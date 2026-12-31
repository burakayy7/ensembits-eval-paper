"""Stage 1 of experiment 08: the structures the simulations start from. No network, no Ensembits, no MD.

    python -I prepare.py            # writes data/inputs/ensembits-eval-08/*.pdb and structures.json

Three proteins are new here: elongation factor Tu, arginine kinase and phosphoglycerate kinase, each a pair
from experiment 04's verified list with an unresolved gap in the chain. LIVBP is not written again: its files
are experiment 05's (`data/inputs/ensembits-eval-05/livbp_*.pdb`, made then and held back for time only), and
this script checks their hashes against experiment 05's own record.

For each new protein: read one chain of each state with the strict reader, align the two states by sequence as
experiment 04 did, keep the residues both have, and write each state as a clean one-chain file: the ATOM records
of those residues and **the chain's SEQRES records**, nothing else. Ligands, ions, waters and every other chain
are not written. The SEQRES records are what lets the platform's PDBFixer build the residues an unresolved gap
leaves out (it builds internal gaps only; chain ends are left alone): without them the two sides of a gap are
bonded to each other across 8 to 11 Angstrom, which was measured (ArgK 8.3 A, PGK 10.6 A) before this was written.
A built loop is a guess; it is simulated, and it is left out of every frame's backbone before anything is
compared (`backbone.load(..., numbers=...)`), so that residue i of an array is residue i of the start structure.

What is recorded per state: the residue numbers of the clean file (`numbers`), the numbers the platform is to
build (`built_ids`: every integer inside a gap between two of them), and a sequence check across the two states.

Run it as `python -I`: the inputs are downloaded files and are untrusted.
"""

from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ROOT = PROJECT.parents[1]
sys.path.insert(0, str(PROJECT))

from ensembits_eval import backbone, hingebench as hb       # noqa: E402

DATA = PROJECT / "data" / "04-single-chain-hinge"
OUT = ROOT / "data" / "inputs" / "ensembits-eval-08"
EXP05_INPUTS = ROOT / "data" / "inputs" / "ensembits-eval-05"
EXP05_STRUCTURES = PROJECT / "experiments" / "05-multiframe-hinge-benchmark" / "structures.json"
MANIFEST04 = PROJECT / "results" / "04-single-chain-hinge-benchmark" / "pairs_manifest.csv"
WRITTEN = HERE / "structures.json"

# key, protein, pair id (experiment 04), why it is here
PANEL = [
    {"key": "livbp", "protein": "leucine/isoleucine/valine-binding protein, E. coli", "reuse": True,
     "pair_id": "mov-xray-livbp-1z15-1z16",
     "role": "PBP type I, the largest rotation at low z (58 degrees, 6.4 A RMSD); no gap; held back from experiment 05 for time only"},
    {"key": "eftu", "protein": "elongation factor Tu, E. coli", "reuse": False, "pair_id": "mov-xray-eftu-6eze-2bvn",
     "role": "domain 1 turns about 90 degrees against domains 2 and 3 (11.3 A RMSD); a nucleotide-state switch"},
    {"key": "argk", "protein": "arginine kinase, Limulus polyphemus", "reuse": False, "pair_id": "mov-xray-argk-3m10-1m15",
     "role": "guanidino kinase domain closure (35 degrees, 3.1 A) with a loop folding"},
    {"key": "pgk", "protein": "phosphoglycerate kinase 1, human", "reuse": False, "pair_id": "mov-xray-pgk-2xe6-2wzb",
     "role": "hinge-bending domain closure (29 degrees, 99.5% closure share, 3.7 A)"},
    # added 2026-12-25 after the README was frozen, on the user's decision (README, "Changes after this was frozen"): run only
    # if fewer than three of the four above stay apart
    {"key": "murd", "protein": "UDP-N-acetylmuramoyl-L-alanine:D-glutamate ligase MurD, E. coli", "reuse": False,
     "pair_id": "mov-xray-murd-1eeh-2uag",
     "role": "C-terminal domain turns about 107 degrees (14.1 A RMSD), Mur ligase closure; three gaps; the one verified pair that met the rule and was held back for time"},
]


def sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def clean_chain(path: Path, chain: str, numbers: set) -> tuple[list, dict]:
    """ATOM lines of one chain, restricted to `numbers`, first alternate location, chain id A; hydrogens are not
    kept (some high-resolution entries carry them, the build adds its own)."""
    lines, seen, left = [], {}, {"hetatm": 0, "altloc_second": 0, "other_chain": 0, "residue_not_aligned": 0, "hydrogen": 0}
    for line in open(path, errors="replace"):
        record = line[:6]
        if record == "HETATM":
            left["hetatm"] += 1
            continue
        if record != "ATOM  ":
            continue
        if line[21] != chain:
            left["other_chain"] += 1
            continue
        number = int(line[22:26])
        if number not in numbers:
            left["residue_not_aligned"] += 1
            continue
        if line[26] != " ":
            raise SystemExit(f"{path}: insertion code at residue {number}; refused as everywhere else")
        if line[76:78].strip() == "H":
            left["hydrogen"] += 1
            continue
        key = (number, line[12:16])
        alt = line[16]
        if alt != " ":
            first = seen.setdefault(key, alt)
            if alt != first:
                left["altloc_second"] += 1
                continue
        seen.setdefault(key, " ")
        lines.append(line[:16] + " " + line[17:21] + "A" + line[22:54] + "  1.00" + line[60:].rstrip("\n").ljust(26)[:26] + "\n")
    return lines, left


def seqres_lines(path: Path, chain: str) -> list:
    return [line[:11] + "A" + line[12:] for line in open(path, errors="replace") if line.startswith("SEQRES") and line[11] == chain]


def residues_in(lines: list) -> list:
    out = []
    for line in lines:
        key = (int(line[22:26]), line[17:20])
        if not out or out[-1] != key:
            out.append(key)
    return out


def manifest_row(pair_id: str) -> dict:
    for row in csv.DictReader(open(MANIFEST04)):
        if row["pair_id"] == pair_id:
            return row
    raise SystemExit(f"{pair_id} is not in experiment 04's manifest")


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    report = {}
    old = json.loads(EXP05_STRUCTURES.read_text())
    for spec in PANEL:
        row = manifest_row(spec["pair_id"])
        id_a, id_b, chain_a, chain_b = row["entry_a"], row["entry_b"], row["chain_a"] or "A", row["chain_b"] or "A"
        path_a, path_b = DATA / id_a / f"{id_a}.pdb", DATA / id_b / f"{id_b}.pdb"
        pair = hb.build_pair(path_a, chain_a, path_b, chain_b)
        if pair.aligned.mismatches:
            raise SystemExit(f"{spec['key']}: {len(pair.aligned.mismatches)} sequence differences between the states")
        if int(row["residues_aligned"]) != pair.residues:
            raise SystemExit(f"{spec['key']}: {pair.residues} residues aligned now, experiment 04 had {row['residues_aligned']}")
        info = {"protein": spec["protein"], "role": spec["role"], "pair_id": spec["pair_id"], "residues": int(pair.residues),
                "breaks": int(pair.notes["breaks"]), "ca_rmsd_aligned_A": float(hb.pairs.ca_rmsd(pair.coords_a, pair.coords_b)),
                "ligands_stripped": {"open": row["ligands_a"].split(), "closed": row["ligands_b"].split()},
                "left_out_to_match": {"open": len(pair.aligned.only_first), "closed": len(pair.aligned.only_second)}, "states": {}}
        for state, path, chain, entry, numbers in (("open", path_a, chain_a, id_a, pair.numbers_a),
                                                   ("closed", path_b, chain_b, id_b, pair.numbers_b)):
            numbers = [int(n) for n in numbers]
            record = {"entry": entry, "chain": chain, "source_sha256": sha(path), "numbers_first_last": [numbers[0], numbers[-1]]}
            if spec["reuse"]:
                target = EXP05_INPUTS / f"{spec['key']}_{state}.pdb"
                recorded = old[spec["key"]]["states"][state]
                if sha(target) != recorded["sha256"]:
                    raise SystemExit(f"{target.name} is not the file experiment 05 recorded")
                record |= {"input": str(target.relative_to(ROOT)), "sha256": recorded["sha256"], "residues": recorded["residues"],
                           "atoms": recorded["atoms"], "numbers": numbers, "built_ids": [], "left_out": recorded["left_out"],
                           "sequence": recorded["sequence"], "note": "experiment 05's file, unchanged"}
            else:
                lines, left = clean_chain(path, chain, set(numbers))
                kept = residues_in(lines)
                if [n for n, _ in kept] != numbers:
                    raise SystemExit(f"{spec['key']} {state}: the clean file holds residues {kept[:3]}..., the alignment {numbers[:3]}...")
                built = [n for a, b in zip(numbers, numbers[1:]) if b != a + 1 for n in range(a + 1, b)]
                seqres = seqres_lines(path, chain)
                if built and not seqres:
                    raise SystemExit(f"{spec['key']} {state}: a gap and no SEQRES records; the platform could not build it")
                target = OUT / f"{spec['key']}_{state}.pdb"
                target.write_text("".join(seqres) + "".join(lines) + "TER\nEND\n")
                record |= {"input": str(target.relative_to(ROOT)), "sha256": sha(target), "residues": len(kept), "atoms": len(lines),
                           "numbers": numbers, "built_ids": built, "seqres_lines": len(seqres), "left_out": left,
                           "sequence": "".join(backbone.ONE_LETTER.get(name, "X") for _, name in kept)}
            info["states"][state] = record
        if info["states"]["open"]["sequence"] != info["states"]["closed"]["sequence"]:
            raise SystemExit(f"{spec['key']}: the two clean files do not have one sequence")
        if len(info["states"]["open"]["built_ids"]) != len(info["states"]["closed"]["built_ids"]):
            print(f"  note: {spec['key']} has {len(info['states']['open']['built_ids'])} built residues in the open state and "
                  f"{len(info['states']['closed']['built_ids'])} in the closed state")
        report[spec["key"]] = info
    WRITTEN.write_text(json.dumps(report, indent=1) + "\n")
    print(f"{'protein':7s} {'aligned':>7s} {'RMSD':>6s} {'state':6s} {'entry':5s} {'chain':5s} {'atoms':>6s} {'to build':>9s}  stripped")
    for key, info in report.items():
        for state, record in info["states"].items():
            print(f"{key:7s} {info['residues']:7d} {info['ca_rmsd_aligned_A']:6.2f} {state:6s} {record['entry']:5s} {record['chain']:5s} "
                  f"{record['atoms']:6d} {len(record['built_ids']):9d}  {', '.join(info['ligands_stripped'][state]) or '-'}"
                  f"{'  (left out to match: ' + str(info['left_out_to_match'][state]) + ')' if info['left_out_to_match'][state] else ''}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
