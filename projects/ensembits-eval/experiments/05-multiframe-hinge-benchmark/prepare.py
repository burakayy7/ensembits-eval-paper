"""Stage 1 of experiment 05: the structures the simulations start from. No network, no Ensembits, no MD.

    python -I prepare.py            # writes data/inputs/ensembits-eval-05/*.pdb and prints the panel

For each new protein: read one chain of each state with the strict reader (ATOM
records only, first alternate location, no insertion codes), align the two
states by sequence exactly as experiment 04 did, keep the residues both have,
and write each state as a clean one-chain file with nothing in it but those
residues' ATOM records. Ligands, ions, waters and every other chain are not
written, so `openmm.sample` cannot meet a HETATM residue that happens to be an
amino acid (1LST's bound lysine) and cannot build a loop from a SEQRES record
(there is none). The two states of a protein come out with the same residues in
the same order, so residue i of one is residue i of the other.

Run it as `python -I`: the inputs are downloaded files and are untrusted. The
adenylate kinase states are not written again: experiment 05 reuses
`run_0118_4ake_sample` and `run_0119_1ake_sample`, made from
`data/inputs/4ake.pdb` and `1ake.pdb` chain A.
"""

from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ROOT = PROJECT.parents[1]
sys.path.insert(0, str(PROJECT))

from ensembits_eval import backbone, hingebench as hb       # noqa: E402

DATA = PROJECT / "data" / "04-single-chain-hinge"
OUT = ROOT / "data" / "inputs" / "ensembits-eval-05"
INPUTS = ROOT / "data" / "inputs"
MANIFEST04 = PROJECT / "results" / "04-single-chain-hinge-benchmark" / "pairs_manifest.csv"
WRITTEN = HERE / "structures.json"

# key, protein, open, closed, why it is on the panel
PANEL = [
    {"key": "adk", "protein": "adenylate kinase, E. coli", "reuse": True,
     "a": (INPUTS / "4ake.pdb", "A", "4AKE"), "b": (INPUTS / "1ake.pdb", "A", "1AKE"),
     "runs": {"open": "run_0118_4ake_sample", "closed": "run_0119_1ake_sample"},
     "pair_id": "mov-xray-adk-classic-4ake-1ake",
     "role": "high-NN-changed mover, 54 degree closure; the calibration protein of experiments 02 and 03"},
    {"key": "lao", "protein": "lysine/arginine/ornithine-binding protein, S. typhimurium", "reuse": False,
     "a": (DATA / "2LAO" / "2LAO.pdb", "A", "2LAO"), "b": (DATA / "1LST" / "1LST.pdb", "A", "1LST"),
     "pair_id": "mov-xray-lao-2lao-1lst",
     "role": "rigid low-z classic hinge (52 degrees, 99.9% closure, half of residues change neighbours)"},
    {"key": "livbp", "protein": "leucine/isoleucine/valine-binding protein, E. coli", "reuse": False,
     "a": (DATA / "1Z15" / "1Z15.pdb", "A", "1Z15"), "b": (DATA / "1Z16" / "1Z16.pdb", "A", "1Z16"),
     "pair_id": "mov-xray-livbp-1z15-1z16",
     "role": "rigid low-z classic hinge, the largest rotation here (58 degrees, 6.5 A RMSD) at low z"},
    {"key": "mbp", "protein": "maltodextrin-binding protein, E. coli", "reuse": False,
     "a": (DATA / "1OMP" / "1OMP.pdb", "A", "1OMP"), "b": (DATA / "1ANF" / "1ANF.pdb", "A", "1ANF"),
     "pair_id": "mov-xray-mbp-1omp-1anf",
     "role": "medium hinge (36 degrees, 98% closure); the largest protein of the panel, 370 residues"},
    {"key": "arf6", "protein": "ADP-ribosylation factor 6, human", "reuse": False,
     "a": (DATA / "1E0S" / "1E0S.pdb", "A", "1E0S"), "b": (DATA / "2J5X" / "2J5X.pdb", "A", "2J5X"),
     "pair_id": "mov-xray-arf6-1e0s-2j5x",
     "role": "high-NN-changed mover that is a nucleotide switch rather than a hinge (82% of residues change neighbours)"},
]

BACKBONE_ATOMS = {"N", "CA", "C", "O"}


def sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def clean_chain(path: Path, chain: str, numbers: set) -> tuple[list, dict]:
    """ATOM lines of one chain, restricted to `numbers`, first alternate location, chain id A.

    Returns the lines and a count of what was left out. HETATM records are never
    read, hydrogens in the file (none in an X-ray entry) are kept as written."""
    lines, seen, left = [], {}, {"hetatm": 0, "altloc_second": 0, "other_chain": 0, "residue_not_aligned": 0}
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
    for spec in PANEL:
        (path_a, chain_a, id_a), (path_b, chain_b, id_b) = spec["a"], spec["b"]
        row = manifest_row(spec["pair_id"])
        pair = hb.build_pair(path_a, chain_a, path_b, chain_b)
        if pair.aligned.mismatches:
            raise SystemExit(f"{spec['key']}: {len(pair.aligned.mismatches)} sequence differences between the states; "
                             f"the simulations would not be of one protein")
        if int(row["residues_aligned"]) != pair.residues:
            raise SystemExit(f"{spec['key']}: {pair.residues} residues aligned now, experiment 04 had {row['residues_aligned']}")
        info = {"protein": spec["protein"], "role": spec["role"], "pair_id": spec["pair_id"],
                "residues": int(pair.residues), "breaks": int(pair.notes["breaks"]),
                "ca_rmsd_aligned_A": float(hb.pairs.ca_rmsd(pair.coords_a, pair.coords_b)),
                "ligands_stripped": {"open": row["ligands_a"].split(), "closed": row["ligands_b"].split()},
                "hetatm_amino_acids_not_read": {"open": pair.notes["first"]["hetatm_amino_acids_left_out"],
                                                "closed": pair.notes["second"]["hetatm_amino_acids_left_out"]},
                "left_out_to_match": {"open": len(pair.aligned.only_first), "closed": len(pair.aligned.only_second)},
                "states": {}}
        for state, path, chain, entry, numbers in (("open", path_a, chain_a, id_a, pair.numbers_a),
                                                   ("closed", path_b, chain_b, id_b, pair.numbers_b)):
            record = {"entry": entry, "chain": chain, "source_sha256": sha(path)}
            if spec["reuse"]:
                record |= {"input": str(Path(path).relative_to(ROOT)), "run": spec["runs"][state],
                           "note": "the files of experiments 02 and 03, chain A, named on the structure in plans/adk.toml"}
            else:
                lines, left = clean_chain(path, chain, set(int(n) for n in numbers))
                kept = residues_in(lines)
                if [n for n, _ in kept] != [int(n) for n in numbers]:
                    raise SystemExit(f"{spec['key']} {state}: the clean file holds residues {kept[:3]}..., "
                                     f"the alignment {list(numbers[:3])}...")
                target = OUT / f"{spec['key']}_{state}.pdb"
                target.write_text("".join(lines) + "TER\nEND\n")
                heavy = sum(1 for line in lines if line[76:78].strip() != "H")
                record |= {"input": str(target.relative_to(ROOT)), "sha256": sha(target),
                           "residues": len(kept), "atoms": len(lines), "heavy_atoms": heavy,
                           "numbered": [int(numbers[0]), int(numbers[-1])], "left_out": left,
                           "sequence": "".join(backbone.ONE_LETTER.get(name, "X") for _, name in kept)}
            info["states"][state] = record
        if not spec["reuse"]:
            if info["states"]["open"]["sequence"] != info["states"]["closed"]["sequence"]:
                raise SystemExit(f"{spec['key']}: the two clean files do not have one sequence")
        report[spec["key"]] = info
    WRITTEN.write_text(json.dumps(report, indent=1) + "\n")
    print(f"{'protein':8s} {'res':>4s} {'RMSD':>5s}  {'state':6s} {'entry':5s} {'file atoms':>10s}  stripped")
    for key, info in report.items():
        for state, record in info["states"].items():
            atoms = record.get("atoms", "(reuse)")
            print(f"{key:8s} {info['residues']:4d} {info['ca_rmsd_aligned_A']:5.2f}  {state:6s} {record['entry']:5s} "
                  f"{str(atoms):>10s}  {', '.join(info['ligands_stripped'][state]) or '-'}"
                  f"{'  (left out to match: ' + str(info['left_out_to_match'][state]) + ')' if info['left_out_to_match'][state] else ''}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
