"""Stage 1 of experiment 07: the structures the simulations start from. No network, no Ensembits, no MD.

    python -I prepare.py            # writes data/inputs/ensembits-eval-07/*.pdb and structures.json

Two files, both of maltodextrin-binding protein (MBP):

  mbp_closed_maltose.pdb   experiment 05's closed state (1ANF chain A, 370 residues, ATOM records only) with the
                           maltose that 1ANF holds put back: its two alpha-D-glucopyranose residues (chain B,
                           HETATM `GLC` 1 and 2, bonded O4 of 1 to C1 of 2 by a LINK record) written with the residue
                           and atom names of the GLYCAM_06j force field that OpenMM ships, so that
                           `openmm.sample` with `keep_hetero` can parameterise them:

                             GLC B1, its O1                  ->  ROH   (the reducing end's hydroxyl)
                             GLC B1, the other 11 atoms      ->  4GA   (alpha-D-Glcp, O4 substituted)
                             GLC B2 (it has no O1)           ->  0GA   (alpha-D-Glcp, the non-reducing end)

                           Atom names are 1ANF's, which are GLYCAM's heavy-atom names; hydrogens are added by the
                           run. Every atom keeps the coordinate 1ANF gives it. The bonds between the residues
                           (ROH.O1-4GA.C1 and 4GA.O4-0GA.C1) and inside them are written as CONECT records, from
                           the distances in 1ANF, because a residue the force field has not seen as a chain has no
                           other way to say what is bonded to what.
  mbp_open_b.pdb           experiment 05's open state, byte for byte (1OMP chain A, no ligand), under a new name so
                           that its ensemble has its own label.

Nothing in either file is edited by hand and no coordinate is changed; `structures.json` records that, and the
checks that were made, so that an independent reader can repeat them. Run it as `python -I`: the source files are
downloaded and untrusted.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ROOT = PROJECT.parents[1]

CLEAN = ROOT / "data" / "inputs" / "ensembits-eval-05"
SOURCE = PROJECT / "data" / "04-single-chain-hinge" / "1ANF" / "1ANF.pdb"
OUT = ROOT / "data" / "inputs" / "ensembits-eval-07"
WRITTEN = HERE / "structures.json"
EXP05 = HERE.parent / "05-multiframe-hinge-benchmark" / "structures.json"

BOND_MAX = 1.75          # A: the longest covalent bond between two heavy atoms here (C-C 1.54, C-O 1.43)
GLYCAM_NAMES = {"ROH": ("O1",),
                "4GA": ("C1", "C2", "C3", "C4", "C5", "C6", "O2", "O3", "O4", "O5", "O6"),
                "0GA": ("C1", "C2", "C3", "C4", "C5", "C6", "O2", "O3", "O4", "O5", "O6")}


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def fields(line: str) -> dict:
    return {"name": line[12:16].strip(), "res": line[17:20].strip(), "chain": line[21], "seq": int(line[22:26]),
            "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])), "element": line[76:78].strip()}


def main() -> int:
    exp05 = json.loads(EXP05.read_text())["mbp"]["states"]
    clean_closed = (CLEAN / "mbp_closed.pdb").read_bytes()
    clean_open = (CLEAN / "mbp_open.pdb").read_bytes()
    source = SOURCE.read_bytes()
    for what, data, expected in (("experiment 05's closed MBP file", clean_closed, exp05["closed"]["sha256"]),
                                 ("experiment 05's open MBP file", clean_open, exp05["open"]["sha256"]),
                                 ("1ANF as downloaded", source, exp05["closed"]["source_sha256"])):
        if sha(data) != expected:
            raise SystemExit(f"{what} is not the file experiment 05 recorded: {sha(data)} against {expected}")

    protein = [line for line in clean_closed.decode().splitlines() if line.startswith("ATOM")]
    last = int(protein[-1][22:26])
    sugar = [line for line in source.decode().splitlines()
             if line.startswith("HETATM") and line[17:20] == "GLC" and line[21] == "B"]
    link = [line for line in source.decode().splitlines() if line.startswith("LINK")]
    if len(sugar) != 23 or [fields(l)["seq"] for l in sugar].count(1) != 12 or [fields(l)["seq"] for l in sugar].count(2) != 11:
        raise SystemExit("1ANF chain B is not the two glucose residues (12 and 11 heavy atoms) this expects")
    if not any(l[12:16].strip() == "O4" and l[17:20] == "GLC" and l[22:26].strip() == "1"
               and l[42:46].strip() == "C1" and l[47:50] == "GLC" and l[52:56].strip() == "2" for l in link):
        raise SystemExit("1ANF's LINK record does not join O4 of GLC B1 to C1 of GLC B2")

    first = [fields(l) for l in sugar if int(l[22:26]) == 1]
    second = [fields(l) for l in sugar if int(l[22:26]) == 2]
    pieces = (("ROH", last + 1, [a for a in first if a["name"] == "O1"]),
              ("4GA", last + 2, [a for a in first if a["name"] != "O1"]),
              ("0GA", last + 3, second))
    for residue, _, atoms in pieces:
        if sorted(a["name"] for a in atoms) != sorted(GLYCAM_NAMES[residue]):
            raise SystemExit(f"{residue}: atoms {sorted(a['name'] for a in atoms)} are not GLYCAM's heavy atoms for it")

    lines, serial = [], 0
    for line in protein:
        serial += 1
        lines.append(line[:6] + "%5d" % serial + line[11:])
    lines.append("TER")
    placed = {}
    for residue, number, atoms in pieces:
        for a in atoms:
            serial += 1
            placed[serial] = (residue, a["name"], a["xyz"])
            lines.append("HETATM%5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s"
                         % (serial, a["name"] if len(a["name"]) == 4 else " " + a["name"], residue, number, *a["xyz"], a["element"]))
    bonds = []
    for a, (_, _, p) in placed.items():
        near = [b for b, (_, _, q) in placed.items() if b != a and math.dist(p, q) < BOND_MAX]
        bonds.append((a, near))
        lines.append("CONECT%5d" % a + "".join("%5d" % b for b in near))
    lines.append("END")
    written = ("\n".join(lines) + "\n").encode()

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "mbp_closed_maltose.pdb").write_bytes(written)
    (OUT / "mbp_open_b.pdb").write_bytes(clean_open)

    # checks on what was written, read back from the files
    back = (OUT / "mbp_closed_maltose.pdb").read_text().splitlines()
    protein_back = [fields(l) for l in back if l.startswith("ATOM")]
    protein_src = [fields(l) for l in clean_closed.decode().splitlines() if l.startswith("ATOM")]
    moved = max(max(abs(x - y) for x, y in zip(a["xyz"], b["xyz"])) for a, b in zip(protein_back, protein_src))
    sugar_back = [fields(l) for l in back if l.startswith("HETATM")]
    sugar_src = {(a["res"], a["seq"], a["name"]): a for a in (fields(l) for l in sugar)}
    sugar_moved = 0.0
    for a in sugar_back:
        key = ("GLC", 1 if a["res"] in ("ROH", "4GA") else 2, a["name"])
        sugar_moved = max(sugar_moved, max(abs(x - y) for x, y in zip(a["xyz"], sugar_src[key]["xyz"])))
    heavy_bonds = sum(len(near) for _, near in bonds) // 2
    between = [(placed[a][0], placed[a][1], placed[b][0], placed[b][1], round(math.dist(placed[a][2], placed[b][2]), 3))
               for a, near in bonds for b in near if a < b and placed[a][0] != placed[b][0]]
    expect_between = {("ROH", "O1", "4GA", "C1"), ("4GA", "O4", "0GA", "C1")}
    if {t[:4] for t in between} != expect_between:
        raise SystemExit(f"the bonds between the three residues are {between}, expected {sorted(expect_between)}")
    record = {
        "experiment": "07-liganded-hinges",
        "protein": "maltodextrin-binding protein, E. coli",
        "closed_with_maltose": {
            "entry": "1ANF", "chain": "A (protein) and the maltose, which 1ANF files under chain B",
            "source_sha256": sha(source), "protein_input": "data/inputs/ensembits-eval-05/mbp_closed.pdb",
            "protein_input_sha256": sha(clean_closed),
            "input": "data/inputs/ensembits-eval-07/mbp_closed_maltose.pdb", "sha256": sha(written),
            "protein_residues": len({a["seq"] for a in protein_back}), "protein_atoms": len(protein_back),
            "ligand_residues": ["ROH", "4GA", "0GA"], "ligand_heavy_atoms": len(sugar_back),
            "mapping": {"GLC B1 O1": "ROH O1", "GLC B1 (other 11 atoms)": "4GA", "GLC B2": "0GA"},
            "bonds_between_residues": between, "heavy_atom_bonds_written": heavy_bonds,
            "max_protein_coordinate_change_A": moved, "max_ligand_coordinate_change_A": sugar_moved,
            "glycosidic_C1_O4_A": next(t[4] for t in between if t[0] == "4GA"),
            "link_record": link[0].strip() if link else None,
        },
        "open": {
            "entry": "1OMP", "chain": "A", "source_sha256": exp05["open"]["source_sha256"],
            "input": "data/inputs/ensembits-eval-07/mbp_open_b.pdb", "sha256": sha(clean_open),
            "identical_to": "data/inputs/ensembits-eval-05/mbp_open.pdb", "ligand": "none in 1OMP",
        },
    }
    WRITTEN.write_text(json.dumps(record, indent=1) + "\n")
    print(json.dumps({k: v for k, v in record["closed_with_maltose"].items() if k not in ("mapping", "link_record")}, indent=1))
    print("open:", record["open"]["sha256"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
