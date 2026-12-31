"""Make candidates.csv from the three proposal files, and say what was added by hand.

    python -I merge_candidates.py

`proposals/` holds what three agents proposed from the PDB's public records (X-ray
movers, X-ray same-state controls, cryo-EM movers and controls), unedited. This
adds three columns that are decisions and not facts, so that they are in one place
where they can be read and argued with:

* `fold_group`: proposals that share a fold (the periplasmic binding proteins; the ABC
  exporters; the P-type ATPases; the MFS-like transporters) get one group name, so that
  every macro-average can also be given with a fold counted once. Chosen from the
  protein names, before any score.
* `assembly_exception`: the reason the rule "assembly 1 holds one chain" is waived, for a
  proposal where the PDB's assembly is the crystal's asymmetric unit although the protein
  is a monomer. Each is named here and nowhere else.
* `manual_exclusion`: a proposal left out by a decision in the README (a partner that
  defines the state), kept in the list so that it shows as excluded and why.

Nothing here looks at a structure or at Ensembits.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROPOSALS = HERE / "proposals"
OUT = HERE / "candidates.csv"

FILES = [("xray_movers", "xray_candidates.csv"), ("xray_controls", "xray_controls_candidates.csv"),
         ("em", "em_candidates.csv")]
COLUMNS = ["role", "family", "protein", "uniprot", "cluster30", "method", "entry_1", "chain_1", "label_1",
           "resolution_1", "entry_2", "chain_2", "label_2", "resolution_2", "partners", "space_group_1",
           "space_group_2", "motion_note", "source", "notes", "proposed_by", "fold_group", "assembly_exception",
           "manual_exclusion"]

# fold groups: a substring of the protein or family name -> the group
FOLD_GROUPS = [
    (("maltodextrin", "maltose-binding", "mbp", "lysine-arginine-ornithine", "lao", "glutamine-binding", "glnbp",
      "ribose-binding", "rbp", "leucine", "isoleucine", "glucose/galactose", "galactose-binding", "ggbp", "livbp",
      "phosphate-binding", "arabinose-binding", "periplasmic", "glua2", "ligand-binding core", "lactoferrin",
      "transferrin", "oligopeptide-binding", "sulfate-binding", "histidine-binding"),
     "periplasmic-binding-protein-like (two lobes around a cleft)"),
    (("abcb", "abcc", "abcg", "p-glycoprotein", "p-gp", "cftr", "mrp1", "pdr5"), "ABC transporters"),
    (("atpase", "serca", "spf1", "atp13a2"), "P-type ATPases"),
    (("mfs", "slc22", "slc18", "slc15", "spns2", "oct1", "vmat2", "pept1"), "MFS transporters"),
    (("slc6", "sert", "gat1", "leut"), "LeuT-fold transporters"),
    (("mura", "epsps", "enolpyruvyl"), "inside-out alpha/beta (MurA, EPSP synthase)"),
    (("pepck", "phosphoenolpyruvate carboxykinase"), "PEP carboxykinases"),
    (("p450", "cytochrome p450"), "cytochromes P450"),
    (("lipase",), "lipases"),
    (("murd", "fpgs", "folylpolyglutamate", "mur ligase"), "Mur ligase fold"),
    (("eftu", "elongation factor tu", "eef2", "elongation factor 2"), "translation GTPases"),
]

# Rows added by hand: the pair the brief names that the proposals leave out. It is proposed here, and
# curate.py checks it like any other.
HAND_ROWS = [{
    "role": "mover", "family": "adk_classic", "protein": "adenylate kinase (E. coli)", "uniprot": "P69441",
    "method": "X-RAY DIFFRACTION", "entry_1": "4AKE", "chain_1": "A", "label_1": "apo, open", "resolution_1": "2.2",
    "entry_2": "1AKE", "chain_2": "A", "label_2": "Ap5A-bound, closed", "resolution_2": "2.0",
    "motion_note": "hinge; LID and NMP-binding domains close over the core",
    "source": "the brief names AdK; experiments 02 and 03 use chain A of these two entries; Muller et al. 1996 (1AKE) and Muller & Schulz 1992 (4AKE)",
    "notes": "The proposals left this pair out because 4AKE's assembly 1 is an author-defined dimer (two chains of one asymmetric unit); adenylate kinase is a monomer in solution.",
    "proposed_by": "hand (the brief)",
    "assembly_exception": "E. coli adenylate kinase is a monomer in solution (214 residues, one chain); the PDB's assembly 1 "
                          "for 4AKE is the two-chain asymmetric unit, author-defined as dimeric. Waived because the brief names AdK "
                          "and experiments 02 and 03 use chain A of 4AKE and 1AKE; one chain is read."}]

MANUAL_EXCLUSIONS = {
    # (role, entry_1) -> reason
    ("mover", "4X8H"): "the same family as the classic adenylate kinase pair 4AKE/1AKE, which the brief names and experiments "
                       "02 and 03 use; this one (P177A mutants) was the proposals' stand-in for it, because 4AKE's assembly 1 is a dimer "
                       "(README, 'Added after, before any score')",
    ("mover", "7UL4"): "a partner that defines the state: the active entry is bound to a G protein and the inactive one to an antagonist "
                       "and a megabody; the comparison is of complexes, not of one chain (README, 'Added after, before any score')",
    ("mover", "7Z4L"): "a partner that defines the state: the two states differ in the nucleic acid bound (an R-loop of 18 nucleotides, "
                       "checkpoint against catalytic), which is not a state of the chain alone (README, 'Added after, before any score')",
}


def fold_group(row: dict) -> str:
    text = (row["family"] + " " + row["protein"]).lower()
    for keys, name in FOLD_GROUPS:
        if any(k in text for k in keys):
            return name
    return row["family"]


def main() -> int:
    rows = []
    for tag, name in FILES:
        path = PROPOSALS / name
        if not path.is_file():
            print(f"missing {path.relative_to(HERE)}: not merged", file=sys.stderr)
            continue
        with open(path, newline="") as handle:
            for row in csv.DictReader(handle):
                row = {k: (row.get(k) or "").strip() for k in COLUMNS}
                row["proposed_by"] = tag
                row["fold_group"] = fold_group(row)
                row["manual_exclusion"] = MANUAL_EXCLUSIONS.get((row["role"], row["entry_1"].upper()), "")
                rows.append(row)
    for hand in HAND_ROWS:
        row = {k: hand.get(k, "") for k in COLUMNS}
        row["fold_group"] = fold_group(row)
        rows.append(row)
    with open(OUT, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    by = {}
    for r in rows:
        by[(r["proposed_by"], r["role"])] = by.get((r["proposed_by"], r["role"]), 0) + 1
    print(f"wrote {OUT.name}: {len(rows)} proposals " + ", ".join(f"{k[0]} {k[1]} {v}" for k, v in sorted(by.items())))
    print("fold groups: " + ", ".join(sorted({r['fold_group'] for r in rows if r['fold_group'] != r['family']})))
    print("assembly exceptions: " + ", ".join(r["family"] for r in rows if r["assembly_exception"]))
    print("manual exclusions: " + ", ".join(r["family"] for r in rows if r["manual_exclusion"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
