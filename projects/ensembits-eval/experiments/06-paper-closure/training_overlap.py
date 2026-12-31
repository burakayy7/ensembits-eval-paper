"""Post-hoc description (experiment 06, README "Changes after this was frozen", item 2): which of experiment 04's
92 pairs share a PDB entry with a backbone cache the tokenizer was trained on.

Run:  .venvs/ensembits-eval/bin/python -I experiments/06-paper-closure/training_overlap.py

Inputs: results/04-.../pairs_manifest.csv (included pairs) and results/06-paper-closure/authors_archive_cache_names.json.gz
(the file names of the three backbone-cache folders in the authors' archive). Matching is by PDB id: MISATO caches are named
`1LST.npz`, BioEmu-CATH and mdCATH caches by CATH domain (`cath1_1b43A02.npz`, `12asA00.npz`), whose first four characters
after any `cathN_` prefix are the PDB id. "Overlap" means the entry's id is in a training folder; it does not mean the exact
chain, ligand state or frames were trained on, and an id that is absent can still be seen through a homolog. Nothing is scored.
"""
from __future__ import annotations

import csv
import gzip
import json
import re
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[2]
RESULTS = PROJECT / "results"
OUT = RESULTS / "06-paper-closure"

names = json.load(gzip.open(OUT / "authors_archive_cache_names.json.gz", "rt"))["sets"]


def pdb_ids(folder: str) -> set:
    ids = set()
    for n in names[folder]:
        stem = n.rsplit(".", 1)[0]
        stem = re.sub(r"^cath\d+_", "", stem)
        ids.add(stem[:4].lower())
    return ids


SETS = {"misato": pdb_ids("misato_real_bb"), "bioemu_cath": pdb_ids("bioemu_cath_real_bb"), "mdcath_eval": pdb_ids("mdcath_real_bb")}
rows = []
with open(RESULTS / "04-single-chain-hinge-benchmark" / "pairs_manifest.csv", newline="") as handle:
    for r in csv.DictReader(handle):
        if r["included"].lower() not in ("true", "1", "yes"):
            continue
        a, b = r["entry_a"].lower(), r["entry_b"].lower()
        row = {"pair_id": r["pair_id"], "role": r["role"], "subgroup": r["subgroup"], "entry_a": r["entry_a"], "entry_b": r["entry_b"]}
        for key, ids in SETS.items():
            row[f"a_in_{key}"] = a in ids
            row[f"b_in_{key}"] = b in ids
        row["either_in_training"] = any(row[f"{x}_in_{k}"] for x in "ab" for k in ("misato", "bioemu_cath"))
        row["both_in_training"] = all(any(row[f"{x}_in_{k}"] for k in ("misato", "bioemu_cath")) for x in "ab")
        rows.append(row)

fields = list(rows[0])
with open(OUT / "exp04_training_overlap.csv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields)
    writer.writeheader()
    writer.writerows(rows)


def count(pick, key):
    sel = [r for r in rows if pick(r)]
    return len(sel), sum(1 for r in sel if r[key])


summary = {"pairs": len(rows), "set_sizes_in_pdb_ids": {k: len(v) for k, v in SETS.items()}}
for label, pick in (("all", lambda r: True), ("movers", lambda r: r["role"] == "mover"), ("controls", lambda r: r["role"] == "control"),
                    ("xray", lambda r: r["subgroup"] == "xray"), ("cryoem", lambda r: r["subgroup"] != "xray")):
    n, either = count(pick, "either_in_training")
    _, both = count(pick, "both_in_training")
    summary[label] = {"pairs": n, "either_entry_in_a_training_cache": either, "both_entries_in_a_training_cache": both}
(OUT / "exp04_training_overlap.json").write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))
