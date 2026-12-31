"""The PDB ids an ATLAS chain is filtered against: the tokenizer's training caches.

Reads results/06-paper-closure/authors_archive_cache_names.json.gz (the file names of
the three backbone-cache folders in the authors' archive) and writes the id sets that
`select_chains.py` filters on. Nothing here touches the network and nothing is scored.

A PDB id is read from a cache file name the same way experiments/06-paper-closure/
training_overlap.py reads it: drop an optional `cathN_` prefix, take the first four
characters, lower case.

  misato_real_bb       training cache -> an ATLAS chain with this id is DROPPED
  bioemu_cath_real_bb  training cache -> an ATLAS chain with this id is DROPPED
  mdcath_real_bb       evaluation set -> recorded per chain, never filtered on

Run:  .venvs/ensembits-eval/bin/python -I \
        projects/ensembits-eval/experiments/09-arxiv-closure/atlas_prep/training_overlap_sets.py
"""
from __future__ import annotations

import gzip
import json
import re
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[3]
ARCHIVE = PROJECT / "results" / "06-paper-closure" / "authors_archive_cache_names.json.gz"
OUT = PROJECT / "data" / "09-arxiv-closure" / "atlas" / "training_overlap_ids.json"

# Which folders are training (filter on) and which are evaluation (record only).
FILTER_ON = ("misato_real_bb", "bioemu_cath_real_bb")
RECORD_ONLY = ("mdcath_real_bb",)


def pdb_ids(names: list) -> set:
    """The distinct PDB ids in a list of cache file names."""
    ids = set()
    for name in names:
        stem = name.rsplit(".", 1)[0]
        stem = re.sub(r"^cath\d+_", "", stem)
        ids.add(stem[:4].lower())
    return ids


def main() -> int:
    if not ARCHIVE.exists():
        print(f"no cache-name archive at {ARCHIVE}", file=sys.stderr)
        return 1
    with gzip.open(ARCHIVE, "rt") as handle:
        sets = json.load(handle)["sets"]

    by_folder = {folder: pdb_ids(sets[folder]) for folder in FILTER_ON + RECORD_ONLY}
    drop = set().union(*(by_folder[folder] for folder in FILTER_ON))
    record = set().union(*(by_folder[folder] for folder in RECORD_ONLY))

    payload = {
        "note": "PDB ids of the Ensembits training caches. An ATLAS chain whose PDB id is "
                "in `drop_if_in` is removed (training overlap); `record_if_in` is the mdCATH "
                "evaluation set, recorded per chain and never filtered on. Overlap means the "
                "entry's id is in a cache folder; it does not mean the same chain or frames "
                "were trained on, and an absent id can still be seen through a homolog.",
        "source": str(ARCHIVE.relative_to(PROJECT)),
        "files_per_folder": {folder: len(sets[folder]) for folder in by_folder},
        "distinct_ids_per_folder": {folder: len(ids) for folder, ids in by_folder.items()},
        "drop_if_in": sorted(drop),
        "record_if_in": sorted(record),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload))
    print(json.dumps({k: v for k, v in payload.items()
                      if k not in ("drop_if_in", "record_if_in")}, indent=1))
    print(f"drop_if_in: {len(drop)} ids    record_if_in: {len(record)} ids")
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
