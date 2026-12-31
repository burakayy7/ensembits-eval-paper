"""The rule that picks 20 ATLAS chains, in code. Metadata only; no trajectory is read.

This file is the pre-registration. It was written and frozen BEFORE any ATLAS chain
list was in hand (the host blocks this agent: see README.md), so the rule cannot have
been tuned to the data it selects. README.md states the same rule in words.

    filters, in this order, each surviving count recorded
      F0  every chain in the ATLAS list
      F1  training overlap: drop pdb_id in drop_if_in (MISATO | BioEmu-CATH).
          in_mdcath is recorded per chain and never filtered on
      F2  length: keep 16 <= length <= 350
      F3  single chain: keep one chain id per list entry, as ATLAS supplies it
      F4  gap: drop a chain the metadata marks as holding modelled (unresolved in the
          crystal) residues, when the list exposes such a field. ATLAS modelled every
          gap of <= 10 residues before simulating, so the supplied topology is gapless
          either way; extract_frames.py checks the topology again and drops a chain
          whose residue numbers are not consecutive

    buckets
      length  S 16-120, M 121-200, L 201-350
      class   mainly_alpha, mainly_beta, alpha_beta, other, unknown
              (unknown when the list gives no class: the rule then degenerates to the
              length buckets alone, which is said here in advance)
      bucket order is length S, M, L and within each the class order above

    selection
      within a bucket, sort by (pdb_id, chain_id) ascending -- pure metadata
      round-robin across buckets in bucket order, one chain per turn, until 20
      at most one chain per PDB id, so 20 chains come from 20 entries
      a bucket that runs out is skipped; if fewer than 20 exist, take all and say so

    replacement
      a chosen chain that fails download or the extract_frames.py checks is dropped,
      recorded with its reason, and replaced by the next unused candidate IN THE SAME
      BUCKET in that bucket's sorted order; if that bucket is exhausted, by the next
      unused candidate from the next bucket in bucket order (the round-robin simply
      carries on from where it stopped). Re-run with --exclude to apply this.

Run:
  .venvs/ensembits-eval/bin/python -I .../atlas_prep/select_chains.py CHAIN_LIST [--exclude ID ...]

CHAIN_LIST is ATLAS's own chain list (.csv/.tsv/.json). Required columns, by any of the
aliases below: a PDB id, a chain id and a residue count. The script refuses a list whose
required columns it cannot find rather than guessing.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[3]
OUT = PROJECT / "data" / "09-arxiv-closure" / "atlas"
IDS = OUT / "training_overlap_ids.json"

ALIASES = {
    "pdb_id": ("pdb_id", "pdb", "pdbid", "pdb_code", "entry", "entry_id", "PDB", "PDB_ID"),
    "chain_id": ("chain_id", "chain", "chainid", "auth_chain", "chain_name", "Chain"),
    "length": ("length", "n_residues", "nres", "num_residues", "size", "seq_length",
               "sequence_length", "residues", "Length"),
}
OPTIONAL = {
    "class": ("class", "structural_class", "cath_class", "ecod_class", "sse_class",
              "secondary_structure_class", "x_class", "ecod_x", "Class"),
    "resolution": ("resolution", "reso", "resolution_A", "Resolution"),
    "release_date": ("release_date", "deposition_date", "date", "released"),
    "modelled": ("modelled_residues", "modeled_residues", "n_modelled", "gaps",
                 "missing_residues", "n_missing", "modelled"),
}

LENGTH_BUCKETS = (("S", 16, 120), ("M", 121, 200), ("L", 201, 350))
CLASS_ORDER = ("mainly_alpha", "mainly_beta", "alpha_beta", "other", "unknown")
TARGET = 20

# How a raw class label is mapped onto the four class buckets. Substring match, lower
# case, first hit in this order wins.
CLASS_MAP = (
    ("mainly_alpha", ("mainly alpha", "mainly-alpha", "all alpha", "all-alpha", "alpha/alpha",
                      "a-class", "1.", "arc")),
    ("mainly_beta", ("mainly beta", "mainly-beta", "all beta", "all-beta", "beta/beta",
                     "b-class", "2.", "brc")),
    ("alpha_beta", ("alpha beta", "alpha-beta", "alpha/beta", "a/b", "a+b", "3.", "abc")),
    ("other", ("few secondary", "irregular", "special", "coil", "4.", "other")),
)


def class_bucket(raw) -> str:
    if raw is None or str(raw).strip() == "":
        return "unknown"
    text = str(raw).strip().lower()
    for bucket, needles in CLASS_MAP:
        if any(needle in text for needle in needles):
            return bucket
    return "other"


def length_bucket(length: int):
    for name, low, high in LENGTH_BUCKETS:
        if low <= length <= high:
            return name
    return None


def read_rows(path: Path) -> list:
    text = path.read_text()
    if path.suffix.lower() == ".json" or text.lstrip()[:1] in "[{":
        data = json.loads(text)
        if isinstance(data, dict):
            for key in ("chains", "proteins", "data", "entries", "results"):
                if isinstance(data.get(key), list):
                    data = data[key]
                    break
            else:
                data = [dict(v, **{"_key": k}) if isinstance(v, dict) else {"_key": k, "value": v}
                        for k, v in data.items()]
        return [row for row in data if isinstance(row, dict)]
    delimiter = "\t" if path.suffix.lower() in (".tsv", ".tab") else ","
    return list(csv.DictReader(text.splitlines(), delimiter=delimiter))


def find_column(fields, aliases):
    lowered = {str(f).strip().lower(): f for f in fields}
    for alias in aliases:
        if alias.lower() in lowered:
            return lowered[alias.lower()]
    return None


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("chain_list", type=Path)
    parser.add_argument("--exclude", nargs="*", default=[],
                        help="pdbid_chain of a chain that failed; the replacement rule "
                             "then takes the next unused candidate in the same bucket")
    args = parser.parse_args()

    if not IDS.exists():
        print(f"run training_overlap_sets.py first: no {IDS}", file=sys.stderr)
        return 1
    overlap = json.loads(IDS.read_text())
    drop_if_in = set(overlap["drop_if_in"])
    record_if_in = set(overlap["record_if_in"])

    rows = read_rows(args.chain_list)
    if not rows:
        print(f"{args.chain_list} holds no rows", file=sys.stderr)
        return 1
    fields = list(rows[0].keys())
    columns = {}
    for key, aliases in ALIASES.items():
        column = find_column(fields, aliases)
        if column is None:
            print(f"{args.chain_list}: no column for {key!r}. Looked for {list(aliases)}; "
                  f"the file has {fields}. Add the alias rather than guessing.", file=sys.stderr)
            return 1
        columns[key] = column
    for key, aliases in OPTIONAL.items():
        columns[key] = find_column(fields, aliases)

    excluded = {item.lower() for item in args.exclude}
    counts = {"F0_atlas_chains": len(rows)}
    candidates, dropped = [], []
    for row in rows:
        pdb = str(row[columns["pdb_id"]]).strip().lower()[:4]
        chain = str(row[columns["chain_id"]]).strip()
        try:
            length = int(float(str(row[columns["length"]]).strip()))
        except (TypeError, ValueError):
            dropped.append({"chain": f"{pdb}_{chain}", "filter": "F2_length",
                            "reason": f"length {row[columns['length']]!r} is not a number"})
            continue
        item = {
            "chain": f"{pdb}_{chain}", "pdb_id": pdb, "chain_id": chain, "length": length,
            "class_raw": row.get(columns["class"]) if columns["class"] else None,
            "resolution": row.get(columns["resolution"]) if columns["resolution"] else None,
            "release_date": row.get(columns["release_date"]) if columns["release_date"] else None,
            "modelled_raw": row.get(columns["modelled"]) if columns["modelled"] else None,
            "in_mdcath": pdb in record_if_in,
        }
        if pdb in drop_if_in:
            dropped.append(dict(item, filter="F1_training_overlap",
                                reason="pdb id is in a MISATO or BioEmu-CATH training cache"))
            continue
        if length_bucket(length) is None:
            dropped.append(dict(item, filter="F2_length",
                                reason=f"length {length} is outside 16-350"))
            continue
        item["length_bucket"] = length_bucket(length)
        item["class_bucket"] = class_bucket(item["class_raw"])
        candidates.append(item)

    counts["F1_after_training_overlap"] = counts["F0_atlas_chains"] - sum(
        1 for d in dropped if d["filter"] == "F1_training_overlap")
    counts["F2_after_length"] = len(candidates)

    # F3: ATLAS supplies one chain per entry, but a list may hold two chains of one
    # entry. At most one chain per PDB id, the lowest chain id, decided on metadata.
    by_pdb = {}
    for item in sorted(candidates, key=lambda i: (i["pdb_id"], i["chain_id"])):
        by_pdb.setdefault(item["pdb_id"], []).append(item)
    single, extra = [], []
    for pdb, items in by_pdb.items():
        single.append(items[0])
        for other in items[1:]:
            extra.append(dict(other, filter="F3_single_chain",
                              reason=f"a second chain of entry {pdb}; the rule keeps one"))
    dropped.extend(extra)
    counts["F3_after_single_chain"] = len(single)

    # F4: a metadata gap field, when the list exposes one.
    kept = []
    for item in single:
        raw = item["modelled_raw"]
        flagged = False
        if raw is not None and str(raw).strip() != "":
            text = str(raw).strip().lower()
            if text not in ("0", "0.0", "no", "false", "none", "[]", "{}"):
                flagged = True
        if flagged:
            dropped.append(dict(item, filter="F4_gap",
                                reason=f"metadata marks modelled/missing residues ({raw!r})"))
        else:
            kept.append(item)
    counts["F4_after_gap"] = len(kept)
    counts["F4_gap_field_present"] = columns["modelled"] is not None

    # buckets, then round-robin
    buckets = {}
    for item in kept:
        buckets.setdefault((item["length_bucket"], item["class_bucket"]), []).append(item)
    order = [(length, klass) for length, _, _ in LENGTH_BUCKETS for klass in CLASS_ORDER]
    order = [key for key in order if key in buckets]
    for key in buckets:
        buckets[key].sort(key=lambda i: (i["pdb_id"], i["chain_id"]))

    chosen, used_pdb, cursor = [], set(), {key: 0 for key in buckets}
    while len(chosen) < TARGET and any(cursor[k] < len(buckets[k]) for k in order):
        for key in order:
            if len(chosen) >= TARGET:
                break
            while cursor[key] < len(buckets[key]):
                item = buckets[key][cursor[key]]
                cursor[key] += 1
                is_excluded = item["chain"].lower() in excluded
                if item["pdb_id"] in used_pdb or is_excluded:
                    dropped.append(dict(item, filter="skipped",
                                        reason="excluded by --exclude (failed earlier)"
                                        if is_excluded
                                        else f"entry {item['pdb_id']} already chosen"))
                    continue
                used_pdb.add(item["pdb_id"])
                chosen.append(dict(item, bucket=f"{key[0]}/{key[1]}",
                                   reason=f"next unused chain of bucket {key[0]}/{key[1]} by "
                                          f"(pdb_id, chain_id); round-robin pick "
                                          f"{len(chosen) + 1} of {TARGET}"))
                break

    counts["chosen"] = len(chosen)
    counts["short_of_target"] = max(0, TARGET - len(chosen))
    counts["bucket_sizes"] = {f"{k[0]}/{k[1]}": len(v) for k, v in sorted(buckets.items())}

    OUT.mkdir(parents=True, exist_ok=True)
    fieldnames = ["chain", "pdb_id", "chain_id", "length", "length_bucket", "class_bucket",
                  "class_raw", "resolution", "release_date", "in_mdcath", "bucket", "reason"]
    for name, rowset in (("atlas_candidates.csv", kept), ("atlas_chosen.csv", chosen),
                         ("atlas_dropped.csv", dropped)):
        with open(OUT / name, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames + ["filter"],
                                    extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rowset)
    (OUT / "atlas_selection_counts.json").write_text(json.dumps(
        {"counts": counts, "columns_used": columns,
         "chain_list": str(args.chain_list), "excluded": sorted(excluded)}, indent=1))
    print(json.dumps(counts, indent=1))
    for item in chosen:
        print(f"  {item['chain']:>8}  L={item['length']:<4} {item['bucket']:<18} "
              f"mdcath={item['in_mdcath']}")
    print(f"wrote {OUT}/atlas_chosen.csv and three more")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
