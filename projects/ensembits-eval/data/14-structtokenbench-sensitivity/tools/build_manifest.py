"""Compare this reproduction's kept set against the authors' released, already
filtered splits, and write pairs_manifest.json.

Usage: python -I build_manifest.py <exp_dir>
  reads  <exp_dir>/load_check.json
         <exp_dir>/raw/processed_structured/authors_kept_pairs.json
  writes <exp_dir>/pairs_manifest.json
"""

import json
import os
import statistics
import sys

AUTHOR_FILE = {
    "fold_switching_test": "processed_structured_tm_score_fold_switching_test",
    "apo_holo_test": "processed_structured_tm_score_apo_holo_test",
}


def main():
    exp = sys.argv[1]
    lc = json.load(open(os.path.join(exp, "load_check.json")))
    au = json.load(open(os.path.join(
        exp, "raw", "processed_structured", "authors_kept_pairs.json")))

    manifest = {
        "benchmark": "StructTokenBench sensitivity (conformational switch)",
        "code_commit": "2681b240f6a1060291be654c743649d8bfa3985e",
        "filter_length": 600,
        "splits": {},
    }

    for split, res in lc.items():
        rows = res["pairs"]
        mine = [(r["chain1"]["pdb_id"], r["chain1"]["chain_id"],
                 r["chain2"]["pdb_id"], r["chain2"]["chain_id"])
                for r in rows if r["kept_by_authors_code"]]
        theirs_rows = au[AUTHOR_FILE[split]]
        theirs = [tuple(t["prot1"].split(".") + t["prot2"].split("."))
                  for t in theirs_rows]

        print("=" * 74)
        print(f"{split}")
        print(f"  csv rows                      : {res['rows_in_csv']}")
        for k, v in res["stage_counts"].items():
            print(f"  {k:42s}: {v}")
        print(f"  authors' released split holds : {len(theirs)}")
        print(f"  identical as an ordered list  : {mine == theirs}")
        print(f"  identical as a set            : {set(mine) == set(theirs)}")
        if set(mine) != set(theirs):
            print(f"    only mine  : {sorted(set(mine) - set(theirs))}")
            print(f"    only theirs: {sorted(set(theirs) - set(mine))}")

        dropped = [r for r in rows if not r["kept_by_authors_code"]]
        print(f"  dropped ({len(dropped)}):")
        for r in dropped:
            c1, c2 = r["chain1"], r["chain2"]
            print(f"    index {r['index']:3d}  "
                  f"{c1['pdb_id']}.{c1['chain_id']} ({c1['residues']} res) vs "
                  f"{c2['pdb_id']}.{c2['chain_id']} ({c2['residues']} res)")
            print(f"              {r['reason_if_dropped']}")

        # residue-count / sequence agreement summary over all rows
        n_seq_match = sum(1 for r in rows
                          if r["chain1"].get("matches_csv_seq"))
        n_seqres_match_c1 = sum(1 for r in rows
                                if r["chain1"].get("matches_csv_seqres"))
        n_seqres_match_c2 = sum(1 for r in rows
                                if r["chain2"].get("matches_csv_seqres"))
        n_len_eq_seqlen = sum(1 for r in rows
                              if r["chain1"]["residues"] == r["csv_seqlen"])
        print(f"  chain1 sequence == csv 'seq'      : {n_seq_match}/{len(rows)}")
        print(f"  chain1 sequence == csv 'seqres'   : {n_seqres_match_c1}/{len(rows)}")
        print(f"  chain2 sequence == csv 'seqres'   : {n_seqres_match_c2}/{len(rows)}"
              f"   (the code calls this 'prot2_seq')")
        print(f"  len(chain1) == csv 'seqlen'       : {n_len_eq_seqlen}/{len(rows)}")
        gaps1 = sum(1 for r in rows
                    if r["chain1"]["residues"] != r["chain1"]["residues_complete_backbone"])
        gaps2 = sum(1 for r in rows
                    if r["chain2"]["residues"] != r["chain2"]["residues_complete_backbone"])
        print(f"  chains with an incomplete N/CA/C  : prot1 {gaps1}, prot2 {gaps2}"
              f" (of {len(rows)})")
        nonauth = sum(1 for r in rows for k in ("chain1", "chain2")
                      if r[k].get("used_author_fields") is False)
        print(f"  chain loads needing "
              f"use_author_fields=False : {nonauth}")

        # authors' own tm_score distribution (their numbers, not recomputed here)
        tms = [t["tm_score"] for t in theirs_rows]
        print(f"  authors' released tm_score: mean {statistics.mean(tms):.4f} "
              f"median {statistics.median(tms):.4f} "
              f"min {min(tms):.4f} max {max(tms):.4f}")

        # cross-check residue counts against the authors' own loaded chains
        by_key = {}
        for t in theirs_rows:
            by_key[tuple(t["prot1"].split(".") + t["prot2"].split("."))] = t
        mismatch = []
        for r in rows:
            if not r["kept_by_authors_code"]:
                continue
            k = (r["chain1"]["pdb_id"], r["chain1"]["chain_id"],
                 r["chain2"]["pdb_id"], r["chain2"]["chain_id"])
            t = by_key.get(k)
            if t is None:
                continue
            if (t["prot1_residues"] != r["chain1"]["residues"]
                    or t["prot2_residues"] != r["chain2"]["residues"]):
                mismatch.append((k, (t["prot1_residues"], t["prot2_residues"]),
                                 (r["chain1"]["residues"], r["chain2"]["residues"])))
        print(f"  residue counts differing from the authors' own loaded chains: "
              f"{len(mismatch)}")
        for m in mismatch[:10]:
            print("    ", m)

        manifest["splits"][split] = {
            "csv_file": res["csv_file"],
            "csv_last_column": res["csv_last_column"],
            "rows_in_csv": res["rows_in_csv"],
            "stage_counts": res["stage_counts"],
            "authors_released_split_size": len(theirs),
            "kept_set_identical_to_authors": set(mine) == set(theirs),
            "kept_order_identical_to_authors": mine == theirs,
            "residue_count_mismatches_vs_authors": mismatch,
            "pairs": [
                {
                    "index": r["index"],
                    "chain1": r["chain1"],
                    "chain2": r["chain2"],
                    "csv_seqlen": r["csv_seqlen"],
                    "kept_by_authors_code": r["kept_by_authors_code"],
                    "reason_if_dropped": r["reason_if_dropped"],
                    "authors_tm_score": by_key.get(
                        (r["chain1"]["pdb_id"], r["chain1"]["chain_id"],
                         r["chain2"]["pdb_id"], r["chain2"]["chain_id"]), {}
                    ).get("tm_score"),
                    "authors_negrmsd_score": by_key.get(
                        (r["chain1"]["pdb_id"], r["chain1"]["chain_id"],
                         r["chain2"]["pdb_id"], r["chain2"]["chain_id"]), {}
                    ).get("negrmsd_score"),
                }
                for r in rows
            ],
        }

    dest = os.path.join(exp, "pairs_manifest.json")
    with open(dest, "w") as f:
        json.dump(manifest, f, indent=1)
    print("\nwrote", dest)


if __name__ == "__main__":
    main()
