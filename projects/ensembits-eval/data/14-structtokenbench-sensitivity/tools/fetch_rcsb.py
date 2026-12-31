"""Download one mmCIF per PDB entry named in the two sensitivity CSVs.

The benchmark loads structures from `<pdb_data_dir>/mmcif_files/{pdb_id}.cif`
(vendor/aminoaseed/src/src/dataset/base.py line 220), i.e. a plain mmCIF of the
whole entry, chain selected afterwards. So one file per entry is what is needed.

Usage: python -I fetch_rcsb.py <csv_dir> <out_dir>
"""

import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.request

import pandas as pd

BASE = "https://files.rcsb.org/download/{}.cif"


def entry_ids(csv_dir):
    ids = {}
    for fn, split in (("codnas.csv", "fold_switching_test"),
                      ("apo.csv", "apo_holo_test")):
        df = pd.read_csv(os.path.join(csv_dir, fn))
        df.columns = df.columns.values.tolist()[:-1] + ["other"]
        for col in ("name", "other"):
            for v in df[col].astype(str):
                pdb_id = v.split(".")[0]
                ids.setdefault(pdb_id, set()).add(split)
    return {k: sorted(v) for k, v in sorted(ids.items())}


def main():
    csv_dir, out_dir = sys.argv[1], sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    ids = entry_ids(csv_dir)
    print(f"{len(ids)} distinct PDB entries to fetch")
    log = {}
    for i, pdb_id in enumerate(ids, 1):
        dest = os.path.join(out_dir, f"{pdb_id}.cif")
        if os.path.exists(dest) and os.path.getsize(dest) > 0:
            blob = open(dest, "rb").read()
            log[pdb_id] = {"status": "cached", "bytes": len(blob),
                           "sha256": hashlib.sha256(blob).hexdigest(),
                           "splits": ids[pdb_id]}
            continue
        url = BASE.format(pdb_id)
        for attempt in range(3):
            try:
                req = urllib.request.Request(
                    url, headers={"User-Agent": "structure-benchmark-client/1.0"})
                with urllib.request.urlopen(req, timeout=120) as r:
                    blob = r.read()
                with open(dest, "wb") as f:
                    f.write(blob)
                log[pdb_id] = {"status": "ok", "bytes": len(blob),
                               "sha256": hashlib.sha256(blob).hexdigest(),
                               "url": url, "splits": ids[pdb_id]}
                break
            except urllib.error.HTTPError as e:
                log[pdb_id] = {"status": f"http_{e.code}", "url": url,
                               "splits": ids[pdb_id]}
                break
            except Exception as e:  # transient
                if attempt == 2:
                    log[pdb_id] = {"status": f"error:{type(e).__name__}:{e}",
                                   "url": url, "splits": ids[pdb_id]}
                time.sleep(2 * (attempt + 1))
        if i % 25 == 0:
            print(f"  {i}/{len(ids)}", flush=True)
        time.sleep(0.05)
    bad = {k: v for k, v in log.items() if v["status"] not in ("ok", "cached")}
    print(f"failures: {len(bad)}")
    for k, v in bad.items():
        print("  ", k, v["status"])
    with open(os.path.join(os.path.dirname(out_dir.rstrip('/')),
                           "rcsb_download_log.json"), "w") as f:
        json.dump(log, f, indent=1)
    print("log written")


if __name__ == "__main__":
    main()
