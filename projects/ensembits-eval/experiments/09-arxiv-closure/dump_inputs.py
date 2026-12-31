"""Dumps the inputs other programs need, as plain arrays. No Ensembits score is computed here.

    python -I dump_inputs.py pairs    # the 92 pairs of experiment 04's frozen manifest, as the aligned N/CA/C arrays Ensembits was given
    python -I dump_inputs.py audit    # the MD backbones of ARF6, LIVBP, EF-Tu and PGK (every replica, every frame), for the independent recomputation

Written to data/09-arxiv-closure/ (git-ignored). `pairs` refuses a manifest that differs from the frozen one.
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
sys.path.insert(0, str(PROJECT))

from ensembits_eval import backbone, frames, hingebench as hb          # noqa: E402

EXP04 = PROJECT / "results" / "04-single-chain-hinge-benchmark"
OUT = PROJECT / "data" / "09-arxiv-closure"


def sha(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pairs():
    frozen = json.loads((PROJECT / "experiments" / "04-single-chain-hinge-benchmark" / "frozen.json").read_text())
    manifest = EXP04 / "pairs_manifest.csv"
    if sha(manifest) != frozen["sha256"]:
        raise SystemExit("experiment 04's manifest is not the frozen one")
    with open(manifest, newline="") as handle:
        rows = [r for r in csv.DictReader(handle) if r["included"] == "yes"]
    (OUT / "pairs").mkdir(parents=True, exist_ok=True)
    listing = []
    for r in rows:
        for key in ("a", "b"):
            if sha(PROJECT / r[f"file_{key}"]) != r[f"sha256_{key}"]:
                raise SystemExit(f"{r['file_' + key]} is not the file the manifest was made from")
        pair = hb.build_pair(PROJECT / r["file_a"], r["chain_a"], PROJECT / r["file_b"], r["chain_b"])
        np.savez_compressed(OUT / "pairs" / f"{r['pair_id']}.npz", coords_a=pair.coords_a, coords_b=pair.coords_b, mask=pair.mask,
                            numbers_a=pair.numbers_a, numbers_b=pair.numbers_b)
        listing.append({"pair_id": r["pair_id"], "role": r["role"], "subgroup": r["subgroup"], "entries": [r["entry_a"], r["entry_b"]],
                        "residues": int(pair.residues), "unmasked": int(pair.mask.sum())})
    (OUT / "pairs" / "index.json").write_text(json.dumps({"manifest_sha256": frozen["sha256"], "pairs": listing}, indent=1))
    print(f"{len(listing)} pairs -> data/09-arxiv-closure/pairs/")


def audit():
    exp05 = json.loads((PROJECT / "experiments" / "05-multiframe-hinge-benchmark" / "runs.json").read_text())
    exp08 = json.loads((PROJECT / "experiments" / "08-more-movers" / "runs.json").read_text())
    structures = json.loads((PROJECT / "experiments" / "08-more-movers" / "structures.json").read_text())
    (OUT / "audit").mkdir(parents=True, exist_ok=True)
    for key in ("arf6", "livbp", "eftu", "pgk"):
        runs = exp05[key] if key in exp05 else exp08[key]
        arrays, meta = {}, {}
        for state in ("open", "closed"):
            ens = frames.get(runs[state]["run"], verdicts=("pass",))
            numbers = None
            if key in structures and structures[key]["states"][state]["built_ids"]:
                numbers = structures[key]["states"][state]["numbers"]
            for k, member in enumerate(ens.members[:3], 1):
                arrays[f"{state}_r{k}"] = backbone.load(ens, member, numbers=numbers).astype(np.float32)
            meta[state] = ens.cite()
        np.savez_compressed(OUT / "audit" / f"{key}.npz", **arrays)
        (OUT / "audit" / f"{key}.json").write_text(json.dumps({"cite": meta, "shape": {k: list(v.shape) for k, v in arrays.items()}}, indent=1, default=str))
        print(f"{key}: {len(arrays)} replicas, {next(iter(arrays.values())).shape}")


if __name__ == "__main__":
    {"pairs": pairs, "audit": audit}[sys.argv[1]]()
