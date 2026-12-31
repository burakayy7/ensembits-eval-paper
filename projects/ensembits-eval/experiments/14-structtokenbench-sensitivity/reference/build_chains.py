"""Load the 164 kept pairs with the benchmark authors' own loader, and recompute their TM-score targets.

    .venvs/ensembits-eval-aminoaseed/bin/python -I reference/build_chains.py

Writes, under `data/14-structtokenbench-sensitivity/reference/`:

* `chains.npz` -- one `(L, 3, 3) float32` array per chain, key
  `<split>__<csv_index:03d>__<1|2>`, holding the N, CA and C coordinates in
  Angstrom of the chain's residues in chain order (atom37 columns 0, 1, 2 of
  `WrappedProteinChain.atom37_positions`, which are the mmCIF's own
  coordinates; no normalisation, no re-centring).
* `targets.json` -- per split, per pair: the two keys, the recomputed
  `tm_score`, `negrmsd_score`, the authors' released `tm_score` from
  `pairs_manifest.json`, and `|difference|`; plus the max, mean and
  over-tolerance count of those differences (README gate G3).

What is the authors' code and what is this file's
-------------------------------------------------
The two chains of a pair are loaded by calling the authors' own
`dataset/base.py:218-226` `BaseDataset.get_pdb_chain` (which calls
`protein_chain.py:48-148` `WrappedProteinChain.from_cif`) as an unbound
function on a stand-in object that carries the two attributes it reads,
`PDB_DATA_DIR` and `py_logger`; the dataset class itself is never constructed,
because constructing it reads the authors' pickled splits and re-derives the
whole benchmark. The TM-score is the authors' `util.py:121-128`
`calculate_tm_rmsd_score`, combined as `conformational_switch.py:108-110` does:
`(tm_norm_chain1 + tm_norm_chain2) / 2`, and `-rmsd`. The pair order, the
`prot1`/`prot2` order and the kept set come from `pairs_manifest.json`, which
`conformational_switch.py:65-83` and the authors' own released splits agree on.

Fold-switching CSV index 2 is not in the kept set -- the authors' code drops it
unconditionally (`conformational_switch.py:104-106`) -- so no TM-score is
computed for it here either.
"""

from __future__ import annotations

import importlib.util
import json
import os
import sys
import time
from pathlib import Path

# vendored.py sits beside this file; load it by path, as run.py loads this
# experiment's modules, so no directory has to go on sys.path.
_spec = importlib.util.spec_from_file_location(
    "vendored", Path(__file__).resolve().parent / "vendored.py")
V = importlib.util.module_from_spec(_spec)
sys.modules["vendored"] = V
_spec.loader.exec_module(V)


class _Loader:
    """The two attributes `BaseDataset.get_pdb_chain` reads off `self`."""

    class _Logger:
        @staticmethod
        def info(message):
            print(f"[authors' logger] {message}", flush=True)

    def __init__(self, pdb_data_dir: Path):
        self.PDB_DATA_DIR = str(pdb_data_dir)
        self.py_logger = self._Logger()


def pdb_data_dir() -> Path:
    """A directory holding `mmcif_files/`, which is what `get_pdb_chain` joins onto.

    The downloaded entries live in `raw/rcsb_mmcif/`; a symlink gives them the
    name the authors' path expects without copying 599 MB.
    """
    root = V.OUT / "pdb_data"
    root.mkdir(parents=True, exist_ok=True)
    link = root / "mmcif_files"
    if not link.exists():
        link.symlink_to(V.MMCIF_DIR, target_is_directory=True)
    return root


def main() -> int:
    import numpy as np

    protein_chain, util, base = V.authors("protein_chain", "util", "dataset.base")
    get_pdb_chain = base.BaseDataset.get_pdb_chain          # the authors' function
    loader = _Loader(pdb_data_dir())

    pairs = V.kept_pairs()
    print(f"{len(pairs)} kept pairs, {2 * len(pairs)} chain loads")

    arrays: dict[str, "np.ndarray"] = {}
    chains: dict[str, object] = {}
    t0 = time.perf_counter()
    for split, pair in pairs:
        for which in (1, 2):
            spec = pair[f"chain{which}"]
            name = V.key(split, pair["index"], which)
            chain = get_pdb_chain(loader, spec["pdb_id"], spec["chain_id"])
            if chain is None:
                # get_pdb_chain has a bare `except:`; ask again without it, so the
                # reason is a sentence rather than a silent None.
                path = os.path.join(loader.PDB_DATA_DIR,
                                    f"mmcif_files/{spec['pdb_id']}.cif")
                try:
                    protein_chain.WrappedProteinChain.from_cif(
                        path, chain_id=spec["chain_id"], id=spec["pdb_id"])
                except Exception as exc:
                    raise SystemExit(
                        f"the authors' loader could not read chain {spec['chain_id']} of "
                        f"{spec['pdb_id']} ({name}) from {path}: {type(exc).__name__}: {exc}")
                raise SystemExit(f"the authors' loader returned None for {name} but "
                                 f"re-reading it succeeded; the load is not reproducible")

            coords = np.asarray(chain.atom37_positions[:, [0, 1, 2], :], dtype=np.float32)
            if coords.shape != (len(chain.sequence), 3, 3):
                raise SystemExit(f"{name}: expected ({len(chain.sequence)}, 3, 3) N/CA/C "
                                 f"coordinates, got {tuple(coords.shape)}")
            if coords.shape[0] != spec["residues"]:
                raise SystemExit(f"{name}: the loader gives {coords.shape[0]} residues, "
                                 f"the manifest records {spec['residues']}")
            if not np.isfinite(coords).all():
                bad = int((~np.isfinite(coords).all(axis=(1, 2))).sum())
                raise SystemExit(f"{name}: {bad} of {coords.shape[0]} residues have a "
                                 f"non-finite N, CA or C coordinate; the data stage "
                                 f"recorded every kept chain as complete")
            arrays[name] = coords
            chains[name] = chain
    load_seconds = time.perf_counter() - t0
    print(f"loaded {len(arrays)} chains in {load_seconds:.1f} s")

    V.OUT.mkdir(parents=True, exist_ok=True)
    np.savez(V.OUT / "chains.npz", **arrays)
    print(f"wrote {V.OUT / 'chains.npz'}")

    # ---------------------------------------------------------------- targets
    targets: dict[str, dict] = {}
    t0 = time.perf_counter()
    for split, pair in pairs:
        key1 = V.key(split, pair["index"], 1)
        key2 = V.key(split, pair["index"], 2)
        tm1, tm2, rmsd = util.calculate_tm_rmsd_score(chains[key1], chains[key2])
        tm_score = (tm1 + tm2) / 2
        released = pair["authors_tm_score"]
        entry = {
            "index": pair["index"],
            "key1": key1,
            "key2": key2,
            "pdb1": f"{pair['chain1']['pdb_id']}.{pair['chain1']['chain_id']}",
            "pdb2": f"{pair['chain2']['pdb_id']}.{pair['chain2']['chain_id']}",
            "residues1": int(arrays[key1].shape[0]),
            "residues2": int(arrays[key2].shape[0]),
            "tm_norm_chain1": float(tm1),
            "tm_norm_chain2": float(tm2),
            "tm_score": float(tm_score),
            "negrmsd_score": float(-rmsd),
            "authors_tm_score": released,
            "abs_difference": abs(float(tm_score) - released),
        }
        targets.setdefault(split, {"pairs": []})["pairs"].append(entry)
    tm_seconds = time.perf_counter() - t0
    print(f"recomputed {len(pairs)} TM-scores in {tm_seconds:.1f} s")

    tolerance = V.common().G3_TOLERANCE
    for split, block in targets.items():
        diffs = [entry["abs_difference"] for entry in block["pairs"]]
        block["n"] = len(diffs)
        block["max_abs_difference"] = max(diffs)
        block["mean_abs_difference"] = sum(diffs) / len(diffs)
        block["n_over_tolerance"] = sum(1 for d in diffs if d > tolerance)
        block["tolerance"] = tolerance
        print(f"{split}: n={block['n']}  max|diff|={block['max_abs_difference']:.3e}  "
              f"mean|diff|={block['mean_abs_difference']:.3e}  "
              f"over {tolerance:g}: {block['n_over_tolerance']}")

    payload = {
        "what": "TM-score targets of StructTokenBench's sensitivity splits, recomputed with "
                "the authors' util.calculate_tm_rmsd_score on the chains their loader reads "
                "from the RCSB mmCIF files",
        "code_commit": V.PINNED_COMMIT,
        "repository_head_observed": V.git_head(V.VENDOR),
        "tm_score_is": "(tm_norm_chain1 + tm_norm_chain2) / 2, as conformational_switch.py:108-109",
        "authors_tm_score_is": "the value in the authors' released processed split, read out in "
                               "the data stage (DATA_NOTES.md section 3)",
        "versions": V.versions(),
        "seconds": {"load_chains": round(load_seconds, 2), "tm_align": round(tm_seconds, 2)},
        "splits": targets,
    }
    (V.OUT / "targets.json").write_text(json.dumps(payload, indent=1) + "\n")
    print(f"wrote {V.OUT / 'targets.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
