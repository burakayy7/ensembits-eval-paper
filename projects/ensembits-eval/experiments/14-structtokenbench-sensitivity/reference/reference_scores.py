"""Score the authors' tokenizers with the authors' own ZeroshotProximityModel.

    .venvs/ensembits-eval-aminoaseed/bin/python -I reference/reference_scores.py
    .venvs/ensembits-eval-aminoaseed/bin/python -I reference/reference_scores.py --limit 5

Reads `reference/<tokenizer>.npz` and `reference/targets.json`; writes
`reference/reference_scores.json` and prints the table beside the published
Table 3 values.

    {tokenizer: {protocol: {split: {n, rho, pearson, scores, pair_indices}}}}

The alignment score and the correlation are the authors' code, imported
unchanged: `model_module.py:315-382` `ZeroshotProximityModel` (its `__init__`
builds the discrete substitution matrix, its `forward` runs
`biotite.sequence.align.align_optimal` and calls the metric) and
`util.py:102-119` `calculate_regression_metric` (torchmetrics `R2Score`,
`PearsonCorrCoef`, `SpearmanCorrCoef`). `model_module.py` imports cleanly in
this interpreter once three unrelated modules are stubbed (see
`vendored.py`), so nothing is copied.

* **discrete** protocol: `codebook_embedding = wrapper.get_codebook_embedding()`,
  i.e. the `__codebook` array of the npz -- AminoAseed's
  `model.quantizer.codebook.weight` (512 x 1024) and ESM3's
  `tokenizer_encoder.codebook.embeddings` (4096 x 128). This is the protocol the
  published Table 3 reports (`config/data/conformational_switch.yaml:11`
  `use_continuous: false`).
* **continuous** protocol: `codebook_embedding = None` and the per-residue
  `__latent` arrays.

One deviation from the authors' data path, recorded in REFERENCE.md: the batch
handed to `forward` is a ragged list of one pair per element (with a `shape`
attribute, which is all `forward` reads off it) rather than the padded tensor
`collate_fn` builds, so the whole split goes through in one call and the metric
is computed over all its pairs at once -- which is what the authors' own
`_valid_or_test_epoch_end` (`model_module.py:517`, the recomputation at
`585-591`) does anyway. For
the discrete protocol this is exactly equivalent, because `forward` drops every
token `>= real_num_tokens` and the pad token is `codebook_size + 3`. For the
continuous protocol it is *not* equivalent and the ragged form is the only
defensible one: `util.pad_structures` fills the padding of a `[L, dim]`
representation with the scalar `pad_token_id` (517 for AminoAseed, 4099 for
ESM3) and the continuous branch of `forward` applies no mask, so in a padded
batch every chain shorter than the longest one in its batch acquires extra
"residues" whose latent is a constant vector. No published number depends on
this, because every published codebook-owning row is discrete.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
import time
from pathlib import Path
from types import SimpleNamespace

# vendored.py sits beside this file; load it by path, as run.py loads this
# experiment's modules, so no directory has to go on sys.path.
_spec = importlib.util.spec_from_file_location(
    "vendored", Path(__file__).resolve().parent / "vendored.py")
V = importlib.util.module_from_spec(_spec)
sys.modules["vendored"] = V
_spec.loader.exec_module(V)

# Table 3 of arXiv:2503.00089 (identical in v1, v2 and PMLR), as transcribed in
# data/14-structtokenbench-sensitivity/published/PUBLISHED_NOTES.md section 1,
# divided by 100. These are the DISCRETE protocol.
PUBLISHED_RHO = {
    "aminoaseed": {"apo_holo": 0.5488, "fold_switching": 0.7589},
    "esm3": {"apo_holo": 0.5097, "fold_switching": 0.6223},
}
PUBLISHED_PEARSON = {
    "aminoaseed": {"apo_holo": 0.4247, "fold_switching": 0.6561},
    "esm3": {"apo_holo": 0.3976, "fold_switching": 0.5712},
}
# model.d_model, from the README's command lines: 1024 for AminoAseed/VanillaVQ,
# and dmodel_list's first entry for ESM3. ZeroshotProximityModel only stores it.
D_MODEL = {"aminoaseed": 1024, "esm3": 128}


class Ragged(list):
    """A list of per-pair tensors that `ZeroshotProximityModel.forward` can batch.

    `forward` reads only `.shape[0]` and `[i]`; a ragged batch therefore needs no
    padding at all.
    """

    @property
    def shape(self):
        return (len(self),)


def split_pairs(targets_file):
    """{split: [(index, key1, key2, tm_score)]}, in the manifest's order."""
    out = {}
    for split, block in targets_file["splits"].items():
        out[split] = [(entry["index"], entry["key1"], entry["key2"], entry["tm_score"])
                      for entry in block["pairs"]]
    return out


def score_one(model_module, codebook, inputs1, inputs2, targets, d_model):
    """The authors' model, one call per split. -> (scores, metrics, seconds)."""
    import torch

    model = model_module.ZeroshotProximityModel(
        SimpleNamespace(d_model=d_model), codebook_embedding=codebook)
    t0 = time.perf_counter()
    with torch.no_grad():
        (_loss, metrics), scores, _ = model((Ragged(inputs1), Ragged(inputs2)),
                                            targets=targets)
    return scores, metrics, time.perf_counter() - t0


def main(argv=None) -> int:
    import numpy as np
    import torch

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--limit", type=int, default=None,
                        help="first N pairs of each split only, for timing")
    parser.add_argument("--tokenizers", default="aminoaseed,esm3")
    arguments = parser.parse_args(argv)

    V.common().check_frozen()      # the README's preregistered part, before any score
    model_module, util = V.authors("model_module", "util")
    import inspect
    class_source = inspect.getsource(model_module.ZeroshotProximityModel)

    targets_file = json.loads((V.OUT / "targets.json").read_text())
    pairs = split_pairs(targets_file)
    tolerance = V.common().G1_TOLERANCE

    results = {}
    timings = {}
    for name in [t for t in arguments.tokenizers.split(",") if t]:
        path = V.OUT / f"{name}.npz"
        if not path.is_file():
            raise SystemExit(f"{path} is missing: run `run_reference.py {name}` first")
        with np.load(path, allow_pickle=False) as blob:
            codebook = torch.from_numpy(np.asarray(blob["__codebook"], dtype=np.float32))
            meta = json.loads(str(blob["__meta__"]))
            tokens = {k[: -len("__tokens")]: torch.from_numpy(blob[k].astype(np.int64))
                      for k in blob.files if k.endswith("__tokens")}
            latents = {k[: -len("__latent")]: torch.from_numpy(blob[k].astype(np.float32))
                       for k in blob.files if k.endswith("__latent")}
        print(f"\n{name}: codebook {tuple(codebook.shape)}, {len(tokens)} chains "
              f"(device {meta['device']})")

        results[name] = {}
        timings[name] = {}
        for protocol, per_chain, embedding in (("discrete", tokens, codebook),
                                               ("continuous", latents, None)):
            results[name][protocol] = {}
            timings[name][protocol] = {}
            for split, entries in pairs.items():
                todo = entries if arguments.limit is None else entries[: arguments.limit]
                missing = [k for _, k1, k2, _ in todo for k in (k1, k2)
                           if k not in per_chain]
                if missing:
                    raise SystemExit(f"{name} {protocol}: {len(missing)} chains are not "
                                     f"in {path.name}, first {missing[0]}")
                target = torch.tensor([tm for _, _, _, tm in todo], dtype=torch.float32)
                scores, metrics, seconds = score_one(
                    model_module, embedding,
                    [per_chain[k1] for _, k1, _, _ in todo],
                    [per_chain[k2] for _, _, k2, _ in todo],
                    target, D_MODEL[name])
                rho = float(metrics["spearmanr"])
                pearson = float(metrics["pearsonr"])
                results[name][protocol][split] = {
                    "n": len(todo),
                    "rho": rho,
                    "pearson": pearson,
                    "scores": [float(x) for x in scores.tolist()],
                    "pair_indices": [index for index, _, _, _ in todo],
                    "seconds": round(seconds, 2),
                }
                timings[name][protocol][split] = round(seconds, 2)
                print(f"  {protocol:10s} {split:15s} n={len(todo):3d}  "
                      f"rho={rho:+.4f}  pearson={pearson:+.4f}  ({seconds:.1f} s)",
                      flush=True)

    # -------------------------------------------------------------- the table
    lines = ["",
             "reference rho against the published Table 3 (discrete protocol)",
             f"{'tokenizer':12s} {'split':16s} {'protocol':11s} {'n':>3s} "
             f"{'rho':>8s} {'published':>10s} {'diff':>8s}  within 0.05?"]
    gate = {}
    for name, blocks in results.items():
        for protocol, splits in blocks.items():
            for split, block in splits.items():
                published = PUBLISHED_RHO.get(name, {}).get(split)
                if protocol == "discrete" and published is not None:
                    diff = block["rho"] - published
                    ok = abs(diff) <= tolerance
                    gate[f"{name}/{split}"] = {"rho": block["rho"],
                                               "published": published,
                                               "difference": diff,
                                               "within_tolerance": bool(ok),
                                               "tolerance": tolerance}
                    lines.append(f"{name:12s} {split:16s} {protocol:11s} {block['n']:3d} "
                                 f"{block['rho']:+8.4f} {published:10.4f} {diff:+8.4f}  "
                                 f"{'yes' if ok else 'NO'}")
                else:
                    lines.append(f"{name:12s} {split:16s} {protocol:11s} {block['n']:3d} "
                                 f"{block['rho']:+8.4f} {'--':>10s} {'--':>8s}  "
                                 f"no published counterpart")
    print("\n".join(lines))

    payload = {
        "what": "StructTokenBench sensitivity, recomputed on the 164 kept pairs with the "
                "authors' own ZeroshotProximityModel and calculate_regression_metric",
        "code_commit": V.PINNED_COMMIT,
        "repository_head_observed": V.git_head(V.VENDOR),
        "scoring_code": {
            "class": "model_module.ZeroshotProximityModel (imported, not copied)",
            "class_lines_in_vendored_file": "315-382",
            "class_source_sha256": hashlib.sha256(class_source.encode()).hexdigest(),
            "model_module_sha256": V.sha256(V.VENDOR_SRC / "model_module.py"),
            "util_sha256": V.sha256(V.VENDOR_SRC / "util.py"),
            "metric": "util.calculate_regression_metric (torchmetrics SpearmanCorrCoef / "
                      "PearsonCorrCoef / R2Score), over all pairs of a split at once",
            "align_optimal": "biotite.sequence.align.align_optimal(seq1, seq2, matrix) "
                             "with the authors' three arguments only, so gap_penalty=-10, "
                             "terminal_penalty=True, local=False, max_number=1000",
        },
        "published_table_3_rho": PUBLISHED_RHO,
        "published_table_3_pearson": PUBLISHED_PEARSON,
        "g1_tolerance": tolerance,
        "g1": gate,
        "versions": V.versions(),
        "seconds": timings,
        "limit": arguments.limit,
        "results": results,
    }
    out = V.OUT / "reference_scores.json"
    out.write_text(json.dumps(payload, indent=1) + "\n")
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
