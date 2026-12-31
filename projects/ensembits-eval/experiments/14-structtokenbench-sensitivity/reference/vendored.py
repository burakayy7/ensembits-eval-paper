"""The benchmark authors' own modules, imported unchanged, and the paths around them.

This file imports nothing of its own beyond the standard library; what it hands
back is the authors' code from `vendor/aminoaseed/src/src` at the pinned commit.
Three modules the authors import at the top of their files are not installed in
this project's interpreter and are stubbed in `sys.modules` before the import,
because every one of them belongs to a code path this experiment never runs:

* `deepspeed` -- a training-only import of `util.py`, `model_module.py` and
  `vqvae_model.py` (`deepspeed.utils.safe_get_full_grad`, used in the training
  step). Experiment 09's `adapter_aminoaseed.py` stubs the same module for the
  same reason.
* `tape` -- `model_module.py:25` imports `ProteinBertModel` for the sequence
  baselines; `dataset/tape_remote_homology.py` imports `tape.datasets`. Neither
  is on the sensitivity path.
* `sequence_models` -- `tokenizer.py:31-33` imports MIF's loader *outside* any
  try/except (unlike mini3di, ProToken, AIDO and CHEAP, which are guarded), so
  `import tokenizer` fails without it. MIF is a different tokenizer.

Nothing in `vendor/` is edited. `dataset/__init__.py` imports all ten dataset
classes, several of which need packages that are not installed; a `dataset`
package object with its `__path__` set is placed in `sys.modules` first, so
`import dataset.base` loads the authors' `dataset/base.py` verbatim without
running that `__init__.py`.
"""

from __future__ import annotations

import hashlib
import importlib
import importlib.util
import json
import subprocess
import sys
import types
from pathlib import Path

HERE = Path(__file__).resolve().parent                     # .../reference
EXPERIMENT = HERE.parent                                   # .../14-structtokenbench-sensitivity
PROJECT = EXPERIMENT.parents[1]                            # projects/ensembits-eval
ROOT = PROJECT.parents[1]                                  # the repository root

VENDOR = PROJECT / "vendor" / "aminoaseed" / "src"
VENDOR_SRC = VENDOR / "src"
PINNED_COMMIT = "2681b240f6a1060291be654c743649d8bfa3985e"

DATA = PROJECT / "data" / "14-structtokenbench-sensitivity"
MANIFEST = DATA / "pairs_manifest.json"
MMCIF_DIR = DATA / "raw" / "rcsb_mmcif"
OUT = DATA / "reference"

AMINOASEED_CKPT = (PROJECT / "data" / "09-arxiv-closure" / "weights"
                   / "aminoaseed" / "mp_rank_00_model_states.pt")
AMINOASEED_CKPT_SHA256 = (
    "d64b93eeca0899f3c9a901b394e3e00ea262b5d0f9442627ade5aebbe5063e34")
ESM3_ENCODER_PTH = (PROJECT / "data" / "09-arxiv-closure" / "weights"
                    / "esm3" / "esm3_structure_encoder_v0.pth")

# The manifest's split names, and the shorter ones this stage's keys use.
SPLITS = {"fold_switching_test": "fold_switching", "apo_holo_test": "apo_holo"}


def common():
    """experiments/14-.../common.py, loaded by path (it is not on sys.path)."""
    spec = importlib.util.spec_from_file_location("common", EXPERIMENT / "common.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules["common"] = module
    spec.loader.exec_module(module)
    return module


def _stub(name: str, attrs=()) -> types.ModuleType:
    module = types.ModuleType(name)
    for attr in attrs:
        setattr(module, attr, None)
    sys.modules[name] = module
    return module


STUBBED = ("deepspeed", "tape", "sequence_models")


def authors(*names):
    """Import the authors' modules by name, e.g. `authors("protein_chain", "util")`."""
    if str(VENDOR_SRC) not in sys.path:
        if not (VENDOR_SRC / "tokenizer.py").exists():
            raise SystemExit(
                f"the benchmark's source is not at {VENDOR_SRC}; vendor/aminoaseed must "
                f"hold {PINNED_COMMIT}")
        sys.path.insert(0, str(VENDOR_SRC))

    if "deepspeed" not in sys.modules:
        deepspeed = _stub("deepspeed")
        deepspeed.utils = _stub("deepspeed.utils")
        deepspeed.utils.safe_get_full_grad = lambda p: None
        _stub("tape", ["ProteinBertModel"])
        sequence_models = _stub("sequence_models")
        sequence_models.pretrained = _stub(
            "sequence_models.pretrained", ["load_model_and_alphabet"])
        sequence_models.pdb_utils = _stub(
            "sequence_models.pdb_utils", ["parse_PDB", "process_coords"])
        package = types.ModuleType("dataset")
        package.__path__ = [str(VENDOR_SRC / "dataset")]
        sys.modules["dataset"] = package

    return tuple(importlib.import_module(name) for name in names)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def git_head(repo: Path) -> str:
    try:
        done = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"],
                              capture_output=True, text=True, timeout=20)
        return done.stdout.strip() if done.returncode == 0 else "unavailable"
    except Exception as exc:                                    # pragma: no cover
        return f"unavailable: {type(exc).__name__}"


def versions() -> dict:
    import importlib.metadata as metadata
    out = {"python": sys.version.split()[0]}
    for name in ("torch", "numpy", "biotite", "tmtools", "torchmetrics", "esm",
                 "omegaconf", "scipy", "pandas", "biopython"):
        try:
            out[name] = metadata.version(name)
        except Exception:
            out[name] = "not installed"
    return out


def kept_pairs():
    """[(split, pair_dict)] for every pair the authors' own code keeps, in CSV order."""
    manifest = json.loads(MANIFEST.read_text())
    out = []
    for long_name, split in SPLITS.items():
        pairs = manifest["splits"][long_name]["pairs"]
        out.extend((split, pair) for pair in pairs if pair["kept_by_authors_code"])
    return out


def key(split: str, index: int, which: int) -> str:
    return f"{split}__{index:03d}__{which}"
