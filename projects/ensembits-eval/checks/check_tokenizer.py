"""The tokenizer as this project calls it: the pinned clone, run as a script.

Exit 0 pass, 1 fail, 77 skip. Skipped when the environment or the clone is not
there: the clone is 37 MB fetched on first use (`ensembits_eval.vendor.ensure`),
and this check does not fetch it unasked.
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))
sys.path.insert(0, str(PROJECT.parents[1]))

try:
    import numpy as np
    import torch                                        # noqa: F401
except ImportError as error:
    print(f"skip: {error}. Build .venvs/ensembits-eval")
    sys.exit(77)

from ensembits_eval import tokenizer, vendor            # noqa: E402

if not vendor.DIRECTORY.is_dir():
    print("skip: vendor/Ensembits is not cloned. "
          "python -c 'from ensembits_eval import vendor; vendor.ensure()'")
    sys.exit(77)

try:
    vendor.ensure()                                     # at the pinned commit?
except vendor.VendorError as error:
    print(f"FAIL: {error}")
    sys.exit(1)

# Crambin's real backbone, from this repository's own sample, as three frames
# with a little thermal noise: a plausible protein, which random numbers are not.
sample = PROJECT.parents[1] / "data" / "samples" / "1crn.pdb"
atoms = {}
for line in sample.read_text().splitlines():
    if line.startswith("ATOM") and line[12:16].strip() in ("N", "CA", "C"):
        atoms.setdefault(int(line[22:26]), {})[line[12:16].strip()] = [
            float(line[30:38]), float(line[38:46]), float(line[46:54])]
reference = np.array([[atoms[r]["N"], atoms[r]["CA"], atoms[r]["C"]]
                      for r in sorted(atoms)], dtype=np.float32)       # (46, 3, 3)
assert reference.shape == (46, 3, 3), reference.shape
noise = np.random.default_rng(0).normal(0, 0.3, (3,) + reference.shape)
coords = (reference[None] + noise).astype(np.float32)

with tempfile.TemporaryDirectory() as directory:
    first = tokenizer.tokens(coords, directory, "crambin3")
    again = tokenizer.tokens(coords, directory, "crambin3again")
    assert first["L0"].shape == (46,), first["L0"].shape
    assert first["rvq"].shape == (46, 3), first["rvq"].shape
    assert first["L0"].dtype == np.int64
    assert ((0 <= first["L0"]) & (first["L0"] < 2048)).all()
    assert (first["L0"] == again["L0"]).all(), "same input, different tokens"
    # The frames are a set: the order they come in does not matter.
    shuffled = tokenizer.tokens(coords[::-1].copy(), directory, "reversed")
    assert (shuffled["L0"] == first["L0"]).all(), "frame order changed the tokens"
    # One frame is a legal ensemble.
    single = tokenizer.tokens(coords[:1], directory, "single")
    assert single["L0"].shape == (46,)
    try:
        tokenizer.tokens(coords[:, :10], directory, "short")
    except tokenizer.TokenizerError as error:
        assert "16" in str(error), error
    else:
        raise AssertionError("ten residues went through a tokenizer that needs 16")

print("tokenizer: deterministic, order-independent, refuses a chain under 16")
