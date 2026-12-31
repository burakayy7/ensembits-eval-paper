"""Run the published tokenizer on backbone coordinates, as the authors' script.

It is called as their own script in a process of its own: this is the
reference path, their inference entry point with their descriptor and their
checkpoint, and it writes tokens and nothing else. `model.py` loads the same
model in this process to reach the latent, the codebooks and the decoder, and
`checks/check_model.py` holds the two to the same tokens.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np

from . import vendor


class TokenizerError(Exception):
    """The tokenizer's script failed, with the end of what it said."""


def tokens(coords: np.ndarray, workdir, label: str, device: str = "cpu",
           timeout: int = 900) -> dict:
    """Level-0 and residual tokens for one ensemble, shape (P, L, 3, 3) in.

    Returns {"L0": (L,) int64 in 0..2047, "rvq": (L, 3) int64}. `workdir` gets
    the input and output files, so a surprising token can be traced to what was
    fed in; the interpreter runs isolated (`-I`) with that directory, not the
    vendored one, as its working directory.
    """
    if coords.ndim != 4 or coords.shape[2:] != (3, 3):
        raise TokenizerError(f"expected (P, L, 3, 3) coordinates, got "
                             f"{coords.shape}")
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    source, target = workdir / f"{label}.npy", workdir / f"{label}.tokens.npz"
    np.save(source, coords.astype(np.float32))
    command = [sys.executable, "-I", str(vendor.script()),
               "--coords", str(source), "--model-dir", str(vendor.checkpoint()),
               "--device", device, "--out", str(target)]
    done = subprocess.run(command, cwd=str(workdir), capture_output=True,
                          text=True, timeout=timeout)
    if done.returncode != 0 or not target.is_file():
        tail = (done.stderr or done.stdout).strip().splitlines()[-6:]
        raise TokenizerError(f"the tokenizer exited {done.returncode}: "
                             + " | ".join(tail))
    found = np.load(target)
    return {"L0": found["tokens_L0"], "rvq": found["tokens_rvq"]}
