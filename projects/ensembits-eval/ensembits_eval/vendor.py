"""The tokenizer's own code, cloned at one commit and never edited.

It is somebody else's work and this project judges it, so it is used exactly as
published: cloned into `vendor/` (git-ignored) and pinned here, by commit and
by the hash of the checkpoint. Two ways in, and they must agree:

  * `tokenizer.py` runs the authors' inference script in a process of its own;
  * `model.py` imports their model classes (`on_path`) to reach what the script
    does not write out: the latent, the three codebooks and the decoder.

If the clone is at any other commit, or the checkpoint is not the one pinned,
nothing runs.
"""

from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

REPO = "https://github.com/OliverLaboratory/Ensembits.git"
COMMIT = "99ce2047dbee8f752b50439a29ea6095c93be320"
CHECKPOINT = "bioemu_cath_misato_lam10"
# SHA-256 of ckpt/<CHECKPOINT>/best.pt in the pinned commit, as first used on
# 2026-12-19. The commit pins the file's content in git; this pins it on disk,
# where a later edit or a partial copy would not show up in `git rev-parse`.
BEST_PT_SHA256 = "f2023eb670c8d230350a1365aeec62d4d712dce91338442399087178a61d39b4"
PROJECT = Path(__file__).resolve().parents[1]
DIRECTORY = PROJECT / "vendor" / "Ensembits"


class VendorError(Exception):
    """The tokenizer's code is missing or is not the version this project pins."""


def _git(*arguments, cwd=None) -> str:
    done = subprocess.run(["git", *arguments], cwd=str(cwd) if cwd else None,
                          capture_output=True, text=True, timeout=600)
    if done.returncode != 0:
        raise VendorError(f"git {' '.join(arguments)} failed: "
                          f"{done.stderr.strip()[-300:]}")
    return done.stdout.strip()


def ensure() -> Path:
    """The clone, fetched if it is not there, and checked either way."""
    if not DIRECTORY.is_dir():
        DIRECTORY.mkdir(parents=True)
        _git("init", "--quiet", cwd=DIRECTORY)
        _git("fetch", "--quiet", "--depth", "1", REPO, COMMIT, cwd=DIRECTORY)
        _git("checkout", "--quiet", "FETCH_HEAD", cwd=DIRECTORY)
    found = _git("rev-parse", "HEAD", cwd=DIRECTORY)
    if found != COMMIT:
        raise VendorError(f"{DIRECTORY} is at {found[:10]} and this project "
                          f"pins {COMMIT[:10]}. Results from a different "
                          f"version of the tokenizer are a different question: "
                          f"change COMMIT in vendor.py on purpose, or remove "
                          f"the directory to fetch the pinned one.")
    return DIRECTORY


def script() -> Path:
    return ensure() / "inference" / "quantize_ensemble.py"


def checkpoint() -> Path:
    return ensure() / "ckpt" / CHECKPOINT


def model() -> dict:
    """What a result says about the tokenizer it was made with."""
    best = checkpoint() / "best.pt"
    return {"repo": REPO, "commit": COMMIT, "checkpoint": CHECKPOINT,
            "best_pt_sha256": hashlib.sha256(best.read_bytes()).hexdigest()[:16]}


def verify_checkpoint() -> Path:
    """The checkpoint directory, after checking best.pt is the pinned file."""
    directory = checkpoint()
    found = hashlib.sha256((directory / "best.pt").read_bytes()).hexdigest()
    if found != BEST_PT_SHA256:
        raise VendorError(
            f"{directory / 'best.pt'} hashes to {found[:16]} and this project "
            f"pins {BEST_PT_SHA256[:16]}. Tokens from a different checkpoint "
            f"are a different question: restore the file from the pinned "
            f"commit, or change BEST_PT_SHA256 in vendor.py on purpose.")
    return directory


def on_path() -> Path:
    """Put the pinned clone on sys.path so its `ensembits` package imports.

    Done once, after `ensure()`, and last on the path so that nothing of the
    project's or the standard library's is shadowed by the clone.
    """
    root = ensure()
    if str(root) not in sys.path:
        sys.path.append(str(root))
    return root
