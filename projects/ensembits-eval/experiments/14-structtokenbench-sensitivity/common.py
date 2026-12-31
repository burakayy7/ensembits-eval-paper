"""Paths, hashing and the freeze for experiment 14 (StructTokenBench sensitivity).

Standard library only, so every interpreter this experiment uses can import it. The freeze mirrors experiment 09's: the README above
its last heading is hashed once, before any Ensembits score, and every scoring stage refuses to run if that text has changed.
"""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ROOT = PROJECT.parents[1]

NAME = "14-structtokenbench-sensitivity"
OUT = PROJECT / "results" / NAME
DATA = PROJECT / "data" / NAME
README = HERE / "README.md"
FROZEN = HERE / "preregistered.json"
MARKER = "\n## Changes after this was frozen"

REF = DATA / "reference"                        # the reference harness's outputs (reference/*.py): chains, targets, the authors' reps and scores
CHAINS = REF / "chains.npz"                     # (L, 3, 3) N/CA/C of the 328 chains, the one input every tokenizer is given
TARGETS = REF / "targets.json"                  # TM-score of each kept pair, from the authors' own function, and its comparison with theirs
ENSEMBITS = DATA / "ensembits.npz"              # Ensembits' representations of those chains (represent_ensembits.py)
SCORES = DATA / "scores"                        # one JSON per representation set: the alignment score of every pair, no correlation
G4 = DATA / "g4" / "g4.json"                    # the independent re-derivation's own report (README gate G4)
GATES = OUT / "gates.json"
PUBLISHED = DATA / "published" / "published_sensitivity.json"
PYTHON_ENSEMBITS = ROOT / ".venvs" / "ensembits-eval" / "bin" / "python"
PYTHON_BENCHMARK = ROOT / ".venvs" / "ensembits-eval-aminoaseed" / "bin" / "python"
SPLITS = ("fold_switching", "apo_holo")
SEED = 20261228                       # the bootstrap's seed, stated in the README
RESAMPLES = 10_000                    # the bootstrap's number of resamples, stated in the README
G1_TOLERANCE = 0.05                   # |rho - published|, per split, README gate G1
G2_TOLERANCE = 0.01                   # |rho(E-L0) - rho(E-L0-vec)|, per split, README gate G2
G3_TOLERANCE = 1e-6                   # TM-score targets against the authors' loader, README gate G3
G4_TOLERANCE = 1e-4                   # relative, the independent re-derivation of alignment scores, README gate G4


def sha(data) -> str:
    """SHA-256 of bytes, or of a file's contents when given a path."""
    if isinstance(data, (str, Path)) and Path(data).exists():
        data = Path(data).read_bytes()
    elif isinstance(data, str):
        data = data.encode()
    return hashlib.sha256(data).hexdigest()


def frozen_text() -> bytes:
    text = README.read_text()
    return text.split(MARKER)[0].encode()


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def write(path: Path, payload) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n")


def read(path: Path):
    return json.loads(Path(path).read_text())


def freeze() -> None:
    if FROZEN.exists():
        raise SystemExit(f"{FROZEN.name} exists: the README was frozen at {read(FROZEN)['frozen_utc']}; "
                         f"a change goes under the README's last heading")
    write(FROZEN, {"readme_sha256_above_the_changes_heading": sha(frozen_text()),
                   "frozen_utc": now(),
                   "note": "frozen before any Ensembits representation, alignment score or Spearman correlation was computed on any pair "
                           "of the two splits; the published table had not been read when G1's tolerance was written"})


def check_frozen() -> None:
    if not FROZEN.exists():
        raise SystemExit("the README has not been frozen: run `run.py freeze` first")
    if sha(frozen_text()) != read(FROZEN)["readme_sha256_above_the_changes_heading"]:
        raise SystemExit("the frozen part of README.md has changed since it was frozen; "
                         "put the change under 'Changes after this was frozen', not above it")
