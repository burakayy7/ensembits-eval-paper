"""What every stage of experiment 09 shares: paths, the freeze, reading and writing results. No scoring here."""

from __future__ import annotations

import csv
import hashlib
import json
import sys
import warnings
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ROOT = PROJECT.parents[1]
sys.path.insert(0, str(PROJECT))

warnings.filterwarnings("ignore", message="All-NaN slice")
warnings.filterwarnings("ignore", message="Mean of empty slice")

NAME = "09-arxiv-closure"
OUT = PROJECT / "results" / NAME
DATA = PROJECT / "data" / NAME
README = HERE / "README.md"
FROZEN = HERE / "preregistered.json"
MARKER = "\n## Changes after this was frozen"
GATE = 1e-6                                         # a reproduction gate: every stored number reproduced within this
TRIM_ENDS = 5                                       # residues left out of the classes at each end of the chain (experiment 05)

EXP04 = PROJECT / "results" / "04-single-chain-hinge-benchmark"
EXP05 = PROJECT / "results" / "05-multiframe-hinge-benchmark"
EXP06 = PROJECT / "results" / "06-paper-closure"
EXP07 = PROJECT / "results" / "07-liganded-hinges"
EXP08 = PROJECT / "results" / "08-more-movers"
EXP_DIR = PROJECT / "experiments"

# the five proteins that stayed two states in the same implicit-solvent molecular dynamics (experiments 05 and 08)
PROTEINS = ("adk", "arf6", "livbp", "eftu", "pgk")
BLIND_EXCLUDE = ("adk",)
TITLES = {"adk": "AdK", "arf6": "ARF6", "livbp": "LIVBP", "eftu": "EF-Tu", "pgk": "PGK"}
INTACT = ("adk", "arf6", "livbp")                   # no unresolved gap
GAPPED = ("eftu", "pgk")                            # a gap built from SEQRES, simulated and left out of the analysis


def sibling(name: str):
    """Another script of this experiment, loaded by path (not imported by name: the layout rule counts a bare import as a dependency)."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def sha(data) -> str:
    return hashlib.sha256(data if isinstance(data, bytes) else Path(data).read_bytes()).hexdigest()


def frozen_text() -> bytes:
    text = README.read_text()
    if MARKER not in text:
        raise SystemExit(f"{README.name} has no '{MARKER.strip()}' heading; that is where the frozen part ends")
    return text.split(MARKER)[0].encode()


def freeze():
    if FROZEN.exists():
        raise SystemExit(f"{FROZEN.name} exists: the README was frozen at {json.loads(FROZEN.read_text())['frozen_utc']}; "
                         f"a change goes under the README's last heading")
    write(FROZEN, {"readme_sha256_above_the_changes_heading": sha(frozen_text()),
                   "frozen_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                   "note": "frozen before any Ensembits score of this experiment: no depth-2 or depth-3 measure, no other tokenizer's "
                           "token, no ATLAS floor and no multiplicity-adjusted p-value had been computed"})


def check_frozen():
    if not FROZEN.exists():
        raise SystemExit("the README has not been frozen: run `run.py freeze` first")
    recorded = json.loads(FROZEN.read_text())["readme_sha256_above_the_changes_heading"]
    if sha(frozen_text()) != recorded:
        raise SystemExit("the frozen part of README.md has changed since it was frozen; "
                         "put the change under 'Changes after this was frozen', not above it")


def freeze_set(kind: str, paths: list):
    """A second, later freeze for inputs that did not exist when the README was frozen (the tokenizer adapters, the ATLAS chain list and frames):
    their SHA-256 is recorded once, before the stage that reads them, and the stage refuses to run if any has changed."""
    target = HERE / f"{kind}_frozen.json"
    if target.exists():
        raise SystemExit(f"{target.name} exists (frozen {json.loads(target.read_text())['frozen_utc']})")
    check_frozen()
    files = {str(Path(p).relative_to(PROJECT)): sha(p) for p in sorted(paths)}
    write(target, {"readme_sha256_above_the_changes_heading": sha(frozen_text()), "files": files,
                   "frozen_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                   "note": f"the {kind} inputs, frozen after the README and before any score that reads them"})


def check_set(kind: str):
    target = HERE / f"{kind}_frozen.json"
    if not target.exists():
        raise SystemExit(f"the {kind} inputs have not been frozen: run `run.py freeze{kind}` first")
    recorded = json.loads(target.read_text())
    for rel, digest in recorded["files"].items():
        path = PROJECT / rel
        if not path.exists() or sha(path) != digest:
            raise SystemExit(f"{rel} is not the file that was frozen in {target.name}")
    return recorded


def write(path: Path, payload: dict):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=1, default=float) + "\n")
    print(f"wrote {path.relative_to(ROOT)}")


def write_csv(path: Path, rows: list):
    if not rows:
        return
    columns = list(dict.fromkeys(k for r in rows for k in r))
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for r in rows:
            writer.writerow({k: ("" if r.get(k) is None else (f"{r[k]:.8g}" if isinstance(r.get(k), float) else r.get(k))) for k in columns})
    print(f"wrote {path.relative_to(ROOT)} ({len(rows)} rows)")


def read(path: Path):
    return json.loads(Path(path).read_text())
