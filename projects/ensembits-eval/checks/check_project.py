"""This project's own check. Run it with `python3 tools/check_all.py --project ensembits-eval`.

Exit 0 is a pass, 1 a failure, and 77 a skip: the project's environment is not
built on this machine, which is not a failure and is not a pass either.
"""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))
sys.path.insert(0, str(PROJECT.parents[1]))          # the platform's reader

try:
    import tomllib
except ImportError:
    print("skip: needs Python 3.11 for tomllib")
    sys.exit(77)

from ensembits_eval import vendor                       # noqa: E402  (standard library only)

# Experiment 09's tokenizer adapters import the authors' own packages, which live in their own interpreters
# (.venvs/ensembits-eval-<name>) and never in this project's. The layout rule wants them declared; this is
# where each one is looked for: (interpreter, directory the adapter puts on sys.path, relative to the repository).
OTHER_INTERPRETERS = {
    "esm": (".venvs/ensembits-eval-esm3", "projects/ensembits-eval/vendor/esm3"),
    "omegaconf": (".venvs/ensembits-eval-aminoaseed", None),
    "vqvae_model": (".venvs/ensembits-eval-aminoaseed", "projects/ensembits-eval/vendor/aminoaseed/src/src"),
    "byprot": (".venvs/ensembits-eval-dplm2", "projects/ensembits-eval/vendor/dplm2/repo/src"),
    # experiment 12: the MD scripts run in the platform's OpenMM interpreter (never installed into this project's)
    "openmm": (".venvs/openmm", None),
    "pdbfixer": (".venvs/openmm", None),
    # experiment 14: the benchmark's own metric (alignment, TM-score, Spearman) runs in the interpreter that already holds the benchmark's code
    "biotite": (".venvs/ensembits-eval-aminoaseed", None),
    "tmtools": (".venvs/ensembits-eval-aminoaseed", None),
    "torchmetrics": (".venvs/ensembits-eval-aminoaseed", None),
    "pandas": (".venvs/ensembits-eval-aminoaseed", None),
}
REPOSITORY = PROJECT.parents[1]


def importable_elsewhere(name: str) -> bool | None:
    """True if the name is found by the interpreter that is meant to hold it, False if that interpreter is there and does not find it,
    None if the interpreter is not built on this machine (a skip, not a pass)."""
    venv, extra = OTHER_INTERPRETERS[name]
    python = REPOSITORY / venv / "bin" / "python"
    if not python.is_file():
        return None
    code = ("import sys, importlib.util\n"
            + (f"sys.path.insert(0, {str(REPOSITORY / extra)!r})\n" if extra else "")
            + f"sys.exit(0 if importlib.util.find_spec({name!r}) else 1)")
    return subprocess.run([str(python), "-I", "-c", code], capture_output=True).returncode == 0


manifest = tomllib.loads((PROJECT / "PROJECT.toml").read_text())
missing = []
for name in manifest["imports"]:
    if name in OTHER_INTERPRETERS:
        found = importable_elsewhere(name)
        if found is None:
            missing.append(f"{name} (in {OTHER_INTERPRETERS[name][0]})")
        elif not found:
            print(f"FAIL: {name} is not importable from {OTHER_INTERPRETERS[name][0]}, which is where the tokenizer adapters import it")
            sys.exit(1)
        continue
    if name == "ensembits":
        # The tokenizer's own package: not installed, but cloned at a pinned
        # commit and put on the path by vendor.on_path(). A clone at any other
        # commit is a failure, not a skip.
        if not vendor.DIRECTORY.is_dir():
            print("skip: vendor/Ensembits is not cloned. "
                  "python -c 'from ensembits_eval import vendor; vendor.ensure()'")
            sys.exit(77)
        try:
            vendor.on_path()
        except vendor.VendorError as error:
            print(f"FAIL: {error}")
            sys.exit(1)
    if importlib.util.find_spec(name) is None:
        missing.append(name)
if missing:
    print(f"skip: {', '.join(missing)} not importable here. Build the "
          f"environment: .venvs/{manifest['name']}")
    sys.exit(77)

from ensembits_eval import frames                       # noqa: E402,F401

print(f"ok: {manifest['name']} imports with its declared environment")
