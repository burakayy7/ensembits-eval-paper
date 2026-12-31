"""Experiment 14: where does Ensembits land on StructTokenBench's sensitivity metric (Spearman of alignment score against TM-score)?

    python -I run.py freeze        # record the README's hash, once, before any Ensembits representation or score
    python -I run.py represent     # Ensembits' per-residue representations of the 328 chains (spawns .venvs/ensembits-eval itself)
    python -I run.py align         # the alignment score of every pair, for every representation set (no correlation is printed)
    python -I run.py gate          # README gates G1 to G4 -> results/.../gates.json (G4 reads the independent re-derivation's report)
    python -I run.py analyse       # rho, bootstrap intervals, paired differences, the published table -> results/.../*.csv and result.json
    python -I run.py diagnose      # post hoc: the spread of the substitution scores per set -> results/.../substitution_scores.csv
    python -I run.py robustness    # post hoc: partial rho by length summary; training overlap -> results/.../partial_by_length_summary.csv, training_overlap.csv, rho_without_training_overlap.csv

Run every stage after `freeze` with `.venvs/ensembits-eval-aminoaseed/bin/python -I` (`represent` starts the Ensembits interpreter itself);
`reference/` has the stages that run the authors' own pipeline first (`build_chains.py`, `run_reference.py`, `reference_scores.py`). The question, the gates and how the answer is read are in README.md, written
before any Ensembits output on these pairs existed; every scoring stage refuses to run if its frozen part has changed.
"""

from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(name: str):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage", choices=("freeze", "represent", "align", "gate", "analyse", "diagnose", "robustness"))
    parser.add_argument("names", nargs="*")
    arguments = parser.parse_args(argv)
    C = load("common")
    if arguments.stage == "freeze":
        C.freeze()
        print(f"froze {C.README.name}: {C.read(C.FROZEN)['readme_sha256_above_the_changes_heading']}")
        return 0
    stages = load("stages")
    if arguments.stage in ("represent", "align", "gate", "diagnose", "robustness"):
        getattr(stages, arguments.stage)(C)
        return 0
    if arguments.stage == "analyse":
        load("analyse").run(C, stages)
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
