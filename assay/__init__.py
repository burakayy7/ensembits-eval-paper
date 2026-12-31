"""assay -- test a protein design and say whether it held up.

The validation side of proteinCAD: take a structure, measure it with
molecular dynamics or Rosetta or anything else, and judge it against limits
that are written down beside the answer.

    python3 -m assay triage design.pdb        what is wrong with this file
    python3 -m assay doctor                   what can run on this machine
    python3 -m assay run plans/screen.toml    run a plan

This package imports **nothing outside the standard library**. The engines
live in their own interpreters and are reached through files in a run
directory, which is what lets a machine that cannot install OpenMM still
plan, judge and report -- and say plainly that it cannot run OpenMM.

Start with docs/architecture.md for how the pieces fit, or catalogue.py for
what can be asked for.
"""

__version__ = "0.1.0"
