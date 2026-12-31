"""One experiment: take an ensemble, measure something, write result.json.

    python experiments/11-apo-2wzb-explicit-pilot/run.py --run run_0007_1crn_sample

Replace `measure`. Everything else is the part that keeps the result
traceable: the frames are loaded through the platform's reader, checked, and
cited in the result.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT))                 # this project's own package

from ensembits_eval import frames               # noqa: E402


def measure(ensemble) -> dict:
    """The experiment itself. This stand-in only counts what is there, which
    is all that can be said without reading a trajectory."""
    return {
        "frames": ensemble.frames,
        "replicas": len(ensemble.members),
        "atoms": ensemble.atoms,
        "spacing_ps": sorted({member.spacing_ps for member in ensemble.members}),
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run", required=True, action="append",
                        help="a run id from `python3 -m assay ensembles`")
    parser.add_argument("--verdict", action="append", default=None,
                        help="acceptable verdicts (default: pass)")
    arguments = parser.parse_args(argv)

    chosen = [frames.get(run, tuple(arguments.verdict or ("pass",)))
              for run in arguments.run]
    result = {
        "experiment": "11-apo-2wzb-explicit-pilot",
        "env": frames.env_digest(PROJECT),
        "ensembles": [item.cite() for item in chosen],
        "measured": [measure(item) for item in chosen],
    }
    out = PROJECT / "results" / "11-apo-2wzb-explicit-pilot"
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps(result, indent=2))
    print(f"wrote {out / 'result.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
