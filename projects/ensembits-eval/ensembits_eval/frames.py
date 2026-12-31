"""Where this project takes frames from the platform.

The one place project code touches `assay`, and it touches only
`assay.ensembles`. Everything else a project needs from the platform it asks
for with `python3 -m assay ...`, which leaves a run in the store that this
reads back.
"""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

try:
    from assay import ensembles
except ImportError:
    # Not installed into this environment: use the checkout this project sits
    # in. The platform's reader has no dependencies, so there is nothing to
    # install; `pip install -e .` from the repository root does the same.
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
    from assay import ensembles


def get(ref, verdicts=("pass",)):
    """A sealed ensemble by run id, with its files checked and its verdict read.

    `verdicts` says which runs are acceptable. The default is `pass`, because
    most questions are about a protein that held its fold; a project about
    unfolding passes `("pass", "fail", "incomplete")` and says why.
    """
    ensemble = ensembles.load(ref, verify=True)
    if ensemble.verdict not in verdicts:
        raise ensembles.EnsembleError(
            f"{ensemble.run_id} is {ensemble.verdict}, and this was asked for "
            f"with verdicts {verdicts}. `python3 -m assay show "
            f"{ensemble.run_id}` says why.")
    return ensemble


def env_digest(project: Path) -> str:
    """A short hash of the pinned environment, for a result to carry."""
    pins = Path(project) / "env" / "requirements.txt"
    return hashlib.sha256(pins.read_bytes()).hexdigest()[:12]
