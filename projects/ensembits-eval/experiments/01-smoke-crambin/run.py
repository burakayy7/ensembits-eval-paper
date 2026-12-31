"""Smoke test: frames in, tokens out, compared with what chance would give.

    python experiments/01-smoke-crambin/run.py --run run_0022_1crn_sample

Not a test of the tokenizer. Crambin is a 46-residue rigid domain and the run
is a nanosecond, so there is nothing for a conformational-ensemble tokenizer to
find. This proves the pipeline -- platform frames, backbone array, the pinned
tokenizer, comparison with a stated chance level -- end to end, and writes down
what the numbers look like when nothing interesting happens, which is what any
later number has to be read against.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT))                 # this project's own package

from ensembits_eval import backbone, compare, frames, tokenizer, vendor   # noqa: E402

NAME = "01-smoke-crambin"
SWEEP = (1, 2, 5, 10)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run", required=True,
                        help="an openmm.sample run with at least two replicas")
    parser.add_argument("--p", type=int, default=10,
                        help="frames per ensemble (Ensembits was trained on "
                             f"at most {backbone.TRAINED_P_MAX})")
    parser.add_argument("--scheme", default="even",
                        choices=("even", "first", "random"))
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--verdict", action="append", default=None,
                        help="acceptable verdicts for the run (default: pass)")
    arguments = parser.parse_args(argv)

    ensemble = frames.get(arguments.run, tuple(arguments.verdict or ("pass",)))
    if len(ensemble.members) < 2:
        raise SystemExit(f"{ensemble.run_id} has {len(ensemble.members)} "
                         f"replica; this compares replicas, so it needs two.")
    work = PROJECT / "data" / NAME
    p, scheme = arguments.p, arguments.scheme

    def tokens(coords, label):
        return tokenizer.tokens(coords, work, label, arguments.device)["L0"]

    trajectories = {member.name: backbone.load(ensemble, member)
                    for member in ensemble.members}
    first, second = list(trajectories)[:2]
    pick = lambda name, count: trajectories[name][
        backbone.choose_frames(len(trajectories[name]), count, scheme)]

    whole = {name: tokens(pick(name, p), f"ensemble_{name}") for name in (first, second)}
    one = {name: tokens(pick(name, 1), f"single_{name}") for name in (first, second)}
    static = tokens(backbone.load_structure(ensemble.topology), "static")

    measured = {
        "replicas_compared": [first, second],
        "ensemble_vs_ensemble": compare.compare(whole[first], whole[second]),
        "single_vs_single": compare.compare(one[first], one[second]),
        "single_vs_own_ensemble": {name: compare.compare(one[name], whole[name])
                                   for name in (first, second)},
        "static_vs_ensemble": {name: compare.compare(static, whole[name])
                               for name in (first, second)},
        "frames_for_ensemble": {
            "p": min(p, len(trajectories[first])), "scheme": scheme,
            "per_replica_available": [len(item) for item in trajectories.values()],
            "spacing_ps": sorted({m.spacing_ps for m in ensemble.members})},
        "p_sweep_vs_p10_on_first_replica": {},
    }
    reference = whole[first] if p == 10 else tokens(pick(first, 10), "sweep_10")
    for count in SWEEP:
        measured["p_sweep_vs_p10_on_first_replica"][str(count)] = compare.compare(
            tokens(pick(first, count), f"sweep_{count}"), reference)

    result = {
        "experiment": NAME,
        "env": frames.env_digest(PROJECT),
        "model": vendor.model(),
        "ensembles": [ensemble.cite()],
        "device": arguments.device,
        "measured": measured,
        "not_shown": [
            "anything about multi-conformation proteins: crambin is rigid",
            "that these frames are an equilibrium ensemble: one starting "
            "structure, implicit solvent, a nanosecond or so",
            "that Ensembits is good or bad: nothing here has a ground truth",
        ],
    }
    out = PROJECT / "results" / NAME
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(measured, indent=2))
    print(f"wrote {out / 'result.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
