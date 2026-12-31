"""What experiment 06 added: another checkpoint loaded by hash, the neighbour sets without the residue itself,
and the decision rule that reads a sweep.

Exit 0 pass, 1 fail, 77 skip (no environment or no clone).

Held against answers that do not come from the code under test: a Jaccard distance worked by hand from the
sets themselves, the pinned checkpoint loaded through the new argument and compared with the default path,
and a sweep made up so that the rule's three answers are each the only one possible.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
ROOT = PROJECT.parents[1]
sys.path.insert(0, str(PROJECT))
sys.path.insert(0, str(ROOT))

try:
    import numpy as np
    import torch                                         # noqa: F401
    import scipy                                         # noqa: F401
except ImportError as error:
    print(f"skip: {error}. Build .venvs/ensembits-eval")
    sys.exit(77)

from ensembits_eval import backbone, baselines, model, pairs, vendor   # noqa: E402

if not vendor.DIRECTORY.is_dir():
    print("skip: vendor/Ensembits is not cloned. "
          "python -c 'from ensembits_eval import vendor; vendor.ensure()'")
    sys.exit(77)

CRAMBIN = ROOT / "data" / "samples" / "1crn.pdb"
failures = []


def check(name, condition, detail=""):
    if not condition:
        failures.append(f"{name} {detail}".strip())
        print(f"FAIL {name} {detail}")


crambin = backbone.read_pdb(CRAMBIN).coords.astype(np.float32)           # (1, 46, 3, 3)
rng = np.random.default_rng(11)
frames = np.stack([crambin[0] + rng.normal(0, 0.15, crambin[0].shape).astype(np.float32) for _ in range(3)])

# -- the neighbour sets without the residue itself ------------------------------------------
with_self = baselines.neighbour_sets(frames)
without = baselines.neighbour_sets(frames, include_self=False)
check("the default keeps 16 neighbours with the residue first",
      with_self.shape == (3, 46, 16) and (with_self[..., 0] == np.arange(46)[None]).all())
check("without the residue there are 15 and none is the residue itself",
      without.shape == (3, 46, 15) and not (without == np.arange(46)[None, :, None]).any())
check("the 15 are the other 15 of the 16, in the same order",
      (without == with_self[..., 1:]).all())
check("each row of the neighbour counts sums to 15 per frame",
      (baselines.counts(without).sum(1) == 15 * 3).all()
      and (baselines.counts(with_self).sum(1) == 16 * 3).all())

# the other reading: 16 others (17 nearest, the residue removed)
sixteen = baselines.neighbour_sets(frames, include_self=False, neighbours=17)
seventeen = baselines.neighbour_sets(frames, include_self=True, neighbours=17)
check("16 others: shape (P, L, 16), none is the residue, and they are the 17 nearest minus the residue",
      sixteen.shape == (3, 46, 16) and not (sixteen == np.arange(46)[None, :, None]).any()
      and (sixteen == seventeen[..., 1:]).all())
check("the 16 others contain the 15 others", all(set(without[p, i].tolist()) <= set(sixteen[p, i].tolist())
                                                for p in range(3) for i in range(46)))

# a Jaccard distance worked by hand from the sets, one frame each, then through the Measurer
a, b = frames[0:1], frames[1:2]
sa, sb = baselines.neighbour_sets(a, include_self=False)[0], baselines.neighbour_sets(b, include_self=False)[0]
by_hand = np.array([1 - len(set(x.tolist()) & set(y.tolist())) / len(set(x.tolist()) | set(y.tolist())) for x, y in zip(sa, sb)])
got = baselines.jaccard_distance(baselines.counts(baselines.neighbour_sets(a, False)), baselines.counts(baselines.neighbour_sets(b, False)))
check("Jaccard without the residue is the set Jaccard of the other 15, worked by hand", np.allclose(got, by_hand, atol=1e-12),
      f"largest difference {np.abs(got - by_hand).max():.2e}")
by_hand16 = np.array([1 - len(set(x.tolist()) & set(y.tolist())) / len(set(x.tolist()) | set(y.tolist()))
                      for x, y in zip(baselines.neighbour_sets(a)[0], baselines.neighbour_sets(b)[0])])
check("with the residue it is the Jaccard of the 16", np.allclose(
    baselines.jaccard_distance(baselines.counts(baselines.neighbour_sets(a)), baselines.counts(baselines.neighbour_sets(b))),
    by_hand16, atol=1e-12))
check("the two differ somewhere (so the sensitivity test can see something)", np.abs(by_hand - by_hand16).max() > 0)

# -- the classes: only the neighbour-set part may move --------------------------------------------
moved = crambin.copy()
moved[0, 20:] += np.array([3.0, 0.0, 0.0], dtype=np.float32)               # a rigid shift of the second half: a made-up hinge-ish pair
c16, c15 = pairs.classes(crambin, moved, 30.0), pairs.classes(crambin, moved, 30.0, include_self=False)
check("the hinge class does not use neighbour sets, so it does not change", (c16.hinge == c15.hinge).all())
check("the rigid class is stable and not hinge in both versions", (c16.rigid == (c16.nn_stable & ~c16.hinge)).all()
      and (c15.rigid == (c15.nn_stable & ~c15.hinge)).all())

# -- another checkpoint, by hash ---------------------------------------------------------------------
default = model.Tokenizer()
same = model.Tokenizer(checkpoint=(vendor.checkpoint(), vendor.BEST_PT_SHA256))
check("the default says it is the pinned checkpoint, the other path says it is not",
      default.describe()["pinned_checkpoint"] is True and same.describe()["pinned_checkpoint"] is False)
x = frames[:2]
e0, e1 = default.encode(x), same.encode(x)
check("the pinned file loaded through the new argument gives the same tokens and latent",
      (e0.tokens == e1.tokens).all() and np.abs(e0.z - e1.z).max() == 0.0)
try:
    model.Tokenizer(checkpoint=(vendor.checkpoint(), "0" * 64))
except model.ModelError as caught:
    check("a hash that is not the file's is refused with a sentence", "not loading it" in str(caught), str(caught))
else:
    check("a wrong hash is refused", False, "did not raise")
check("the default path still refuses nothing and the module's describe names the commit",
      default.describe()["commit"] == vendor.COMMIT)

# -- the decision rule over a sweep ---------------------------------------------------------------------
spec = importlib.util.spec_from_file_location("exp06_run", PROJECT / "experiments" / "06-paper-closure" / "run.py")
run = importlib.util.module_from_spec(spec)
spec.loader.exec_module(run)


def fake_sweep(floor_of, q_shift=0.0, w_shift=0.0):
    """A sweep over the real checkpoint list: latent 0.80, flip 0.60, z_pool 0.82 at P10; the floor is `floor_of(lambda)`."""
    triple = np.linspace(-0.02, 0.02, 36)
    out = {"proteins": ["adk", "arf6"], "checkpoints": {}}
    for weight, tag in run.CHECKPOINT_LIST + run.EXTRA_LIST:
        entry = {"lambda": weight, "tag": tag, "proteins": {}}
        for key in ("adk", "arf6"):
            def measure(held, per, floor):
                return {"held_out": held, "per_triple": [float(v) for v in per], "same_mean": floor}
            ten = {"latent": measure(0.80, 0.80 + triple, 0.3), "flip": measure(0.60 + q_shift * (weight or 0), 0.60 + triple + q_shift * (weight or 0), floor_of(weight or 0.0)),
                   "z_pool": measure(0.82 + w_shift * (weight or 0), 0.82 + triple + w_shift * (weight or 0), 0.3)}
            one = {"latent": measure(0.70, 0.70 + triple, 0.3)}
            entry["proteins"][key] = {"P10": ten, "P1": one}
        out["checkpoints"][tag] = entry
    return out


flat = run.decide(fake_sweep(lambda w: 0.47))
check("a sweep that does not move anything does not depend on lambda",
      all(v["verdict"] == "does not depend on lambda" for v in flat["contrasts"].values()),
      str({k: v["verdict"] for k, v in flat["contrasts"].items()}))
moving = run.decide(fake_sweep(lambda w: 0.47 + (0.3 if w <= 5 and w is not None else 0.0)))
check("a floor 0.3 higher at every lambda up to 5 depends on lambda; the others do not",
      moving["contrasts"]["F"]["verdict"] == "depends on lambda"
      and moving["contrasts"]["Q"]["verdict"] == "does not depend on lambda"
      and moving["contrasts"]["G"]["verdict"] == "does not depend on lambda",
      str({k: v["verdict"] for k, v in moving["contrasts"].items()}))
one_off = run.decide(fake_sweep(lambda w: 0.47 + (0.3 if w == 500.0 else 0.0)))
check("one checkpoint far off is mixed, not dependence", one_off["contrasts"]["F"]["verdict"] == "mixed",
      one_off["contrasts"]["F"]["verdict"])
check("each protein has its own Spearman correlation", set(flat["contrasts"]["F"]["spearman_with_log_lambda"]) == {"adk", "arf6"})
boost = run.decide(fake_sweep(lambda w: 0.47, w_shift=0.001))            # z_pool - latent grows with lambda: 0.02 + 0.001 x lambda
check("the label of a contrast is computed from the 36 per-triple gaps, with the margin 0.05",
      flat["values"]["lam10"]["adk"]["W"]["verdict"] == "reflects" and flat["values"]["lam500"]["adk"]["W"]["verdict"] == "reflects"
      and boost["values"]["lam500"]["adk"]["W"]["verdict"] == "adds" and boost["values"]["lam10"]["adk"]["W"]["verdict"] == "reflects",
      f"{boost['values']['lam500']['adk']['W']} {boost['values']['lam10']['adk']['W']}")

if failures:
    print(f"{len(failures)} failed")
    sys.exit(1)
print("ok: another checkpoint by hash, the neighbour sets without slot 0, and the decision rule over a sweep")
