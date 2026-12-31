"""The multi-frame measures, the frame choices, the decision rules and the stay-apart check.

Exit 0 pass, 1 fail, 77 skip (no environment or no clone).

Each piece is held against an answer that does not come from the code under test: a
circular mean worked by hand, the five measures against `baselines.analyse` (experiment
03's own analysis) on the same ensembles, `z_pool` against a mean of single-frame
encodings made separately, a rule applied to numbers chosen to land on each side of it,
and trajectories built to stay apart, to collapse, and to differ by less than their own
noise.
"""

from __future__ import annotations

import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
ROOT = PROJECT.parents[1]
sys.path.insert(0, str(PROJECT))

try:
    import numpy as np
    import scipy                                         # noqa: F401
    import torch                                         # noqa: F401
except ImportError as error:
    print(f"skip: {error}. Build .venvs/ensembits-eval")
    sys.exit(77)

from ensembits_eval import backbone, baselines, calibrate, model, multiframe as mf, pairs, sweep, vendor   # noqa: E402

if not vendor.DIRECTORY.is_dir():
    print("skip: vendor/Ensembits is not cloned.")
    sys.exit(77)

CRAMBIN = ROOT / "data" / "samples" / "1crn.pdb"
failures = []


def check(name, condition, detail=""):
    if not condition:
        failures.append(f"{name} {detail}".strip())
        print(f"FAIL {name} {detail}")


def raises(name, call, error, fragment):
    try:
        call()
    except error as caught:
        check(name, fragment in str(caught), f"said {caught}")
    else:
        check(name, False, "did not raise")


# -- circular means and the angle measure ------------------------------------------
check("circular mean of 350 and 10 is 0", abs(mf.circular_mean(np.array([[350.0], [10.0]]))[0]) < 1e-9)
check("circular mean of 170 and -170 is 180",
      abs(abs(mf.circular_mean(np.array([[170.0], [-170.0]]))[0]) - 180.0) < 1e-9)
check("circular mean of 90 alone is 90", abs(mf.circular_mean(np.array([[90.0]]))[0] - 90.0) < 1e-9)
undefined = mf.circular_mean(np.array([[np.nan, 30.0], [np.nan, 50.0]]))
check("a residue with no defined angle is NaN, another is not", np.isnan(undefined[0]) and abs(undefined[1] - 40.0) < 1e-9)
check("NaN frames are skipped, not zero",
      abs(mf.circular_mean(np.array([[np.nan], [20.0], [40.0]]))[0] - 30.0) < 1e-9)

base = backbone.load_structure(CRAMBIN)[0].astype(np.float64)
length = len(base)


def hinge(coords, residue, degrees, axis=(0.3, 0.5, 0.8)):
    """Rotate everything after `residue` about an axis through its CA."""
    axis = np.asarray(axis, float) / np.linalg.norm(np.asarray(axis, float))
    theta = np.radians(degrees)
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    rotation = np.eye(3) + np.sin(theta) * k + (1 - np.cos(theta)) * k @ k
    out = coords.copy()
    pivot = coords[residue, 1]
    out[residue + 1:] = (coords[residue + 1:] - pivot) @ rotation.T + pivot
    return out


closed = hinge(base, 22, 60.0)
one_a, one_b = base[None].astype(np.float32), closed[None].astype(np.float32)
check("angle distance at one frame is pairs.turn (on the same float32 coordinates)",
      np.nanmax(np.abs(mf.angle_distance(mf.mean_torsions(one_a), mf.mean_torsions(one_b))
                       - pairs.turn(one_a[0], one_b[0]))) < 1e-6)
check("the same structure has angle distance 0",
      np.nanmax(mf.angle_distance(mf.mean_torsions(one_a), mf.mean_torsions(one_a))) < 1e-9)

# -- which frames ---------------------------------------------------------------------
rng = np.random.default_rng(0)
trajectory = np.stack([base + rng.normal(0, 0.15, base.shape) for _ in range(100)]).astype(np.float32)
choices = mf.frame_choices(trajectory)
check("P1 is the middle frame", choices["P1"] == [50], str(choices["P1"]))
check("P5 is five evenly spaced frames", choices["P5"] == [0, 25, 50, 74, 99], str(choices["P5"]))
check("P10 is ten evenly spaced frames", choices["P10"] == [0, 11, 22, 33, 44, 55, 66, 77, 88, 99], str(choices["P10"]))
check("P1d0..P1d9 are the P10 frames, one each", [choices[f"P1d{k}"][0] for k in range(10)] == choices["P10"])
check("fps gives ten distinct frames", len(set(choices["P10fps"])) == 10 and choices["P10fps"] == sorted(choices["P10fps"]))
check("random sets have the right sizes", all(len(choices[f"R{p}s{s}"]) == p for p in (1, 5, 10) for s in range(1, 6)))
check("random sets differ between seeds", choices["R10s1"] != choices["R10s2"])
check("random sets are reproducible", mf.frame_choices(trajectory)["R10s3"] == choices["R10s3"])
check("there are 4 + 10 + 15 choices", len(choices) == 29, str(len(choices)))

# -- the decision rule -----------------------------------------------------------------
check("all above zero with a mean over 0.05 adds", mf.verdict(np.full(36, 0.06))["verdict"] == "adds")
check("a mean of exactly 0.05 adds", mf.verdict(np.full(36, 0.05))["verdict"] == "adds")
check("a mean under 0.05 reflects", mf.verdict(np.full(36, 0.049))["verdict"] == "reflects")
lone = np.full(36, 0.2)
lone[7] = -0.001
check("one triple below zero stops an add", mf.verdict(lone)["verdict"] == "reflects")
check("all below zero with a mean under -0.05 loses", mf.verdict(np.full(36, -0.06))["verdict"] == "loses")
lone = np.full(36, -0.2)
lone[3] = 0.001
check("one triple above zero stops a loss", mf.verdict(lone)["verdict"] == "reflects")
check("a zero among positives is not above zero", mf.verdict(np.r_[np.full(35, 0.3), 0.0])["verdict"] == "reflects")
check("no gap gives none", mf.verdict(None) is None)
votes = {p: mf.verdict(np.full(36, g)) for p, g in (("a", 0.08), ("b", 0.06), ("c", 0.04))}
macro = mf.macro_verdict(votes)
check("macro of 0.08, 0.06, 0.04 adds (mean 0.06, all positive)", macro["verdict"] == "adds" and abs(macro["macro_gap"] - 0.06) < 1e-12)
check("macro counts the per-protein verdicts", macro["counts"] == {"adds": 2, "reflects": 1, "loses": 0}, str(macro["counts"]))
votes = {p: mf.verdict(np.full(36, g)) for p, g in (("a", 0.2), ("b", 0.06), ("c", -0.02))}
check("one protein below zero stops a macro add", mf.macro_verdict(votes)["verdict"] == "reflects")
votes = {p: mf.verdict(np.full(36, g)) for p, g in (("a", -0.2), ("b", -0.06), ("c", -0.03))}
check("macro loses when all are below zero and the mean is under -0.05", mf.macro_verdict(votes)["verdict"] == "loses")
check("a protein without a verdict is not a vote", mf.macro_verdict({"a": None, "b": mf.verdict(np.full(36, 0.1))})["proteins"] == 1)
check("no votes give none", mf.macro_verdict({"a": None}) is None)
check("rescue: 1.0 at ten frames up from 0.7 is rescued", mf.pair_level_rescue(0.7, 1.0) == "rescued")
check("rescue: 1.0 at one frame and at ten is already above, not a rescue", mf.pair_level_rescue(1.0, 1.0) == "already above at P=1")
check("rescue: 0.94 up from 0.6 is partly rescued", mf.pair_level_rescue(0.6, 0.94) == "partly rescued")
check("rescue: 0.94 down from 0.96 is not", mf.pair_level_rescue(0.96, 0.94) == "not")
check("rescue: 0.85 is not", mf.pair_level_rescue(0.5, 0.85) == "not")

fake_high = {m: {"per_triple": [0.8] * 36} for m in mf.MEASURES}
fake_low = {m: {"per_triple": [0.6] * 36} for m in mf.MEASURES}
fake_high["jaccard"] = {"per_triple": [0.7] * 36}
check("delta gap is the gain of a minus the gain of b",
      np.allclose(mf.delta_gap(fake_high, fake_low, "latent", "jaccard"), 0.2 - 0.1))
fake_low["flip"] = {"per_triple": [0.6] * 35}
raises("delta gap refuses different triples", lambda: mf.delta_gap(fake_high, fake_low, "latent", "flip"),
       mf.MultiframeError, "different triples")

# -- the stay-apart check -----------------------------------------------------------------
opened = base.astype(np.float32)
closed32 = closed.astype(np.float32)
starts = {"closed": closed32, "open": opened}


def replicas(centres, sigma, frames=100, seed=1):
    r = np.random.default_rng(seed)
    return {(state, k + 1): np.stack([centres[state] + r.normal(0, sigma, centres[state].shape)
                                      for _ in range(frames)]).astype(np.float32)
            for state in centres for k in range(3)}


apart = mf.stay_apart(replicas(starts, 0.3), starts, {"open": "pass", "closed": "pass"})
check("two clearly separated states stay apart", apart["status"] == "stayed apart", str(apart))
trim = mf.STAY_TRIM
check("... and the start RMSD is what pairs.ca_rmsd says of the residues but the ends",
      abs(apart["start_rmsd_A"] - pairs.ca_rmsd(opened[trim:-trim], closed32[trim:-trim])) < 1e-9)
wild = replicas(starts, 0.3)
for key in wild:                                    # the first and last five residues wander 15 A in every frame
    r = np.random.default_rng(7)
    wild[key][:, :trim] += r.normal(0, 15, wild[key][:, :trim].shape).astype(np.float32)
    wild[key][:, -trim:] += r.normal(0, 15, wild[key][:, -trim:].shape).astype(np.float32)
check("ends that wander do not change whether the states stayed apart", mf.stay_apart(wild, starts, {"open": "pass", "closed": "pass"})["status"] == "stayed apart")
check("C2's ratio is 1.25, which an orthogonal drift of 0.9 of the start separation passes",
      mf.STAY_GAP == 1.25 and mf.STAY_START == 0.5 and mf.STAY_OWN == 0.9)
collapsed = mf.stay_apart(replicas({"open": opened, "closed": opened}, 0.3), starts, {"open": "pass", "closed": "pass"})
check("closed replicas that sit on the open start do not stay apart",
      collapsed["status"] == "incomplete \u2014 did not stay apart" and not collapsed["c1_own_side"], str(collapsed["status"]))
near = {"open": opened, "closed": hinge(base, 22, 3.0).astype(np.float32)}
tiny = mf.stay_apart(replicas(near, 1.2), near, {"open": "pass", "closed": "pass"})
check("a gap smaller than the within-state spread fails C2", not tiny["c2_gap_kept"], f"{tiny['between_over_within']:.2f}")
failed = mf.stay_apart(replicas(starts, 0.3), starts, {"open": "pass", "closed": "fail"})
check("a run whose platform verdict is fail is not used", failed["status"] == "incomplete \u2014 the platform's checks failed")
drift = replicas(starts, 0.3)
slide = {k: v.copy() for k, v in drift.items()}
for k in [k for k in slide if k[0] == "closed" and k[1] == 2]:
    for i in range(100):
        slide[k][i] = (1 - i / 99) * closed32 + (i / 99) * opened + np.random.default_rng(i).normal(0, 0.3, closed32.shape)
slid = mf.stay_apart(slide, starts, {"open": "pass", "closed": "pass"})
check("one replica that slides to the other state fails C1",
      not slid["c1_own_side"] and slid["replicas"]["closed_r2"]["closer_to_own_start"] < 0.9, str(slid["replicas"]["closed_r2"]))

# -- the analysis, held against experiment 03's own ------------------------------------------
tok = model.Tokenizer("cpu")
measurer = baselines.Measurer(tok)
prep = mf.Preparer(measurer)
r2 = np.random.default_rng(7)


def jitter(coords, sigma, n=6):
    return np.stack([coords + r2.normal(0, sigma, coords.shape) for _ in range(n)]).astype(np.float32)


trajectories = {(s, k): jitter(base if s == "open" else closed, 0.2, 12) for s in ("open", "closed") for k in (1, 2, 3)}
ensembles, state_of, items = {}, {}, {}
for (s, k), traj in trajectories.items():
    name = f"{s}_r{k}"
    ensembles[name] = prep.prepare(name, traj, [1, 5, 9])
    state_of[name] = s
    items[name] = measurer.prepare(traj[[1, 5, 9]])
mine = mf.analyse(measurer, ensembles, state_of)
theirs = baselines.analyse(measurer, items, state_of)
check("36 triples, 6 same-state pairs, 9 between-state pairs",
      len(mine.triples) == 36 and len(mine.same_pairs) == 6 and len(mine.between_pairs) == 9)
check("the triples are experiment 03's, in its order", mine.triples == theirs.triples)
for m, theirs_name in (("flip", "token"), ("latent", "latent"), ("codeword", "codeword"),
                       ("jaccard", "jaccard"), ("descriptor", "descriptor")):
    check(f"held-out {m} is baselines.analyse's {theirs_name}",
          np.array_equal(mine.closer[m], theirs.closer[theirs_name]), f"max {np.abs(mine.closer[m] - theirs.closer[theirs_name]).max()}")
    check(f"decided {m} is baselines.analyse's", np.array_equal(mine.decided[m], theirs.decided[theirs_name]))
    same_t, between_t = theirs.pair_values[m]
    check(f"pair values of {m} are baselines.analyse's",
          np.array_equal(mine.values[m][0], same_t) and np.array_equal(mine.values[m][1], between_t))
mine_floor, theirs_ratios = mf.floors(mine), theirs.ratios()
for m in baselines.MEASURES:
    check(f"same and between means of {m} are baselines.ratios'",
          abs(mine_floor[m]["same_mean"] - theirs_ratios[m]["same_mean"]) < 1e-5
          and abs(mine_floor[m]["between_mean"] - theirs_ratios[m]["between_mean"]) < 1e-5)
    check(f"residue-level AUC of {m} is baselines.ratios'",
          abs(mine_floor[m]["residue_auc"] - theirs_ratios[m]["auc_between_vs_same"]) < 1e-9)
score = theirs.score()
mine_held = mf.held_out(mine)
for m, theirs_name in (("flip", "token"), ("latent", "latent"), ("jaccard", "jaccard"), ("descriptor", "descriptor")):
    check(f"held-out score of {m}", abs(mine_held[m]["score"] - score[theirs_name]["score"]) < 1e-12)
    check(f"held-out range of {m}", abs(mine_held[m]["min"] - score[theirs_name]["range"][0]) < 1e-12
          and abs(mine_held[m]["max"] - score[theirs_name]["range"][1]) < 1e-12)
check("each measure has 36 per-triple means", all(len(mine_held[m]["per_triple"]) == 36 for m in mf.MEASURES))

# the added measures
for name, e in ensembles.items():
    traj = trajectories[(name.split("_")[0], int(name[-1]))]
    singles = np.mean([calibrate.prepare(tok, traj[i][None]).encoded.z for i in (1, 5, 9)], axis=0)
    check(f"z_pool of {name} is the mean of three single-frame latents", np.abs(e.z_pool - singles).max() < 1e-5,
          f"max {np.abs(e.z_pool - singles).max():.2e}")
    circular = mf.mean_torsions(traj[[1, 5, 9]].astype(np.float32))
    phi, psi = pairs.dihedrals(traj[[1, 5, 9]])
    manual = np.degrees(np.arctan2(np.sin(np.radians(phi)).sum(0), np.cos(np.radians(phi)).sum(0)))
    check(f"mean phi of {name} is a hand-worked circular mean", np.nanmax(np.abs(
        pairs.angle_difference(circular[0], manual))) < 1e-6)
one_a = prep.prepare("x", trajectories[("open", 1)], [4])
one_b = prep.prepare("y", trajectories[("closed", 1)], [4])
sample = mf.between(measurer, one_a, one_b)
check("at one frame z_pool is latent exactly", np.array_equal(sample["z_pool"], sample["latent"]))
check("at one frame angle is pairs.turn",
      np.nanmax(np.abs(sample["angle"] - pairs.turn(trajectories[("open", 1)][4], trajectories[("closed", 1)][4]))) < 1e-6)

# localisation and the rigid-core check, on values planted by hand
hinge_residues = np.zeros(length, bool)
hinge_residues[20:26] = True
unchanged = np.zeros(length, bool)
unchanged[:15] = True
planted = mf.Analysis(["a"], {}, [], [], {m: (np.full((6, length), 1.0), np.where(hinge_residues, 5.0, 1.0) * np.ones((9, length)))
                                          for m in mf.MEASURES}, [], {}, {})
hinge_big = np.zeros(length, bool)
hinge_big[20:32] = True
planted.values = {m: (np.full((6, length), 1.0), np.where(hinge_big, 5.0, 1.0) * np.ones((9, length))) for m in mf.MEASURES}
locs = mf.localisation(planted, hinge_big, unchanged)
check("AUC is 1 where the shift is only at the hinge", all(locs[m]["auc"] == 1.0 for m in mf.MEASURES), str(locs["latent"]))
check("the excess AUC is also 1", all(locs[m]["auc_excess"] == 1.0 for m in mf.MEASURES))
locs = mf.localisation(planted, hinge_big, np.zeros(length, bool))
check("an empty class gives no AUC, not a number", locs["latent"]["auc"] is None)
tie = mf.Analysis.__new__(mf.Analysis)                      # sixty residues; the first of the hinge ones is one ulp above the rest
cross_tie = np.full((9, 60), 2.0)
cross_tie[:, 0] = 2.0 + 4e-16
tie.values = {m: (np.full((6, 60), 1.0), cross_tie) for m in mf.MEASURES}
hinge_tie, unchanged_tie = np.zeros(60, bool), np.zeros(60, bool)
hinge_tie[:10], unchanged_tie[10:20] = True, True
check("a one-ulp difference in a shift is a tie, not a win (the independent re-derivation's 0.5289 against 0.5292)",
      mf.localisation(tie, hinge_tie, unchanged_tie)["latent"]["auc"] == 0.5
      and mf.localisation(tie, hinge_tie, unchanged_tie)["latent"]["auc_excess"] == 0.5,
      str(mf.localisation(tie, hinge_tie, unchanged_tie)["latent"]))
small = np.zeros(length, bool)
small[:9] = True
check("a class of nine residues gives no AUC", mf.localisation(planted, small, unchanged)["latent"]["auc"] is None)
rigid_mask = np.zeros(length, bool)
rigid_mask[:14] = True
leak = mf.rigid_leak(planted, rigid_mask)
check("no between-state shift at the rigid residues: AUC 0.5 and no leak",
      leak["latent"]["auc"] == 0.5 and leak["latent"]["leak"] is False, str(leak["latent"]))
planted.values = {m: (np.full((6, length), 1.0), np.full((9, length), 3.0)) for m in mf.MEASURES}
leak = mf.rigid_leak(planted, rigid_mask)
check("a shift at the rigid residues is a leak", leak["latent"]["auc"] == 1.0 and leak["latent"]["leak"] is True)
check("the rigid class needs ten residues", mf.rigid_leak(planted, small)["latent"]["leak"] is None)
pair_floor = mf.floors(planted)
check("every between-state pair above every same-state pair: pair AUC 1", pair_floor["latent"]["pair_auc"] == 1.0)
check("the pair-level margin is the lowest between-state pair mean over the highest same-state one, minus 1: 3 / 1 - 1 = 2",
      abs(pair_floor["latent"]["pair_margin"] - 2.0) < 1e-12, str(pair_floor["latent"]["pair_margin"]))
planted.values = {m: (np.concatenate([np.full((5, length), 1.0), np.full((1, length), 4.0)]),
                      np.concatenate([np.full((8, length), 5.0), np.full((1, length), 2.0)])) for m in mf.MEASURES}
check("a between-state pair under the highest same-state pair gives a negative margin and a pair AUC under 1",
      abs(mf.floors(planted)["latent"]["pair_margin"] - (2.0 / 4.0 - 1)) < 1e-12 and mf.floors(planted)["latent"]["pair_auc"] < 1.0)
planted.values = {m: (np.full((6, length), 1.0), np.full((9, length), 3.0)) for m in mf.MEASURES}
planted.values = {m: (np.full((6, length), 1.0), np.full((9, length), 1.0)) for m in mf.MEASURES}
check("identical pairs: pair AUC 0.5", mf.floors(planted)["latent"]["pair_auc"] == 0.5)

# -- the tables and verdicts built from scores ----------------------------------------------------------
NAMES = ["P1", "P5", "P10", "P10fps"] + [f"P1d{k}" for k in range(10)] + [f"R{p}s{s}" for p in (1, 5, 10) for s in range(1, 6)]


def fake_protein(status, latent_gain, seed):
    r = np.random.default_rng(seed)
    choices = {}
    for name in NAMES:
        if name.startswith("R"):
            level = {1: 0.0, 5: 0.5, 10: 1.0}[int(name[1:name.index("s")])]
        elif name.startswith("P1d"):
            level = 0.0
        else:
            level = {"P1": 0.0, "P5": 0.5, "P10": 1.0, "P10fps": 1.0}[name]
        held_ = {m: {"score": 0.6, "min": 0.5, "max": 0.7, "decided": 0.9,
                     "per_triple": [0.6 + 0.1 * level * (latent_gain if m == "latent" else 1.0) + 0.001 * r.normal() for _ in range(36)]}
                 for m in mf.MEASURES}
        choices[name] = {"floors": {m: {"same_mean": 1.0 - 0.1 * level, "between_mean": 1.5, "ratio": 1.5, "pair_auc": 1.0,
                                        "pair_margin": 0.1, "residue_auc": 0.6} for m in mf.MEASURES},
                         "held_out": held_,
                         "localisation": {m: {"auc": 0.7, "auc_excess": 0.6, "hinge": 20, "unchanged": 40} for m in mf.MEASURES},
                         "localisation_untrimmed": {m: {"auc": 0.7, "auc_excess": 0.6, "hinge": 22, "unchanged": 44} for m in mf.MEASURES},
                         "rigid": {m: {"auc": 0.5, "ratio": 1.0, "leak": False, "rigid": 30} for m in mf.MEASURES}}
    sizes = {"hinge": 22, "unchanged": 44, "rigid": 30, "nn_changed": 50, "moving": 51}
    return {"status": status, "residues": 100, "classes": sizes, "classes_trimmed": {**sizes, "hinge": 20, "unchanged": 40},
            "ca_rmsd_between_starts_A": 4.0, "choices": choices}


fake = {"proteins": {"a": fake_protein("stayed apart", 3.0, 1), "b": fake_protein("stayed apart", 3.0, 2),
                     "c": fake_protein("incomplete \u2014 did not stay apart", -3.0, 3)}}
rows = sweep.verdict_rows(fake)
check("verdict rows exist for every protein, including one that did not stay apart", {r["protein"] for r in rows} == {"a", "b", "c"})
macros = sweep.macro_rows(rows)
check("macro rows count only the proteins that stayed apart", all(m["proteins"] == 2 for m in macros), str({m["proteins"] for m in macros}))
gain = next(m for m in macros if (m["scope"], m["lead"], m["test"], m["comparator"], m["basis"]) == ("all", "latent", "delta", "jaccard", "even"))
check("a latent that gains 0.3 more than jaccard in both proteins adds as a macro, and the third protein is not counted",
      gain["verdict"] == "adds" and gain["proteins"] == 2, str(gain))
unpooled = next(r for r in rows if (r["protein"], r["lead"], r["test"], r["comparator"], r["basis"]) == ("c", "latent", "delta", "jaccard", "even"))
check("the protein that did not stay apart still has its own verdict, and it is a loss", unpooled["verdict"] == "loses", str(unpooled["verdict"]))
check("the pre-registered flag is on V1, V2 and V3 and not on the codeword",
      next(r for r in rows if r["comparator"] == "flip" and r["at"] == "P10" and r["basis"] == "even")["preregistered"]
      and next(r for r in rows if r["comparator"] == "z_pool" and r["at"] == "P5" and r["basis"] == "even")["preregistered"]
      and not next(r for r in rows if r["comparator"] == "codeword" and r["at"] == "P10" and r["basis"] == "even")["preregistered"])
check("a V1 at P=1 for z_pool is not pre-registered (it is latent at one frame)",
      not next(r for r in rows if r["comparator"] == "z_pool" and r["at"] == "P1" and r["basis"] == "even")["preregistered"])
check("the sweep has a row per protein, frame choice and measure", len(sweep.sweep_rows(fake)) == 3 * 4 * 7)
check("the sweep carries the gain from P=1 and its normalised form", all("heldout_delta_from_P1" in r and "heldout_gain_normalised" in r for r in sweep.sweep_rows(fake)))
check("the macro summary is over two proteins, in both scopes it has", all(r["proteins"] == 2 for r in sweep.macro_summary(fake)))
check("rescue labels use the pair-level AUC", all(r["label"] == "already above at P=1" for r in sweep.rescue_rows(fake)))
ceiling = fake_protein("stayed apart", 1.0, 4)
for name in ("P1",) + tuple(f"P1d{k}" for k in range(10)):
    ceiling["choices"][name]["held_out"]["jaccard"]["score"] = 0.97
flagged = next(r for r in sweep.verdict_rows({"proteins": {"a": ceiling}})
               if (r["lead"], r["test"], r["comparator"], r["basis"]) == ("latent", "delta", "jaccard", "even"))
check("a comparator that scores 0.97 at one frame is marked ceiling", flagged["ceiling"] is True)
capped_lead = fake_protein("stayed apart", 1.0, 5)
for name in ("P1",):
    capped_lead["choices"][name]["held_out"]["latent"]["score"] = 0.96
check("the lead measure at ceiling is marked too, not only the comparator",
      next(r for r in sweep.verdict_rows({"proteins": {"a": capped_lead}})
           if (r["lead"], r["test"], r["comparator"], r["basis"]) == ("latent", "delta", "flip", "even"))["ceiling"] is True)

# -- the label that survives a change of frames, the blind macro, the margin ---------------------------
check("robust label: adds stands when fps, the ten draws and 4 of 5 random sets agree",
      sweep.robust_label({"even": "adds", "fps": "adds", sweep.AVG: "adds", "R1": "adds", "R2": "adds", "R3": "adds", "R4": "adds", "R5": "reflects"}) == ("adds", False))
check("robust label: adds falls to reflects when only 3 of 5 random sets agree",
      sweep.robust_label({"even": "adds", "R1": "adds", "R2": "adds", "R3": "adds", "R4": "reflects", "R5": "reflects"}) == ("reflects", True))
check("robust label: adds falls to reflects when the ten-draw P=1 disagrees (the middle-frame trap)",
      sweep.robust_label({"even": "adds", sweep.AVG: "reflects", "R1": "adds", "R2": "adds", "R3": "adds", "R4": "adds", "R5": "adds"}) == ("reflects", True))
check("robust label: a primary reflects stays reflects, and loses needs the same agreement",
      sweep.robust_label({"even": "reflects", "R1": "adds"})[0] == "reflects"
      and sweep.robust_label({"even": "loses", "fps": "adds", "R1": "loses", "R2": "loses", "R3": "loses", "R4": "loses", "R5": "loses"})[0] == "reflects")
robust = sweep.robust_rows(rows)
mine = next(r for r in robust if (r["protein"], r["lead"], r["test"], r["comparator"]) == ("a", "latent", "delta", "jaccard"))
check("a latent that gains more than jaccard on every basis is robustly adds", mine["verdict"] == "adds" and not mine["downgraded"], str(mine["other_bases"]))
check("V2b rows exist: the flip against jaccard and descriptor, pre-registered, and the codeword",
      all(any(r["lead"] == lead and r["comparator"] == c and r["test"] == "delta" and r["preregistered"] for r in rows)
          for lead in ("flip", "codeword") for c in ("jaccard", "descriptor")))
check("V2b has no level rows (only the gain was asked for)", not any(r["lead"] != "latent" and r["test"] == "level" for r in rows))
with_adk = {"proteins": {"adk": fake_protein("stayed apart", 3.0, 8), "a": fake_protein("stayed apart", 3.0, 1), "b": fake_protein("stayed apart", 3.0, 2)}}
adk_rows = sweep.macro_rows(sweep.verdict_rows(with_adk))
blind = next(m for m in adk_rows if (m["scope"], m["lead"], m["test"], m["comparator"], m["basis"]) == ("blind", "latent", "delta", "jaccard", "robust"))
everyone = next(m for m in adk_rows if (m["scope"], m["lead"], m["test"], m["comparator"], m["basis"]) == ("all", "latent", "delta", "jaccard", "robust"))
check("the blind macro leaves AdK out and the other counts it", blind["proteins"] == 2 and everyone["proteins"] == 3, f"{blind['proteins']} {everyone['proteins']}")
check("a macro robust row carries the labels of the other bases", "fps" in blind["other_bases"] and "R5" in blind["other_bases"])
margin = next(r for r in sweep.rescue_rows(fake) if r["protein"] == "a" and r["measure"] == "latent")
check("the rescue rows carry the pair-level margin and say whether fps and the random sets agree", margin["pair_margin_P10"] == 0.1 and margin["consistent"] is True)

# -- run.py's class trimming and the report tables, end to end on made-up scores ----------------------
import importlib.util
spec = importlib.util.spec_from_file_location("run05", PROJECT / "experiments" / "05-multiframe-hinge-benchmark" / "run.py")
run05 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(run05)
cls = {k: np.ones(50, bool) for k in ("hinge", "unchanged", "rigid", "nn_changed")}
kept = run05.trimmed(cls, "mbp") if len(cls["hinge"]) > 314 else run05.trimmed(cls, "lao")
check("trimming leaves out the first and last five residues", not kept["hinge"][:5].any() and not kept["hinge"][-5:].any() and kept["hinge"][5:-5].all())
big = {k: np.ones(370, bool) for k in ("hinge", "unchanged", "rigid", "nn_changed")}
kept = run05.trimmed(big, "mbp")
check("... and for MBP residues 311-314 (1ANF's distorted peptide), 1-based", not kept["hinge"][310:314].any() and kept["hinge"][309] and kept["hinge"][314]
      and kept["left_out"] == 10 + 4)
check("... and for another protein 311-314 stay", run05.trimmed(big, "lao")["left_out"] == 10)
scores_tables = {"proteins": {k: fake_protein("stayed apart" if k != "arf6" else "incomplete — did not stay apart", 2.0, i)
                              for i, k in enumerate(run05.PROTEINS)}}
sep = {k: {"status": scores_tables["proteins"][k]["status"], "between_median_A": 8.0, "within_median_A": 2.0, "between_over_within": 4.0,
           "start_rmsd_A": 4.0, "between_over_start": 2.0, "c1_own_side": True, "c2_gap_kept": True, "c3_platform_pass": True,
           "replicas": {"open_r1": {"closer_to_own_start": 1.0}, "closed_r1": {"closer_to_own_start": 1.0}}} for k in run05.PROTEINS}
runs_ = {k: {s: {"entry": "X", "chain": "A", "residues": 10, "atoms": 100, "run": "run_x", "verdict": "pass", "wall_seconds": 60,
                 "spec_hash": "a", "code_rev": "b", "replicas": 3, "start_file": "f", "metrics": {}} for s in ("open", "closed")}
         for k in run05.PROTEINS}
structs = {k: {"protein": "p", "states": {"open": {}, "closed": {}}} for k in run05.PROTEINS}
tables_ = run05.tables(scores_tables, sep, runs_, structs)[0]
check("every table the report text may use is built", {"manifest", "stay", "v1", "v2", "v2b", "macro_blind", "macro_all", "rescue", "loc",
                                                       "loc_untrimmed", "pair_margin", "macro_heldout_blind", "macro_floor_all", "classes"} <= set(tables_),
      str(sorted(tables_)))
check("a protein that did not stay apart is marked (not pooled) in the tables", "ARF6 (not pooled)" in tables_["v1"] and "(not pooled)" not in tables_["macro_blind"])
manifest = run05.manifest_rows({**runs_, "mbp": {"problem": "no sealed ensemble"}}, {**sep, "mbp": {"status": "incomplete — frames missing"}}, structs)
check("a protein with no frames is a manifest row with its problem, and the others go on", any(r.get("problem") == "no sealed ensemble" for r in manifest) and len(manifest) == 3 * 2 + 1)

if failures:
    print(f"\n{len(failures)} failed")
    sys.exit(1)
print("pass: multi-frame measures, frame choices, decision rules, stay-apart and the analysis agree "
      "with experiment 03's and with hand-worked answers")
