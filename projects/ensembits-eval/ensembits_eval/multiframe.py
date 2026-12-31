"""Two states of one protein as MD ensembles of P frames: floors, held-out triples, localisation, verdicts.

The definitions are the README of `experiments/05-multiframe-hinge-benchmark`,
written before any new frame was scored. This module holds the arithmetic and
nothing about which proteins or runs: the experiment's `run.py` supplies those.

* **Seven measures** between two ensembles, per residue: the five of
  `baselines.Measurer.between` (flip, latent, codeword, jaccard, descriptor),
  and two added here: `angle`, `max(|dphi|, |dpsi|)` between the ensembles'
  circular-mean torsions, and `z_pool`, the mean of Ensembits' own *single-frame*
  latents, so that `latent` (the set encoder) can be set against Ensembits
  averaging its own one-frame outputs. At one frame `z_pool` equals `latent` and
  `angle` equals `pairs.turn`.
* **Six ensembles** per protein (three replicas of each of two states) give nine
  between-state pairs, six same-state pairs and 36 held-out triples.
* **The decision rule** is experiment 03's, per protein on the 36 per-triple
  paired differences, and a macro rule over proteins, one vote each.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

import numpy as np

from . import backbone, baselines, calibrate, pairs

MEASURES = ("flip", "latent", "codeword", "jaccard", "descriptor", "angle", "z_pool")
CORE = baselines.MEASURES                      # the five that experiments 03 and 04 used
MARGIN = 0.05              # the size of a difference between two held-out scores that is called one
CEILING = 0.95             # a comparator already this high at P = 1 cannot show a gain
LEAK_AUC = 0.65            # rigid-core AUC at or above this is a "leak" (a convention, not calibrated)
HINGE_DEG = 30.0           # a residue is hinge at or above this turn
UNCHANGED_DEG = 10.0       # and backbone-unchanged below this one
MIN_CLASS = 10             # residues a class needs before an AUC against it is reported
STAY_OWN = 0.90            # C1: share of every replica's frames closer to its own start
STAY_GAP = 1.25            # C2: between-state RMSD at least this times the within-state one ... (1.5 until the review, see the README)
STAY_START = 0.5           # ... and at least this share of the RMSD between the two starts
TIE_DECIMALS = 10          # per-residue shifts and pair means are rounded to this before an AUC ranks them (below)
STAY_TRIM = 5              # residues left out at each end of the chain when the RMSDs of C1 and C2 are taken


class MultiframeError(Exception):
    """A multi-frame comparison cannot be made as asked, and why."""


# -- which frames -------------------------------------------------------------

def frame_choices(trajectory: np.ndarray) -> dict:
    """The README's frame sets for one replica: name -> frame indices.

    P1, P5, P10   evenly spaced (`backbone.choose_frames`); P1 is the middle frame
    P10fps        farthest-point sampling on this replica's own frames
    P1d0..P1d9    each of the ten P10 frames on its own
    R<P>s<seed>   a seeded random subset, seeds 1 to 5, for P = 1, 5 and 10
    """
    n = len(trajectory)
    out = {"P1": backbone.choose_frames(n, 1, "even"),
           "P5": backbone.choose_frames(n, 5, "even"),
           "P10": backbone.choose_frames(n, 10, "even"),
           "P10fps": backbone.fps_frames(trajectory, 10)}
    for k, index in enumerate(out["P10"]):
        out[f"P1d{k}"] = [index]
    for p in (1, 5, 10):
        for seed in range(1, 6):
            out[f"R{p}s{seed}"] = backbone.choose_frames(n, p, "random", seed)
    return out


# -- torsions, pooled -----------------------------------------------------------

def circular_mean(angles: np.ndarray) -> np.ndarray:
    """(L,) the mean direction in degrees of (P, L) angles, NaN where none is defined."""
    radians = np.radians(np.asarray(angles, float))
    with np.errstate(all="ignore"):
        defined = (~np.isnan(radians)).sum(0)
        out = np.degrees(np.arctan2(np.nansum(np.sin(radians), 0), np.nansum(np.cos(radians), 0)))
    out[defined == 0] = np.nan
    return out


def mean_torsions(coords: np.ndarray) -> np.ndarray:
    """(2, L) circular-mean phi and psi of (P, L, 3, 3) frames."""
    phi, psi = pairs.dihedrals(coords)
    return np.stack([circular_mean(phi), circular_mean(psi)])


def angle_distance(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    """(L,) max(|dphi|, |dpsi|) in degrees between two (2, L) mean torsions; NaN where neither is defined."""
    both = np.stack([pairs.angle_difference(first[0], second[0]),
                     pairs.angle_difference(first[1], second[1])])
    with np.errstate(all="ignore"):
        return np.nanmax(both, axis=0)


# -- an ensemble, prepared -------------------------------------------------------

@dataclass(frozen=True)
class Ensemble:
    """What the seven measures need of one ensemble: the baselines' `Item`, the mean
    torsions, and the mean of the single-frame latents."""
    item: baselines.Item
    torsions: np.ndarray
    z_pool: np.ndarray
    frames: tuple


class Preparer:
    """Encodes ensembles, and each frame alone once, for the `z_pool` measure."""

    def __init__(self, measurer: baselines.Measurer):
        self.measurer = measurer
        self._single = {}

    def single(self, key, index: int, coords: np.ndarray) -> calibrate.Prepared:
        """One frame encoded alone. `key` names the replica the frame is from."""
        if (key, index) not in self._single:
            self._single[(key, index)] = calibrate.prepare(self.measurer.tok, coords[None])
        return self._single[(key, index)]

    def prepare(self, key, trajectory: np.ndarray, indices) -> Ensemble:
        indices = [int(i) for i in indices]
        coords = np.ascontiguousarray(trajectory[indices], dtype=np.float32)
        item = self.measurer.prepare(coords)
        if len(indices) == 1:
            self._single.setdefault((key, indices[0]), item.prepared)
            z = item.prepared.encoded.z
        else:
            z = np.mean([self.single(key, i, coords[j]).encoded.z for j, i in enumerate(indices)],
                        axis=0, dtype=np.float64)
        # float32, as the encoder's own latent is, so that at one frame the distance below is
        # the same arithmetic as `calibrate.latent_distance` and the two are equal to the bit
        return Ensemble(item, mean_torsions(coords), np.asarray(z, dtype=np.float32), tuple(indices))


def between(measurer: baselines.Measurer, a: Ensemble, b: Ensemble) -> dict:
    """The seven measures between two ensembles, each (L,) float."""
    out = dict(measurer.between(a.item, b.item))
    out["angle"] = angle_distance(a.torsions, b.torsions)
    out["z_pool"] = np.linalg.norm(a.z_pool - b.z_pool, axis=1)
    return {m: np.asarray(out[m], float) for m in MEASURES}


# -- a whole protein at one frame choice -------------------------------------------

@dataclass
class Analysis:
    """Everything measured between six ensembles of two states, kept per pair, triple and residue.

    values   measure -> (same-state (6, L), between-state (9, L))
    closer   measure -> (36, L): 1 / 0.5 / 0 where the reference is closer to its own state's
             held-out replica / tied / closer to the other state's; NaN where undefined
    """
    names: list
    state_of: dict
    same_pairs: list
    between_pairs: list
    values: dict
    triples: list
    closer: dict
    decided: dict


def _closer(same: np.ndarray, other: np.ndarray) -> np.ndarray:
    out = calibrate.own_closer(same, other)
    return np.where(np.isnan(same) | np.isnan(other), np.nan, out)


def analyse(measurer: baselines.Measurer, ensembles: dict, state_of: dict, between_fn=None, measures=MEASURES) -> Analysis:
    """The pairs, the 36 triples and every measure, per residue. `between_fn(measurer, a, b)` (default `between`) and
    `measures` (default the seven) let experiment 09 add measures; with the defaults nothing changes."""
    between_fn = between_fn or between
    names = list(ensembles)
    states = sorted(set(state_of[n] for n in names))
    if len(states) != 2:
        raise MultiframeError("this compares exactly two states")
    same = [(a, b) for a, b in combinations(names, 2) if state_of[a] == state_of[b]]
    cross = [(a, b) for a, b in combinations(names, 2) if state_of[a] != state_of[b]]
    if not cross:
        raise MultiframeError("no pair of ensembles from different states")
    length = len(next(iter(ensembles.values())).z_pool)

    memo = {}

    def pair(a, b):
        if (a, b) not in memo:
            memo[(a, b)] = between_fn(measurer, ensembles[a], ensembles[b])
        return memo[(a, b)]

    values = {m: (np.array([pair(a, b)[m] for a, b in same]).reshape(len(same), length),
                  np.array([pair(a, b)[m] for a, b in cross]).reshape(len(cross), length))
              for m in measures}
    triples, closer, decided = [], {m: [] for m in measures}, {m: [] for m in measures}
    for ref in names:
        for held in names:
            if held == ref or state_of[held] != state_of[ref]:
                continue
            for other in names:
                if state_of[other] == state_of[ref]:
                    continue
                to_same, to_other = pair(ref, held), pair(ref, other)
                triples.append((ref, held, other))
                for m in measures:
                    closer[m].append(_closer(to_same[m], to_other[m]))
                    decided[m].append(np.where(np.isnan(to_same[m]) | np.isnan(to_other[m]), np.nan,
                                               (to_same[m] != to_other[m]).astype(float)))
    return Analysis(names, dict(state_of), same, cross, values, triples,
                    {m: np.array(v).reshape(len(triples), length) for m, v in closer.items()},
                    {m: np.array(v).reshape(len(triples), length) for m, v in decided.items()})


# -- what is read off an analysis ----------------------------------------------------

def floors(analysis: Analysis, measures=MEASURES) -> dict:
    """Per measure: the mean over same-state pairs and residues, the same for
    between-state pairs, their ratio, the pair-level AUC (whole-protein mean of each
    pair; 9 x 6 comparisons), the pair-level margin (the lowest between-state pair mean over the highest
    same-state pair mean, minus 1: what an AUC of 1.0 does not say about how far apart the groups are)
    and the residue-level AUC (pooled residues)."""
    out = {}
    for m in measures:
        same, cross = analysis.values[m]
        same_pairs, cross_pairs = np.nanmean(same, axis=1), np.nanmean(cross, axis=1)
        same_mean, cross_mean = float(np.nanmean(same)), float(np.nanmean(cross))
        lowest_between, highest_same = float(np.nanmin(cross_pairs)), float(np.nanmax(same_pairs))
        out[m] = {"same_mean": same_mean, "between_mean": cross_mean,
                  "ratio": cross_mean / same_mean if same_mean > 0 else None,
                  "pair_auc": baselines.auc(np.round(cross_pairs, TIE_DECIMALS), np.round(same_pairs, TIE_DECIMALS)),
                  "pair_margin": lowest_between / highest_same - 1 if highest_same > 0 else None,
                  "residue_auc": baselines.auc(cross[np.isfinite(cross)], same[np.isfinite(same)]),
                  "same_pair_means": [float(v) for v in same_pairs],
                  "between_pair_means": [float(v) for v in cross_pairs]}
    return out


def held_out(analysis: Analysis, measures=MEASURES) -> dict:
    """Per measure: the held-out score (mean over the 36 triples and residues), the
    range of the per-triple means, the share of residue-decisions that were not ties,
    and the per-triple means themselves."""
    out = {}
    for m in measures:
        per_triple = np.nanmean(analysis.closer[m], axis=1)
        out[m] = {"score": float(per_triple.mean()), "min": float(per_triple.min()),
                  "max": float(per_triple.max()),
                  "decided": float(np.nanmean(analysis.decided[m])),
                  "per_triple": [float(v) for v in per_triple]}
    return out


def localisation(analysis: Analysis, hinge: np.ndarray, unchanged: np.ndarray, measures=MEASURES) -> dict:
    """Per measure: the AUC that a hinge residue's between-state shift (mean over the nine
    pairs) exceeds a backbone-unchanged residue's, and the same on the shift minus the
    same-state shift. None where either class has fewer than `MIN_CLASS` residues."""
    out = {}
    for m in measures:
        same, cross = analysis.values[m]
        # Two residues can have the same shift mathematically (integer counts over the same totals) and differ by one
        # ulp in float64 because the pairs were summed in another order; rounding before the ranking keeps that a tie.
        shift = np.round(np.nanmean(cross, axis=0), TIE_DECIMALS)
        excess = np.round(np.nanmean(cross, axis=0) - np.nanmean(same, axis=0), TIE_DECIMALS)
        positive, negative = np.asarray(hinge, bool) & np.isfinite(shift), np.asarray(unchanged, bool) & np.isfinite(shift)
        if positive.sum() < MIN_CLASS or negative.sum() < MIN_CLASS:
            out[m] = {"hinge": int(positive.sum()), "unchanged": int(negative.sum()), "auc": None, "auc_excess": None}
            continue
        out[m] = {"hinge": int(positive.sum()), "unchanged": int(negative.sum()),
                  "auc": baselines.auc(shift[positive], shift[negative]),
                  "auc_excess": baselines.auc(excess[positive], excess[negative])}
    return out


def rigid_leak(analysis: Analysis, rigid: np.ndarray, measures=MEASURES) -> dict:
    """Per measure, at the strictly rigid residues only: the residue-level AUC of the
    between-state values against the same-state ones, their ratio of means, and whether
    the AUC is at least `LEAK_AUC`. None where fewer than `MIN_CLASS` residues."""
    rigid = np.asarray(rigid, bool)
    out = {}
    for m in measures:
        same, cross = analysis.values[m]
        if rigid.sum() < MIN_CLASS:
            out[m] = {"rigid": int(rigid.sum()), "auc": None, "ratio": None, "leak": None}
            continue
        s, c = same[:, rigid], cross[:, rigid]
        auc = baselines.auc(c[np.isfinite(c)], s[np.isfinite(s)])
        out[m] = {"rigid": int(rigid.sum()), "auc": auc,
                  "ratio": float(np.nanmean(c) / np.nanmean(s)) if np.nanmean(s) > 0 else None,
                  "leak": bool(auc >= LEAK_AUC)}
    return out


# -- the decision rule ---------------------------------------------------------------

def verdict(gap) -> dict:
    """Experiment 03's rule on a per-triple paired difference: `adds` if every one is above
    0 and their mean at least +0.05, `loses` if every one is below 0 and their mean at
    most -0.05, otherwise `reflects`. None gives None."""
    if gap is None:
        return None
    gap = np.asarray(gap, float)
    mean = float(np.mean(gap))
    if gap.min() > 0 and mean >= MARGIN:
        label = "adds"
    elif gap.max() < 0 and mean <= -MARGIN:
        label = "loses"
    else:
        label = "reflects"
    return {"verdict": label, "mean": mean, "min": float(gap.min()), "max": float(gap.max()),
            "triples": int(gap.size)}


def gap(per_triple_a, per_triple_b) -> np.ndarray:
    return np.asarray(per_triple_a, float) - np.asarray(per_triple_b, float)


def delta_gap(high: dict, low: dict, a: str, b: str) -> np.ndarray:
    """Per triple, (the gain of `a` from the low frame count to the high one) minus (the gain of `b`):
    the quantity of V2 and V3. `high` and `low` are `held_out` results over the same triples."""
    ha, hb = np.asarray(high[a]["per_triple"]), np.asarray(high[b]["per_triple"])
    la, lb = np.asarray(low[a]["per_triple"]), np.asarray(low[b]["per_triple"])
    if not (ha.shape == hb.shape == la.shape == lb.shape):
        raise MultiframeError("the two frame counts were scored on different triples")
    return (ha - la) - (hb - lb)


def macro_verdict(per_protein: dict) -> dict:
    """One vote per protein: `per_protein` maps protein -> a `verdict` dict. The macro gap is
    the mean of the per-protein mean gaps; `adds` if it is at least +0.05 and every protein's
    mean gap is above 0, `loses` if it is at most -0.05 and every one is below 0, `reflects`
    otherwise. The counts of per-protein verdicts are returned beside it."""
    votes = {k: v for k, v in per_protein.items() if v is not None}
    if not votes:
        return None
    means = np.array([v["mean"] for v in votes.values()])
    macro = float(means.mean())
    if macro >= MARGIN and (means > 0).all():
        label = "adds"
    elif macro <= -MARGIN and (means < 0).all():
        label = "loses"
    else:
        label = "reflects"
    counts = {k: sum(1 for v in votes.values() if v["verdict"] == k) for k in ("adds", "reflects", "loses")}
    return {"verdict": label, "macro_gap": macro, "proteins": len(votes), "counts": counts,
            "per_protein_mean": {k: float(v["mean"]) for k, v in votes.items()}}


def pair_level_rescue(auc_one, auc_ten) -> str:
    """README (b), as amended before scoring: `already above at P=1` if the pair-level AUC is 1.0 at both
    one and ten frames (nothing to rescue), `rescued` if it is 1.0 at ten and was not at one, `partly
    rescued` if it is at least 0.9 at ten and larger than at one, `not` otherwise."""
    if auc_ten is None or auc_one is None:
        return "not tested"
    one_above, ten_above = auc_one >= 1.0 - 1e-12, auc_ten >= 1.0 - 1e-12
    if one_above and ten_above:
        return "already above at P=1"
    if ten_above:
        return "rescued"
    if auc_ten >= 0.9 - 1e-12 and auc_ten > auc_one:
        return "partly rescued"
    return "not"


# -- did the states stay two states? ---------------------------------------------------

def _rmsd(first: np.ndarray, second: np.ndarray) -> float:
    return pairs.ca_rmsd(first, second)


def stay_apart(trajectories: dict, starts: dict, verdicts: dict, frames_between: int = 10) -> dict:
    """The README's C1, C2 and C3 for one protein.

    trajectories  (state, replica) -> (N, L, 3, 3), every saved frame of that replica
    starts        state -> (L, 3, 3), the structure that state was simulated from
    verdicts      state -> the platform's verdict for that run
    C1  in every replica, at least `STAY_OWN` of the frames are closer (Ca RMSD, one fit
        over all residues but the first and last `STAY_TRIM`) to their own start than to the other state's
    C2  the median RMSD between the two states' ensembles (every open replica with every
        closed one, `frames_between` evenly spaced frames from each) is at least `STAY_GAP`
        times the median between replicas of one state, and at least `STAY_START` of the
        RMSD between the starts
    C3  both runs' platform verdicts are `pass`
    """
    states = sorted(starts)
    if len(states) != 2:
        raise MultiframeError("two starting structures are needed")
    if STAY_TRIM:                                   # the ends of a chain wander in implicit solvent and say nothing about the states
        trajectories = {k: t[:, STAY_TRIM:-STAY_TRIM] for k, t in trajectories.items()}
        starts = {k: v[STAY_TRIM:-STAY_TRIM] for k, v in starts.items()}
    other = {states[0]: states[1], states[1]: states[0]}
    own = {}
    for (state, replica), trajectory in trajectories.items():
        d_own = np.array([_rmsd(f, starts[state]) for f in trajectory])
        d_other = np.array([_rmsd(f, starts[other[state]]) for f in trajectory])
        own[f"{state}_r{replica}"] = {
            "closer_to_own_start": float((d_own < d_other).mean()),
            "median_from_own_start_A": float(np.median(d_own)),
            "median_from_other_start_A": float(np.median(d_other)),
            "first_frame_from_own_A": float(d_own[0]), "last_frame_from_own_A": float(d_own[-1])}
    pick = {key: np.asarray(backbone.choose_frames(len(t), frames_between, "even"))
            for key, t in trajectories.items()}

    def spread(keys):
        return [_rmsd(trajectories[a][i], trajectories[b][j])
                for a, b in keys for i in pick[a] for j in pick[b]]

    keys = list(trajectories)
    cross = [(a, b) for a in keys for b in keys if a[0] == states[0] and b[0] == states[1]]
    within = [(a, b) for a, b in combinations(keys, 2) if a[0] == b[0]]
    between_median = float(np.median(spread(cross)))
    within_median = float(np.median(spread(within)))
    start_rmsd = _rmsd(starts[states[0]], starts[states[1]])
    c1 = all(v["closer_to_own_start"] >= STAY_OWN for v in own.values())
    c2 = between_median >= STAY_GAP * within_median and between_median >= STAY_START * start_rmsd
    c3 = all(v == "pass" for v in verdicts.values())
    status = ("stayed apart" if c1 and c2 and c3 else
              "incomplete \u2014 the platform's checks failed" if not c3 else
              "incomplete \u2014 did not stay apart")
    return {"status": status, "c1_own_side": c1, "c2_gap_kept": c2, "c3_platform_pass": c3,
            "between_median_A": between_median, "within_median_A": within_median,
            "between_over_within": between_median / within_median if within_median > 0 else None,
            "start_rmsd_A": float(start_rmsd), "between_over_start": between_median / start_rmsd,
            "replicas": own, "verdicts": dict(verdicts),
            "thresholds": {"own": STAY_OWN, "gap": STAY_GAP, "start": STAY_START, "trim_residues_each_end": STAY_TRIM}}
