"""What the same test gives without the network, beside what it gives with it.

`calibrate.py` holds the measurements of experiment 02: token flips, latent
distance, the paper's loss, and the held-out own-state test. This module runs
the same test with two measures that use no neural network, so that a number
from Ensembits can be read against what the geometry alone would say:

* **jaccard**: how different a residue's 16 nearest-neighbour set is. The sets
  are the ones the descriptor is built from, taken from the authors' own
  `knn_edges`, one list per frame. For P frames each residue has a neighbour
  *count* vector (in how many frames each residue is among its 16), and the
  distance is 1 - sum(min)/sum(max) of two of them (Ruzicka), which is the
  ordinary Jaccard distance when P = 1. The residue itself is one of the 16.
  Counts are integers so that ties between distances are exact.
* **descriptor**: the paper's reconstruction loss between the *real*
  descriptors of two ensembles. It needs no encoder and no decoder.

and adds the one measure of the network that experiment 02 did not use:

* **codeword**: the distance between the two level-0 codebook vectors, where
  `flip` only says whether they are the same vector.

Nothing here is about one protein, and nothing here changes the tokenizer.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

import numpy as np

from . import calibrate

MEASURES = ("flip", "latent", "codeword", "jaccard", "descriptor")
HELD_OUT = ("token", "latent", "codeword", "decoder", "jaccard", "descriptor")
NEIGHBOURS = 16


class BaselineError(Exception):
    """A measurement cannot be made as asked, and why."""


# -- the neighbour sets ------------------------------------------------------

def neighbour_sets(coords: np.ndarray, include_self: bool = True, neighbours: int = NEIGHBOURS) -> np.ndarray:
    """(P, L, 16) the residues each descriptor is built from, per frame, closest
    first; slot 0 is the residue itself. The authors' `knn_edges` over every
    frame of `coords` (P, L, 3, 3), so what is counted is what the model was given.

    `include_self=False` returns (P, L, 15): the residue itself taken out of its
    own set wherever it is (always slot 0 unless the residue has no valid frame,
    where the farthest is taken out instead), the way the paper's text describes
    the 16 nearest neighbours. `neighbours=17` with `include_self=False` is the other
    reading of that sentence, 16 others (one more than the model's descriptor sees). Everything before experiment 06 used `True`, which is
    what the model's descriptor is built from; `False` exists to measure how much
    that choice moves the Jaccard measure and the rigid-core class.
    """
    import torch
    from . import vendor
    vendor.on_path()
    from ensembits import geometry as G                       # noqa: E402
    coords = np.asarray(coords, dtype=np.float32)
    if coords.ndim != 4 or coords.shape[2:] != (3, 3):
        raise BaselineError(f"expected (P, L, 3, 3) coordinates, got {coords.shape}")
    frames = torch.from_numpy(coords)
    _, _, mask = G.backbone_frames(frames)
    sets = G.knn_edges(frames, mask, int(neighbours)).numpy()
    if include_self:
        return sets
    own = np.arange(sets.shape[1])[None, :, None]
    keep = sets != own                                  # (P, L, 16): everything but the residue itself
    keep[keep.all(-1), -1] = False                      # a row without the residue loses its farthest instead
    if not (keep.sum(-1) == sets.shape[-1] - 1).all():
        raise BaselineError("the residue appears more than once in its own neighbour set")
    return sets[keep].reshape(sets.shape[0], sets.shape[1], sets.shape[-1] - 1)


def counts(sets: np.ndarray) -> np.ndarray:
    """(L, L) int32: entry [i, j] is in how many frames residue j is one of
    residue i's nearest. Rows sum to 16 x the number of frames. Integers on
    purpose: two Jaccard distances are tied exactly when their integer sums are
    equal, and float32 shares would call some of those ties by rounding."""
    sets = np.asarray(sets)
    if sets.ndim != 3:
        raise BaselineError(f"expected (P, L, K) neighbour sets, got {sets.shape}")
    frames, length, k = sets.shape
    out = np.zeros((length, length), dtype=np.int32)
    rows = np.repeat(np.arange(length), k)
    for frame in sets:
        np.add.at(out, (rows, frame.reshape(-1)), 1)
    return out


def frequency(sets: np.ndarray) -> np.ndarray:
    """(L, L) float32: `counts` divided by the number of frames, so rows sum to
    16. For reading; the distances are made from `counts`."""
    return counts(sets) / np.float32(np.asarray(sets).shape[0])


def jaccard_distance(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    """(L,) 1 - sum(min)/sum(max) per residue of two (L, L) neighbour-count (or
    frequency) matrices from the same number of frames. 0 where the
    neighbourhoods are the same, 1 where they share nothing. With integer counts
    the sums are exact, and equal sums give bit-identical distances."""
    first, second = np.asarray(first), np.asarray(second)
    if first.shape != second.shape:
        raise BaselineError(f"neighbour matrices of {first.shape} and {second.shape}")
    kind = np.int64 if first.dtype.kind in "iu" and second.dtype.kind in "iu" else np.float64
    low = np.minimum(first, second).sum(1, dtype=kind)
    high = np.maximum(first, second).sum(1, dtype=kind)
    return 1.0 - low / high


# -- the measures, between two encoded ensembles -----------------------------

@dataclass(frozen=True)
class Item:
    """An ensemble, encoded once, and the neighbour counts of its frames."""
    prepared: calibrate.Prepared
    counts: np.ndarray

    @property
    def frames(self) -> int:
        return self.prepared.frames

    @property
    def tokens0(self) -> np.ndarray:
        return self.prepared.encoded.tokens[:, 0]


class Measurer:
    """The measures of one tokenizer, with what they re-use kept."""

    def __init__(self, tokenizer, include_self: bool = True, neighbours: int = NEIGHBOURS):
        self.tok = tokenizer
        self.include_self = include_self                  # False: the others only (experiment 06's sensitivity)
        self.neighbours = neighbours                      # 16 (the model's), or 17 with include_self False for 16 others
        self.book0 = tokenizer.codebooks[0]               # (2048, 128): level-0 codes
        self._decoded = {}
        self._between = {}
        self._losses = {}

    def prepare(self, coords: np.ndarray) -> Item:
        coords = np.asarray(coords, dtype=np.float32)
        return Item(calibrate.prepare(self.tok, coords), counts(neighbour_sets(coords, self.include_self, self.neighbours)))

    def between(self, a: Item, b: Item) -> dict:
        """The five measures, each (L,), between two ensembles. `descriptor` is the
        loss of `a`'s descriptors taken as the prediction against `b`'s as the
        target. It is symmetric in practice (measured: no difference at P=1, at most
        2e-6 at P=10 on noisy copies), but callers keep their order anyway.
        Remembered per ordered pair; the items are kept so their ids stay theirs."""
        key = (id(a), id(b))
        if key not in self._between:
            self._between[key] = (a, b, {
                "flip": (a.tokens0 != b.tokens0).astype(float),
                "latent": calibrate.latent_distance(a.prepared, b.prepared),
                "codeword": np.linalg.norm(self.book0[a.tokens0] - self.book0[b.tokens0], axis=1),
                "jaccard": jaccard_distance(a.counts, b.counts),
                "descriptor": calibrate.descriptor_change(self.tok, a.prepared, b.prepared)})
        return self._between[key][2]

    def decoded(self, item: Item) -> np.ndarray:
        key = id(item)
        if key not in self._decoded:       # the item is kept, so its id cannot be reused
            self._decoded[key] = (item, self.tok.decode(item.prepared.encoded.tokens))
        return self._decoded[key][1]

    def decoder_loss(self, ref: Item, target: Item) -> np.ndarray:
        """(L,) the loss of `ref`'s decoded set against `target`'s real descriptors."""
        key = (id(ref), id(target))
        if key not in self._losses:
            self._losses[key] = (ref, target, self.tok.reconstruction_loss(
                self.decoded(ref), target.prepared.descriptors))
        return self._losses[key][2]

    def held_out(self, ref: Item, same: Item, other: Item) -> dict:
        """For one (reference, held-out same state, other state) triple: per
        residue, 1 / 0.5 / 0 for 'closer to its own state' by each of `HELD_OUT`.
        `distance_same` and `distance_other` hold the raw distances too."""
        if same.frames != other.frames:
            raise BaselineError(f"the held-out ensembles have {same.frames} and "
                                f"{other.frames} frames; they need the same number")
        to_same, to_other = self.between(ref, same), self.between(ref, other)
        distance_same = {"token": to_same["flip"], "latent": to_same["latent"],
                         "codeword": to_same["codeword"], "jaccard": to_same["jaccard"],
                         "descriptor": to_same["descriptor"],
                         "decoder": self.decoder_loss(ref, same)}
        distance_other = {"token": to_other["flip"], "latent": to_other["latent"],
                          "codeword": to_other["codeword"], "jaccard": to_other["jaccard"],
                          "descriptor": to_other["descriptor"],
                          "decoder": self.decoder_loss(ref, other)}
        return {"closer": {m: calibrate.own_closer(distance_same[m], distance_other[m])
                           for m in HELD_OUT},
                "decided": {m: (distance_same[m] != distance_other[m]).astype(float)
                            for m in HELD_OUT}}


# -- a whole data set: floors, ratios and the held-out test ------------------

def auc(larger: np.ndarray, smaller: np.ndarray) -> float:
    """The probability that a random value of `larger` exceeds a random value of
    `smaller`, a tie counting a half (Mann-Whitney U over n1 n2). 0.5 is chance."""
    from scipy.stats import rankdata
    larger, smaller = np.asarray(larger, float), np.asarray(smaller, float)
    if not larger.size or not smaller.size:
        return float("nan")
    ranks = rankdata(np.concatenate([larger, smaller]))
    n1, n2 = larger.size, smaller.size
    return float((ranks[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n2))


@dataclass
class Analysis:
    """Everything measured on one pool of ensembles of two states.

    pairs        {"same_state": [...], "between_state": [...]} of ensemble names
    pair_values  measure -> (same_state array (pairs, L), between_state array)
    triples      [(reference, held-out, other)]
    closer, decided  measure -> (T, L): the held-out test, kept per triple and
                 residue so that any subset of residues can be scored afterwards
    """
    pairs: dict
    pair_values: dict
    triples: list
    closer: dict
    decided: dict
    states: dict

    def score(self, mask=None, measure_set=HELD_OUT) -> dict:
        """The held-out test restricted to the residues in `mask` (boolean (L,);
        None for all): mean over triples and residues, the range of the per-triple
        means, the share of residue-decisions that were not ties, and how many
        triples and residues went into it."""
        out = {}
        for m in measure_set:
            if not self.triples:
                out[m] = None
                continue
            c, d = self.closer[m], self.decided[m]
            if mask is not None:
                mask = np.asarray(mask, bool)
                c, d = c[:, mask], d[:, mask]
            if c.shape[1] == 0:
                out[m] = None
                continue
            per_triple = c.mean(1)
            out[m] = {"score": float(per_triple.mean()),
                      "range": [float(per_triple.min()), float(per_triple.max())],
                      "decided": float(d.mean()), "triples": int(c.shape[0]),
                      "residues": int(c.shape[1])}
        return out

    def split_by_decision(self, by: str, measure_set=("latent", "descriptor", "token", "jaccard")) -> dict:
        """Where the measure `by` committed (its two distances differed) against
        where it tied: the number of (triple, residue) cells in each, and each
        measure's held-out score on them. A tie counts a half in a score, so a
        measure that ties is scored on how often it commits as well as on how
        right it is when it does; this separates the two."""
        decided = self.decided[by].astype(bool)
        out = {"measure": by, "cells_decided": int(decided.sum()), "cells_tied": int((~decided).sum())}
        for label, chosen in (("where_decided", decided), ("where_tied", ~decided)):
            out[label] = {m: (float(self.closer[m][chosen].mean()) if chosen.any() else None)
                          for m in measure_set}
        return out

    def by_reference(self, measure_set=("latent", "descriptor", "jaccard")) -> dict:
        """The held-out score for each reference on its own: mean over its
        triples and residues. A reference that is not like the others of its
        state shows up here and is hidden in the pooled mean."""
        out = {}
        for ref in dict.fromkeys(t[0] for t in self.triples):
            chosen = [i for i, t in enumerate(self.triples) if t[0] == ref]
            out[ref] = {"triples": len(chosen),
                        **{m: float(self.closer[m][chosen].mean()) for m in measure_set}}
        return out

    def paired_difference(self, a: str, b: str, mask=None) -> dict:
        """Per-triple difference of two held-out scores (a minus b): the unit the
        experiment's verdicts are made in, because both are scored on the same
        reference, held-out and other."""
        if not self.triples:
            return None
        ca, cb = self.closer[a], self.closer[b]
        if mask is not None:
            ca, cb = ca[:, np.asarray(mask, bool)], cb[:, np.asarray(mask, bool)]
        diff = ca.mean(1) - cb.mean(1)
        return {"mean": float(diff.mean()), "min": float(diff.min()),
                "max": float(diff.max()), "triples": int(diff.size)}

    def ratios(self, mask=None) -> dict:
        """Per measure: the mean over same-state pairs, over between-state pairs,
        their ratio (between / same; 1 means indistinguishable) and the AUC that
        a between-state residue measurement exceeds a same-state one."""
        out = {}
        for m in MEASURES:
            same, between = self.pair_values[m]
            if mask is not None:
                same = same[:, np.asarray(mask, bool)] if len(same) else same
                between = between[:, np.asarray(mask, bool)] if len(between) else between
            row = {"between_mean": float(between.mean()) if between.size else None,
                   "same_mean": float(same.mean()) if same.size else None}
            if same.size and between.size:
                row["ratio_between_over_same"] = (float(between.mean() / same.mean())
                                                  if same.mean() > 0 else None)
                row["auc_between_vs_same"] = auc(between.ravel(), same.ravel())
            out[m] = row
        return out


def analyse(measurer: Measurer, items: dict, state_of: dict) -> Analysis:
    """The floors, the between-state values and the held-out test over `items`
    (name -> Item), each belonging to the state `state_of[name]`.

    Same-state pairs are unordered; between-state pairs are unordered with the
    names in the order given. Triples are every (reference, held-out copy of the
    reference's state, an ensemble of another state), so a state with a single
    copy can only be the *other* in a triple and the test is one-sided."""
    names = list(items)
    if len(set(state_of[n] for n in names)) != 2:
        raise BaselineError("this compares exactly two states")
    same = [(a, b) for a, b in combinations(names, 2) if state_of[a] == state_of[b]]
    between = [(a, b) for a, b in combinations(names, 2) if state_of[a] != state_of[b]]
    if not between:
        raise BaselineError("no pair of ensembles from different states")
    def pair(a, b):
        return measurer.between(items[a], items[b])

    length = next(iter(items.values())).counts.shape[0]
    pair_values = {m: (np.array([pair(a, b)[m] for a, b in same]).reshape(len(same), length),
                       np.array([pair(a, b)[m] for a, b in between]).reshape(len(between), length))
                   for m in MEASURES}
    triples, closer, decided = [], {m: [] for m in HELD_OUT}, {m: [] for m in HELD_OUT}
    for ref in names:
        for held in names:
            if held == ref or state_of[held] != state_of[ref]:
                continue
            for other in names:
                if state_of[other] == state_of[ref]:
                    continue
                result = measurer.held_out(items[ref], items[held], items[other])
                triples.append((ref, held, other))
                for m in HELD_OUT:
                    closer[m].append(result["closer"][m])
                    decided[m].append(result["decided"][m])
    return Analysis({"same_state": same, "between_state": between}, pair_values, triples,
                    {m: np.array(v).reshape(len(triples), length) for m, v in closer.items()},
                    {m: np.array(v).reshape(len(triples), length) for m, v in decided.items()},
                    dict(state_of))
