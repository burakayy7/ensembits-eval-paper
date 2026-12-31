"""Two states of one protein, as structures: what changed between them.

Everything here is computed from coordinates alone, never from the tokenizer, so
that a residue class made here is a fair thing to ask the tokenizer about:

* **hinge/linker** residues turned: the largest change of phi or psi, taken as
  the median over the state-against-state pairs, is at least a threshold;
* **neighbourhood-changed** residues have a different set of 16 nearest
  neighbours in more than half of the state-against-state pairs; **stable**
  ones in none of them; the rest are **mixed**;
* **strictly rigid** residues are stable and not hinge.

The descriptor the tokenizer reads is made of exactly these things (neighbour
frames, and the sines and cosines of phi and psi), so a measure that reads the
descriptor will see these classes almost by construction. That is stated
wherever the classes are used.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import baselines, calibrate

PEPTIDE_BOND_MAX = 2.0          # angstrom, C(i-1) to N(i); a real bond is 1.33


class PairError(Exception):
    """The two states cannot be compared as asked, and why."""


def _dihedral(a, b, c, d):
    b0, b1, b2 = a - b, c - b, d - c
    b1 = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
    v = b0 - (b0 * b1).sum(-1, keepdims=True) * b1
    w = b2 - (b2 * b1).sum(-1, keepdims=True) * b1
    return np.degrees(np.arctan2((np.cross(b1, v) * w).sum(-1), (v * w).sum(-1)))


def dihedrals(coords: np.ndarray):
    """phi and psi in degrees, each (M, L), from (M, L, 3, 3) N/CA/C.

    NaN where undefined: phi of the first residue, psi of the last, and either
    side of a break (a C to N distance over `PEPTIDE_BOND_MAX`)."""
    coords = np.asarray(coords, float)
    if coords.ndim != 4 or coords.shape[2:] != (3, 3):
        raise PairError(f"expected (M, L, 3, 3) coordinates, got {coords.shape}")
    n, ca, c = coords[:, :, 0], coords[:, :, 1], coords[:, :, 2]
    phi = np.full(n.shape[:2], np.nan)
    psi = np.full(n.shape[:2], np.nan)
    joined = np.linalg.norm(c[:, :-1] - n[:, 1:], axis=-1) <= PEPTIDE_BOND_MAX     # (M, L-1)
    phi[:, 1:] = np.where(joined, _dihedral(c[:, :-1], n[:, 1:], ca[:, 1:], c[:, 1:]), np.nan)
    psi[:, :-1] = np.where(joined, _dihedral(n[:, :-1], ca[:, :-1], c[:, :-1], n[:, 1:]), np.nan)
    return phi, psi


def angle_difference(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Absolute difference of two angles in degrees, wrapped to 0..180."""
    return np.abs((np.asarray(a) - np.asarray(b) + 180.0) % 360.0 - 180.0)


def turn(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    """(L,) max(|d phi|, |d psi|) between two (L, 3, 3) backbones, in degrees;
    NaN where neither angle is defined in both."""
    p1, s1 = dihedrals(first[None])
    p2, s2 = dihedrals(second[None])
    both = np.stack([angle_difference(p1[0], p2[0]), angle_difference(s1[0], s2[0])])
    with np.errstate(all="ignore"):
        out = np.nanmax(both, axis=0)
    return out


def ca_rmsd(first: np.ndarray, second: np.ndarray) -> float:
    """CA RMSD in angstroms after one least-squares superposition over every
    residue. Takes (L, 3, 3) or (L, 3)."""
    first, second = np.asarray(first, float), np.asarray(second, float)
    if first.ndim == 3:
        first, second = first[:, 1], second[:, 1]
    rotation, translation = calibrate.fit(first, second)
    return float(np.sqrt(((first @ rotation.T + translation - second) ** 2).sum(1).mean()))


@dataclass(frozen=True)
class Classes:
    """Residue classes for one pair of states, and the numbers behind them.

    hinge, nn_changed, nn_stable, mixed, rigid   boolean (L,)
    turn_median        (L,) median over cross-state pairs of max(|dphi|, |dpsi|)
    changed_share      (L,) share of cross-state pairs in which the neighbour
                       set differs
    same_state         what the copies of one state disagree by, where there are
                       copies: the 95th percentile of the turn, and the share of
                       residues whose neighbour set differs, per state
    """
    hinge: np.ndarray
    nn_changed: np.ndarray
    nn_stable: np.ndarray
    mixed: np.ndarray
    rigid: np.ndarray
    turn_median: np.ndarray
    changed_share: np.ndarray
    threshold: float
    cross_pairs: int
    same_state: dict

    def sizes(self) -> dict:
        return {name: int(getattr(self, name).sum())
                for name in ("hinge", "nn_changed", "nn_stable", "mixed", "rigid")} | {
            "hinge_or_nn_changed": int((self.hinge | self.nn_changed).sum()),
            "residues": int(self.hinge.size)}


def classes(copies_a: np.ndarray, copies_b: np.ndarray, threshold: float = 30.0, include_self: bool = True,
            neighbours: int = baselines.NEIGHBOURS) -> Classes:
    """The residue classes of a pair of states from every copy of each:
    (Ma, L, 3, 3) and (Mb, L, 3, 3). Every copy of A is set against every copy of B."""
    copies_a, copies_b = np.asarray(copies_a, float), np.asarray(copies_b, float)
    if copies_a.shape[1:] != copies_b.shape[1:]:
        raise PairError(f"the states have {copies_a.shape[1]} and {copies_b.shape[1]} residues")
    sets_a, sets_b = baselines.neighbour_sets(copies_a, include_self, neighbours), baselines.neighbour_sets(copies_b, include_self, neighbours)

    def differs(x, y):                       # (L,) True where the 16-sets are not equal
        return np.array([set(i.tolist()) != set(j.tolist()) for i, j in zip(x, y)])

    turns, changed = [], []
    for i in range(len(copies_a)):
        for j in range(len(copies_b)):
            turns.append(turn(copies_a[i], copies_b[j]))
            changed.append(differs(sets_a[i], sets_b[j]))
    turns, changed = np.array(turns), np.array(changed)
    with np.errstate(all="ignore"):
        turn_median = np.nanmedian(turns, axis=0)
    share = changed.mean(0)
    hinge = np.nan_to_num(turn_median, nan=0.0) >= threshold
    nn_changed = share > 0.5
    nn_stable = share == 0.0
    mixed = ~nn_changed & ~nn_stable
    rigid = nn_stable & ~hinge
    same_state = {}
    for label, copies, sets in (("A", copies_a, sets_a), ("B", copies_b, sets_b)):
        if len(copies) < 2:
            continue
        pairs = [(i, j) for i in range(len(copies)) for j in range(i + 1, len(copies))]
        t = np.array([turn(copies[i], copies[j]) for i, j in pairs])
        c = np.array([differs(sets[i], sets[j]) for i, j in pairs])
        same_state[label] = {
            "copies": int(len(copies)), "pairs": len(pairs),
            "turn_p95_deg": float(np.nanpercentile(t, 95)),
            "turn_median_deg": float(np.nanmedian(t)),
            "share_residues_with_changed_neighbour_set": float(c.mean()),
            "share_over_threshold": float((np.nan_to_num(t, nan=0.0) >= threshold).mean())}
    return Classes(hinge, nn_changed, nn_stable, mixed, rigid, turn_median, share,
                   float(threshold), len(turns), same_state)


def enrichment(values: dict, positive: np.ndarray, negative: np.ndarray) -> dict:
    """For each measure (name -> (L,) per-residue values): how much larger it is
    at `positive` residues than at `negative` ones. `auc` is the probability that
    a random positive residue has the larger value (0.5 is chance); `ratio` the
    ratio of the means. None where either class has fewer than 10 residues,
    because there is nothing to say about a class that small."""
    positive, negative = np.asarray(positive, bool), np.asarray(negative, bool)
    if positive.sum() < 10 or negative.sum() < 10:
        return {"positive": int(positive.sum()), "negative": int(negative.sum()),
                "estimable": False}
    out = {"positive": int(positive.sum()), "negative": int(negative.sum()), "estimable": True,
           "measures": {}}
    for name, v in values.items():
        v = np.asarray(v, float)
        low = v[negative].mean()
        out["measures"][name] = {
            "auc": baselines.auc(v[positive], v[negative]),
            "ratio": float(v[positive].mean() / low) if low > 0 else None,
            "mean_positive": float(v[positive].mean()), "mean_negative": float(low)}
    return out
