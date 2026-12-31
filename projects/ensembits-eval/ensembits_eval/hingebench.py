"""Pairs of single-chain structures, one frame each, and the statistics over many.

Experiment 04 sets a benchmark of such pairs. This module is what it is made of
and that is not particular to it: aligning two chains by sequence, building the
pair of (L, 3, 3) backbones Ensembits is given, what to mask, the per-protein
summaries, and the bootstrap for the comparisons the README's rule decides.
Nothing here changes the tokenizer or reads anything the README did not name.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import backbone, baselines, domains, pairs

BOND_MAX = pairs.PEPTIDE_BOND_MAX
MIN_IDENTITY = 0.98
MIN_COVERAGE = 0.90
MIN_ALIGNED = 100
UNCHANGED_TURN = 10.0               # degrees: below this a residue's backbone is called unchanged
MEASURES = baselines.MEASURES       # flip, latent, codeword, jaccard, descriptor
SUMMARIES = ("mean", "median", "p90")
BOOTSTRAPS = 4000
SEED = 0
MARGIN = 0.05


class PairBuildError(Exception):
    """The two chains cannot be made into a pair as asked, and why."""


# -- aligning two chains by sequence ------------------------------------------

@dataclass(frozen=True)
class Aligned:
    """Which residues two chains share, by sequence.

    first, second   indices into each chain's residues, in the same order
    mismatches      (index in the alignment, number and name in the first, number
                    and name in the second) where the residue types differ
    only_first, only_second   residue numbers left out of the comparison
    offsets         {second number - first number: how many aligned residues}
    islands         residue numbers (in the first chain) of aligned residues that were
                    dropped because they sat in a run shorter than `MIN_RUN` at a
                    numbering offset other than the chain's usual one
    """
    first: np.ndarray
    second: np.ndarray
    mismatches: tuple
    only_first: tuple
    only_second: tuple
    offsets: dict
    unknown: int = 0
    islands: tuple = ()

    @property
    def identity(self) -> float:
        """Over the aligned residues whose type is known in both chains: an unknown
        residue (UNK, as in the first 120 residues of some MRP1 entries) is neither a
        match nor a mismatch."""
        return 1.0 - len(self.mismatches) / max(len(self.first) - self.unknown, 1)


MATCH, MISMATCH, GAP, SAME_OFFSET = 2.0, -1.0, -3.0, 0.5
UNKNOWN = ord("X")                  # `Structure.sequence` writes X for a residue that is not one of the twenty (UNK)


def _needleman_wunsch(sa: str, sb: str, numbers_a, numbers_b, offset=None):
    """Global alignment of two one-letter sequences, ends free: +2 for a match, -1
    for a mismatch, -3 per gap residue, and where `offset` is given +0.5 for a match
    whose residue numbers differ by exactly it. The bonus only settles ties (an
    insertion or deletion that can sit in more than one place); it is smaller than
    any real difference in score. Returns the aligned (index in a, index in b)."""
    a = np.frombuffer(sa.encode(), dtype=np.uint8)
    b = np.frombuffer(sb.encode(), dtype=np.uint8)
    n, m = len(a), len(b)
    same = a[:, None] == b[None, :]
    wild = (a[:, None] == UNKNOWN) | (b[None, :] == UNKNOWN)         # an unknown residue neither matches nor mismatches
    score = np.where(wild, 0.0, np.where(same, MATCH, MISMATCH))
    if offset is not None:
        score = score + SAME_OFFSET * ((same | wild) & ((np.asarray(numbers_b)[None, :]
                                                - np.asarray(numbers_a)[:, None]) == offset))
    h = np.zeros((n + 1, m + 1))
    steps = np.arange(m + 1)
    for i in range(1, n + 1):
        best = np.maximum(h[i - 1, :-1] + score[i - 1], h[i - 1, 1:] + GAP)
        row = np.concatenate([[0.0], best])
        h[i] = np.maximum.accumulate(row - GAP * steps) + GAP * steps
    # the end of the alignment is the best cell of the last row or column
    last_row, last_col = h[n, :], h[:, m]
    if last_row.max() >= last_col.max():
        i, j = n, int(np.argmax(last_row))
    else:
        i, j = int(np.argmax(last_col)), m
    out = []
    while i > 0 and j > 0:
        if h[i, j] == h[i - 1, j - 1] + score[i - 1, j - 1]:
            out.append((i - 1, j - 1))
            i, j = i - 1, j - 1
        elif h[i, j] == h[i - 1, j] + GAP:
            i -= 1
        else:
            j -= 1
    return out[::-1]


MIN_RUN = 5                         # an aligned run shorter than this, at an unusual numbering offset, is an island


def drop_islands(first, second, numbers_a, numbers_b, modal: int, min_run: int = MIN_RUN):
    """Which aligned pairs to keep. A run is a stretch of consecutive aligned pairs whose
    residue numbers differ by the same offset. A run shorter than `min_run` at an offset
    other than the modal one is an island: residues that the alignment paired across a
    gap in the numbering because the sequence let it, not because they are the same
    place in the protein (found in the checked ferroportin, VMAT2 and ERAP1 pairs, 20 to
    27 A apart after the global fit). Longer runs at another offset are kept: a real
    renumbering or a real insertion. Returns a boolean array over the aligned pairs."""
    offsets = np.asarray(numbers_b)[np.asarray(second)] - np.asarray(numbers_a)[np.asarray(first)]
    keep = np.ones(len(offsets), bool)
    start = 0
    for i in range(1, len(offsets) + 1):
        if i == len(offsets) or offsets[i] != offsets[start]:
            if i - start < min_run and offsets[start] != modal:
                keep[start:i] = False
            start = i
    return keep


def align_chains(a: backbone.Structure, b: backbone.Structure) -> Aligned:
    """Align two chains by their one-letter sequences (`_needleman_wunsch`), twice:
    once on sequence alone to find the numbering offset most aligned residues
    share, and again with a small bonus for that offset, which decides where an
    insertion or deletion sits when the sequence alone cannot (and a wrong place
    would pair a residue with one that is elsewhere in space). Substitutions are
    kept and listed; residues in only one chain are left out of both."""
    first_pass = _needleman_wunsch(a.sequence, b.sequence, a.numbers, b.numbers)
    if not first_pass:
        raise PairBuildError("the two sequences share no residue")
    offsets = [int(b.numbers[j] - a.numbers[i]) for i, j in first_pass]
    modal = max(set(offsets), key=offsets.count)
    aligned = _needleman_wunsch(a.sequence, b.sequence, a.numbers, b.numbers, modal)
    first = np.array([i for i, _ in aligned], int)
    second = np.array([j for _, j in aligned], int)
    offsets_second = [int(b.numbers[j] - a.numbers[i]) for i, j in aligned]
    modal_second = max(set(offsets_second), key=offsets_second.count)
    keep = drop_islands(first, second, a.numbers, b.numbers, modal_second)
    islands = tuple(int(n) for n in a.numbers[first[~keep]])
    first, second = first[keep], second[keep]
    is_unknown = lambda s_, i: s_.sequence[i] == "X"                  # noqa: E731
    mismatches = tuple((k, int(a.numbers[i]), a.names[i], int(b.numbers[j]), b.names[j])
                       for k, (i, j) in enumerate(zip(first, second))
                       if a.names[i] != b.names[j] and not is_unknown(a, i) and not is_unknown(b, j))
    unknown = sum(1 for i, j in zip(first, second) if is_unknown(a, i) or is_unknown(b, j))
    shifts = {}
    for i, j in zip(first, second):
        offset = int(b.numbers[j] - a.numbers[i])
        shifts[offset] = shifts.get(offset, 0) + 1
    return Aligned(first, second, mismatches,
                   tuple(int(n) for n in np.delete(a.numbers, first)),
                   tuple(int(n) for n in np.delete(b.numbers, second)), shifts, unknown, islands)


# -- a pair, ready for the tokenizer -------------------------------------------

@dataclass(frozen=True)
class Pair:
    """Two chains aligned: the arrays Ensembits is given and what they are made of.

    coords_a, coords_b   (L, 3, 3) N/CA/C of the aligned residues
    numbers_a, numbers_b (L,) residue numbers as written in each file
    join                 (L-1,) True where residue i and i+1 are bonded in both
    mask                 (L,) True where a residue's own summary is kept: not the
                         residue either side of a break
    notes                what the reader and the alignment left out, and why
    """
    coords_a: np.ndarray
    coords_b: np.ndarray
    numbers_a: np.ndarray
    numbers_b: np.ndarray
    join: np.ndarray
    mask: np.ndarray
    aligned: Aligned
    chain_a: str
    chain_b: str
    length_a: int
    length_b: int
    notes: dict = field(default_factory=dict)

    @property
    def residues(self) -> int:
        return len(self.coords_a)

    @property
    def coverage(self) -> float:
        return self.residues / max(min(self.length_a, self.length_b), 1)


def _bonded(coords: np.ndarray) -> np.ndarray:
    """(L-1,) True where C of residue i is within a peptide bond of N of i+1."""
    return np.linalg.norm(coords[:-1, 2] - coords[1:, 0], axis=-1) <= BOND_MAX


def build_pair(path_a, chain_a, path_b, chain_b, strict: bool = True) -> Pair:
    """Read one chain of each file strictly (`backbone.read_pdb`), align them by
    sequence and refuse what the README's rules refuse: a single model, at least
    `MIN_IDENTITY` identity, `MIN_COVERAGE` of the shorter chain aligned,
    `MIN_ALIGNED` residues. `strict=False` skips the identity, coverage and
    count rules, for a pair that is being looked at rather than admitted."""
    sa, sb = backbone.read_pdb(path_a, chain_a), backbone.read_pdb(path_b, chain_b)
    for label, s in (("first", sa), ("second", sb)):
        if len(s.coords) != 1:
            raise PairBuildError(f"the {label} file has {len(s.coords)} models; one frame per "
                                 f"structure is what this takes")
    aligned = align_chains(sa, sb)
    if len(aligned.first) < 16:
        raise PairBuildError(f"only {len(aligned.first)} residues align; Ensembits needs 16")
    coverage = len(aligned.first) / min(len(sa.numbers), len(sb.numbers))
    if strict:
        if len(aligned.first) < MIN_ALIGNED:
            raise PairBuildError(f"{len(aligned.first)} aligned residues, at least {MIN_ALIGNED} needed")
        if aligned.identity < MIN_IDENTITY:
            raise PairBuildError(f"{aligned.identity:.1%} sequence identity over the aligned residues, "
                                 f"at least {MIN_IDENTITY:.0%} needed")
        if coverage < MIN_COVERAGE:
            raise PairBuildError(f"{coverage:.1%} of the shorter chain aligned, at least "
                                 f"{MIN_COVERAGE:.0%} needed")
    a = sa.coords[0][aligned.first].astype(np.float64)
    b = sb.coords[0][aligned.second].astype(np.float64)
    na, nb = sa.numbers[aligned.first], sb.numbers[aligned.second]
    join = (np.diff(na) == 1) & (np.diff(nb) == 1) & _bonded(a) & _bonded(b)
    mask = np.ones(len(a), bool)
    mask[:-1] &= join
    mask[1:] &= join
    notes = {"first": sa.notes, "second": sb.notes,
             "breaks": int((~join).sum()), "masked_residues": int((~mask).sum()),
             "substitutions": len(aligned.mismatches), "unknown_residues_aligned": aligned.unknown,
             "left_out_first": len(aligned.only_first), "left_out_second": len(aligned.only_second),
             "numbering_offsets": aligned.offsets, "islands_dropped": list(aligned.islands)}
    return Pair(a.astype(np.float32), b.astype(np.float32), na, nb, join, mask, aligned,
                chain_a, chain_b, len(sa.numbers), len(sb.numbers), notes)


# -- what a pair measures ------------------------------------------------------

def geometry(pair: Pair, theta: float = 30.0, include_self: bool = True, neighbours: int = baselines.NEIGHBOURS) -> dict:
    """Everything about a pair from its structures alone: no tokenizer.

    Cα RMSD over the aligned residues and over the unmasked ones, the residue
    classes (from `pairs.classes` with one frame each), and the domain-fit. The
    classes are returned as boolean arrays under `arrays`; the rest is plain."""
    a, b = pair.coords_a[None], pair.coords_b[None]
    classes = pairs.classes(a, b, theta, include_self, neighbours)
    mask = pair.mask
    turn = classes.turn_median
    unchanged = np.nan_to_num(turn, nan=np.inf) < UNCHANGED_TURN
    arrays = {"moving": (classes.hinge | classes.nn_changed) & mask,
              "rigid": classes.rigid & mask,
              "hinge": classes.hinge & mask,
              "unchanged": unchanged & mask,
              "nn_changed": classes.nn_changed & mask,
              "mask": mask, "turn": turn}
    fit = domains.fit(pair.coords_a.astype(float), pair.coords_b.astype(float), pair.join)
    motion = fit.headline
    nn_fraction = float(classes.nn_changed[mask].mean()) if mask.any() else float("nan")
    out = {
        "residues": int(pair.residues), "masked": int((~mask).sum()),
        "ca_rmsd_aligned": pairs.ca_rmsd(pair.coords_a, pair.coords_b),
        "ca_rmsd_unmasked": pairs.ca_rmsd(pair.coords_a[mask], pair.coords_b[mask]),
        "nn_changed_fraction": nn_fraction,
        "class_sizes": {"hinge": int(arrays["hinge"].sum()), "nn_changed": int(arrays["nn_changed"].sum()),
                        "moving": int(arrays["moving"].sum()), "rigid": int(arrays["rigid"].sum()),
                        "unchanged": int(arrays["unchanged"].sum())},
        "turn_p95_deg": float(np.nanpercentile(turn[mask], 95)) if np.isfinite(turn[mask]).any() else None,
        "domains": {
            "found": bool(fit.found), "k": int(fit.k), "fixed_residues": int(fit.fixed_residues),
            "angle_deg": float(motion.angle) if motion else None,
            "translation_A": float(motion.translation) if motion else None,
            "ratio": float(motion.ratio) if motion else None,
            "closure_share": float(motion.closure_share) if motion else None,
            "moving_residues": int(motion.residues) if motion else None,
            "n_dynamic_domains": int(len(fit.motions)),
            "motions": [{"residues": m.residues, "angle_deg": m.angle, "translation_A": m.translation,
                         "ratio": m.ratio, "closure_share": m.closure_share,
                         "numbers_a": [[int(pair.numbers_a[i]), int(pair.numbers_a[j])] for i, j in m.ranges]}
                        for m in fit.motions],
            "bending_residues": int(fit.bending.sum()), "note": fit.note}}
    return {"summary": out, "arrays": arrays, "fit": fit}


def measure(measurer: baselines.Measurer, pair: Pair) -> dict:
    """The five measures between the two structures, each (L,), at one frame each."""
    a = measurer.prepare(pair.coords_a[None])
    b = measurer.prepare(pair.coords_b[None])
    values = measurer.between(a, b)
    return {name: np.asarray(values[name], float) for name in MEASURES}


def summarise(values: np.ndarray, mask: np.ndarray) -> dict:
    """Mean, median and 90th percentile of a (L,) measure over the unmasked residues."""
    v = np.asarray(values, float)[mask]
    return {"mean": float(v.mean()), "median": float(np.median(v)),
            "p90": float(np.percentile(v, 90)), "residues": int(v.size)}


def localisation(values: dict, positive: np.ndarray, negative: np.ndarray) -> dict:
    """Per measure, AUC and fold-enrichment of `positive` over `negative`
    residues, or `{"estimable": False}` where either set has fewer than 10 residues."""
    return pairs.enrichment(values, positive, negative)


def rigid_core(values: dict, rigid: np.ndarray) -> dict | None:
    """Mean of each measure over the strictly rigid residues, or None if fewer than 10."""
    if rigid.sum() < 10:
        return None
    return {name: float(np.asarray(v, float)[rigid].mean()) for name, v in values.items()}


# -- statistics over proteins ---------------------------------------------------

def auc_with_interval(movers, controls, other_movers=None, other_controls=None,
                      draws: int = BOOTSTRAPS, seed: int = SEED, minimum: int = 4) -> dict:
    """Probability that a random mover's value exceeds a random control's (a tie
    a half), and a 95% percentile bootstrap interval over proteins: movers and
    controls resampled separately. Not estimable below `minimum` of either.

    With `other_*`, the same for a second measure on the *same* resamples, and the
    difference of the two AUCs (first minus second) with its interval."""
    movers, controls = np.asarray(movers, float), np.asarray(controls, float)
    if len(movers) < minimum or len(controls) < minimum:
        return {"estimable": False, "movers": int(len(movers)), "controls": int(len(controls))}
    rng = np.random.default_rng(seed)
    first = baselines.auc(movers, controls)
    out = {"estimable": True, "movers": int(len(movers)), "controls": int(len(controls)), "auc": first}
    second_m = second_c = None
    if other_movers is not None:
        second_m, second_c = np.asarray(other_movers, float), np.asarray(other_controls, float)
        out["auc_other"] = baselines.auc(second_m, second_c)
        out["difference"] = first - out["auc_other"]
    resampled, resampled_other, diffs = [], [], []
    for _ in range(draws):
        i = rng.integers(len(movers), size=len(movers))
        j = rng.integers(len(controls), size=len(controls))
        x = baselines.auc(movers[i], controls[j])
        resampled.append(x)
        if second_m is not None:
            y = baselines.auc(second_m[i], second_c[j])
            resampled_other.append(y)
            diffs.append(x - y)
    out["interval"] = [float(np.percentile(resampled, 2.5)), float(np.percentile(resampled, 97.5))]
    if second_m is not None:
        out["interval_other"] = [float(np.percentile(resampled_other, 2.5)),
                                 float(np.percentile(resampled_other, 97.5))]
        out["difference_interval"] = [float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))]
    return out


def mean_difference_with_interval(first, second, draws: int = BOOTSTRAPS, seed: int = SEED,
                                  minimum: int = 8) -> dict:
    """Mean of first - second over proteins (paired), and a 95% percentile bootstrap
    interval resampling proteins. Not estimable below `minimum` proteins."""
    first, second = np.asarray(first, float), np.asarray(second, float)
    keep = np.isfinite(first) & np.isfinite(second)
    d = (first - second)[keep]
    if len(d) < minimum:
        return {"estimable": False, "proteins": int(len(d))}
    rng = np.random.default_rng(seed)
    means = [d[rng.integers(len(d), size=len(d))].mean() for _ in range(draws)]
    return {"estimable": True, "proteins": int(len(d)), "mean": float(d.mean()),
            "interval": [float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))]}


def verdict(difference: dict | None) -> str:
    """The README's rule on a difference z - m with its interval: *adds* if the mean
    is at least +MARGIN and the interval lies above 0, *loses* if at most -MARGIN and
    it lies below 0, otherwise *reflects* (could not tell, which is not equal)."""
    if not difference or not difference.get("estimable"):
        return "not decided"
    if "difference" in difference:                  # from `auc_with_interval`, whose own `interval` is for the first AUC
        mean, (low, high) = difference["difference"], difference["difference_interval"]
    else:                                           # from `mean_difference_with_interval`
        mean, (low, high) = difference["mean"], difference["interval"]
    if mean >= MARGIN and low > 0:
        return "adds"
    if mean <= -MARGIN and high < 0:
        return "loses"
    return "reflects"
