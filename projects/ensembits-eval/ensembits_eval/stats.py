"""The multiplicity checks of experiment 09: Holm-Bonferroni, exact sign-flip tests, Fisher's method, a bootstrap p.

Nothing here decides anything the earlier READMEs' rules decided. These are p-values for a *check* on those
rules' headline contrasts, with every limitation said where they are used: the units of a sign-flip test are
reference replicas, which share held-out replicas with each other, and a bootstrap p-value from a percentile
interval is an approximation. `holm` is the arithmetic and is held against a hand-worked example in checks/check_stats.py.
"""

from __future__ import annotations

import numpy as np
from scipy import stats

from . import baselines

ALPHA = 0.05
EXACT_LIMIT = 20            # up to this many values the sign-flip test enumerates every pattern; above it, a seeded Monte Carlo
MONTE_CARLO = 200_000
TOLERANCE = 1e-12


def holm(p_values, alpha: float = ALPHA) -> list:
    """Holm-Bonferroni over a family of p-values (any order). Returns, for each in the input order,
    {"p": ..., "adjusted": ..., "rank": ..., "reject": ...}: sort ascending; adjusted(i) = max over j <= i of
    min(1, (m - j + 1) p(j)); reject where adjusted <= alpha."""
    p = np.asarray(p_values, float)
    if p.ndim != 1 or not len(p) or np.isnan(p).any() or (p < 0).any() or (p > 1).any():
        raise ValueError("p-values must be a non-empty list of numbers in [0, 1]")
    m = len(p)
    order = np.argsort(p, kind="stable")
    adjusted = np.empty(m)
    running = 0.0
    for rank, index in enumerate(order):
        running = max(running, min(1.0, (m - rank) * p[index]))
        adjusted[index] = running
    ranks = np.empty(m, dtype=int)
    ranks[order] = np.arange(1, m + 1)
    return [{"p": float(p[i]), "adjusted": float(adjusted[i]), "rank": int(ranks[i]), "reject": bool(adjusted[i] <= alpha)} for i in range(m)]


def sign_flip_p(values, seed: int = 0, two_sided: bool = True) -> dict:
    """The probability, under random signs on each value, of a mean at least as far from 0 as the observed one.
    Exact (every one of the 2^n patterns) for n <= EXACT_LIMIT, otherwise `MONTE_CARLO` seeded draws with the
    observed pattern counted once (p is then at least 1 / (draws + 1)). The smallest two-sided p an exact test over
    n values can give is 2 / 2^n (1 / 2^n one-sided), and it is returned as `smallest_possible`."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    n = len(v)
    if n == 0:
        return {"n": 0, "p": None, "mean": None, "exact": True, "smallest_possible": None}
    observed = float(v.mean())
    if n <= EXACT_LIMIT:
        signs = ((np.arange(2 ** n)[:, None] >> np.arange(n)[None, :]) & 1) * 2.0 - 1.0
        means = (signs * v[None, :]).mean(axis=1)
        exact, total = True, 2 ** n
    else:
        rng = np.random.default_rng(seed)
        means = np.concatenate([[observed], (rng.choice([-1.0, 1.0], size=(MONTE_CARLO, n)) * v[None, :]).mean(axis=1)])
        exact, total = False, MONTE_CARLO + 1
    if two_sided:
        hits = int((np.abs(means) >= abs(observed) - TOLERANCE).sum())
        smallest = 2.0 / 2 ** n
    else:
        hits = int((means >= observed - TOLERANCE).sum()) if observed >= 0 else int((means <= observed + TOLERANCE).sum())
        smallest = 1.0 / 2 ** n
    return {"n": n, "p": min(1.0, hits / total), "mean": observed, "exact": exact, "two_sided": two_sided, "smallest_possible": smallest}


def fisher(p_values) -> dict:
    """Fisher's method over k independent p-values: -2 sum(ln p) against a chi-squared with 2k degrees of freedom.
    A p of exactly 0 is refused (an exact test never gives one)."""
    p = np.asarray(p_values, float)
    if not len(p) or (p <= 0).any() or (p > 1).any():
        raise ValueError("Fisher's method needs p-values in (0, 1]")
    statistic = float(-2.0 * np.log(p).sum())
    return {"k": int(len(p)), "statistic": statistic, "p": float(stats.chi2.sf(statistic, 2 * len(p)))}


def bootstrap_auc_difference_p(movers, controls, other_movers, other_controls, draws: int = 4000, seed: int = 0) -> dict:
    """Experiment 04's paired bootstrap (movers and controls resampled separately, `hingebench.auc_with_interval`'s own
    scheme and seed) of AUC(first) - AUC(second); the two-sided p is 2 min(P(d* <= 0), P(d* >= 0)) with each tail
    counted as (1 + hits) / (draws + 1), at most 1. An approximation, not an exact test."""
    movers, controls = np.asarray(movers, float), np.asarray(controls, float)
    other_movers, other_controls = np.asarray(other_movers, float), np.asarray(other_controls, float)
    rng = np.random.default_rng(seed)
    observed = baselines.auc(movers, controls) - baselines.auc(other_movers, other_controls)
    diffs = np.empty(draws)
    for k in range(draws):
        i = rng.integers(len(movers), size=len(movers))
        j = rng.integers(len(controls), size=len(controls))
        diffs[k] = baselines.auc(movers[i], controls[j]) - baselines.auc(other_movers[i], other_controls[j])
    low = (1 + int((diffs <= 0).sum())) / (draws + 1)
    high = (1 + int((diffs >= 0).sum())) / (draws + 1)
    return {"difference": float(observed), "p": float(min(1.0, 2.0 * min(low, high))), "draws": draws,
            "interval": [float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))]}
