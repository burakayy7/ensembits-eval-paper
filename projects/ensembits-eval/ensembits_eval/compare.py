"""Comparing two token sequences, and saying what chance would have given.

An agreement of 0.40 means nothing until it is set beside what two unrelated
sequences from the same vocabulary would agree on. The level-0 codebook has
2048 entries but a protein uses few of them, so chance is not 1/2048.
"""

from __future__ import annotations

import numpy as np


def agreement(first, second) -> float:
    """The fraction of residues given the identical token."""
    first, second = np.asarray(first), np.asarray(second)
    if first.shape != second.shape or first.ndim != 1 or not first.size:
        raise ValueError(f"need two token sequences of one length, got "
                         f"{first.shape} and {second.shape}")
    return float(np.mean(first == second))


def chance(first, second) -> float:
    """The agreement expected if the residues of one were matched to those of
    the other at random: the sum, over tokens, of the product of how often each
    sequence uses it. Exact, not simulated."""
    first, second = np.asarray(first), np.asarray(second)
    if not first.size or not second.size:
        raise ValueError("empty token sequence")
    tokens, counts_a = np.unique(first, return_counts=True)
    freq_a = dict(zip(tokens.tolist(), (counts_a / first.size).tolist()))
    tokens, counts_b = np.unique(second, return_counts=True)
    freq_b = dict(zip(tokens.tolist(), (counts_b / second.size).tolist()))
    return float(sum(freq_a[key] * freq_b[key] for key in freq_a if key in freq_b))


def compare(first, second) -> dict:
    """Agreement, its chance level, and how many residues that is."""
    first, second = np.asarray(first), np.asarray(second)
    same = agreement(first, second)
    return {"agreement": round(same, 4), "chance": round(chance(first, second), 4),
            "residues": int(first.size),
            "identical": int(round(same * first.size)),
            "distinct_tokens": [int(np.unique(first).size),
                                int(np.unique(second).size)]}
