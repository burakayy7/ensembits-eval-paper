"""Alignment scores and Spearman correlations for experiment 14, as the StructTokenBench sensitivity metric defines them.

Run in `.venvs/ensembits-eval-aminoaseed` (numpy, torch, scipy, biotite), as `python -I`. This file is this experiment's own
implementation; it does not import the authors' `ZeroshotProximityModel`, which is what makes README gate G1(b) a comparison of two
implementations. What it reproduces, and where the authors' code does it (vendor/aminoaseed/src/src/model_module.py, class
`ZeroshotProximityModel`, `__init__` and `forward`):

* discrete: `embed = F.normalize(codebook, p=2, dim=-1).to(float16)`, `sim = embed @ embed.T`, `sim.numpy() * 100` (still float16),
  a `SubstitutionMatrix` over the alphabet `0..K-1`, then `align_optimal(seq1, seq2, matrix)[0].score` on the two token sequences with
  the tokens `>= K` removed;
* continuous: both chains' vectors L2-normalised, `sim = u @ v.T` (float32) times 100, an (L1 + L2) x (L1 + L2) matrix that is zero
  except for `sim` in its upper-right block, the first chain as symbols `0..L1-1` and the second as `L1..L1+L2-1`, the same alignment;
* biotite's `SubstitutionMatrix` stores `score_matrix.astype(np.int32)`, which truncates toward zero. That truncation is part of the
  published metric and is written out below (`to_int`); a check holds it equal to what biotite does with the float matrix;
* `align_optimal` is called with biotite's defaults (`gap_penalty=-10`, `terminal_penalty=True`, `local=False`); only `max_number` is
  1 here (the authors leave it at the library default), because the optimal score does not depend on how many optimal alignments are
  returned and enumerating them on tie-rich integer matrices is slow. A check holds the two equal.

`nw_score` is a separate, numpy-only Needleman-Wunsch with the same gap rule, used by `checks/check_sensitivity.py` to hold biotite's
number equal to a second implementation. Nothing in this file reads a file or a result.
"""

from __future__ import annotations

import numpy as np

GAP_PENALTY = -10           # biotite's default, which is what the authors' call uses
SCALE = 100                 # the benchmark's factor on the cosine


def to_int(similarity: np.ndarray) -> np.ndarray:
    """What biotite's `SubstitutionMatrix` does to a float matrix: `astype(np.int32)`, truncation toward zero."""
    return np.asarray(similarity).astype(np.int32)


def codebook_matrix(codebook: np.ndarray) -> np.ndarray:
    """The discrete substitution matrix (K, K) int32 from a codebook (K, D), as the authors build it (float16 cosines)."""
    import torch
    import torch.nn.functional as F
    embed = F.normalize(torch.as_tensor(np.ascontiguousarray(codebook, dtype=np.float32)), p=2, dim=-1).to(torch.float16)
    similarity = torch.matmul(embed, embed.T).numpy() * SCALE          # float16, as in the authors' code
    return to_int(similarity)


def vector_matrix(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    """(L1, L2) int32 substitution scores between two chains' per-residue vectors (float32 cosines)."""
    import torch
    import torch.nn.functional as F
    u = F.normalize(torch.as_tensor(np.ascontiguousarray(first, dtype=np.float32)), p=2, dim=-1)
    v = F.normalize(torch.as_tensor(np.ascontiguousarray(second, dtype=np.float32)), p=2, dim=-1)
    return to_int(torch.matmul(u, v.T).detach().cpu().numpy() * SCALE)


def centre(vectors: dict, mean: np.ndarray | None = None) -> tuple:
    """Subtract one mean from every chain's vectors. With no mean given it is the mean over every residue of every chain given
    (the README's S1). Returns (centred dict, the mean)."""
    if mean is None:
        mean = np.concatenate([np.asarray(v, dtype=np.float64) for v in vectors.values()]).mean(axis=0)
    return {k: (np.asarray(v, dtype=np.float64) - mean).astype(np.float32) for k, v in vectors.items()}, mean


class Aligner:
    """Alignment scores by biotite, for one representation set."""

    def __init__(self, codebook: np.ndarray | None = None):
        from biotite.sequence import Alphabet
        from biotite.sequence.align import SubstitutionMatrix
        self.codebook = codebook
        self.discrete = codebook is not None
        if self.discrete:
            self.size = len(codebook)
            self.alphabet = Alphabet(list(range(self.size)))
            self.matrix = SubstitutionMatrix(self.alphabet, self.alphabet, codebook_matrix(codebook))

    def tokens(self, first: np.ndarray, second: np.ndarray) -> int:
        """Discrete: the global alignment score of two token sequences (tokens outside the codebook are removed first)."""
        from biotite.sequence import GeneralSequence
        from biotite.sequence.align import align_optimal
        a = np.asarray(first)[np.asarray(first) < self.size]
        b = np.asarray(second)[np.asarray(second) < self.size]
        return int(align_optimal(GeneralSequence(self.alphabet, a), GeneralSequence(self.alphabet, b), self.matrix,
                                 gap_penalty=GAP_PENALTY, terminal_penalty=True, local=False, max_number=1)[0].score)

    def vectors(self, first: np.ndarray, second: np.ndarray) -> int:
        """Continuous: the same, over the cosine matrix of the two chains' per-residue vectors, built the authors' way."""
        from biotite.sequence import Alphabet, GeneralSequence
        from biotite.sequence.align import SubstitutionMatrix, align_optimal
        block = vector_matrix(first, second)
        l1, l2 = block.shape
        full = np.zeros((l1 + l2, l1 + l2), dtype=np.int32)
        full[:l1, l1:] = block
        alphabet = Alphabet(list(range(l1 + l2)))
        return int(align_optimal(GeneralSequence(alphabet, np.arange(l1)), GeneralSequence(alphabet, np.arange(l2) + l1),
                                 SubstitutionMatrix(alphabet, alphabet, full),
                                 gap_penalty=GAP_PENALTY, terminal_penalty=True, local=False, max_number=1)[0].score)


def nw_score(scores: np.ndarray, gap: int = GAP_PENALTY) -> int:
    """Global alignment score (Needleman-Wunsch, linear gap, end gaps penalised like any other) of two sequences whose pairwise
    substitution scores are `scores` (L1, L2). Numpy only; independent of biotite."""
    scores = np.asarray(scores, dtype=np.int64)
    l1, l2 = scores.shape
    columns = np.arange(l2 + 1)
    previous = columns * gap                                   # first row: the second sequence against nothing
    for i in range(1, l1 + 1):
        # diagonal and vertical moves first, then the horizontal ones as a running maximum along the row
        best = np.empty(l2 + 1, dtype=np.int64)
        best[0] = i * gap
        best[1:] = np.maximum(previous[:-1] + scores[i - 1], previous[1:] + gap)
        # H[j] = max over k <= j of best[k] + (j - k) * gap
        previous = np.maximum.accumulate(best - columns * gap) + columns * gap
    return int(previous[-1])


def ranks(values) -> np.ndarray:
    """Average ranks, ties shared (what scipy and torchmetrics use for a Spearman)."""
    from scipy.stats import rankdata
    return rankdata(values, method="average", axis=-1)


def spearman(x, y) -> float:
    """Spearman's rho in float64: the Pearson correlation of average ranks. nan if either side is constant."""
    rx, ry = ranks(np.asarray(x, dtype=np.float64)), ranks(np.asarray(y, dtype=np.float64))
    rx, ry = rx - rx.mean(), ry - ry.mean()
    denominator = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / denominator) if denominator > 0 else float("nan")


def spearman_resampled(x, y, index: np.ndarray) -> np.ndarray:
    """rho on each row of `index` (R, n): the pairs drawn for each resample, same draws for every x given. Vectorised."""
    x, y = np.asarray(x, dtype=np.float64)[index], np.asarray(y, dtype=np.float64)[index]
    rx, ry = ranks(x), ranks(y)
    rx = rx - rx.mean(axis=1, keepdims=True)
    ry = ry - ry.mean(axis=1, keepdims=True)
    denominator = np.sqrt((rx ** 2).sum(axis=1) * (ry ** 2).sum(axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(denominator > 0, (rx * ry).sum(axis=1) / denominator, np.nan)
