"""The three levels of Ensembits' residual quantizer, scored at every depth.

Experiments 02 to 08 used the primary token only: `flip` is whether the level-0 code differs between two
encodings, and `codeword` is the distance between the two level-0 codebook vectors (it was labelled "sum of
codes" in `paper_tables.py` until experiment 09; it never was a sum). The model quantizes the latent in three
levels, 2048 x 128 x 128 codes, each level coding what the levels before it left over, and its decoder reads
the SUM of the three codebook vectors. This module scores the same comparisons at depth 1, 2 and 3.

    depth k   token              what is compared                             distance
    1         L0                 the level-0 code                             c0
    2         L0+L1              the pair of codes (level 0, level 1)         c0+c1
    3         L0+L1+L2           all three codes                              c0+c1+c2   (what the decoder reads)

* `flip{k}`: 1 where ANY of the first k codes differs (the tuple of codes is not equal), else 0. `flip1` is the
  `flip` of every earlier experiment, bit for bit.
* `cw{k}`: the Euclidean distance between the sums of the first k codebook vectors. `cw1` is the `codeword`
  of every earlier experiment, bit for bit; `cw3` is |q_a - q_b|, the distance between what the decoder reads.

And, for a flip of the level-0 code, how far apart the two codes are (`flip_distance`) and where the second sits
among the first's neighbours in the codebook (`code_rank`): that is what tells a flip across a cell boundary
between two neighbouring codes from a jump to a code that is far away.
"""

from __future__ import annotations

import numpy as np

from . import multiframe as mf

DEPTHS = (1, 2, 3)
EXTRA = ("flip2", "flip3", "cw2", "cw3")
MEASURES = mf.MEASURES + EXTRA
LABEL = {"flip": "L0 flip", "flip2": "L0+L1 flip", "flip3": "L0+L1+L2 flip",
         "codeword": "c0", "cw2": "c0+c1", "cw3": "c0+c1+c2", "latent": "latent z", "z_pool": "pooled z"}
FLIPS = ("flip", "flip2", "flip3")
CODEWORDS = ("codeword", "cw2", "cw3")


def depth_flip(tokens_a: np.ndarray, tokens_b: np.ndarray, depth: int) -> np.ndarray:
    """(L,) 1.0 where any of the first `depth` codes differs. `tokens` are (L, 3)."""
    a, b = np.asarray(tokens_a), np.asarray(tokens_b)
    if a.shape != b.shape or a.ndim != 2 or not 1 <= depth <= a.shape[1]:
        raise ValueError(f"tokens of {a.shape} and {b.shape}, depth {depth}")
    return (a[:, :depth] != b[:, :depth]).any(axis=1).astype(float)


def depth_codeword(levels_a: np.ndarray, levels_b: np.ndarray, depth: int) -> np.ndarray:
    """(L,) the distance between the sums of the first `depth` codebook vectors. `levels` is (L, 3, 128)
    (`model.Encoded.q_levels`). The sum runs in level order, as the model's own cumulative sum does."""
    a, b = np.asarray(levels_a), np.asarray(levels_b)
    if a.shape != b.shape or a.ndim != 3 or not 1 <= depth <= a.shape[1]:
        raise ValueError(f"levels of {a.shape} and {b.shape}, depth {depth}")
    sum_a, sum_b = a[:, 0].copy(), b[:, 0].copy()
    for level in range(1, depth):
        sum_a = sum_a + a[:, level]
        sum_b = sum_b + b[:, level]
    return np.linalg.norm(sum_a - sum_b, axis=1)


def between(measurer, a: mf.Ensemble, b: mf.Ensemble) -> dict:
    """The seven measures of experiment 05 and the four deeper ones, between two ensembles, each (L,)."""
    out = mf.between(measurer, a, b)
    ea, eb = a.item.prepared.encoded, b.item.prepared.encoded
    for depth, flip, word in ((2, "flip2", "cw2"), (3, "flip3", "cw3")):
        out[flip] = depth_flip(ea.tokens, eb.tokens, depth)
        out[word] = depth_codeword(ea.q_levels, eb.q_levels, depth)
    return out


def static_between(measurer, a, b) -> dict:
    """The five measures of experiment 04 and the four deeper ones, between two single frames given as
    `baselines.Item` (`measurer.prepare(coords[None])`), each (L,)."""
    out = dict(measurer.between(a, b))
    ea, eb = a.prepared.encoded, b.prepared.encoded
    for depth, flip, word in ((2, "flip2", "cw2"), (3, "flip3", "cw3")):
        out[flip] = depth_flip(ea.tokens, eb.tokens, depth)
        out[word] = depth_codeword(ea.q_levels, eb.q_levels, depth)
    return {m: np.asarray(v, float) for m, v in out.items()}


# -- how far a flip goes ------------------------------------------------------------------------------

def codebook_scales(book: np.ndarray) -> dict:
    """The distances a flip can be read against, from the level-0 codebook alone (no data):
    `nearest`, the median over codes of the distance to the nearest other code; `pair`, the median over all pairs
    of distinct codes; `midpoint`, their geometric mean (the convention the README uses to call a flip small or
    large); and `matrix`, the (n, n) distances."""
    book = np.asarray(book, dtype=np.float64)
    squared = (book ** 2).sum(1)
    distance = np.sqrt(np.maximum(squared[:, None] + squared[None, :] - 2.0 * book @ book.T, 0.0))
    np.fill_diagonal(distance, np.inf)
    nearest = float(np.median(distance.min(axis=1)))
    off = distance[np.isfinite(distance)]
    pair = float(np.median(off))
    np.fill_diagonal(distance, 0.0)
    return {"nearest": nearest, "pair": pair, "midpoint": float(np.sqrt(nearest * pair)), "matrix": distance}


def code_rank(matrix: np.ndarray) -> np.ndarray:
    """(n, n) int32: `rank[a, b]` is the place of code b among code a's neighbours, 1 for the nearest other code,
    n - 1 for the farthest; the diagonal is 0. Ties are broken by code number, which is arbitrary and said so."""
    order = np.argsort(matrix, axis=1, kind="stable")
    rank = np.empty(matrix.shape, dtype=np.int32)
    n = matrix.shape[0]
    rank[np.arange(n)[:, None], order] = np.arange(n)[None, :]
    return rank


def flip_distance(tokens0_a: np.ndarray, tokens0_b: np.ndarray, book: np.ndarray, rank: np.ndarray) -> dict:
    """For the residues whose level-0 code differs: the distance between the two codebook vectors and the rank of
    the second code among the first's neighbours. Arrays of the flipped residues only, and their indices."""
    a, b = np.asarray(tokens0_a), np.asarray(tokens0_b)
    index = np.flatnonzero(a != b)
    distance = np.linalg.norm(np.asarray(book)[a[index]] - np.asarray(book)[b[index]], axis=1)
    return {"index": index, "distance": distance, "rank": rank[a[index], b[index]]}
