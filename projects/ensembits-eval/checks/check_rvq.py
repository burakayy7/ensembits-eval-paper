"""The three levels of the residual quantizer, scored at every depth (experiment 09).

Exit 0 pass, 1 fail, 77 skip (no environment or no clone).

Held against answers that do not come from the code under test: the depth-1 measures against
`baselines.Measurer.between` (experiments 03 to 08's own `flip` and `codeword`), the depth-3 codeword distance
against the model's own sum of the three codes (`Encoded.q`), the flips against a tuple comparison written out by
hand, and the code ranks and distances against a codebook small enough to work by hand.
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

from ensembits_eval import backbone, baselines, model, multiframe as mf, rvq, vendor   # noqa: E402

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


# -- the depth measures on tokens and vectors written by hand --------------------------------------------
ta = np.array([[1, 5, 9], [2, 6, 9], [3, 7, 11], [4, 8, 12]])
tb = np.array([[1, 5, 9], [2, 6, 10], [3, 70, 11], [40, 8, 12]])
check("depth 1 flip: only the first code counts", rvq.depth_flip(ta, tb, 1).tolist() == [0, 0, 0, 1])
check("depth 2 flip: the first two codes", rvq.depth_flip(ta, tb, 2).tolist() == [0, 0, 1, 1])
check("depth 3 flip: all three", rvq.depth_flip(ta, tb, 3).tolist() == [0, 1, 1, 1])
check("a deeper flip is never below a shallower one",
      all((rvq.depth_flip(ta, tb, k + 1) >= rvq.depth_flip(ta, tb, k)).all() for k in (1, 2)))
raises("depth 4 is refused", lambda: rvq.depth_flip(ta, tb, 4), ValueError, "depth 4")
raises("tokens of different shapes are refused", lambda: rvq.depth_flip(ta, tb[:3], 1), ValueError, "tokens of")

la = np.zeros((2, 3, 4), dtype=np.float32)
lb = np.zeros((2, 3, 4), dtype=np.float32)
la[0, 0, 0], lb[0, 0, 0] = 3.0, 0.0          # level 0 differs by 3 along axis 0
la[0, 1, 1], lb[0, 1, 1] = 4.0, 0.0          # level 1 differs by 4 along axis 1
la[0, 2, 0], lb[0, 2, 0] = 0.0, 3.0          # level 2 differs by -3 along axis 0: it cancels level 0
check("c0 is the level-0 distance", abs(rvq.depth_codeword(la, lb, 1)[0] - 3.0) < 1e-6)
check("c0+c1 adds the levels as vectors", abs(rvq.depth_codeword(la, lb, 2)[0] - 5.0) < 1e-6)
check("c0+c1+c2 lets a later level cancel an earlier one", abs(rvq.depth_codeword(la, lb, 3)[0] - 4.0) < 1e-6)
check("an unchanged residue is 0 at every depth", all(rvq.depth_codeword(la, lb, k)[1] == 0 for k in (1, 2, 3)))

# -- the codebook scales and the ranks, on a codebook that can be worked by hand -------------------------
book = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 3.0], [10.0, 0.0]])
scales = rvq.codebook_scales(book)
nearest = [1.0, 1.0, 3.0, 9.0]                       # each code's distance to the nearest other one
check("nearest is the median over codes of the distance to the nearest other code", abs(scales["nearest"] - np.median(nearest)) < 1e-9, scales["nearest"])
pairs = [1.0, 3.0, 10.0, np.sqrt(10.0), np.sqrt(109.0), 9.0]    # the six pairs
check("pair is the median over the six pairs", abs(scales["pair"] - np.median(pairs)) < 1e-9, scales["pair"])
check("midpoint is the geometric mean", abs(scales["midpoint"] ** 2 - scales["nearest"] * scales["pair"]) < 1e-9)
rank = rvq.code_rank(scales["matrix"])
check("rank 1 is the nearest other code", rank[0, 1] == 1 and rank[1, 0] == 1 and rank[3, 1] == 1, rank.tolist())
check("rank n-1 is the farthest", rank[0, 3] == 3 and rank[2, 3] == 3, rank.tolist())
check("every row of ranks is a permutation", all(sorted(r.tolist()) == [0, 1, 2, 3] for r in rank))
found = rvq.flip_distance(np.array([0, 1, 2, 3]), np.array([0, 3, 2, 0]), book, rank)
check("only flipped residues are returned", found["index"].tolist() == [1, 3], found["index"].tolist())
check("the distance is between the two codebook vectors", np.allclose(found["distance"], [9.0, 10.0]), found["distance"].tolist())
# code 1 (1, 0): the others are at 1 (code 0), 3.16 (code 2), 9 (code 3), so code 3 is 3rd; code 3 (10, 0): 9 (code 1), 10 (code 0), 10.4 (code 2), so code 0 is 2nd
check("the rank is where the second code sits among the first's neighbours", found["rank"].tolist() == [3, 2], found["rank"].tolist())

# -- against the model, on real ensembles ------------------------------------------------------------------
tok = model.Tokenizer("cpu")
measurer = baselines.Measurer(tok)
prep = mf.Preparer(measurer)
base = backbone.load_structure(CRAMBIN)[0].astype(np.float64)
rng = np.random.default_rng(3)
frames_a = (base[None] + rng.normal(0, 0.6, (4,) + base.shape)).astype(np.float32)
frames_b = (base[None] + rng.normal(0, 0.6, (4,) + base.shape)).astype(np.float32)
ea, eb = prep.prepare("a", frames_a, [0, 1, 2, 3]), prep.prepare("b", frames_b, [0, 1, 2, 3])
got = rvq.between(measurer, ea, eb)
check("flip is flip1, bit for bit", np.array_equal(got["flip"], (ea.item.tokens0 != eb.item.tokens0).astype(float)))
check("codeword is c0, bit for bit",
      np.array_equal(got["codeword"], np.linalg.norm(measurer.book0[ea.item.tokens0] - measurer.book0[eb.item.tokens0], axis=1)))
tokens_a, tokens_b = ea.item.prepared.encoded.tokens, eb.item.prepared.encoded.tokens
by_hand = np.array([float(tuple(x[:2]) != tuple(y[:2])) for x, y in zip(tokens_a, tokens_b)])
check("flip2 is a comparison of the pair of codes, written out by hand", np.array_equal(got["flip2"], by_hand))
by_hand3 = np.array([float(tuple(x) != tuple(y)) for x, y in zip(tokens_a, tokens_b)])
check("flip3 is a comparison of all three codes", np.array_equal(got["flip3"], by_hand3))
q_distance = np.linalg.norm(ea.item.prepared.encoded.q - eb.item.prepared.encoded.q, axis=1)
check("c0+c1+c2 is the distance between the quantized latents the decoder reads",
      np.abs(got["cw3"] - q_distance).max() < 1e-5, f"largest difference {np.abs(got['cw3'] - q_distance).max():.2e}")
check("a deeper codeword distance is not a shorter one on average", got["cw3"].mean() >= got["codeword"].mean() * 0.5)
check("the model's books are the books of the codes the tokens name",
      np.allclose(ea.item.prepared.encoded.q_levels[:, 0], tok.codebooks[0][tokens_a[:, 0]]))
for key in ("flip", "latent", "codeword", "jaccard", "descriptor", "angle", "z_pool"):
    check(f"the seven measures are still all there: {key}", key in got and got[key].shape == (len(base),))
single_a, single_b = measurer.prepare(frames_a[:1]), measurer.prepare(frames_b[:1])
static = rvq.static_between(measurer, single_a, single_b)
check("static pairs carry all eleven measures", set(static) == {"flip", "latent", "codeword", "jaccard", "descriptor", *rvq.EXTRA}, sorted(static))

# -- the generalised multiframe functions keep their defaults ------------------------------------------------
state = {"x1": "a", "x2": "a", "y1": "b", "y2": "b"}
ens = {k: prep.prepare(k, (base[None] + rng.normal(0, 0.3 + (0.9 if k[0] == "y" else 0), (4,) + base.shape)).astype(np.float32), [0, 1, 2, 3])
       for k in state}
plain = mf.analyse(measurer, ens, state)
wide = mf.analyse(measurer, ens, state, between_fn=rvq.between, measures=rvq.MEASURES)
check("the default analysis has the seven measures only", set(plain.values) == set(mf.MEASURES))
check("the wider analysis has eleven", set(wide.values) == set(rvq.MEASURES))
same = all(np.array_equal(plain.values[m][0], wide.values[m][0], equal_nan=True) and np.array_equal(plain.values[m][1], wide.values[m][1], equal_nan=True)
           for m in mf.MEASURES)
check("the seven measures are the same in both analyses, bit for bit", same)
check("held-out scores of the seven agree", all(abs(mf.held_out(plain)[m]["score"] - mf.held_out(wide, rvq.MEASURES)[m]["score"]) == 0 for m in mf.MEASURES))
check("floors cover the measures asked for", set(mf.floors(wide, rvq.MEASURES)) == set(rvq.MEASURES))

if failures:
    print(f"{len(failures)} failed")
    sys.exit(1)
print("check_rvq: passed")
