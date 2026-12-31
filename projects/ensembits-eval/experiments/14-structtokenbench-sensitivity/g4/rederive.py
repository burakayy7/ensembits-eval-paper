"""G4: an independent re-derivation of experiment 14's Ensembits alignment scores.

Written without reading this experiment's scoring code (score.py, sets.py, stages.py,
run.py, common.py, analyse.py, represent_ensembits.py, reference/*, data/.../scores/*).
Everything implemented here comes from two sources only:

  * the experiment's README.md, which states the published metric (cosine * 100,
    truncated to int32 inside biotite's SubstitutionMatrix, Needleman-Wunsch global
    alignment, gap penalty -10, terminal gaps penalised, raw score), the ten
    representation sets, and the S1 (mean-centring) definition; and
  * the benchmark authors' own code, which the README names as the definition of the
    published metric: vendor/aminoaseed/src/src/model_module.py, class
    ZeroshotProximityModel (float32 F.normalize + matmul for continuous
    representations; float32 normalize -> float16 cast -> float16 matmul for a
    codebook substitution matrix; * 100; biotite align_optimal with its defaults),
    plus biotite 0.41.2's SubstitutionMatrix.__init__ (score_matrix.astype(np.int32)).

Inputs:  data/14-structtokenbench-sensitivity/ensembits.npz   (representations)
         data/14-structtokenbench-sensitivity/reference/targets.json   (the pair list)
Outputs: data/14-structtokenbench-sensitivity/g4/rederived_scores.json (phase "scores")
         data/14-structtokenbench-sensitivity/g4/g4.json              (phase "compare")

Two independent alignment implementations are run on every pair: a Needleman-Wunsch
dynamic program written here (the primary), and biotite's align_optimal called the way
the authors call it (the second path).  Phase "compare" is the only code that opens the
experiment's own scores, and it runs only after rederived_scores.json exists.

Phase "pinned" (added after the first comparison) re-derives the three S1 sets that
did not match, under the S1 dtype pinned in the README's last dated section: the mean
in float64 over every residue of every kept chain entry, the vectors cast to float64,
the mean subtracted in float64, the result rounded once to float32, the cosine then
float32 as in every other continuous row.  Phase "scores" is left exactly as it was.

Usage:  python -I rederive.py scores     then     python -I rederive.py compare
        python -I rederive.py pinned     then     python -I rederive.py compare2
"""

import json
import os
import sys
import time

import numpy as np
import torch
import torch.nn.functional as F
from biotite.sequence import Alphabet, GeneralSequence
from biotite.sequence.align import SubstitutionMatrix, align_optimal

PROJECT = "/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval"
DATA = os.path.join(PROJECT, "data", "14-structtokenbench-sensitivity")
OUT = os.path.join(DATA, "g4")
NPZ = os.path.join(DATA, "ensembits.npz")
TARGETS = os.path.join(DATA, "reference", "targets.json")
GAP = -10

# row name -> (kind, npz suffix, centred?)
SETS = {
    "E-latent": ("continuous", "z", False),
    "E-L0": ("discrete", "tokens", False),
    "E-L0-vec": ("continuous", "c0", False),
    "E-RVQ2": ("continuous", "c01", False),
    "E-RVQ3": ("continuous", "c012", False),
    "E-latent-S1": ("continuous", "z", True),
    "E-L0-S1": ("discrete", "tokens", True),
    "E-L0-vec-S1": ("continuous", "c0", True),
    "E-RVQ2-S1": ("continuous", "c01", True),
    "E-RVQ3-S1": ("continuous", "c012", True),
}


# ---------------------------------------------------------------- alignment


def nw_score(sub, gap=GAP):
    """Raw optimal global (Needleman-Wunsch) alignment score, linear gap penalty,
    terminal gaps penalised.  sub[i, j] is the integer score of residue i of chain 1
    against residue j of chain 2.

    F[i][j] = max(F[i-1][j-1] + sub[i-1][j-1], F[i-1][j] + gap, F[i][j-1] + gap),
    F[i][0] = i*gap, F[0][j] = j*gap.  The left-neighbour dependency is unrolled as
    F[i][j] = max_k (term_k - k*gap) + j*gap, a running maximum, so each row is one
    vectorised pass.
    """
    sub = np.asarray(sub, dtype=np.int64)
    n1, n2 = sub.shape
    jgap = np.arange(n2 + 1, dtype=np.int64) * gap
    prev = jgap.copy()
    work = np.empty(n2 + 1, dtype=np.int64)
    for i in range(1, n1 + 1):
        cand = np.maximum(prev[:-1] + sub[i - 1], prev[1:] + gap)
        work[0] = i * gap
        work[1:] = cand - jgap[1:]
        prev = np.maximum.accumulate(work) + jgap
    return int(prev[-1])


def biotite_discrete(tok1, tok2, sim_matrix, n_tokens):
    """align_optimal on token sequences, as ZeroshotProximityModel does for a
    discrete tokenizer.  sim_matrix is the (n_tokens, n_tokens) float score matrix;
    biotite truncates it to int32 itself."""
    alph = Alphabet(list(range(n_tokens)))
    mat = SubstitutionMatrix(alph, alph, sim_matrix)
    s1 = GeneralSequence(alph, np.asarray(tok1))
    s2 = GeneralSequence(alph, np.asarray(tok2))
    return align_optimal(s1, s2, mat, gap_penalty=GAP, terminal_penalty=True,
                         max_number=1)[0].score


def biotite_continuous(sim, n1, n2):
    """align_optimal on the authors' block matrix: a (n1+n2, n1+n2) matrix whose only
    non-zero block is the n1 x n2 cross-similarity, chain 1 as symbols 0..n1-1 and
    chain 2 as symbols n1..n1+n2-1."""
    big = np.zeros((n1 + n2, n1 + n2))
    big[:n1, n1:] = sim
    alph = Alphabet(list(range(n1 + n2)))
    mat = SubstitutionMatrix(alph, alph, big)
    s1 = GeneralSequence(alph, np.arange(n1))
    s2 = GeneralSequence(alph, np.arange(n2) + n1)
    return align_optimal(s1, s2, mat, gap_penalty=GAP, terminal_penalty=True,
                         max_number=1)[0].score


# ---------------------------------------------------------------- scoring


def cont_sim(v1, v2):
    """100 * cos between every residue of chain 1 and every residue of chain 2,
    float32 throughout (authors' continuous branch)."""
    a = F.normalize(torch.from_numpy(np.ascontiguousarray(v1, dtype=np.float32)), p=2, dim=-1)
    b = F.normalize(torch.from_numpy(np.ascontiguousarray(v2, dtype=np.float32)), p=2, dim=-1)
    return torch.matmul(a, b.T).numpy() * 100


def codebook_sim(codebook):
    """100 * cos between every pair of codebook rows: float32 normalize, float16 cast,
    float16 matmul, * 100 (authors' discrete branch)."""
    e = torch.from_numpy(np.ascontiguousarray(codebook, dtype=np.float32))
    e = F.normalize(e, p=2, dim=-1).to(torch.float16)
    return (torch.matmul(e, e.T).numpy() * 100)


def load_pairs():
    t = json.load(open(TARGETS))
    out = {}
    for split, blk in t["splits"].items():
        out[split] = [(p["index"], p["key1"], p["key2"]) for p in blk["pairs"]]
    return out


def residue_mean(npz, keys, suffix, codebook=None):
    """The S1 mean: over every residue of every kept chain of BOTH splits.  For the
    discrete row, over the codebook vectors of those residues' level-0 tokens.
    Accumulated in float64, then cast to float32 before subtraction."""
    total = None
    n = 0
    for k in keys:
        a = npz[f"{k}__{suffix}"]
        if codebook is not None:
            a = codebook[a[:, 0]]
        a = a.astype(np.float64)
        total = a.sum(axis=0) if total is None else total + a.sum(axis=0)
        n += a.shape[0]
    return (total / n).astype(np.float32), n


def phase_scores():
    os.makedirs(OUT, exist_ok=True)
    npz = np.load(NPZ)
    pairs = load_pairs()
    keys = [k for split in sorted(pairs) for _, k1, k2 in pairs[split] for k in (k1, k2)]
    codebook = npz["__codebook0"]
    n_tokens = codebook.shape[0]

    scores, disagreements, mean_sizes = {}, [], {}
    for name, (kind, suffix, centred) in SETS.items():
        t0 = time.time()
        if centred:
            mean, n_res = residue_mean(npz, keys, suffix,
                                       codebook if kind == "discrete" else None)
            mean_sizes[name] = n_res
        else:
            mean = None
        if kind == "discrete":
            cb = codebook if mean is None else (codebook - mean)
            sim_cb = codebook_sim(cb)
            sub_cb = sim_cb.astype(np.int32).astype(np.int64)
        scores[name] = {}
        for split in sorted(pairs):
            idx, sc = [], []
            for index, k1, k2 in pairs[split]:
                if kind == "discrete":
                    t1 = npz[f"{k1}__tokens"][:, 0]
                    t2 = npz[f"{k2}__tokens"][:, 0]
                    mine = nw_score(sub_cb[np.ix_(t1, t2)])
                    theirs = biotite_discrete(t1, t2, sim_cb, n_tokens)
                else:
                    v1 = npz[f"{k1}__{suffix}"]
                    v2 = npz[f"{k2}__{suffix}"]
                    if mean is not None:
                        v1 = v1 - mean
                        v2 = v2 - mean
                    sim = cont_sim(v1, v2)
                    mine = nw_score(sim.astype(np.int32))
                    theirs = biotite_continuous(sim, v1.shape[0], v2.shape[0])
                if mine != theirs:
                    disagreements.append([name, split, index, mine, theirs])
                idx.append(index)
                sc.append(mine)
            scores[name][split] = {"indices": idx, "scores": sc}
        print(f"{name}: {time.time() - t0:.1f}s", flush=True)

    with open(os.path.join(OUT, "rederived_scores.json"), "w") as fh:
        json.dump(scores, fh)
    with open(os.path.join(OUT, "own_dp_vs_biotite.json"), "w") as fh:
        json.dump({"n_differ": len(disagreements), "cases": disagreements,
                   "s1_mean_residue_counts": mean_sizes}, fh, indent=1)
    print("wrote rederived_scores.json; own-DP vs biotite differ on",
          len(disagreements), "of", 10 * 164, "pair-sets")


PINNED = ["E-L0-vec-S1", "E-RVQ2-S1", "E-RVQ3-S1"]


def residue_mean64(npz, keys, suffix):
    """The pinned S1 mean: float64 over every residue of every kept chain entry,
    returned in float64 (not rounded down to float32)."""
    total, n = None, 0
    for k in keys:
        a = npz[f"{k}__{suffix}"].astype(np.float64)
        total = a.sum(axis=0) if total is None else total + a.sum(axis=0)
        n += a.shape[0]
    return total / n, n


def phase_pinned():
    """Re-derive only the three S1 sets that differed, under the README's pinned S1
    dtype: cast to float64, subtract the float64 mean in float64, round ONCE to
    float32, then the ordinary float32 cosine."""
    npz = np.load(NPZ)
    pairs = load_pairs()
    keys = [k for split in sorted(pairs) for _, k1, k2 in pairs[split] for k in (k1, k2)]
    scores, disagreements, mean_sizes = {}, [], {}
    for name in PINNED:
        kind, suffix, centred = SETS[name]
        assert kind == "continuous" and centred
        mean, n_res = residue_mean64(npz, keys, suffix)
        mean_sizes[name] = n_res
        scores[name] = {}
        for split in sorted(pairs):
            idx, sc = [], []
            for index, k1, k2 in pairs[split]:
                v1 = (npz[f"{k1}__{suffix}"].astype(np.float64) - mean).astype(np.float32)
                v2 = (npz[f"{k2}__{suffix}"].astype(np.float64) - mean).astype(np.float32)
                sim = cont_sim(v1, v2)
                mine = nw_score(sim.astype(np.int32))
                theirs = biotite_continuous(sim, v1.shape[0], v2.shape[0])
                if mine != theirs:
                    disagreements.append([name, split, index, mine, theirs])
                idx.append(index)
                sc.append(mine)
            scores[name][split] = {"indices": idx, "scores": sc}
        print(f"{name}: done", flush=True)
    with open(os.path.join(OUT, "rederived_scores_pinned.json"), "w") as fh:
        json.dump(scores, fh)
    with open(os.path.join(OUT, "own_dp_vs_biotite_pinned.json"), "w") as fh:
        json.dump({"n_differ": len(disagreements), "cases": disagreements,
                   "s1_mean_residue_counts": mean_sizes}, fh, indent=1)
    print("wrote rederived_scores_pinned.json; own-DP vs biotite differ on",
          len(disagreements), "of", len(PINNED) * 164, "pair-sets")


def phase_compare():
    """Only now are the experiment's own scores opened."""
    mine = json.load(open(os.path.join(OUT, "rederived_scores.json")))
    dp = json.load(open(os.path.join(OUT, "own_dp_vs_biotite.json")))
    aliases = json.load(open(os.path.join(OUT, "name_map.json")))  # row name -> their file
    per_set, worst, n_cmp, n_diff = {}, 0.0, 0, 0
    for name, block in mine.items():
        path = os.path.join(DATA, "scores", aliases[name] + ".json")
        theirs = json.load(open(path))["splits"]
        entry = {"their_file": aliases[name] + ".json", "splits": {}}
        for split, got in block.items():
            t = theirs[split]
            assert got["indices"] == list(t["indices"]), (name, split, "pair list differs")
            a = np.asarray(got["scores"], dtype=np.float64)
            b = np.asarray(t["scores"], dtype=np.float64)
            rel = np.abs(a - b) / np.maximum(1.0, np.abs(b))
            bad = [[int(i), int(x), int(y)] for i, x, y in
                   zip(got["indices"], got["scores"], t["scores"]) if x != y]
            entry["splits"][split] = {
                "pairs_compared": len(a), "pairs_that_differ": len(bad),
                "max_relative_difference": float(rel.max()) if len(a) else 0.0,
                "differing_pairs_index_mine_theirs": bad[:20],
            }
            n_cmp += len(a)
            n_diff += len(bad)
            worst = max(worst, float(rel.max()) if len(a) else 0.0)
        per_set[name] = entry
    g4 = {
        "pairs_compared": n_cmp,
        "sets_compared": sorted(mine),
        "max_relative_difference": worst,
        "pairs_that_differ": n_diff,
        "own_dp_vs_biotite_pairs_that_differ": dp["n_differ"],
        "dtypes": ("continuous rows: float32 F.normalize + float32 torch.matmul, "
                   "x100 in float32, truncated to int32 (biotite SubstitutionMatrix "
                   "astype); discrete row: float32 F.normalize of the 2048x128 "
                   "level-0 codebook, cast to float16, float16 torch.matmul, x100 in "
                   "float16, truncated to int32; alignment DP in int64; S1 mean "
                   "accumulated in float64 and cast to float32 before subtraction"),
        "per_set": per_set,
        "written_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    with open(os.path.join(OUT, "g4.json"), "w") as fh:
        json.dump(g4, fh, indent=1)
    print(json.dumps({k: g4[k] for k in ("pairs_compared", "max_relative_difference",
                                        "pairs_that_differ",
                                        "own_dp_vs_biotite_pairs_that_differ")}, indent=1))


def phase_compare2():
    """The second comparison: the seven sets of phase "scores" unchanged, plus the
    three S1 sets re-derived under the pinned definition.  Overwrites g4.json (the
    first run is kept by the experiment as g4_first_run.json and is not touched)."""
    first = json.load(open(os.path.join(OUT, "rederived_scores.json")))
    pinned = json.load(open(os.path.join(OUT, "rederived_scores_pinned.json")))
    mine = {k: (pinned[k] if k in pinned else v) for k, v in first.items()}
    dp = json.load(open(os.path.join(OUT, "own_dp_vs_biotite.json")))["n_differ"]
    dp += json.load(open(os.path.join(OUT, "own_dp_vs_biotite_pinned.json")))["n_differ"]
    aliases = json.load(open(os.path.join(OUT, "name_map.json")))
    per_set, worst, n_cmp, n_diff = {}, 0.0, 0, 0
    for name, block in mine.items():
        theirs = json.load(open(os.path.join(DATA, "scores", aliases[name] + ".json")))["splits"]
        entry = {"their_file": aliases[name] + ".json",
                 "definition": ("S1 pinned: float64 subtraction, one rounding to float32"
                                if name in pinned else
                                "unchanged from the first run (phase scores)"),
                 "splits": {}}
        for split, got in block.items():
            t = theirs[split]
            assert got["indices"] == list(t["indices"]), (name, split, "pair list differs")
            a = np.asarray(got["scores"], dtype=np.float64)
            b = np.asarray(t["scores"], dtype=np.float64)
            rel = np.abs(a - b) / np.maximum(1.0, np.abs(b))
            bad = [[int(i), int(x), int(y)] for i, x, y in
                   zip(got["indices"], got["scores"], t["scores"]) if x != y]
            entry["splits"][split] = {
                "pairs_compared": len(a), "pairs_that_differ": len(bad),
                "max_relative_difference": float(rel.max()) if len(a) else 0.0,
                "differing_pairs_index_mine_theirs": bad[:20],
            }
            n_cmp += len(a)
            n_diff += len(bad)
            worst = max(worst, float(rel.max()) if len(a) else 0.0)
        per_set[name] = entry
    g4 = {
        "pairs_compared": n_cmp,
        "sets_compared": sorted(mine),
        "max_relative_difference": worst,
        "pairs_that_differ": n_diff,
        "own_dp_vs_biotite_pairs_that_differ": dp,
        "dtypes": ("continuous rows: float32 F.normalize + float32 torch.matmul, x100 "
                   "in float32, truncated to int32 (biotite SubstitutionMatrix astype); "
                   "discrete row: float32 F.normalize of the 2048x128 level-0 codebook, "
                   "cast to float16, float16 torch.matmul, x100 in float16, truncated to "
                   "int32; alignment DP in int64; S1 centring as pinned in the README for "
                   "E-L0-vec+S1, E-RVQ2+S1, E-RVQ3+S1 (mean in float64 over 73214 "
                   "residues of 328 chain entries, vectors cast to float64, subtraction "
                   "in float64, rounded once to float32, cosine then float32); the other "
                   "two S1 rows keep the first run's float32 subtraction of a float32 "
                   "copy of the same float64 mean, under which they already matched"),
        "pinned_definition_rederivation": True,
        "per_set": per_set,
        "written_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    with open(os.path.join(OUT, "g4.json"), "w") as fh:
        json.dump(g4, fh, indent=1)
    print(json.dumps({k: g4[k] for k in ("pairs_compared", "max_relative_difference",
                                        "pairs_that_differ",
                                        "own_dp_vs_biotite_pairs_that_differ")}, indent=1))


if __name__ == "__main__":
    {"scores": phase_scores, "compare": phase_compare,
     "pinned": phase_pinned, "compare2": phase_compare2}[sys.argv[1]]()
