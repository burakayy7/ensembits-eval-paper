"""Diagnostics on my own re-derivation only: how sensitive are the S1 rows to
(a) the dtype the centring mean is accumulated in, (b) counting a chain that occurs in
two pairs once or twice."""
import sys, json, numpy as np
sys.path.insert(0, "/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/experiments/14-structtokenbench-sensitivity/g4")
import rederive as R
npz = np.load(R.NPZ); pairs = R.load_pairs()
t = json.load(open(R.TARGETS))
# duplicate chains?
occ = {}
for split, blk in t["splits"].items():
    for p in blk["pairs"]:
        for side in (1, 2):
            occ.setdefault(p[f"pdb{side}"], []).append(f"{split}__{p['index']:03d}__{side}")
dups = {k: v for k, v in occ.items() if len(v) > 1}
print("unique pdb.chain:", len(occ), "of", sum(len(v) for v in occ.values()), "slots; duplicated:", len(dups))
print(list(dups.items())[:6])

keys = [k for split in sorted(pairs) for _, k1, k2 in pairs[split] for k in (k1, k2)]
ukeys = [v[0] for v in occ.values()]   # one slot per physical chain
cb = npz["__codebook0"]

def mean_variant(suffix, keyset, dtype, codebook=None):
    tot = None; n = 0
    for k in keyset:
        a = npz[f"{k}__{suffix}"]
        if codebook is not None: a = codebook[a[:, 0]]
        a = a.astype(dtype)
        tot = a.sum(0) if tot is None else tot + a.sum(0)
        n += a.shape[0]
    return (tot / n).astype(np.float32)

mine = json.load(open("/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/data/14-structtokenbench-sensitivity/g4/rederived_scores.json"))
for name, (kind, suffix, centred) in R.SETS.items():
    if not centred: continue
    base = mean_variant(suffix, keys, np.float64, cb if kind == "discrete" else None)
    alts = {"f32_accum": mean_variant(suffix, keys, np.float32, cb if kind == "discrete" else None),
            "unique_chains": mean_variant(suffix, ukeys, np.float64, cb if kind == "discrete" else None)}
    for tag, m in alts.items():
        ndiff = 0; worst = 0
        for split in sorted(pairs):
            for (index, k1, k2), ref in zip(pairs[split], mine[name][split]["scores"]):
                if kind == "discrete":
                    sim = R.codebook_sim(cb - m)
                    sub = sim.astype(np.int32).astype(np.int64)
                    a = npz[f"{k1}__tokens"][:, 0]; b = npz[f"{k2}__tokens"][:, 0]
                    s = R.nw_score(sub[np.ix_(a, b)])
                else:
                    s = R.nw_score(R.cont_sim(npz[f"{k1}__{suffix}"] - m, npz[f"{k2}__{suffix}"] - m).astype(np.int32))
                if s != ref: ndiff += 1; worst = max(worst, abs(s - ref) / max(1, abs(ref)))
        print(f"{name:14s} {tag:14s} mean max|d|={np.abs(m-base).max():.3e}  pairs differing {ndiff}/164 worst rel {worst:.2e}")
