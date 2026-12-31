"""Last diagnostic: two more candidate constructions of the S1 mean for the c0 row
(counts-weighted over the codebook, float32 and float64), and the reverse-split order."""
import sys, json, numpy as np
sys.path.insert(0, "/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/experiments/14-structtokenbench-sensitivity/g4")
import rederive as R
npz = np.load(R.NPZ); pairs = R.load_pairs()
SC = "/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/data/14-structtokenbench-sensitivity/scores/"
keys = [k for split in sorted(pairs) for _, k1, k2 in pairs[split] for k in (k1, k2)]
rkeys = [k for split in sorted(pairs, reverse=True) for _, k1, k2 in pairs[split] for k in (k1, k2)]
cb = npz["__codebook0"]
# c0 is exactly the codebook row?
same = all(np.array_equal(npz[f"{k}__c0"], cb[npz[f"{k}__tokens"][:, 0]]) for k in keys)
print("c0 == codebook0[token0] exactly for every chain:", same)
toks = np.concatenate([npz[f"{k}__tokens"][:, 0] for k in keys])
counts = np.bincount(toks, minlength=cb.shape[0]).astype(np.float64)
cands = {
  "counts@cb f64": ((counts @ cb.astype(np.float64)) / counts.sum()).astype(np.float32),
  "counts@cb f32": ((counts.astype(np.float32) @ cb) / np.float32(counts.sum())).astype(np.float32),
  "f32 loop rev-order": None,
}
tot = np.zeros(128, np.float32); n = 0
for k in rkeys:
    a = npz[f"{k}__c0"]; tot = tot + a.sum(0, dtype=np.float32); n += a.shape[0]
cands["f32 loop rev-order"] = tot / np.float32(n)
th = json.load(open(SC + "E-L0-vec+S1.json"))["splits"]
for tag, m in cands.items():
    nd = 0
    for split in sorted(pairs):
        for (index, k1, k2), ref in zip(pairs[split], th[split]["scores"]):
            s = R.nw_score(R.cont_sim(npz[f"{k1}__c0"] - m, npz[f"{k2}__c0"] - m).astype(np.int32))
            nd += (s != ref)
    print(f"E-L0-vec-S1  {tag:20s} differs from theirs on {nd:3d}/164")
