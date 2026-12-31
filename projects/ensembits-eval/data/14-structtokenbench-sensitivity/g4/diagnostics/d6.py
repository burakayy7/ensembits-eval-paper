"""Does the experiment's E-L0-vec+S1 use the unweighted mean of the 2048 codebook rows
(rather than the residue-weighted mean the README defines)?"""
import sys, json, numpy as np
sys.path.insert(0, "/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/experiments/14-structtokenbench-sensitivity/g4")
import rederive as R
npz = np.load(R.NPZ); pairs = R.load_pairs()
SC = "/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/data/14-structtokenbench-sensitivity/scores/"
cb = npz["__codebook0"]
cands = {"unweighted codebook mean f32": cb.mean(0, dtype=np.float32),
         "unweighted codebook mean f64": cb.mean(0, dtype=np.float64).astype(np.float32)}
th = json.load(open(SC + "E-L0-vec+S1.json"))["splits"]
for tag, m in cands.items():
    nd = 0
    for split in sorted(pairs):
        for (index, k1, k2), ref in zip(pairs[split], th[split]["scores"]):
            s = R.nw_score(R.cont_sim(npz[f"{k1}__c0"] - m, npz[f"{k2}__c0"] - m).astype(np.int32))
            nd += (s != ref)
    print(f"E-L0-vec-S1  {tag:30s} differs from theirs on {nd:3d}/164")
# how big is that mean's distance from the residue-weighted one?
keys = [k for split in sorted(pairs) for _, k1, k2 in pairs[split] for k in (k1, k2)]
mw = R.residue_mean(npz, keys, "c0")[0]
print("max|unweighted - residue-weighted| =", float(np.abs(cb.mean(0) - mw).max()))
