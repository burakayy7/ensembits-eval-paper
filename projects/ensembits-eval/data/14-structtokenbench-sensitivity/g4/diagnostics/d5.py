"""Hypothesis test: an S1 row whose centring promotes the float32 representation to
float64 (numpy: float32 array - float64 mean -> float64), so the cosine is computed in
float64 for the S1 rows only.  Diagnostic; my submitted scores are unchanged."""
import sys, json, numpy as np, torch
import torch.nn.functional as F
sys.path.insert(0, "/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/experiments/14-structtokenbench-sensitivity/g4")
import rederive as R
npz = np.load(R.NPZ); pairs = R.load_pairs()
SC = "/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/data/14-structtokenbench-sensitivity/scores/"
keys = [k for split in sorted(pairs) for _, k1, k2 in pairs[split] for k in (k1, k2)]

def sim64(v1, v2):
    a = F.normalize(torch.from_numpy(np.ascontiguousarray(v1, dtype=np.float64)), p=2, dim=-1)
    b = F.normalize(torch.from_numpy(np.ascontiguousarray(v2, dtype=np.float64)), p=2, dim=-1)
    return torch.matmul(a, b.T).numpy() * 100

for name, their in [("E-L0-vec-S1", "E-L0-vec+S1"), ("E-RVQ2-S1", "E-RVQ2+S1"),
                    ("E-RVQ3-S1", "E-RVQ3+S1"), ("E-latent-S1", "E-latent+S1")]:
    suffix = R.SETS[name][1]
    stack = [npz[f"{k}__{suffix}"].astype(np.float64) for k in keys]
    m64 = np.concatenate(stack, 0).mean(0)          # float64 mean, not cast down
    th = json.load(open(SC + their + ".json"))["splits"]
    nd = 0
    for split in sorted(pairs):
        for (index, k1, k2), ref in zip(pairs[split], th[split]["scores"]):
            s = R.nw_score(sim64(npz[f"{k1}__{suffix}"] - m64, npz[f"{k2}__{suffix}"] - m64).astype(np.int32))
            nd += (s != ref)
    print(f"{name:14s} float64 centring+cosine differs from theirs on {nd:3d}/164")
