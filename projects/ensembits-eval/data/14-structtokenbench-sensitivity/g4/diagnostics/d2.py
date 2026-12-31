"""Diagnostic only (my g4.json scores are unchanged): which plausible reading of the
README's S1 mean, if any, reproduces the experiment's own scores for the three rows
that disagree?  No file of the experiment's code is read."""
import sys, json, numpy as np, torch
sys.path.insert(0, "/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/experiments/14-structtokenbench-sensitivity/g4")
import rederive as R
npz = np.load(R.NPZ); pairs = R.load_pairs()
SC = "/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/data/14-structtokenbench-sensitivity/scores/"
keys = [k for split in sorted(pairs) for _, k1, k2 in pairs[split] for k in (k1, k2)]

def variants(suffix):
    stack = [npz[f"{k}__{suffix}"] for k in keys]
    cat32 = np.concatenate(stack, 0)
    out = {}
    out["f64_loop(mine)"] = R.residue_mean(npz, keys, suffix)[0]
    out["np_mean_f32_cat"] = cat32.mean(0, dtype=np.float32)
    out["np_mean_f64_cat"] = cat32.mean(0, dtype=np.float64).astype(np.float32)
    out["torch_mean_f32"] = torch.from_numpy(cat32).mean(0).numpy()
    out["mean_of_chain_means"] = np.stack([a.mean(0, dtype=np.float32) for a in stack]).mean(0, dtype=np.float32)
    return out

for name, their in [("E-L0-vec-S1", "E-L0-vec+S1"), ("E-RVQ2-S1", "E-RVQ2+S1"), ("E-RVQ3-S1", "E-RVQ3+S1")]:
    suffix = R.SETS[name][1]
    th = json.load(open(SC + their + ".json"))["splits"]
    for tag, m in variants(suffix).items():
        nd = 0
        for split in sorted(pairs):
            for (index, k1, k2), ref in zip(pairs[split], th[split]["scores"]):
                s = R.nw_score(R.cont_sim(npz[f"{k1}__{suffix}"] - m, npz[f"{k2}__{suffix}"] - m).astype(np.int32))
                nd += (s != ref)
        print(f"{name:12s} {tag:20s} differs from theirs on {nd:3d}/164")
