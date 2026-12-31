"""Diagnostic: (a) how close the centred cosines sit to integer boundaries, per row;
(b) what the disagreement does to the reported quantity, Spearman rho."""
import sys, json, numpy as np
from scipy.stats import spearmanr
sys.path.insert(0, "/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/experiments/14-structtokenbench-sensitivity/g4")
import rederive as R
npz = np.load(R.NPZ); pairs = R.load_pairs(); tg = json.load(open(R.TARGETS))
keys = [k for split in sorted(pairs) for _, k1, k2 in pairs[split] for k in (k1, k2)]
print("--- fraction of 100*cos entries within 1e-4 of an integer (3 pairs per row) ---")
for name, (kind, suffix, centred) in R.SETS.items():
    if kind != "continuous": continue
    m = R.residue_mean(npz, keys, suffix)[0] if centred else 0.0
    fr = []
    for index, k1, k2 in pairs["fold_switching"][:3]:
        s = R.cont_sim(npz[f"{k1}__{suffix}"] - m, npz[f"{k2}__{suffix}"] - m)
        d = np.abs(s - np.rint(s))
        fr.append(float((d < 1e-4).mean()))
    print(f"{name:14s} {np.mean(fr):.4f}")

print("--- Spearman rho from my scores vs from theirs ---")
mine = json.load(open("/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/data/14-structtokenbench-sensitivity/g4/rederived_scores.json"))
SC = "/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/data/14-structtokenbench-sensitivity/scores/"
nm = json.load(open("/Users/burakayyorgun/Documents/gitclones/simulations/projects/ensembits-eval/data/14-structtokenbench-sensitivity/g4/name_map.json"))
tm = {sp: {p["index"]: p["tm_score"] for p in blk["pairs"]} for sp, blk in tg["splits"].items()}
for name in mine:
    th = json.load(open(SC + nm[name] + ".json"))["splits"]
    for split in sorted(pairs):
        idx = mine[name][split]["indices"]
        y = [tm[split][i] for i in idx]
        a = spearmanr(mine[name][split]["scores"], y).statistic
        b = spearmanr(th[split]["scores"], y).statistic
        print(f"{name:14s} {split:15s} mine {a:+.6f}  theirs {b:+.6f}  d {a-b:+.2e}")
