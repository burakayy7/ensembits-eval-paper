"""Part 3: how big is the same-state floor in explicit solvent? ATLAS replicas, no new simulation.

    python -I run.py atlas       # floors at P = 1, 5, 10 between the three 100 ns replicas of each chain, and their correlation with the RMSF

ATLAS (explicit-solvent MD of single chains, three replicas of 100 ns each) was downloaded by `atlas_prep/`, which chose the chains
by a rule that uses only metadata and wrote `frames.npz` for each: N, CA, C of the frames the README names, and each replica's
per-residue C-alpha RMSF over every frame. Nothing here simulates; nothing re-measures a trajectory.
"""

from __future__ import annotations

import time
from itertools import combinations

import numpy as np
from scipy.stats import spearmanr

FLOOR_MEASURES = ("flip", "flip3", "latent", "z_pool", "jaccard")
EXTRA_MEASURES = ("codeword", "cw3", "descriptor")
LEVELS = (("P1", 1), ("P5", 5), ("P10", 10))
TRIM = 5
MIN_RESIDUES_FOR_RHO = 30


def chains(C) -> list:
    listing = C.read(C.HERE / "atlas_prep" / "chains.json")
    return listing["chains"] if isinstance(listing, dict) else listing


def frames_of(C, chain: str) -> dict:
    z = np.load(C.DATA / "atlas" / chain / "frames.npz", allow_pickle=False)
    return {k: z[k] for k in z.files}


def floors_for_chain(C, measurer, prep, chain: str):
    from ensembits_eval import rvq

    z = frames_of(C, chain)
    out = {"chain": chain, "levels": {}}
    rmsf = np.mean([z[f"rmsf_r{k}"] for k in (1, 2, 3)], axis=0)
    for name, p in LEVELS:
        ens = {}
        for k in (1, 2, 3):
            array = z[f"r{k}"] if name == "P10" else z[f"r{k}_p{p}"]
            if array.shape[0] != p:
                raise SystemExit(f"{chain} r{k}: {array.shape[0]} frames for {name}")
            ens[f"r{k}"] = prep.prepare(f"atlas/{chain}/r{k}/{name}", array, list(range(p)))
        per_pair = {}
        for a, b in combinations(ens, 2):
            per_pair[f"{a}-{b}"] = rvq.between(measurer, ens[a], ens[b])
        cell = {"floor": {}, "residue_mean": {}}
        for m in FLOOR_MEASURES + EXTRA_MEASURES:
            stack = np.array([v[m] for v in per_pair.values()])             # (3, L)
            cell["floor"][m] = float(np.nanmean(stack))
            cell["residue_mean"][m] = np.nanmean(stack, axis=0)
        tokens = np.concatenate([e.item.tokens0 for e in ens.values()])
        usage = np.unique(tokens, return_counts=True)[1] / len(tokens)
        cell["chance_flip"] = float(1.0 - (usage ** 2).sum())
        cell["pair_floors"] = {pair: {m: float(np.nanmean(v[m])) for m in FLOOR_MEASURES} for pair, v in per_pair.items()}
        out["levels"][name] = cell
    n = len(rmsf)
    keep = np.zeros(n, bool)
    keep[TRIM:n - TRIM] = True
    out["rmsf"] = {"residues": int(n), "mean_A": float(rmsf.mean()), "rho": {}}
    for name, _ in LEVELS:
        for m in FLOOR_MEASURES:
            v = out["levels"][name]["residue_mean"][m]
            ok = keep & np.isfinite(v) & np.isfinite(rmsf)
            if ok.sum() >= MIN_RESIDUES_FOR_RHO and np.ptp(v[ok]) > 0:
                rho, p_value = spearmanr(v[ok], rmsf[ok])
                out["rmsf"]["rho"][f"{name}:{m}"] = {"rho": float(rho), "p": float(p_value), "residues": int(ok.sum())}
            else:
                out["rmsf"]["rho"][f"{name}:{m}"] = None
    for name, _ in LEVELS:
        out["levels"][name].pop("residue_mean")                          # arrays are not stored; the correlation above is
    return out


def md_floors(C) -> dict:
    """The same floors in the five implicit-solvent MD proteins: the mean over the six same-state pairs, per protein, from this
    experiment's own scores (which reproduced experiments 05 and 08 to 1e-6)."""
    scores = C.read(C.OUT / "rvq_md_scores.result.json")["proteins"]
    out = {}
    for key, protein in scores.items():
        out[key] = {name: {m: protein["choices"][name]["floors"][m]["same_mean"] for m in FLOOR_MEASURES} for name, _ in LEVELS}
    return out


def position(value: float, low: float, high: float) -> str:
    return "below" if value < low else "above" if value > high else "within"


def summary(C, results: dict, md: dict) -> dict:
    from ensembits_eval import stats
    out = {"chains": len(results), "floors": {}, "rmsf": {}, "p_trend": {}}
    for name, _ in LEVELS:
        for m in FLOOR_MEASURES:
            v = np.array([r["levels"][name]["floor"][m] for r in results.values()])
            mdv = np.array([md[k][name][m] for k in md])
            out["floors"][f"{name}:{m}"] = {
                "median": float(np.median(v)), "q1": float(np.percentile(v, 25)), "q3": float(np.percentile(v, 75)), "min": float(v.min()), "max": float(v.max()),
                "md_min": float(mdv.min()), "md_max": float(mdv.max()), "md_median": float(np.median(mdv)),
                "median_against_md_range": position(float(np.median(v)), float(mdv.min()), float(mdv.max())),
                "chains_below_md_min": int((v < mdv.min()).sum()), "chains_above_md_max": int((v > mdv.max()).sum())}
        out["floors"][f"{name}:chance_flip"] = {"median": float(np.median([r["levels"][name]["chance_flip"] for r in results.values()]))}
    for m in FLOOR_MEASURES:
        fall = [r["levels"]["P10"]["floor"][m] < r["levels"]["P1"]["floor"][m] for r in results.values()]
        out["p_trend"][m] = {"chains_where_the_floor_falls_from_P1_to_P10": int(sum(fall)), "of": len(fall)}
    for name, _ in LEVELS:
        for m in FLOOR_MEASURES:
            rhos = np.array([r["rmsf"]["rho"][f"{name}:{m}"]["rho"] for r in results.values() if r["rmsf"]["rho"].get(f"{name}:{m}")])
            if len(rhos):
                test = stats.sign_flip_p(rhos, two_sided=True)
                out["rmsf"][f"{name}:{m}"] = {"chains": int(len(rhos)), "median_rho": float(np.median(rhos)), "q1": float(np.percentile(rhos, 25)),
                                              "q3": float(np.percentile(rhos, 75)), "chains_positive": int((rhos > 0).sum()),
                                              "chains_at_least_0.3": int((rhos >= 0.3).sum()), "sign_flip_p": test["p"], "exact": test["exact"]}
    return out


def run(C):
    from ensembits_eval import baselines, frames, model, multiframe as mf, rvq, vendor

    C.check_frozen()
    if not (C.HERE / "atlas_prep" / "chains.json").exists() or not any((C.DATA / "atlas").glob("*/frames.npz")):
        C.write(C.OUT / "atlas_floors.result.json", {
            "experiment": C.NAME, "stage": "atlas", "status": "not done", "ensembles": [], "readme_sha256": C.sha(C.frozen_text()),
            "reason": "no ATLAS trajectories were in hand: the host's robots.txt disallows the agent that prepared this step, so nothing was fetched "
                      "and no chain was chosen (atlas_prep/README.md section 1). No floor was computed; no sentence of the report rests on this part.",
            "no_frames_because": "nothing was fetched"})
        print("atlas: not done (no frames); wrote atlas_floors.result.json saying so")
        return 0
    C.check_set("atlas")
    tok = model.Tokenizer("cpu")
    measurer = baselines.Measurer(tok)
    prep = mf.Preparer(measurer)
    listing = chains(C)
    results, began = {}, time.time()
    for n, entry in enumerate(listing, 1):
        chain = entry["chain"] if isinstance(entry, dict) else entry
        results[chain] = floors_for_chain(C, measurer, prep, chain)
        f = results[chain]["levels"]["P10"]["floor"]
        print(f"[{n}/{len(listing)}] {chain}: P10 floors " + "  ".join(f"{m} {f[m]:.3f}" for m in FLOOR_MEASURES) + f"  ({time.time() - began:.0f} s)", flush=True)
    md = md_floors(C)
    s = summary(C, results, md)
    C.write(C.OUT / "atlas_floors.result.json", {
        "experiment": C.NAME, "stage": "atlas", "env": frames.env_digest(C.PROJECT), "model": vendor.model(), "device": "cpu", "ensembles": [],
        "no_frames_because": "ATLAS trajectories (DSIMB, explicit solvent) are not sealed ensembles of this platform; their files and hashes are in atlas_prep/README.md",
        "readme_sha256": C.sha(C.frozen_text()), "atlas_prep_readme_sha256": C.sha(C.HERE / "atlas_prep" / "README.md"),
        "summary": s, "md_floors_five_proteins": md, "chains": results})
    rows = []
    for chain, r in results.items():
        for name, _ in LEVELS:
            row = {"chain": chain, "frames": name, "chance_flip": r["levels"][name]["chance_flip"]}
            row.update({f"floor_{m}": v for m, v in r["levels"][name]["floor"].items()})
            row.update({f"rho_rmsf_{m}": (r["rmsf"]["rho"].get(f"{name}:{m}") or {}).get("rho") for m in FLOOR_MEASURES})
            rows.append(row)
    C.write_csv(C.OUT / "atlas_floors.csv", rows)
    C.write_csv(C.OUT / "atlas_summary.csv", [{"quantity": k, **v} for k, v in {**s["floors"], **s["rmsf"]}.items()])
    return 0
