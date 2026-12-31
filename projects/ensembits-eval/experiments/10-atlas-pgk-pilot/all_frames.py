"""Experiment 10, correction (README note 8): the same-state floors over ALL the frames of the ATLAS chain, against BOTH implicit states.

    python -I all_frames.py

The registered reading of experiment 10 scores ten frames per replica against experiment 08's implicit CLOSED replicas. Two things in
that reading were found wrong or thin afterwards: the ATLAS chain starts from an open-like structure (start_check.py), so the like-for-like
implicit reference is the OPEN state; and ten frames per replica (the first of them the shared start frame) say little about a floor that
is only 0.007 wide in the headline cell. Nothing registered is changed or re-scored. This script adds a second reading, run with experiment
10's own code (`run.py`'s `pair_set`, `summarise` helpers, the same `Preparer`, `Measurer` and pinned checkpoint, CPU):

  ATLAS 2wzb_A, frames 1..1000 (the start frame is left out), in disjoint, evenly spread sets that between them use every frame once:
      P = 10: {k + 100 j : j = 0..9}, k = 1..100     (100 sets)
      P = 5 : {k + 200 j : j = 0..4}, k = 1..200     (200 sets)
      P = 1 : every frame 1..1000                     (1000 sets)
  Implicit PGK (experiment 08, 100 frames per replica), open AND closed, the same idea:
      P = 10: {k + 10 j}, k = 0..9 ; P = 5: {k + 20 j}, k = 0..19 ; P = 1: every frame 0..99
Each set gives three replica-pair floors per measure (mean over residues); a set's floor is their mean. The cell is read as the
median and range over sets, and as experiment 10's three-against-three label on the per-pair means (mean over sets).

Gates, before anything is stored: (1) ATLAS registered frames, scored here, reproduce experiment 10's stored resolved pair floors;
(2) the implicit registered frames reproduce experiment 09's stored pair floors, open and closed. Both must be exact to 1e-6.
No p-value is claimed: sets share replicas and frames; the implicit side has 10 sets at P = 10.

Writes results/10-atlas-pgk-pilot/all_frames_floors.json (the summary and what it came from) and all_frames_floors.csv (every set).
"""
from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
E09 = PROJECT / "experiments" / "09-arxiv-closure"
OUT = PROJECT / "results" / "10-atlas-pgk-pilot"
ATLAS = PROJECT / "data" / "09-arxiv-closure" / "atlas"
CHAIN = "2wzb_A"
PAIRS = ("r1-r2", "r1-r3", "r2-r3")
GATE = 1e-6
sys.path.insert(0, str(PROJECT))

from ensembits_eval import baselines, frames, model, multiframe as mf, rvq, vendor  # noqa: E402


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def label_of(a: np.ndarray, b: np.ndarray) -> str:
    """Experiment 10's rule: `below` = all three of a smaller than all three of b."""
    return "above" if a.min() > b.max() else "below" if a.max() < b.min() else "overlapping"


def main() -> int:
    r10 = load_module("e10_run", HERE / "run.py")
    c09 = load_module("e10b_c09_common", E09 / "common.py")
    p1 = load_module("e10b_c09_part1", E09 / "part1.py")
    measures = r10.LABELLED
    measurer = baselines.Measurer(model.Tokenizer("cpu"))
    prep = mf.Preparer(measurer)
    began = time.time()

    # ---- ATLAS frames: every frame of the three replicas, N/CA/C, the resolved residues exactly as experiment 10 keeps them ----
    import mdtraj as md
    raw = ATLAS / CHAIN / "raw"
    full = {}
    for k in (1, 2, 3):
        t = md.load_xtc(str(raw / f"{CHAIN}_R{k}.xtc"), top=str(raw / f"{CHAIN}.pdb"))
        sel = np.array([[{a.name: a.index for a in r.atoms}[n] for n in ("N", "CA", "C")] for r in t.topology.residues])
        full[k] = (t.xyz[:, sel, :] * 10.0).astype(np.float32)
        assert t.n_frames == 1001
    keep, modelled = r10.resolved_mask()
    atlas = {k: np.ascontiguousarray(full[k][:, keep]) for k in (1, 2, 3)}

    def floors_of(arrays: dict, key: str, indices: list) -> dict:
        prepared = {k: prep.prepare(f"{key}/r{k}", arrays[k], indices) for k in (1, 2, 3)}
        pairs = r10.pair_set(rvq, measurer, prepared)
        return {pair: {m: float(np.nanmean(v[m])) for m in measures} for pair, v in pairs.items()}

    # ---- gate 1 ----
    stored = json.loads((OUT / "atlas_pgk_pilot.result.json").read_text())
    z = np.load(ATLAS / CHAIN / "frames.npz", allow_pickle=False)
    registered = json.loads(str(z["frame_indices"]))["replicas"]
    g1 = 0.0
    for name in ("P5", "P10"):
        prepared = {k: prep.prepare(f"gate/atlas/r{k}", atlas[k], registered[f"r{k}"][name]) for k in (1, 2, 3)}
        got = {pair: {m: float(np.nanmean(v[m])) for m in measures} for pair, v in r10.pair_set(rvq, measurer, prepared).items()}
        for pair in got:
            for m in measures:
                g1 = max(g1, abs(got[pair][m] - stored["atlas"]["resolved"][name]["pair_floors"][pair][m]))
    print(f"gate 1: ATLAS registered-frame pair floors against experiment 10's stored ones, worst difference {g1:.2e}", flush=True)
    if g1 > GATE:
        raise SystemExit("gate 1 failed")

    # ---- gate 2 ----
    ensembles, trajectories, _, status = p1.load_protein(c09, "pgk")
    implicit = {s: {k: trajectories[(s, k)] for k in (1, 2, 3)} for s in ("open", "closed")}
    choices = {key: mf.frame_choices(t) for key, t in trajectories.items()}
    stored09 = c09.read(c09.OUT / "rvq_md_scores.result.json")["proteins"]["pgk"]["choices"]
    g2 = 0.0
    for state, offset in (("open", 0), ("closed", 3)):
        for name in ("P5", "P10"):
            prepared = {k: prep.prepare(f"gate/{state}/r{k}", implicit[state][k], choices[(state, k)][name]) for k in (1, 2, 3)}
            pairs = r10.pair_set(rvq, measurer, prepared)
            for j, pair in enumerate(sorted(pairs)):
                for m in measures:
                    g2 = max(g2, abs(float(np.nanmean(pairs[pair][m])) - stored09[name]["floors"][m]["same_pair_means"][offset + j]))
    print(f"gate 2: implicit registered-frame pair floors against experiment 09's stored ones (open and closed), worst difference {g2:.2e}", flush=True)
    if g2 > GATE:
        raise SystemExit("gate 2 failed")

    # ---- the sets ----
    spec = {"atlas": {"source": atlas, "key": "all/atlas", "n": 1001,
                      "sets": {"P10": [[k + 100 * j for j in range(10)] for k in range(1, 101)],
                               "P5": [[k + 200 * j for j in range(5)] for k in range(1, 201)],
                               "P1": [[f] for f in range(1, 1001)]}}}
    for state in ("open", "closed"):
        spec[f"implicit_{state}"] = {"source": implicit[state], "key": f"all/{state}",
                                     "sets": {"P10": [[k + 10 * j for j in range(10)] for k in range(10)],
                                              "P5": [[k + 20 * j for j in range(5)] for k in range(20)],
                                              "P1": [[f] for f in range(100)]}}
    for name, s in spec.items():
        for level, sets in s["sets"].items():
            used = sorted(f for one in sets for f in one)
            assert used == (list(range(1, 1001)) if name == "atlas" else list(range(100))), f"{name} {level}: the sets do not use every frame once"
    rows, got = [], {name: {} for name in spec}
    for name, s in spec.items():
        for level, sets in s["sets"].items():
            got[name][level] = [floors_of(s["source"], s["key"], idx) for idx in sets]
            for i, (idx, pf) in enumerate(zip(sets, got[name][level])):
                row = {"source": name, "P": level, "set": i, "frames": " ".join(map(str, idx))}
                for m in measures:
                    for pair in PAIRS:
                        row[f"{m}_{pair}"] = round(pf[pair][m], 6)
                rows.append(row)
            print(f"  {name} {level}: {len(sets)} sets ({time.time() - began:.0f} s)", flush=True)

    # ---- the reading ----
    def setfloor(sets, m):
        return np.array([np.mean([s[p][m] for p in PAIRS]) for s in sets])

    def pairmeans(sets, m):
        return np.array([np.mean([s[p][m] for s in sets]) for p in PAIRS])

    cells = {}
    for level in ("P10", "P5", "P1"):
        for m in measures:
            a, o, c = (setfloor(got[n][level], m) for n in ("atlas", "implicit_open", "implicit_closed"))
            pa, po, pc = (pairmeans(got[n][level], m) for n in ("atlas", "implicit_open", "implicit_closed"))
            cells[f"{level}:{m}"] = {
                "atlas": {"median": float(np.median(a)), "min": float(a.min()), "max": float(a.max()), "sets": int(len(a)), "pair_means": pa.tolist()},
                "implicit_open": {"median": float(np.median(o)), "min": float(o.min()), "max": float(o.max()), "sets": int(len(o)), "pair_means": po.tolist()},
                "implicit_closed": {"median": float(np.median(c)), "min": float(c.min()), "max": float(c.max()), "sets": int(len(c)), "pair_means": pc.tolist()},
                "ratio_atlas_over_open": float(np.median(a) / np.median(o)), "ratio_atlas_over_closed": float(np.median(a) / np.median(c)),
                "ratio_open_over_closed_implicit": float(np.median(o) / np.median(c)),
                "label_vs_open": label_of(pa, po), "label_vs_closed": label_of(pa, pc),
                "share_of_atlas_sets_below_lowest_open_set": float(np.mean(a < o.min())), "share_below_open_median": float(np.mean(a < np.median(o))),
                "share_of_atlas_sets_below_lowest_closed_set": float(np.mean(a < c.min())), "share_below_closed_median": float(np.mean(a < np.median(c)))}
    decile = {m: [float(np.median(setfloor(got["atlas"]["P1"], m)[i:i + 100])) for i in range(0, 1000, 100)] for m in ("flip", "latent")}

    me = Path(__file__)
    result = {"experiment": "10-atlas-pgk-pilot", "stage": "all_frames_correction", "env": frames.env_digest(PROJECT), "model": vendor.model(), "device": "cpu",
              "ensembles": [ensembles["open"].cite(), ensembles["closed"].cite()], "implicit_reference_status": status,
              "no_frames_because_for_atlas": "the ATLAS trajectories are not sealed ensembles of this platform; their hashes are in data/09-arxiv-closure/atlas/atlas_download_manifest.json",
              "script_sha256": sha(me), "run_py_sha256": sha(HERE / "run.py"), "readme_sha256_above_the_changes_heading": stored["readme_sha256_above_the_changes_heading"],
              "chain": CHAIN, "residues": {"resolved": int(keep.sum()), "modelled_numbers": modelled},
              "gates": {"atlas_registered_frames_worst_difference": g1, "implicit_registered_frames_worst_difference": g2, "limit": GATE},
              "design": {"atlas": "frames 1..1000, disjoint evenly spread sets, every frame once: P10 {k+100j}, P5 {k+200j}, P1 each frame",
                         "implicit": "frames 0..99 of experiment 08's replicas, open and closed: P10 {k+10j}, P5 {k+20j}, P1 each frame"},
              "cells": cells, "atlas_P1_floor_by_100ns_decile": decile,
              "not_shown": "no p-value: sets share replicas and frames; 10 implicit sets at P=10; implicit sets span 0.2 ns, ATLAS sets span 100 ns"}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "all_frames_floors.json").write_text(json.dumps(result, indent=1) + "\n")
    with open(OUT / "all_frames_floors.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote results/10-atlas-pgk-pilot/all_frames_floors.json and .csv ({len(rows)} sets, {time.time() - began:.0f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
