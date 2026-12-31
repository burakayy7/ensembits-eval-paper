"""Experiment 12, a check that was not registered: how close does the protein come to its own periodic image?

    .venvs/ensembits-eval/bin/python -I experiments/12-adk-explicit-validation/image_check.py

Why it exists. The boxes were sized per structure (a rhombic dodecahedron with 1.0 nm of water around the start structure), so the closed state's box is smaller than the
open state's. Once apo 1AKE opens, nothing in the registered gates asked whether it still fits: C1, C2, R3 and the independent recomputation all look at the protein or at
the box volume, not at the distance between the protein and its image. This script asks, for every saved frame of every replica.

What it measures. Heavy atoms of the protein only (the dataset XTC has no solvent), whole molecules as written (the frames are not wrapped). For each frame, the shortest
distance between any heavy atom and any heavy atom of one of the 26 first-neighbour images (the lattice vectors of the frame's own box, so the NPT box change is followed).
The OpenMM dodecahedron vectors are a reduced basis, so the first neighbours contain the nearest image; `--verify` re-does 200 frames per replica against all 124 shifts of
-2..2 and refuses to write if any differs. The nonbonded cutoff of the runner is 1.0 nm, so a distance under 1.0 nm is a frame in which the protein can interact directly
with its own image. It reads `data/12-adk-explicit-validation/dataset/` (the XTC and PDB of each replica, and `<replica>_frames.tsv`) and writes
`results/12-adk-explicit-validation/image_check.result.json`. It changes no score and is not part of the code frozen by `run.py freezedata`.
"""
from __future__ import annotations

import csv
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import mdtraj as md
import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
sys.path.insert(0, str(PROJECT))
DATASET = PROJECT / "data" / "12-adk-explicit-validation" / "dataset"
OUT = PROJECT / "results" / "12-adk-explicit-validation" / "image_check.result.json"
REPLICAS = ("4AKE_r1", "4AKE_r2", "4AKE_r3", "1AKE_r1", "1AKE_r2", "1AKE_r3")
CUTOFF_NM = 1.0                                              # the runner's nonbonded cutoff
FRAME_PS = 10.0                                              # frame i (0-based) is production time (i + 1) x 10 ps
WINDOWS = {"H0.2": (0, 20), "H10": (0, 1000), "H25": (0, 2500), "H70": (0, 7000), **{f"B{k}": (1000 * (k - 1), 1000 * k) for k in range(1, 8)}}
FIRST = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)])
WIDE = np.array([(i, j, k) for i in range(-2, 3) for j in range(-2, 3) for k in range(-2, 3) if (i, j, k) != (0, 0, 0)])


def nearest_image(xyz: np.ndarray, box: np.ndarray, shifts: np.ndarray) -> float:
    tree, best = cKDTree(xyz), 3.0
    for offset in shifts @ box:
        d, _ = tree.query(xyz + offset, distance_upper_bound=best)
        best = min(best, float(d.min()))
    return best


def one_replica(args) -> dict:
    name, verify = args
    from ensembits_eval import backbone                      # the frame choices of experiment 05, as analysis.py makes them
    traj = md.load(str(DATASET / f"{name}.xtc"), top=str(DATASET / f"{name}.pdb"))
    heavy = traj.topology.select("not element H")
    xyz, box = traj.xyz[:, heavy, :], traj.unitcell_vectors
    d = np.array([nearest_image(xyz[f], box[f], FIRST) for f in range(len(traj))])
    if verify:
        for f in np.linspace(0, len(traj) - 1, 200).round().astype(int):
            if abs(nearest_image(xyz[f], box[f], WIDE) - d[f]) > 1e-9:
                raise SystemExit(f"{name}: frame {f}: first-neighbour shifts miss a nearer image")
    rows = list(csv.DictReader(open(DATASET / f"{name}_frames.tsv"), delimiter="\t"))
    r_own = np.array([float(r["rmsd_" + name[:4].lower() + "_A"]) for r in rows])
    r_other = np.array([float(r["rmsd_" + ("1ake" if name.startswith("4") else "4ake") + "_A"]) for r in rows])
    nearer_other = r_other < r_own                           # all 214 Calpha, as the frames table has them (the registered labels use the trimmed Calpha)
    within = d < CUTOFF_NM

    def stats(lo: int, hi: int) -> dict:
        return {"frames": hi - lo, "min_nm": round(float(d[lo:hi].min()), 3), "frames_within_cutoff": int(within[lo:hi].sum()),
                "share_within_cutoff": round(float(within[lo:hi].mean()), 3)}

    chosen = {}
    for window in ("H0.2", "H10"):
        lo, hi = WINDOWS[window]
        chosen[window] = {f"P{p}": {"frames": [int(i) for i in (lo + np.array(backbone.choose_frames(hi - lo, p, "even")))],
                                    "min_nm": round(float(d[lo + np.array(backbone.choose_frames(hi - lo, p, "even"))].min()), 3)} for p in (1, 5, 10)}
    return {"replica": name, "frames_checked": len(traj), "lattice_vector_mean_nm": round(float(np.linalg.norm(box[:, 0], axis=1).mean()), 3),
            "min_nm": round(float(d.min()), 3), "min_at_ns": round(float((int(np.argmin(d)) + 1) * FRAME_PS / 1000), 2),
            "first_frame_within_cutoff_ns": round(float((int(np.argmax(within)) + 1) * FRAME_PS / 1000), 2) if within.any() else None,
            "first_frame_nearer_other_crystal_ns": round(float((int(np.argmax(nearer_other)) + 1) * FRAME_PS / 1000), 2) if nearer_other.any() else None,
            "share_within_cutoff_in_frames_nearer_other_crystal": round(float(within[nearer_other].mean()), 3) if nearer_other.any() else None,
            "windows": {w: stats(*span) for w, span in WINDOWS.items()}, "frames_given_to_the_tokenizer": chosen}


def main() -> int:
    verify = "--verify" in sys.argv
    with ProcessPoolExecutor(max_workers=len(REPLICAS)) as pool:
        results = list(pool.map(one_replica, [(n, verify) for n in REPLICAS]))
    physical = json.loads((OUT.parent / "physical.result.json").read_text())      # the same statement of where the frames came from as the other results of this experiment
    out = {"experiment": "12-adk-explicit-validation", "stage": "image_check (not registered; run after the scores)", "ensembles": physical["ensembles"],
           "no_frames_because": physical["no_frames_because"], "cutoff_nm": CUTOFF_NM,
           "atoms": "protein heavy atoms, dataset XTC (no solvent), whole molecules as written", "images": "26 first-neighbour lattice shifts of each frame's own box",
           "verified_against_124_shifts": verify, "replicas": {r["replica"]: r for r in results}}
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    for r in results:
        print(f"{r['replica']}: closest {r['min_nm']:.3f} nm at {r['min_at_ns']} ns; within {CUTOFF_NM} nm in {100 * r['windows']['H70']['share_within_cutoff']:.0f}% of 70 ns; "
              f"H0.2 {r['windows']['H0.2']['min_nm']:.2f}, H10 {r['windows']['H10']['min_nm']:.2f} nm")
    print("wrote", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
