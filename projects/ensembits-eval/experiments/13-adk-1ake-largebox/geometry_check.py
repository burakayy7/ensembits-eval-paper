"""How big must the 12b box be? The rigorous, free half of the answer, from experiment 12's own frames.

    .venvs/ensembits-eval/bin/python -I experiments/13-adk-1ake-largebox/geometry_check.py [--replicas A,B] [--sample-check 60]

**The bound.** The periodic box here is a rhombic dodecahedron with the vectors OpenMM writes for an edge `d`:
`a = (d, 0, 0)`, `b = (0, d, 0)`, `c = (d/2, d/2, sqrt(2)/2 d)`. Every one of the twelve shortest lattice vectors
(`a`, `b`, `c`, `a - c`, `b - c`, `a + b - c` and their negatives) has length exactly `d`, and no lattice vector is shorter. So for
any two protein heavy atoms `i`, `j` and any non-zero lattice vector `L`,

    |r_i - r_j - L| >= |L| - |r_i - r_j| >= d - D,     D = max over all heavy-atom pairs of |r_i - r_j| in that frame,

which makes `d - D` a *guaranteed* lower bound on the heavy-atom periodic-image clearance of the frame. It is only a bound: the real
clearance is larger whenever the protein's longest axis is not pointing along a lattice vector. That is the point -- a box chosen so
that `d - D >= 1.2 nm` cannot have an image contact, whatever the protein does.

**What this script measures.** `D` for *every* frame of all six experiment 12 replicas (42,000 frames), exactly: the diameter of a
point set is realised by two vertices of its convex hull, so the hull vertices are found with scipy and then brute-forced; a sample
of frames is re-done against all pairs of all heavy atoms and the two must agree to 1e-9 nm. It then reports, per replica, max `D`,
its 99.9th percentile and the frame and time of the max; the guaranteed clearance `d_eq - max D` for a set of candidate equilibrated
edges; and the edges at which the 1.2 nm warning and the 1.0 nm flag of the 12b runner could be reached.

**The self-check that matters.** For every replica the per-frame bound `|a|_frame - D_frame` is compared with the clearance
`image_check.py` actually measured for that replica (`results/12-adk-explicit-validation/image_check.result.json`). A bound that
came out *above* a measured value would mean this script is wrong, and it refuses to write.

Reads `data/12-adk-explicit-validation/dataset/` (each replica's XTC and PDB, with the frame's own box vectors) and writes
`results/13-adk-1ake-largebox/phase1_geometry.json`. Re-runnable; it changes nothing under experiment 12.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")

import mdtraj as md
import numpy as np
from scipy.spatial import ConvexHull

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
DATASET = PROJECT / "data" / "12-adk-explicit-validation" / "dataset"
MEASURED = PROJECT / "results" / "12-adk-explicit-validation" / "image_check.result.json"
OUT = PROJECT / "results" / "13-adk-1ake-largebox" / "phase1_geometry.json"
REPLICAS = ("4AKE_r1", "4AKE_r2", "4AKE_r3", "1AKE_r1", "1AKE_r2", "1AKE_r3")
FRAME_PS = 10.0                       # frame i (0-based) is production time (i + 1) x 10 ps
WARN_NM, FLAG_NM = 1.2, 1.0           # the 12b runner's live clearance check
# Candidate equilibrated edges, reported as a table of guaranteed bounds. 8.0905 and 6.5457 are experiment 12's own two production edges
# (measured); 8.4716 is what the superseded 8.60 nm build equilibrated to locally; 8.75 is the box gate's floor for the 9.00 nm build;
# 8.8942 and 8.8963 are the final frame and the mean of the last 20 ps of the 9.00 nm build's local equilibration (measured,
# `results/13-adk-1ake-largebox/phase1_local.json`); 9.00 is the built edge.
CANDIDATE_EQUILIBRATED_EDGES_NM = (6.5457, 8.0905, 8.40, 8.4716, 8.70, 8.75, 8.80, 8.85, 8.8942, 8.8963, 8.95, 9.00)
CHUNK = 500


def diameter(points: np.ndarray) -> float:
    """Largest distance between two of these points, exactly. The pair realising it is a pair of convex-hull vertices."""
    p = np.ascontiguousarray(points, dtype=np.float64)
    try:
        p = p[ConvexHull(p).vertices]
    except Exception:                 # degenerate hull (never for a protein); fall back to every point
        pass
    g = p @ p.T
    n = np.diag(g)
    d2 = n[:, None] + n[None, :] - 2.0 * g
    return float(math.sqrt(max(d2.max(), 0.0)))


def diameter_all_pairs(points: np.ndarray) -> float:
    """The same, with no hull: every pair of every heavy atom. Used only to check `diameter` on sampled frames."""
    p = np.ascontiguousarray(points, dtype=np.float64)
    d2 = ((p[:, None, :] - p[None, :, :]) ** 2).sum(-1)
    return float(math.sqrt(d2.max()))


def one_replica(name: str, sample_check: int) -> dict:
    top = md.load_topology(str(DATASET / f"{name}.pdb"))
    heavy = top.select("not element H")
    diameters, lattice, n = [], [], 0
    for chunk in md.iterload(str(DATASET / f"{name}.xtc"), top=top, chunk=CHUNK):
        xyz = chunk.xyz[:, heavy, :]
        for f in range(len(chunk)):
            diameters.append(diameter(xyz[f]))
        box = chunk.unitcell_vectors
        # |a| of each frame's own box. The three lattice vectors of a dodecahedron cell all have this length; checked below.
        lattice.append(np.linalg.norm(box[:, 0, :], axis=1))
        n += len(chunk)
    d = np.array(diameters)
    a = np.concatenate(lattice)
    # Is the cell really a dodecahedron of edge |a|? |b| and |c| must equal |a| (checked on frame 0).
    tr = md.load_frame(str(DATASET / f"{name}.xtc"), 0, top=top)
    v0 = tr.unitcell_vectors[0]
    shape_ok = bool(abs(np.linalg.norm(v0[1]) - np.linalg.norm(v0[0])) < 1e-4
                    and abs(np.linalg.norm(v0[2]) - np.linalg.norm(v0[0])) < 1e-4)
    bound = a - d
    checked = []
    if sample_check:
        for f in np.linspace(0, n - 1, sample_check).round().astype(int):
            frame = md.load_frame(str(DATASET / f"{name}.xtc"), int(f), top=top)
            exact = diameter_all_pairs(frame.xyz[0, heavy, :])
            if abs(exact - d[f]) > 1e-9:
                raise SystemExit(f"{name}: frame {f}: hull diameter {d[f]} but all pairs give {exact}")
            checked.append(int(f))
    arg = int(d.argmax())
    return {
        "replica": name, "frames": n, "heavy_atoms": int(len(heavy)),
        "cell_is_dodecahedron_of_edge_a_in_frame_0": shape_ok,
        "diameter_nm": {"max": round(float(d.max()), 4), "p99.9": round(float(np.percentile(d, 99.9)), 4),
                        "p99": round(float(np.percentile(d, 99)), 4), "median": round(float(np.median(d)), 4),
                        "min": round(float(d.min()), 4), "mean": round(float(d.mean()), 4),
                        "max_at_frame": arg, "max_at_ns": round((arg + 1) * FRAME_PS / 1000.0, 3)},
        "lattice_edge_nm": {"mean": round(float(a.mean()), 4), "min": round(float(a.min()), 4), "max": round(float(a.max()), 4)},
        "bound_clearance_nm": {"min": round(float(bound.min()), 4), "min_at_frame": int(bound.argmin()),
                               "min_at_ns": round((int(bound.argmin()) + 1) * FRAME_PS / 1000.0, 3),
                               "median": round(float(np.median(bound)), 4)},
        "all_pairs_checked_frames": checked,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--replicas", default=",".join(REPLICAS))
    parser.add_argument("--sample-check", type=int, default=60, help="frames per replica re-done against every heavy-atom pair")
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    names = [r for r in args.replicas.split(",") if r.strip()]

    started = time.time()
    per = {}
    for name in names:
        t0 = time.time()
        per[name] = one_replica(name, args.sample_check)
        per[name]["seconds"] = round(time.time() - t0, 1)
        info = per[name]
        print(f"{name}: D max {info['diameter_nm']['max']} nm at {info['diameter_nm']['max_at_ns']} ns, "
              f"p99.9 {info['diameter_nm']['p99.9']}, edge {info['lattice_edge_nm']['mean']} nm, "
              f"bound {info['bound_clearance_nm']['min']} nm, {info['seconds']} s", flush=True)

    # The bound must never exceed what image_check.py measured. That is the test of this whole derivation.
    measured = json.loads(MEASURED.read_text())["replicas"] if MEASURED.exists() else {}
    checks = {}
    for name in names:
        if name not in measured:
            checks[name] = {"measured_min_nm": None, "verdict": "incomplete: no measured clearance for this replica"}
            continue
        m = float(measured[name]["min_nm"])
        b = per[name]["bound_clearance_nm"]["min"]
        checks[name] = {"measured_min_nm": m, "bound_min_nm": b, "bound_is_not_above_measured": bool(b <= m + 1e-9),
                        "slack_nm": round(m - b, 4)}
        if not checks[name]["bound_is_not_above_measured"]:
            raise SystemExit(f"{name}: the bound {b} nm is above the measured clearance {m} nm; the derivation is wrong")

    d_all = max(per[n]["diameter_nm"]["max"] for n in names)
    worst = max(names, key=lambda n: per[n]["diameter_nm"]["max"])
    by_state = {s: round(max(per[n]["diameter_nm"]["max"] for n in names if n.startswith(s)), 4)
                for s in ("4AKE", "1AKE") if any(n.startswith(s) for n in names)}

    # The companion of the bound, and the better predictor of what the live check will actually see. The clearance of a frame is
    # d - E, where E = the protein's extent along whichever lattice direction is tightest in that frame, which depends on the
    # conformation AND its orientation in the cell. E <= D always, with equality only when the long axis lies along a lattice
    # vector. E is not a bound (a longer run can re-orient), but it is measured: E = edge - clearance, from image_check.py.
    effective = {}
    for name in names:
        if name in measured:
            e = per[name]["lattice_edge_nm"]["mean"] - float(measured[name]["min_nm"])
            effective[name] = {"max_effective_extent_nm": round(e, 4),
                               "from": "mean lattice edge minus the measured minimum clearance of this replica"}
    e_clean = [v["max_effective_extent_nm"] for n, v in effective.items() if n.startswith("4AKE")]
    e_all = [v["max_effective_extent_nm"] for v in effective.values()]
    out = {
        "experiment": "13-adk-1ake-largebox (12b)",
        "what": "guaranteed heavy-atom periodic-image clearance of a rhombic-dodecahedron cell of edge d is at least d - D",
        "source_frames": "data/12-adk-explicit-validation/dataset/ (6 replicas x 7,000 frames, protein heavy atoms, measured)",
        "measured_reference": "results/12-adk-explicit-validation/image_check.result.json",
        "replicas": per,
        "bound_against_measured": checks,
        "max_diameter_nm": {"all_replicas": round(d_all, 4), "worst_replica": worst, "by_state": by_state},
        "guaranteed_clearance_nm_by_equilibrated_edge": {
            f"{e:.4f}": round(e - d_all, 4) for e in CANDIDATE_EQUILIBRATED_EDGES_NM},
        "guaranteed_clearance_nm_by_equilibrated_edge_4ake_basis": {
            f"{e:.4f}": round(e - by_state.get("4AKE", d_all), 4) for e in CANDIDATE_EQUILIBRATED_EDGES_NM},
        "equilibrated_edge_nm_at_which": {
            f"clearance_falls_to_{WARN_NM}_warning": round(d_all + WARN_NM, 4),
            f"clearance_falls_to_{FLAG_NM}_flag": round(d_all + FLAG_NM, 4),
            f"clearance_falls_to_{WARN_NM}_warning_4ake_basis": round(by_state.get("4AKE", d_all) + WARN_NM, 4),
            f"clearance_falls_to_{FLAG_NM}_flag_4ake_basis": round(by_state.get("4AKE", d_all) + FLAG_NM, 4)},
        "effective_extent": effective,
        "expected_clearance_nm_by_equilibrated_edge": {
            "basis": ("the largest effective extent measured in experiment 12's clean 4AKE replicas; the same conformations and "
                      "orientations in a bigger cell would clear d - E. Measured, but NOT a bound: a free 1AKE can re-orient."),
            "max_effective_extent_nm_4ake": round(max(e_clean), 4) if e_clean else None,
            "max_effective_extent_nm_all": round(max(e_all), 4) if e_all else None,
            "by_edge": {f"{e:.4f}": round(e - max(e_clean), 4) for e in CANDIDATE_EQUILIBRATED_EDGES_NM} if e_clean else {}},
        "note": ("D is measured on frames from experiment 12's boxes. 1AKE's own box was too small for the protein to open freely, "
                 "so its D is a lower bound on what a free open AdK would reach; the open-state 4AKE replicas, which were clean, "
                 "are the better estimate of the open diameter. Both are reported."),
        "seconds": round(time.time() - started, 1),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("max_diameter_nm", "guaranteed_clearance_nm_by_equilibrated_edge",
                                          "guaranteed_clearance_nm_by_equilibrated_edge_4ake_basis",
                                          "equilibrated_edge_nm_at_which", "expected_clearance_nm_by_equilibrated_edge")}, indent=1))
    print("wrote", args.out.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
