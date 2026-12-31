"""Experiment 12b (folder `13-adk-1ake-largebox`): how close does the protein come to its own periodic image? Here this is **registered**, not post-hoc.

    .venvs/ensembits-eval/bin/python -I experiments/13-adk-1ake-largebox/image_check.py [--verify] [--standin] [--frames N]

`run.py clearance` calls `measure()` in this file and merges its answer with experiment 12's stored clearance for the 4AKE half.

**This file is a copy of `experiments/12-adk-explicit-validation/image_check.py`, not an import of it.** What differs, and nothing else does:

1. This docstring, and `REPLICAS` = the three 1AKE replicas this experiment produced. The 4AKE half of the merged six is experiment 12's, and its
   clearance is experiment 12's stored measurement, read by `run.py clearance` -- it is not re-measured here.
2. `load_replica`: experiment 12 read only `dataset/<name>.xtc` + `<name>.pdb`. The 12b runner writes the same per-replica layout as experiment 12's
   (`frames/raw/<name>.d/<name>/seg_*.dcd` + `frame0.pdb` + `seg_*.tsv`) but nothing packages a dataset before this runs, so this reads the raw DCD
   segments when there is no dataset. Both give the same frames; the XTC is rounded to 0.001 nm and the DCD is not.
3. `CAP_NM` 6.0 instead of experiment 12's hard-coded 3.0: in a box of about 8.5 nm the clearance of the closed state can be more than 3 nm, and a
   capped number would be wrong. Values below 3 nm are unchanged, so experiment 12's numbers reproduce exactly.
4. `WARN_NM` 1.2 and the columns the registered rule needs: per window, the closest approach and *when*, the first frame below 1.2 nm and below
   1.0 nm, and the share of frames below each. Experiment 12 reported the 1.0 nm share only.
5. `measure()` is importable by path, and `--frames N` subsamples for a smoke test (the result then says so and is not the registered measurement).

What it measures (unchanged from experiment 12). Heavy atoms of the protein only (the frames hold no solvent), whole molecules as written (the frames
are not wrapped). For each frame, the shortest distance between any heavy atom and any heavy atom of one of the 26 first-neighbour images (the lattice
vectors of the frame's own box, so the NPT box change is followed). The OpenMM dodecahedron vectors are a reduced basis, so the first neighbours
contain the nearest image; `--verify` re-does 200 frames per replica against all 124 shifts of -2..2 and refuses to write if any differs. The
nonbonded cutoff of the runner is 1.0 nm, so a distance under 1.0 nm is a frame in which the protein can interact directly with its own image.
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
NAME = "13-adk-1ake-largebox"
DATA = PROJECT / "data" / NAME
OUT = PROJECT / "results" / NAME / "image_check.result.json"
REPLICAS = ("1AKE_r1", "1AKE_r2", "1AKE_r3")                 # difference 1: 12b produced these; 4AKE is experiment 12's
CUTOFF_NM = 1.0                                              # the runner's nonbonded cutoff
WARN_NM = 1.2                                                # difference 4: the registered rule's "clean" threshold
CAP_NM = 6.0                                                 # difference 3: above this the search stops; 8.5 nm boxes clear more than 3 nm
FRAME_PS = 10.0                                              # frame i (0-based) is production time (i + 1) x 10 ps
WINDOWS = {"H0.2": (0, 20), "H10": (0, 1000), "H25": (0, 2500), "H70": (0, 7000), **{f"B{k}": (1000 * (k - 1), 1000 * k) for k in range(1, 8)}}
FIRST = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)])
WIDE = np.array([(i, j, k) for i in range(-2, 3) for j in range(-2, 3) for k in range(-2, 3) if (i, j, k) != (0, 0, 0)])


def nearest_image(xyz: np.ndarray, box: np.ndarray, shifts: np.ndarray) -> float:
    tree, best = cKDTree(xyz), CAP_NM
    for offset in shifts @ box:
        d, _ = tree.query(xyz + offset, distance_upper_bound=best)
        best = min(best, float(d.min()))
    return best


def load_replica(name: str, data: Path):
    """Difference 2: the dataset XTC if somebody packaged one, else the raw DCD segments the runner wrote. Returns (trajectory, per-frame rows)."""
    dataset = data / "dataset"
    if (dataset / f"{name}.xtc").exists():
        traj = md.load(str(dataset / f"{name}.xtc"), top=str(dataset / f"{name}.pdb"))
        return traj, list(csv.DictReader(open(dataset / f"{name}_frames.tsv"), delimiter="\t")), "dataset XTC (0.001 nm rounding)"
    folder = data / "frames" / "raw" / f"{name}.d" / name
    segments = sorted(folder.glob("seg_*.dcd"))
    if not segments:
        raise SystemExit(f"{name}: neither {dataset}/{name}.xtc nor {folder}/seg_*.dcd exists")
    traj = md.load([str(s) for s in segments], top=str(folder / "frame0.pdb"))
    rows = []
    for table in sorted(folder.glob("seg_*.tsv")):
        rows += list(csv.DictReader(open(table, newline=""), delimiter="\t"))
    return traj, rows, "raw DCD segments (lossless float32)"


def one_replica(args) -> dict:
    name, verify, data, every = args
    from ensembits_eval import backbone                      # the frame choices of experiment 05, as analysis.py makes them
    traj, rows, origin = load_replica(name, Path(data))
    heavy = traj.topology.select("not element H")
    xyz, box = traj.xyz[:, heavy, :], traj.unitcell_vectors
    keep = np.arange(0, len(traj), every)
    d = np.full(len(traj), np.nan)
    d[keep] = [nearest_image(xyz[f], box[f], FIRST) for f in keep]
    if verify:
        for f in np.linspace(0, len(keep) - 1, 200).round().astype(int):
            if abs(nearest_image(xyz[keep[f]], box[keep[f]], WIDE) - d[keep[f]]) > 1e-9:
                raise SystemExit(f"{name}: frame {keep[f]}: first-neighbour shifts miss a nearer image")
    r_own = np.array([float(r["rmsd_" + name[:4].lower() + "_A"]) for r in rows])
    r_other = np.array([float(r["rmsd_" + ("1ake" if name.startswith("4") else "4ake") + "_A"]) for r in rows])
    nearer_other = r_other < r_own                           # all 214 Calpha, as the frames table has them (the registered labels use the trimmed Calpha)
    within, below_warn = d < CUTOFF_NM, d < WARN_NM

    def first_ns(flag: np.ndarray, lo: int = 0):
        index = np.flatnonzero(flag)
        return round(float((lo + int(index[0]) + 1) * FRAME_PS / 1000), 2) if index.size else None

    def stats(lo: int, hi: int) -> dict:
        piece, n = d[lo:hi], int(np.isfinite(d[lo:hi]).sum())
        if not n:                                            # `--frames N` left this window unmeasured: incomplete, never a zero and never a pass
            return {"frames": hi - lo, "frames_measured": 0, "min_nm": None, "min_at_ns": None, "incomplete": "no frame of this window was measured"}
        at = int(np.nanargmin(piece))
        return {"frames": hi - lo, "frames_measured": n, "min_nm": round(float(np.nanmin(piece)), 3),
                "min_at_ns": round(float((lo + at + 1) * FRAME_PS / 1000), 2),
                "frames_below_1.0_nm": int(np.nansum(within[lo:hi])), "share_below_1.0_nm": round(float(np.nansum(within[lo:hi]) / n), 3),
                "first_below_1.0_nm_ns": first_ns(within[lo:hi], lo),
                "frames_below_1.2_nm": int(np.nansum(below_warn[lo:hi])), "share_below_1.2_nm": round(float(np.nansum(below_warn[lo:hi]) / n), 3),
                "first_below_1.2_nm_ns": first_ns(below_warn[lo:hi], lo),
                "saturated_at_cap": bool(np.nanmax(piece) >= CAP_NM - 1e-9)}

    chosen = {}
    for window in ("H0.2", "H10"):
        lo, hi = WINDOWS[window]
        chosen[window] = {f"P{p}": {"frames": [int(i) for i in (lo + np.array(backbone.choose_frames(hi - lo, p, "even")))],
                                    "min_nm": round(float(np.nanmin(d[lo + np.array(backbone.choose_frames(hi - lo, p, "even"))])), 3)} for p in (1, 5, 10)}
    return {"replica": name, "source": "12b", "read_from": origin, "frames_checked": int(len(keep)), "every_nth_frame": int(every),
            "lattice_vector_mean_nm": round(float(np.linalg.norm(box[:, 0], axis=1).mean()), 3),
            "min_nm": round(float(np.nanmin(d)), 3), "min_at_ns": round(float((int(np.nanargmin(d)) + 1) * FRAME_PS / 1000), 2),
            "first_frame_within_cutoff_ns": first_ns(within), "first_frame_below_1.2_nm_ns": first_ns(below_warn),
            "first_frame_nearer_other_crystal_ns": first_ns(nearer_other),
            "share_within_cutoff_in_frames_nearer_other_crystal": round(float(np.nansum(within & nearer_other) / max(1, int(nearer_other.sum()))), 3) if nearer_other.any() else None,
            "windows": {w: stats(*span) for w, span in WINDOWS.items()}, "frames_given_to_the_tokenizer": chosen}


def measure(names=REPLICAS, verify: bool = False, data: Path = DATA, every: int = 1) -> dict:
    """Difference 5: the entry point `run.py clearance` uses. Returns replica -> the dict above.

    One replica at a time when this module was loaded by path (`run.py clearance`): a spawned worker cannot import a module that has no importable
    name, and an experiment may not `import image_check` either (`tools/check_layout.py`: an undeclared top-level import). Running this file itself
    uses one process per replica. Both give the same numbers; the pool is about three times faster."""
    work = [(n, verify, str(data), every) for n in names]
    if __name__ != "__main__":
        results = []
        for item in work:
            results.append(one_replica(item))
            print(f"  {item[0]}: closest {results[-1]['min_nm']:.3f} nm", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=min(3, len(names))) as pool:
            results = list(pool.map(one_replica, work))
    return {r["replica"]: r for r in results}


def main() -> int:
    verify = "--verify" in sys.argv
    every = int(sys.argv[sys.argv.index("--frames") + 1]) if "--frames" in sys.argv else 1
    data = DATA / "standin" if "--standin" in sys.argv else DATA
    results = measure(REPLICAS, verify, data, every)
    out = {"experiment": NAME, "stage": "image_check (registered; the clearance rule in README.md)", "ensembles": [],
           "no_frames_because": "the frames came from a GPU instance on AWS, not from the platform's openmm.sample; their hashes are in data_frozen.json",
           "cutoff_nm": CUTOFF_NM, "clean_at_or_above_nm": WARN_NM, "cap_nm": CAP_NM,
           "atoms": "protein heavy atoms, no solvent in the frames, whole molecules as written", "images": "26 first-neighbour lattice shifts of each frame's own box",
           "verified_against_124_shifts": verify, "every_nth_frame": every,
           "complete": every == 1, "replicas": results}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    for r in results.values():
        print(f"{r['replica']}: closest {r['min_nm']:.3f} nm at {r['min_at_ns']} ns; below {WARN_NM} nm in {100 * r['windows']['H70']['share_below_1.2_nm']:.0f}% and below "
              f"{CUTOFF_NM} nm in {100 * r['windows']['H70']['share_below_1.0_nm']:.0f}% of 70 ns; H0.2 {r['windows']['H0.2']['min_nm']:.2f}, H10 {r['windows']['H10']['min_nm']:.2f} nm")
    print("wrote", OUT.relative_to(PROJECT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
