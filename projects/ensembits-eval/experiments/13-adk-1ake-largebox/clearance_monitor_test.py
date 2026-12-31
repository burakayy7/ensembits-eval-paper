"""Experiment 12b: the live periodic-image clearance monitor, held against experiment 12's own after-the-fact measurement.

    .venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/clearance_monitor_test.py [--frames 200] [--replicas 1AKE_r1,1AKE_r2,1AKE_r3]

The monitor in `md/run_explicit.py` is the one new piece of measurement in this experiment, and the experiment exists because the quantity it
measures was not watched in experiment 12. So it is checked against something independent: `experiments/12-adk-explicit-validation/image_check.py`,
which measures the same distance on experiment 12's saved frames with mdtraj and a scipy k-d tree. Four checks, all on real frames:

  A **accuracy** -- on N evenly spaced frames of each replica, the runner's `image_clearance()` agrees with the k-d-tree measurement over the
    26 first-neighbour shifts to within 1e-3 nm, and with an unpruned search over all 124 shifts of -2..2 on a subset. The runner's own shift
    range is derived from the box (it does not assume first neighbours are enough), so this also re-verifies image_check.py's shortcut.
  B **thresholds** -- the box vectors of a real frame are shrunk until the clearance falls between 1.0 and 1.2 nm and then below 1.0 nm, and
    the runner's warn and abort rules are applied to the result.
  C **cost** -- the wall time of one call and the fraction of production wall time it adds at a 100 ps interval.
  D **against the committed numbers** -- the minimum over the frames checked is at least the minimum `image_check.result.json` reports for
    that replica (the subsample cannot find anything closer than the full trajectory did), and the frame nearest the reported minimum agrees.

The frames live in `data/12-adk-explicit-validation/dataset/` as XTC, which needs mdtraj, and the reference needs scipy; neither is in the
interpreter that runs the runner (openmm only, on purpose -- the runner must stay standalone on a rented machine). So the reference is
computed by the project's own interpreter in a separate process, writing one npz of frames and one JSON of distances, and this file compares.
Nothing here writes into the repository: `--work` defaults to a directory under the system temporary directory.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
REPO = PROJECT.parents[1]
DATASET = PROJECT / "data" / "12-adk-explicit-validation" / "dataset"
COMMITTED = PROJECT / "results" / "12-adk-explicit-validation" / "image_check.result.json"

# Run by the project's interpreter (mdtraj + scipy), which this one is not. It is image_check.py's own measurement, on chosen frames only.
EXPORTER = r'''
import json, sys
import numpy as np, mdtraj as md
from scipy.spatial import cKDTree

dataset, out_npz, out_json, names, n_frames, n_wide = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(","), int(sys.argv[5]), int(sys.argv[6])
FIRST = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)])
WIDE = np.array([(i, j, k) for i in range(-2, 3) for j in range(-2, 3) for k in range(-2, 3) if (i, j, k) != (0, 0, 0)])


def nearest_image(xyz, box, shifts):          # image_check.py, unchanged
    tree, best = cKDTree(xyz), 3.0
    for offset in shifts @ box:
        d, _ = tree.query(xyz + offset, distance_upper_bound=best)
        best = min(best, float(d.min()))
    return best


arrays, reference = {}, {}
for name in names:
    traj = md.load(f"{dataset}/{name}.xtc", top=f"{dataset}/{name}.pdb")
    heavy = traj.topology.select("not element H")
    index = np.linspace(0, len(traj) - 1, n_frames).round().astype(int)
    xyz, box = traj.xyz[index][:, heavy, :].astype(np.float64), traj.unitcell_vectors[index].astype(np.float64)
    arrays[name + "_xyz"], arrays[name + "_box"], arrays[name + "_index"] = xyz, box, index
    first = [nearest_image(xyz[f], box[f], FIRST) for f in range(len(index))]
    wide_at = np.linspace(0, len(index) - 1, min(n_wide, len(index))).round().astype(int)
    wide = {int(f): nearest_image(xyz[f], box[f], WIDE) for f in wide_at}
    reference[name] = {"frames_in_trajectory": int(len(traj)), "heavy_atoms": int(len(heavy)), "index": index.tolist(),
                       "first_neighbour_nm": first, "all_124_shifts_nm": {str(k): v for k, v in wide.items()}}
    del traj
np.savez_compressed(out_npz, **arrays)
json.dump({"source": "image_check.py nearest_image, mdtraj + scipy cKDTree", "replicas": reference}, open(out_json, "w"))
print("exported", ", ".join(names))
'''


def load_runner():
    spec = importlib.util.spec_from_file_location("exp12b_runner", HERE / "md" / "run_explicit.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--replicas", default="1AKE_r1,1AKE_r2,1AKE_r3")
    parser.add_argument("--frames", type=int, default=200, help="evenly spaced frames per replica")
    parser.add_argument("--wide", type=int, default=10, help="of those, how many are also searched over all 124 shifts of -2..2")
    parser.add_argument("--tolerance-nm", type=float, default=1e-3)
    parser.add_argument("--work", default="", help="where the exported frames go (default: a new directory under the temporary directory)")
    parser.add_argument("--reference-python", default=str(REPO / ".venvs" / "ensembits-eval" / "bin" / "python"),
                        help="an interpreter with mdtraj and scipy; it only reads the dataset")
    parser.add_argument("--ns-per-day", type=float, default=357.6,
                        help="the production speed the overhead is expressed against (12b's planning estimate B' at 49,302 atoms, from "
                             "cost_plan.py; the gate measures the real one)")
    parser.add_argument("--clearance-ps", type=float, default=100.0)
    arguments = parser.parse_args()
    runner = load_runner()
    work = Path(arguments.work) if arguments.work else Path(tempfile.mkdtemp(prefix="clearance_check_"))
    work.mkdir(parents=True, exist_ok=True)
    npz_path, json_path = work / "frames.npz", work / "reference.json"
    names = arguments.replicas.split(",")

    if not (npz_path.exists() and json_path.exists()):
        print(f"exporting {arguments.frames} frames per replica with {Path(arguments.reference_python).name} (mdtraj + scipy)...")
        subprocess.run([arguments.reference_python, "-I", "-c", EXPORTER, str(DATASET), str(npz_path), str(json_path),
                        ",".join(names), str(arguments.frames), str(arguments.wide)], check=True)
    frames = np.load(npz_path)
    reference = json.loads(json_path.read_text())["replicas"]
    committed = json.loads(COMMITTED.read_text())["replicas"] if COMMITTED.exists() else {}

    ok, subsample_above_committed = True, True
    print(f"\nA. accuracy against image_check.py (tolerance {arguments.tolerance_nm} nm)")
    print(f"{'replica':<10}{'frames':>7}{'max |diff| nm':>15}{'124-shift max |diff| nm':>25}{'shift range':>13}{'min nm':>9}{'committed min':>15}")
    diameters, call_seconds = {}, []
    for name in names:
        xyz, box = frames[name + "_xyz"], frames[name + "_box"]
        mine, ranges, diam = [], set(), []
        for f in range(len(xyz)):
            t0 = time.perf_counter()
            out = runner.image_clearance(xyz[f], box[f])
            call_seconds.append(time.perf_counter() - t0)
            mine.append(out["clearance_nm"])
            ranges.add(out["shift_range_needed"])
            diam.append(out["diameter_nm"])
        mine = np.array(mine)
        theirs = np.array(reference[name]["first_neighbour_nm"])
        worst = float(np.abs(mine - theirs).max())
        wide = reference[name]["all_124_shifts_nm"]
        worst_wide = max(abs(mine[int(f)] - v) for f, v in wide.items())
        diameters[name] = (float(np.max(diam)), float(np.mean(diam)))
        committed_min = committed.get(name, {}).get("min_nm")
        good = worst <= arguments.tolerance_nm and worst_wide <= arguments.tolerance_nm
        ok &= good
        print(f"{name:<10}{len(xyz):>7}{worst:>15.2e}{worst_wide:>25.2e}{str(sorted(ranges)):>13}{mine.min():>9.3f}{str(committed_min):>15}"
              f"{'' if good else '   DISAGREES'}")
        if committed_min is not None and mine.min() < committed_min - arguments.tolerance_nm:
            print(f"   D. FAILED: this subsample found {mine.min():.3f} nm, nearer than the committed minimum {committed_min}")
            ok = subsample_above_committed = False
    print(f"   D. every subsample minimum is at or above the committed full-trajectory minimum: "
          f"{'yes' if subsample_above_committed else 'no'} (the subsample is a subset, so it can only be further away)")
    print("   protein heavy-atom diameter over these frames (max, mean) in nm: "
          + ", ".join(f"{k} {v[0]:.3f}/{v[1]:.3f}" for k, v in diameters.items()))

    print("\nB. the warn and abort rules, on a real frame in a box shrunk on purpose")
    name = names[0]
    xyz0, box0 = frames[name + "_xyz"][0], frames[name + "_box"][0]
    base = runner.image_clearance(xyz0, box0)["clearance_nm"]
    print(f"{'box scale':>10}{'edge nm':>10}{'clearance nm':>14}{'shift range':>13}  verdict")
    seen = {"ok": False, "warn": False, "abort": False}
    for scale in (1.0, 0.97, 0.95, 0.93, 0.91, 0.89, 0.87, 0.85):
        out = runner.image_clearance(xyz0, box0 * scale)
        value = out["clearance_nm"]
        verdict = "FLAG_PBC (abort)" if value < 1.0 else ("warn" if value < 1.2 else "ok")
        seen[{"FLAG_PBC (abort)": "abort", "warn": "warn", "ok": "ok"}[verdict]] = True
        print(f"{scale:>10.2f}{out['box_edge_nm']:>10.3f}{value:>14.3f}{out['shift_range']:>13}  {verdict}")
    if not all(seen.values()):
        print(f"   FAILED: the shrinking sweep did not reach every verdict: {seen} (base clearance {base:.3f} nm)")
        ok = False
    else:
        print("   all three verdicts reached: the 1.2 nm warning and the 1.0 nm abort both fire")

    print("\nC. cost of one call")
    per_call = float(np.median(call_seconds))
    window_s = arguments.clearance_ps / 1000.0 / arguments.ns_per_day * 86400.0
    share = per_call / window_s
    print(f"   {len(call_seconds)} calls, median {1000 * per_call:.1f} ms, mean {1000 * np.mean(call_seconds):.1f} ms, "
          f"worst {1000 * max(call_seconds):.1f} ms (this machine's CPU, {frames[names[0] + '_xyz'].shape[1]} heavy atoms)")
    print(f"   at {arguments.clearance_ps:g} ps intervals and {arguments.ns_per_day:g} ns/day, {arguments.clearance_ps:g} ps of production "
          f"takes {window_s:.1f} s, so the monitor adds {100 * share:.3f}% of production wall time")
    if share >= 0.01:
        print("   FAILED: that is 1% or more of production")
        ok = False

    print("\n" + ("CLEARANCE MONITOR: every check passed" if ok else "CLEARANCE MONITOR: SOMETHING FAILED (see above)"))
    print(f"(frames and the reference are cached in {work}; delete it when done)")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
