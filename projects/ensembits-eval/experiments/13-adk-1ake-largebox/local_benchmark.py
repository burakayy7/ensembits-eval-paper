"""What this Mac can say about the 12b system before any GPU is rented: the NPT box shrink, and a speed *ratio*.

    .venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/local_benchmark.py equilibrate [--state 1AKE_12b] [--equil-scale 1.0]
    .venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/local_benchmark.py speed [--window-seconds 20] [--rounds 3]
    .venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/local_benchmark.py merge

Two things cannot be measured here and are not pretended to be: the L4's throughput (this machine has no NVIDIA GPU) and the
behaviour of CUDA mixed precision (this machine runs OpenCL at single precision). What *can* be measured here is physics that does
not depend on the device:

`equilibrate` runs experiment 12's own equilibration -- `md/run_explicit.py` is imported by path and read, never edited, so the
schedule, the restraint ladder, the barostat and the seed scheme are the ones that will run on the instance -- on whichever edge is
currently the built and hashed 12b system, and reports the box edge at the end. The NPT edge after equilibration is what the periodic-image clearance is really
measured against, and experiment 12 saw two different shrinks (4AKE 8.237 -> 8.09 nm, -1.8%; 1AKE 6.775 -> 6.54 nm, -3.5%), so it
has to be predicted rather than assumed. Running the same thing on experiment 12's 4AKE system says how much to trust this
machine's answer: it should come back near 8.09 nm.

`speed` times the same number of production-style steps on three systems -- the new 12b system, experiment 12's 4AKE and experiment
12's small-box 1AKE -- interleaved A B C A B C A B C after a warm-up, and reports medians. Only the *ratios* are used: the L4
estimate is experiment 12's measured 4AKE production speed times (this machine's new system) / (this machine's 4AKE). Absolute
numbers from this machine mean nothing for the bill. Other agents are using this CPU at the same time, so `uptime` load averages
are recorded beside every window and the spread of the three rounds is reported; a ratio taken from medians of an interleaved
schedule is the part of this that survives the contention.

Writes `results/13-adk-1ake-largebox/phase1_local.json` (`merge` re-reads the two halves and rewrites the summary). Re-runnable.
Working files go under `data/13-adk-1ake-largebox/local/`, which is git-ignored.
"""
from __future__ import annotations

import sys

sys.dont_write_bytecode = True       # do not drop a .pyc into experiment 12's frozen md/ directory

import argparse
import importlib.util
import json
import math
import platform as pyplatform
import statistics
import subprocess
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import openmm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
EXP12 = PROJECT / "experiments" / "12-adk-explicit-validation"
RUNNER = EXP12 / "md" / "run_explicit.py"
SYSTEMS_12B = PROJECT / "data" / "13-adk-1ake-largebox" / "systems"
SYSTEMS_12 = PROJECT / "data" / "12-adk-explicit-validation" / "systems"
WORK = PROJECT / "data" / "13-adk-1ake-largebox" / "local"
OUT = PROJECT / "results" / "13-adk-1ake-largebox" / "phase1_local.json"
SQRT2_OVER_2 = math.sqrt(2.0) / 2.0
TWELVE_B_PREFIX = "1AKE_12b"


def twelve_b_label() -> str:
    """The 12b label carries the edge of whatever system is currently built and hashed, so nothing here hard-codes it."""
    edge = json.loads((SYSTEMS_12B / "systems.json").read_text())["states"]["1AKE"]["box_edge_nm"]
    return f"{TWELVE_B_PREFIX}_d{edge:.2f}"


# (label, systems directory, state name in that directory, seed base so that the 1AKE seed comes out as wanted)
BENCH_SYSTEMS = (
    (twelve_b_label(), SYSTEMS_12B, "1AKE", 1300),      # seed 1300 + 100 + 1 = 1401, experiment 12's scheme shifted for 12b
    ("4AKE_exp12_d8.237", SYSTEMS_12, "4AKE", 1200),    # 1200 + 0 + 1 = 1201, experiment 12's own 4AKE r1 seed
    ("1AKE_exp12_d6.775", SYSTEMS_12, "1AKE", 1200),    # 1200 + 100 + 1 = 1301, experiment 12's own 1AKE r1 seed
)
# Measured on the rented L4, from data/12-adk-explicit-validation/dataset/run_summary.json (replica wall clock, 70 ns each)
L4_PRODUCTION_NS_PER_DAY = {"4AKE_exp12_d8.237": 508.34, "1AKE_exp12_d6.775": 829.54}


def load_runner():
    """Experiment 12's runner, imported by path and used read-only: the equilibration that will run on the instance."""
    spec = importlib.util.spec_from_file_location("exp12_run_explicit", RUNNER)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def edge_from_volume(volume_nm3: float) -> float:
    """A rhombic dodecahedron of edge d has volume (sqrt(2)/2) d^3, so the edge follows from the logged volume."""
    return float((volume_nm3 / SQRT2_OVER_2) ** (1.0 / 3.0))


def load_averages() -> list:
    try:
        text = subprocess.run(["uptime"], capture_output=True, text=True, timeout=20).stdout
        return [float(x) for x in text.split("load averages:")[1].replace(",", " ").split()[:3]]
    except Exception:
        return []


def make_args(systems: Path, state: str, seed_base: int, platform: str, precision: str, equil_scale: float, out: Path):
    return SimpleNamespace(systems=str(systems), out=str(out), seed_base=seed_base, platform=platform, precision=precision,
                           equil_scale=equil_scale, timestep_fs=4.0, frame_ps=10.0, segment_ps=1000.0, production_ps=70000.0,
                           order="", attempts=1, fail_after_segment=0, s3_bucket="", s3_prefix="")


def device_note(sim) -> dict:
    plat = sim.context.getPlatform()
    info = {"platform": plat.getName(), "openmm": openmm.__version__, "machine": pyplatform.machine(),
            "python": pyplatform.python_version()}
    for prop in ("DeviceName", "Precision", "DeviceIndex"):
        try:
            info[prop] = plat.getPropertyValue(sim.context, prop)
        except Exception:
            pass
    return info


# ------------------------------------------------------------------------------------------------------------ equilibration
def equilibrate(args) -> dict:
    run = load_runner()
    results = {}
    for label, systems, state, seed_base in BENCH_SYSTEMS:
        if args.state and not label.startswith(args.state):
            continue
        out = WORK / "equil" / label
        out.mkdir(parents=True, exist_ok=True)
        a = make_args(systems, state, seed_base, args.platform, args.precision, args.equil_scale, out)
        rep = run.Replica(a, state, 1)
        rep.dir.mkdir(parents=True, exist_ok=True)
        t0 = time.time()
        rep.build()
        built_edge = float(rep.box[0][0].value_in_unit(unit.nanometer)) if hasattr(rep.box[0][0], "value_in_unit") else float(rep.box[0][0])
        meta = rep.equilibrate()
        wall = time.time() - t0
        rows = [line.split("\t") for line in (rep.dir / "log_equil.tsv").read_text().splitlines()[1:]]
        volumes = np.array([float(r[-1]) for r in rows])
        times = np.array([float(r[1]) for r in rows])
        edges = np.array([edge_from_volume(v) for v in volumes])
        last20 = edges[times >= times.max() - 20.0]
        results[label] = {
            "state": state, "seed": rep.seed, "atoms": int(rep.sim.context.getSystem().getNumParticles()),
            "device": device_note(rep.sim),
            "built_edge_nm": round(built_edge, 4),
            "equilibration_ps_run": float(times.max()), "equilibration_ps_in_the_schedule": 160.0 * args.equil_scale,
            "schedule_fraction_covered": round(float(times.max()) / 160.0, 4),
            "equil_scale": args.equil_scale,
            "final_edge_nm": round(float(edges[-1]), 4),
            "mean_edge_last_20ps_nm": round(float(last20.mean()), 4),
            "sd_edge_last_20ps_nm": round(float(last20.std(ddof=1)), 4) if len(last20) > 1 else None,
            "final_volume_nm3": round(float(volumes[-1]), 3),
            "mean_volume_last_20ps_nm3": round(float(volumes[times >= times.max() - 20.0].mean()), 3),
            "shrink_fraction_final": round(float(edges[-1]) / built_edge - 1.0, 5),
            "shrink_fraction_last_20ps": round(float(last20.mean()) / built_edge - 1.0, 5),
            "wall_seconds": round(wall, 1),
            "equilibration_wall_s": meta["equilibration_wall_s"],
            "frame0_rmsd_1ake_A": meta["frame0_rmsd_1ake_A"], "frame0_rmsd_4ake_A": meta["frame0_rmsd_4ake_A"],
            "frame0_rg_ca_A": meta["frame0_rg_ca_A"], "last_logged_T_K": meta["last_logged_T_K"],
            "log": str((rep.dir / "log_equil.tsv").relative_to(PROJECT)),
        }
        print(label, json.dumps({k: results[label][k] for k in ("built_edge_nm", "final_edge_nm", "mean_edge_last_20ps_nm",
                                                               "shrink_fraction_last_20ps", "wall_seconds",
                                                               "schedule_fraction_covered")}), flush=True)
        del rep
    return results


# ------------------------------------------------------------------------------------------------------------ speed ratio
def timed_system(run, label: str, systems: Path, state: str, seed_base: int, args):
    """Prepare one system for timing: experiment 12's own production integrator and barostat, minimised, restraints held on."""
    out = WORK / "speed" / label
    out.mkdir(parents=True, exist_ok=True)
    a = make_args(systems, state, seed_base, args.platform, args.precision, 1.0, out)
    rep = run.Replica(a, state, 1)
    rep.dir.mkdir(parents=True, exist_ok=True)
    rep.build()
    sim = rep.sim
    sim.context.setParameter("k_restraint", 1000.0)     # held on for every system: the same negligible extra force everywhere
    rep.set_temperature(310.0)
    sim.minimizeEnergy(tolerance=10.0 * unit.kilojoule_per_mole / unit.nanometer, maxIterations=args.min_iterations)
    sim.context.setVelocitiesToTemperature(310.0 * unit.kelvin, rep.seed)
    sim.integrator.setStepSize(2.0 * unit.femtoseconds)
    sim.integrator.step(args.warmup_steps)
    sim.integrator.setStepSize(4.0 * unit.femtoseconds)
    sim.integrator.step(args.warmup_steps)
    return rep


def time_window(rep, seconds: float, block: int) -> dict:
    """Step in blocks until `seconds` have passed, then report ns/day over the timed part only."""
    rep.sim.context.getState(getEnergy=True)            # flush the queue before the clock starts
    load_before = load_averages()
    t0 = time.time()
    steps = 0
    while time.time() - t0 < seconds:
        rep.sim.integrator.step(block)
        rep.sim.context.getState(getEnergy=True)        # synchronise, so the wall clock covers work that is finished
        steps += block
    wall = time.time() - t0
    ns = steps * 4.0e-6
    return {"steps": steps, "seconds": round(wall, 3), "ns_per_day": round(ns / wall * 86400.0, 2),
            "load_before": load_before, "load_after": load_averages()}


def speed(args) -> dict:
    run = load_runner()
    reps = {}
    for label, systems, state, seed_base in BENCH_SYSTEMS:
        t0 = time.time()
        reps[label] = timed_system(run, label, systems, state, seed_base, args)
        print(f"prepared {label}: {reps[label].sim.context.getSystem().getNumParticles()} atoms "
              f"in {time.time() - t0:.1f} s", flush=True)
    rounds = {label: [] for label in reps}
    for r in range(args.rounds):
        for label in reps:                               # A B C A B C A B C
            w = time_window(reps[label], args.window_seconds, args.block_steps)
            w["round"] = r + 1
            rounds[label].append(w)
            print(f"round {r + 1} {label}: {w['ns_per_day']} ns/day over {w['seconds']} s, load {w['load_before'][:1]}",
                  flush=True)
    out = {"device": device_note(next(iter(reps.values())).sim),
           "window_seconds": args.window_seconds, "rounds": args.rounds, "block_steps": args.block_steps,
           "restraint_held_on": "k_restraint = 1000 kJ/mol/nm^2 on protein heavy atoms in every system, so the comparison is fair",
           "note": ("this machine's absolute speed is not comparable to the L4's; only the ratios below are used. Other agents "
                    "were using the CPU during these windows; the load averages beside each window say how much."),
           "systems": {}}
    for label, ws in rounds.items():
        v = [w["ns_per_day"] for w in ws]
        out["systems"][label] = {
            "atoms": int(reps[label].sim.context.getSystem().getNumParticles()),
            "windows": ws, "median_ns_per_day": round(statistics.median(v), 2),
            "min_ns_per_day": min(v), "max_ns_per_day": max(v),
            "spread_percent_of_median": round(100.0 * (max(v) - min(v)) / statistics.median(v), 2)}
    new = out["systems"][twelve_b_label()]["median_ns_per_day"]
    for ref, l4 in L4_PRODUCTION_NS_PER_DAY.items():
        ratio = new / out["systems"][ref]["median_ns_per_day"]
        out.setdefault("l4_estimate_from_local_ratio", {})[ref] = {
            "local_ratio_new_over_reference": round(ratio, 4),
            "l4_reference_ns_per_day_measured": l4,
            "l4_estimate_ns_per_day": round(l4 * ratio, 1)}
    return out


# ------------------------------------------------------------------------------------------------------------ writing
def merge(parts: dict) -> dict:
    path = OUT
    old = json.loads(path.read_text()) if path.exists() else {}
    old.update(parts)
    old["experiment"] = "13-adk-1ake-largebox (12b)"
    old["written_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(old, indent=1) + "\n")
    print("wrote", path.name)
    return old


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=("equilibrate", "speed", "merge"))
    parser.add_argument("--platform", default="OpenCL", help="this Mac has no CUDA device; OpenCL single precision is what works")
    parser.add_argument("--precision", default="single")
    parser.add_argument("--state", default="", help="only this label from BENCH_SYSTEMS")
    parser.add_argument("--equil-scale", type=float, default=1.0, help="multiplies every equilibration stage; 1.0 is the real 160 ps")
    parser.add_argument("--window-seconds", type=float, default=20.0)
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--block-steps", type=int, default=250)
    parser.add_argument("--warmup-steps", type=int, default=500)
    parser.add_argument("--min-iterations", type=int, default=600)
    args = parser.parse_args()
    if args.platform == "OpenCL":
        openmm.Platform.getPlatformByName("OpenCL").setPropertyDefaultValue("Precision", args.precision)
    WORK.mkdir(parents=True, exist_ok=True)
    if args.command == "equilibrate":
        merge({"equilibration": equilibrate(args)})
    elif args.command == "speed":
        merge({"local_speed": speed(args)})
    else:
        merge({})
    return 0


if __name__ == "__main__":
    sys.exit(main())
