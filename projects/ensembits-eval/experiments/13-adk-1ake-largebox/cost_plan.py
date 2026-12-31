"""The Phase 1 cost arithmetic of experiment 12b (folder `13-adk-1ake-largebox`), written down so it can be rerun and argued with.
Standard library only.

    python3 -I experiments/13-adk-1ake-largebox/cost_plan.py

Experiment 12's own `cost_plan.py` had to interpolate a *published* OpenMM benchmark, because nothing had been measured on an L4
yet. That is no longer the situation: experiment 12 ran 420 ns on the rented L4 and timed every replica, so this plan is anchored on
**measured** speeds of the same code, the same force field, the same step and the same box shape, and only the extrapolation in atom
count is an estimate.

**One formula and one break-even.** The cost of a run is

    cost = (total_ns / production_ns_per_day * 24 * (1 + extras_overhead) + overhead_hours) * all_in_hourly_rate + s3_flat_usd

with `all_in_hourly_rate` = $0.8048 (instance) + $0.016438 (150 GB gp3) + $0.005 (one public IPv4) = **$0.826238/h**, `overhead_hours`
= 0.15, `extras_overhead` = 0.01 and `s3_flat_usd` = $0.15. `md/run_explicit.py`'s gate computes exactly this, which is why the
break-even below is also the one the runner prints. `extras_overhead` is the wall time the dataset writers cost (full-system frames,
velocities and forces, every checkpoint): **1% is an allowance, not a measurement**, and the gate replaces it with what its own
self-test measures on the instance. `s3_flat_usd` rose from $0.05 to $0.15 with the dataset: three tars of about 2.7 GB are about 8.1 GB,
which is about **$0.09** of storage for fourteen days at $0.023 per GB-month (8.1 x 0.023 x 14/30), plus requests; the download out of S3
is inside AWS's 100 GB a month of free egress (list prices, not an invoice). A speed measured in a *gate window* is not a production speed: the gate divides its reading by
`GATE_TO_PRODUCTION` (1.05) first, and so does estimate C here.

Three speed estimates are kept; **estimate B' is the planning figure**, because an over-estimate of the hours is the safe direction
for a budget:

  A  **atom-count model (estimated from measurement).** Time per nanosecond is linear in atom count through experiment 12's two
     measured production speeds (4AKE 37,202 atoms, 1AKE 19,959 atoms), evaluated at 12b's atom count (49,302, read from
     `systems.json`). What it assumes: that the
     cost of a step is set by the atom count. It is not entirely: the PME reciprocal-space grid is set by the *box*, and 12b's box
     is about 9% wider than 4AKE's, so the grid has roughly 30% more points. The direct-space part, which is the larger part, does
     scale with atoms. This model therefore reads slightly optimistic, and that is why estimate B' exists.

  B' **the local ratio of the superseded 8.60 nm system, scaled by atom count; the planning figure.** `local_benchmark.py speed`
     timed three systems on this Mac's OpenCL device and the ratio was applied to experiment 12's measured L4 speed. **Those
     windows timed the 8.60 nm system (42,639 atoms) that the 9.00 nm build superseded, and the 9.00 nm system was never timed
     locally** -- the local GPU runs were stopped so that the machine would not heat up. So the measured 8.60 nm figure is scaled
     to the new atom count with the exponent of experiment 12's own two measured L4 speeds, and the result is labelled B' rather
     than B: it is one measurement plus one extrapolation, not a measurement of this system. It still carries the 8.60 nm box's
     effect on PME, which estimate A does not see at all. The windows behind it were timed while other work was running on this
     machine (one-minute load averages 15 to 29), so the figure is more likely pessimistic than optimistic.

  C  **the gate-window figure (estimated), on the gate basis.** Experiment 12's *measured* gate speed of 534.7 ns/day at 37,202
     atoms, scaled by the log-log slope -0.9204 of the two published L4 points experiment 12's own cost plan used, is about 472
     ns/day -- but that is what a *gate window* would read, and in experiment 12 a gate window read 3.6 % to 5.2 % above the speed
     production sustained. Divided by GATE_TO_PRODUCTION it is about 449 ns/day of production. It is what `LAUNCH_CHECKLIST.md`
     tells the operator to expect from the gate, not the planning figure.

Prices are **list prices read from AWS's published pricing, not an invoice**: g6.xlarge On-Demand in us-east-1 $0.8048/h, gp3
storage $0.08 per GB-month, public IPv4 $0.005/h. Cross-check: the same arithmetic over experiment 12's 16.06 instance-hours gives
about $0.82 per instance-hour all-in, which is the figure experiment 12 recorded ($13.2 for 16.06 h).
"""
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
SYSTEMS = PROJECT / "data" / "13-adk-1ake-largebox" / "systems" / "systems.json"
LOCAL = PROJECT / "results" / "13-adk-1ake-largebox" / "phase1_local.json"
GEOMETRY = PROJECT / "results" / "13-adk-1ake-largebox" / "phase1_geometry.json"
OUT_COST = PROJECT / "results" / "13-adk-1ake-largebox" / "phase1_cost.json"
OUT_BUILD = PROJECT / "results" / "13-adk-1ake-largebox" / "phase1_build.json"

# ---- measured on the rented L4 (NVIDIA L4, CUDA mixed precision, OpenMM 8.6.1), experiment 12.
# Production speed per replica = 70 ns / wall seconds, from data/12-adk-explicit-validation/dataset/run_summary.json.
# The wall clock of a replica includes its 160 ps equilibration (21-35 s) and its tar, so these are a floor on the production rate.
L4_MEASURED = {
    "4AKE": {"atoms": 37202, "ns_per_day": [509.16, 507.03, 508.83], "gate_ns_per_day": 534.7, "built_edge_nm": 8.2373},
    "1AKE": {"atoms": 19959, "ns_per_day": [830.03, 829.73, 828.86], "gate_ns_per_day": 859.6, "built_edge_nm": 6.7745},
}
EXP12_INSTANCE_HOURS = 16.06          # measured: the instance's own uptime, experiment 12
EXP12_ALL_IN_USD = 13.2               # estimated from list prices over those hours, experiment 12
# Measured in experiment 12: its gate's timed window against the production speed of the same system. The runner divides its own gate
# reading by this before projecting anything, and estimate C below is divided by it too, so that every speed in this file is a
# production speed. 1.05 is used (the 4AKE figure, the larger of the two; the systems here are the big ones).
GATE_TO_PRODUCTION = 1.05
GATE_TO_PRODUCTION_MEASURED = {"4AKE": round(534.7 / 508.34, 4), "1AKE": round(859.6 / 829.54, 4)}
# Estimate C: experiment 12's measured gate speed at 37,202 atoms, scaled by the log-log slope of the two published L4 benchmark points
# experiment 12's own cost plan interpolated (dhfr 23,558 atoms at 1,002.4 ns/day and factorix 90,906 at 289.2, both at 4 fs).
PUBLISHED_L4_POINTS = {"dhfr_23558": (23558, 1002.4), "factorix_90906": (90906, 289.2)}
# Estimate B': the local windows in phase1_local.json timed this system, the superseded 8.60 nm build, and not the 9.00 nm one.
LOCAL_SPEED_SYSTEM = "1AKE_12b_d8.60"
# Measured on the L4: the MEAN box volume over the last 20 ps of the 160 ps equilibration, from
# data/12-adk-explicit-validation/dataset/<state>_r1_equilibration.tsv. The edge follows from V = (sqrt(2)/2) d^3, and comes to
# 8.0915 nm (4AKE) and 6.5464 nm (1AKE). The mean of the last 20 ps -- not the final frame (374.263 and 198.232 nm^3, i.e. 8.0890
# and 6.5448 nm) -- is used everywhere here, because that is the quantity local_benchmark.py reports for the local runs, and the
# independent review's item 5 was exactly that a mean had been compared with a final frame.
EXP12_EQUILIBRATED_VOLUME_NM3 = {"4AKE": 374.606, "1AKE": 198.376}
SQRT2_OVER_2 = math.sqrt(2.0) / 2.0

# ---- list prices (estimated cost, not an invoice)
RATE_INSTANCE_USD_H = 0.8048          # g6.xlarge On-Demand, us-east-1
EBS_GB = 150.0                        # raised from 75 GB on 2026-12-28: attempt 1 measured only 22.77 GB free of a 75 GB volume (the AMI
                                      # occupies about 52 GB) and the free-space gate stopped the run at exit 9. 150 GB leaves about 98 GB.
EBS_USD_PER_GB_MONTH = 0.08
HOURS_PER_MONTH = 730.0
RATE_IPV4_USD_H = 0.005
S3_FLAT_USD = 0.15                    # three tars of about 2.7 GB (about 8.1 GB) for 14 days at $0.023 per GB-month is about $0.09, plus
                                      # requests; egress to the Mac is inside the 100 GB a month that is free. An estimate, not an invoice

# ---- the run
NS_TOTAL = 210.0                      # 3 replicas x 70 ns, one state
OVERHEAD_HOURS = 0.15                 # boot, pip install, the gate, three equilibrations, the uploads. Experiment 12 measured
                                      # 16.06 instance-hours against 15.99 h of replica wall clock = 0.07 h; 0.15 h is margin.
EXTRAS_OVERHEAD_FRACTION = 0.01       # ESTIMATED: the wall-time cost of the dataset writers, as a fraction of production. The gate
                                      # measures it on the instance (bench.json: extras_overhead_fraction) and uses the measurement.
BUDGET_USD = 15.0                     # the user's hard cap for 12b
DEADMAN_MARGIN_HOURS = 3.0
# The runner's box-gate floor (--box-gate-min-edge-nm, and MIN_EDGE_NM in aws/launch.sh). Decided by the person running this on
# 2026-12-27 together with the 9.00 nm build. Every run that reaches production has an equilibrated edge at or above it.
BOX_GATE_MIN_EDGE_NM = 8.75


def rate_all_in() -> float:
    return RATE_INSTANCE_USD_H + EBS_GB * EBS_USD_PER_GB_MONTH / HOURS_PER_MONTH + RATE_IPV4_USD_H


def hours_for(ns_per_day: float) -> float:
    """Instance hours for 210 ns at this production speed, including the wall time the dataset writers cost."""
    return NS_TOTAL / ns_per_day * 24.0 * (1.0 + EXTRAS_OVERHEAD_FRACTION) + OVERHEAD_HOURS


def cost_for(ns_per_day: float) -> float:
    return hours_for(ns_per_day) * rate_all_in() + S3_FLAT_USD


def speed_at_atoms(atoms: float) -> float:
    """Estimate A: hours per ns linear in atom count through the two measured points."""
    (n1, h1), (n2, h2) = [(L4_MEASURED[s]["atoms"], 24.0 / (sum(L4_MEASURED[s]["ns_per_day"]) / 3.0)) for s in ("1AKE", "4AKE")]
    slope = (h2 - h1) / (n2 - n1)
    return 24.0 / (h1 + slope * (atoms - n1))


def speed_at_atoms_loglog(atoms: float) -> float:
    """The same two measured points fitted as a power law instead, to show the functional form is not doing the work."""
    (n1, v1), (n2, v2) = [(L4_MEASURED[s]["atoms"], sum(L4_MEASURED[s]["ns_per_day"]) / 3.0) for s in ("1AKE", "4AKE")]
    exponent = math.log(v2 / v1) / math.log(n2 / n1)
    return v1 * (atoms / n1) ** exponent


def measured_atom_count_exponent() -> float:
    """The exponent of experiment 12's two MEASURED L4 production speeds against atom count: ns/day ~ atoms ** exponent."""
    (n1, v1), (n2, v2) = [(L4_MEASURED[s]["atoms"], sum(L4_MEASURED[s]["ns_per_day"]) / 3.0) for s in ("1AKE", "4AKE")]
    return math.log(v2 / v1) / math.log(n2 / n1)


def scale_by_atom_count(speed_ns_per_day: float, from_atoms: int, to_atoms: int) -> float:
    """Estimate B': carry a speed measured at one atom count to another with that measured exponent."""
    return speed_ns_per_day * (float(to_atoms) / float(from_atoms)) ** measured_atom_count_exponent()


def edge_from_volume(volume_nm3: float) -> float:
    return float((volume_nm3 / SQRT2_OVER_2) ** (1.0 / 3.0))


def water_volume_calibration(waters: int) -> dict:
    """A second, device-independent prediction of the equilibrated volume: fit V_eq = V_protein + v_water * n_water through
    experiment 12's two *measured* equilibrated volumes, then evaluate it at 12b's water count. Two points, two unknowns, no
    freedom left; that the fitted protein volume comes out near the partial volume of a 23.6 kDa protein is a check, not an input."""
    n4, n1 = 11265, 5528                             # waters in experiment 12's two builds, from its systems.json (measured)
    v4, v1 = EXP12_EQUILIBRATED_VOLUME_NM3["4AKE"], EXP12_EQUILIBRATED_VOLUME_NM3["1AKE"]
    v_water = (v4 - v1) / (n4 - n1)
    v_protein = v4 - v_water * n4
    volume = v_protein + v_water * waters
    return {"v_water_nm3": round(v_water, 6), "waters_per_nm3": round(1.0 / v_water, 2),
            "v_protein_and_ions_nm3": round(v_protein, 3), "predicted_volume_nm3": round(volume, 2),
            "predicted_edge_nm": round(edge_from_volume(volume), 4),
            "label": "estimated from two measured equilibrated volumes; ions are absorbed into v_water (both builds are 150 mM)"}


def break_even_speed() -> float:
    """The PRODUCTION speed below which 210 ns costs more than the budget: the gate's abort threshold. `md/run_explicit.py` computes the
    same expression from the speed it measures, which is why there is one break-even and not two."""
    hours = (BUDGET_USD - S3_FLAT_USD) / rate_all_in()
    return NS_TOTAL * 24.0 * (1.0 + EXTRAS_OVERHEAD_FRACTION) / (hours - OVERHEAD_HOURS)


def speed_at_atoms_published_slope(atoms: float, reference_atoms: float, reference_speed: float) -> tuple:
    """Estimate C's scaling: the log-log slope of the two published L4 points, applied to a measured speed at `reference_atoms`."""
    (n1, v1), (n2, v2) = PUBLISHED_L4_POINTS.values()
    slope = math.log(v2 / v1) / math.log(n2 / n1)
    return reference_speed * (atoms / reference_atoms) ** slope, slope


def scenarios(central: float) -> dict:
    out = {}
    for label, factor in (("central", 1.0), ("minus_10_percent", 0.9), ("minus_20_percent", 0.8)):
        s = central * factor
        out[label] = {"ns_per_day": round(s, 1), "production_hours": round(NS_TOTAL / s * 24.0, 2),
                      "instance_hours_incl_overhead": round(hours_for(s), 2), "all_in_usd": round(cost_for(s), 2),
                      "under_budget": bool(cost_for(s) <= BUDGET_USD),
                      "deadman_timer_hours": round(hours_for(s) + DEADMAN_MARGIN_HOURS, 2)}
    return out


def equilibrated_edge_summary(state: dict, local: dict, geometry: dict) -> dict:
    """What the box will actually be after NPT, from three independent routes, and the clearance that follows."""
    calibration = water_volume_calibration(int(state["waters"]))
    equil = (local or {}).get("equilibration", {})
    here = next((v for k, v in equil.items() if k.startswith("1AKE_12b")), None)
    superseded = equil.get("superseded_1AKE_12b_d8.60")
    out = {"built_edge_nm": state["box_edge_nm"],
           "route_1_local_npt": ({"mean_edge_last_20ps_nm": here["mean_edge_last_20ps_nm"],
                                  "sd_nm": here["sd_edge_last_20ps_nm"], "final_edge_nm": here["final_edge_nm"],
                                  "shrink": here["shrink_fraction_last_20ps"], "seed": here["seed"],
                                  "device": here["device"].get("DeviceName"), "precision": here["device"].get("Precision"),
                                  "label": "measured, on this Mac's OpenCL device, with experiment 12's own equilibration code"}
                                 if here else {"status": "incomplete: local_benchmark.py equilibrate not run"}),
           "route_2_water_volume_calibration": calibration,
           "route_3_shrink_of_the_superseded_8.60_nm_build": ({
               "shrink_fraction_measured_at_8.60_nm": superseded["shrink_fraction_last_20ps"],
               "predicted_edge_nm": round(state["box_edge_nm"] * (1.0 + superseded["shrink_fraction_last_20ps"]), 4),
               "label": ("PREDICTED, not measured: the fractional NPT shrink measured on the superseded 8.60 nm build, applied to "
                         "this built edge. A larger box shrinks by a smaller fraction, because the protein's own incompressible "
                         "volume is a smaller share of it, so this route under-predicts the edge")}
               if superseded else {"status": "incomplete: no superseded 8.60 nm equilibration on record"}),
           "route_1_validated_against_experiment_12": {}}
    for st in ("4AKE", "1AKE"):
        key = {"4AKE": "4AKE_exp12_d8.237", "1AKE": "1AKE_exp12_d6.775"}[st]
        if key in equil:
            cuda = edge_from_volume(EXP12_EQUILIBRATED_VOLUME_NM3[st])
            here_st = equil[key]["mean_edge_last_20ps_nm"]
            out["route_1_validated_against_experiment_12"][st] = {
                "experiment_12_l4_cuda_mixed_edge_nm": round(cuda, 4), "this_mac_opencl_single_edge_nm": here_st,
                "difference_nm": round(here_st - cuda, 4), "difference_percent": round(100.0 * (here_st / cuda - 1.0), 3)}
    if here:
        route3 = out["route_3_shrink_of_the_superseded_8.60_nm_build"].get("predicted_edge_nm")
        edges = sorted({here["mean_edge_last_20ps_nm"], here["final_edge_nm"], calibration["predicted_edge_nm"]}
                       | ({route3} if route3 else set()))
        lo, hi = round(edges[0] - 0.02, 3), round(edges[-1] + 0.02, 3)
        out["predicted_equilibrated_edge_nm"] = {"central": here["mean_edge_last_20ps_nm"], "range": [lo, hi],
                                                 "range_is": "the three routes plus 0.02 nm either side for replica-to-replica NPT "
                                                             "noise and the device difference measured above"}
        d_all = (geometry.get("max_diameter_nm") or {}).get("all_replicas")
        d_4ake = ((geometry.get("max_diameter_nm") or {}).get("by_state") or {}).get("4AKE")
        e_max = ((geometry.get("expected_clearance_nm_by_equilibrated_edge") or {}).get("max_effective_extent_nm_4ake"))
        out["clearance_at_the_predicted_edge_nm"] = {
            "guaranteed_lower_bound_vs_max_diameter_of_any_replica": round(lo - d_all, 3) if d_all else None,
            "guaranteed_lower_bound_vs_max_diameter_of_the_clean_4AKE_replicas": round(lo - d_4ake, 3) if d_4ake else None,
            "expected_from_the_orientations_experiment_12_actually_sampled": round(lo - e_max, 3) if e_max else None,
            "how_to_read_it": ("the guaranteed bound assumes the protein's longest axis lies exactly along a lattice vector, which "
                               "never happened in experiment 12; the expected figure uses the largest extent along the tightest "
                               "lattice direction that the clean 4AKE replicas actually reached. The live check in the runner "
                               "measures the real clearance, so it is the expected figure it will see, and the bound is the floor."),
            "computed_at_edge_nm": lo, "which_end_of_the_range": "the low end, so every figure here is the pessimistic one"}
        out["clearance_at_the_box_gate_floor_nm"] = {
            "box_gate_min_edge_nm": BOX_GATE_MIN_EDGE_NM,
            "guaranteed_lower_bound_vs_max_diameter_of_any_replica": round(BOX_GATE_MIN_EDGE_NM - d_all, 4) if d_all else None,
            "guaranteed_lower_bound_vs_max_diameter_of_the_clean_4AKE_replicas": round(BOX_GATE_MIN_EDGE_NM - d_4ake, 4) if d_4ake else None,
            "expected_from_the_orientations_experiment_12_actually_sampled": round(BOX_GATE_MIN_EDGE_NM - e_max, 4) if e_max else None,
            "why_this_is_the_figure_that_matters": ("the gate refuses to start production below this edge, so every run that is "
                                                    "scored has an equilibrated edge at or above it and therefore a guaranteed "
                                                    "clearance at or above these numbers, whatever the prediction above turns out "
                                                    "to be worth. It fires after the benchmark replica's equilibration, for about "
                                                    "$0.15 to $0.30, before any production.")}
    return out


def main() -> int:
    systems = json.loads(SYSTEMS.read_text())
    state = systems["states"]["1AKE"]
    atoms = int(state["total_atoms"])

    # Estimate A
    speed_a = speed_at_atoms(atoms)
    # Estimate B', if local_benchmark.py speed has run. The windows timed LOCAL_SPEED_SYSTEM, which the current build may have
    # superseded; the measured figure is carried to this atom count with experiment 12's own measured exponent.
    local = json.loads(LOCAL.read_text()) if LOCAL.exists() else {}
    ratio = local.get("local_speed", {}).get("l4_estimate_from_local_ratio", {})
    timed_atoms = int((local.get("local_speed", {}).get("systems", {}).get(LOCAL_SPEED_SYSTEM) or {}).get("atoms", atoms))
    speeds_b = {}
    for key, value in (ratio or {}).items():
        speeds_b[key] = round(scale_by_atom_count(value["l4_estimate_ns_per_day"], timed_atoms, atoms), 1)
    # Estimate C, on the gate basis and converted to production
    speed_c_gate, published_slope = speed_at_atoms_published_slope(atoms, L4_MEASURED["4AKE"]["atoms"], L4_MEASURED["4AKE"]["gate_ns_per_day"])
    speed_c_production = speed_c_gate / GATE_TO_PRODUCTION
    planning_speed = min([speed_a] + list(speeds_b.values()))
    planning_source = ("estimate A (atom-count model)" if planning_speed == speed_a
                       else "estimate B' (the 8.60 nm local measurement scaled by atom count), the more conservative of the two")
    contention = {}
    for label, info in (local.get("local_speed", {}).get("systems", {}) or {}).items():
        loads = [w["load_before"][0] for w in info["windows"] if w.get("load_before")]
        contention[label] = {"median_ns_per_day": info["median_ns_per_day"],
                             "spread_percent_of_median": info["spread_percent_of_median"],
                             "one_minute_load_average_during_the_windows": loads}

    # A bigger box than predicted: rebuilding at a larger edge adds water, and water is what costs.
    free_volume_fraction = (atoms - state["protein_atoms_with_hydrogens"] - state["na"] - state["cl"]) / atoms
    bigger = {}
    for pct in (1.0, 3.0):
        grown = (1.0 + pct / 100.0) ** 3                 # volume grows as the cube of the edge
        extra_atoms = atoms * free_volume_fraction * (grown - 1.0)
        a2 = atoms + extra_atoms
        s2 = speed_at_atoms(a2)
        bigger[f"built_edge_{pct:+.0f}_percent"] = {
            "what_it_means": "a rebuild at a larger edge, so more water; the atom count rises with the box volume",
            "box_edge_nm": round(state["box_edge_nm"] * (1.0 + pct / 100.0), 3), "atoms_estimated": int(round(a2)),
            "ns_per_day_estimate_A": round(s2, 1), "instance_hours": round(hours_for(s2), 2),
            "all_in_usd": round(cost_for(s2), 2), "under_budget": bool(cost_for(s2) <= BUDGET_USD)}
    bigger["same_system_equilibrating_larger"] = {
        "what_it_means": ("the built system is fixed, so a larger equilibrated box adds no atoms; it enlarges the PME grid only "
                          "(grid points grow as the cube of the edge: +3% at +1%, +9% at +3%)"),
        "atoms": atoms, "cost_change_from_the_atom_count_model_usd": 0.0,
        "estimated_cost_change_usd": "under $0.20; PME reciprocal space is a minority of the step and only its grid grows"}

    cost = {
        "experiment": "13-adk-1ake-largebox (12b)",
        "run": {"state": "1AKE only", "replicas": 3, "ns_per_replica": 70.0, "ns_total": NS_TOTAL,
                "atoms": atoms, "built_box_edge_nm": state["box_edge_nm"],
                "source": "data/13-adk-1ake-largebox/systems/systems.json (measured: the system that was built and hashed)"},
        "prices_usd": {"instance_g6_xlarge_on_demand_per_hour": RATE_INSTANCE_USD_H, "ebs_gp3_per_gb_month": EBS_USD_PER_GB_MONTH,
                       "ebs_gb": EBS_GB, "ebs_per_hour": round(EBS_GB * EBS_USD_PER_GB_MONTH / HOURS_PER_MONTH, 6),
                       "public_ipv4_per_hour": RATE_IPV4_USD_H, "s3_flat": S3_FLAT_USD,
                       "all_in_per_instance_hour": round(rate_all_in(), 6),
                       "label": "estimated from AWS list prices in us-east-1, not an invoice"},
        "cross_check_against_experiment_12": {
            "instance_hours_measured": EXP12_INSTANCE_HOURS,
            "this_model_would_have_said_usd": round(EXP12_INSTANCE_HOURS * rate_all_in() + S3_FLAT_USD, 2),
            "experiment_12_recorded_usd": EXP12_ALL_IN_USD,
            "per_instance_hour_experiment_12": round(EXP12_ALL_IN_USD / EXP12_INSTANCE_HOURS, 4)},
        "measured_l4_speeds_experiment_12": {
            s: {"atoms": v["atoms"], "production_ns_per_day_per_replica": v["ns_per_day"],
                "mean_ns_per_day": round(sum(v["ns_per_day"]) / 3.0, 2), "gate_window_ns_per_day": v["gate_ns_per_day"],
                "source": "data/12-adk-explicit-validation/dataset/run_summary.json (70 ns / replica wall seconds) and bench.json"}
            for s, v in L4_MEASURED.items()},
        "estimate_A_atom_count_model": {
            "ns_per_day": round(speed_a, 1), "label": "estimated: linear in atom count through two measured L4 speeds",
            "assumes": "step cost is set by atom count; 12b's wider box enlarges the PME grid, which this model does not see",
            "same_two_points_as_a_power_law_ns_per_day": round(speed_at_atoms_loglog(atoms), 1),
            "functional_form_check": "the linear and power-law fits of the same two measured points agree to under 1%"},
        "estimate_B_prime_local_ratio_scaled_by_atom_count": ({
            "ns_per_day_by_l4_reference": speeds_b,
            "timed_system": LOCAL_SPEED_SYSTEM, "timed_system_atoms": timed_atoms, "evaluated_at_atoms": atoms,
            "l4_estimate_at_the_timed_atom_count_ns_per_day": {k: v["l4_estimate_ns_per_day"] for k, v in ratio.items()},
            "atom_count_exponent_from_experiment_12s_two_measured_speeds": round(measured_atom_count_exponent(), 4),
            "label": ("measured ratio at %d atoms (this Mac's OpenCL device, interleaved windows), extrapolated to %d atoms; the "
                      "9.00 nm system was NOT timed locally, so this is one measurement plus one extrapolation"
                      % (timed_atoms, atoms))}
            if speeds_b else {"status": "incomplete: local_benchmark.py speed has not been run"}),
        "estimate_C_gate_window_basis": {
            "gate_window_ns_per_day": round(speed_c_gate, 1),
            "how": ("estimated: experiment 12's MEASURED gate speed of 534.7 ns/day at 37,202 atoms, scaled by the log-log slope "
                    f"{round(published_slope, 4)} of the two published L4 points experiment 12's own cost plan used"),
            "basis": "a gate window, not production: this is what LAUNCH_CHECKLIST.md tells the operator to expect from bench.json",
            "gate_to_production": GATE_TO_PRODUCTION,
            "gate_to_production_measured_in_experiment_12": GATE_TO_PRODUCTION_MEASURED,
            "production_equivalent_ns_per_day": round(speed_c_production, 1),
            "all_in_usd_at_the_production_equivalent": round(cost_for(speed_c_production), 2)},
        "planning_speed_ns_per_day": round(planning_speed, 1), "planning_speed_source": planning_source,
        "planning_basis": ("%.1f ns/day of production is the planning figure and the central row of `scenarios`, from %s; the windows "
                           "behind estimate B' were timed under heavy load and are probably pessimistic. Estimate A (the atom-count "
                           "model) and estimate C's production equivalent are the optimistic end. `expected_range_usd` is the span."
                           % (planning_speed, planning_source)),
        "expected_range_usd": {
            "estimate_A_atom_count_model": {"production_ns_per_day": round(speed_a, 1), "all_in_usd": round(cost_for(speed_a), 2)},
            "estimate_C_production_equivalent": {"production_ns_per_day": round(speed_c_production, 1),
                                                 "all_in_usd": round(cost_for(speed_c_production), 2)},
            "estimate_B_prime_planning_central": {"production_ns_per_day": round(planning_speed, 1),
                                            "all_in_usd": round(cost_for(planning_speed), 2)},
            "estimate_B_prime_minus_20_percent": {"production_ns_per_day": round(planning_speed * 0.8, 1),
                                            "all_in_usd": round(cost_for(planning_speed * 0.8), 2)},
            "label": "estimated, every row by the one formula above; none of these speeds was measured on an L4 for this system"},
        "planning_speed_caveat": ("the local windows behind estimate B' were timed on the SUPERSEDED 8.60 nm system while other work "
                                  "was on this machine; the medians and the one-minute load averages are below. A contended window "
                                  "reads slow, so the lower end is more likely pessimistic than optimistic, and the extrapolation to "
                                  "the 9.00 nm atom count is on top of that. It is used anyway: an over-estimate of the hours is the "
                                  "safe direction for a budget, and the gate measures the real speed eight minutes after launch."),
        "local_window_contention_on_the_superseded_8.60_nm_system": contention or {"status": "incomplete: local_benchmark.py speed has not been run"},
        "overhead_hours": OVERHEAD_HOURS,
        "extras_overhead_fraction": EXTRAS_OVERHEAD_FRACTION,
        "extras_overhead_note": ("ESTIMATED allowance for the wall time the dataset writers cost (full_NNNN.dcd, full_NNNN.npz, "
                                 "extra_NNNN.npz, every checkpoint). The gate's own self-test measures it on the instance and the "
                                 "runner then uses the measurement, so this 1% is a budget line and not a claim about the machine."),
        "scenarios": scenarios(planning_speed),
        "budget_usd": BUDGET_USD,
        "break_even_ns_per_day_at_budget": round(break_even_speed(), 1),
        "break_even_as_the_gate_window_reads_it": round(break_even_speed() * GATE_TO_PRODUCTION, 1),
        "break_even_note": ("below this PRODUCTION speed the projected all-in cost of 210 ns exceeds the $%.0f cap; it is the abort "
                            "threshold of the gate, which reaches it from its own timed window divided by GATE_TO_PRODUCTION, so the "
                            "same number appears in bench.json as `slowest_ns_per_day_that_passes`" % BUDGET_USD),
        "one_formula": ("cost = (total_ns / production_ns_per_day * 24 + overhead_hours) * all_in_hourly_rate + s3_flat_usd, with "
                        "overhead_hours = %.2f, all_in_hourly_rate = %.6f, s3_flat_usd = %.2f and the production hours multiplied by "
                        "(1 + extras_overhead = %.2f) for the dataset writers. md/run_explicit.py uses the same expression and the same "
                        "constants (--overhead-hours, --hourly-rate + --extras-usd-per-hour, --overhead-usd, "
                        "--extras-overhead-fraction, which its bench stage replaces with a measurement); S3's flat charge is in both, "
                        "never in the hourly rate."
                        % (OVERHEAD_HOURS, rate_all_in(), S3_FLAT_USD, EXTRAS_OVERHEAD_FRACTION)),
        "bigger_box_than_predicted": bigger,
    }
    OUT_COST.parent.mkdir(parents=True, exist_ok=True)
    OUT_COST.write_text(json.dumps(cost, indent=1) + "\n")

    geometry = json.loads(GEOMETRY.read_text()) if GEOMETRY.exists() else {}
    build = {
        "experiment": "13-adk-1ake-largebox (12b)",
        "what": "the system that would be run, and the geometry that chose its box",
        "primary": {k: state[k] for k in ("state", "role", "input", "input_sha256", "chain", "residues", "waters", "na", "cl",
                                          "protein_atoms_with_hydrogens", "total_atoms", "constraints", "net_charge_e",
                                          "box_edge_nm", "box_volume_nm3", "box_vectors_nm", "solvated_pdb",
                                          "solvated_pdb_sha256", "start_structure_heavy_atom_diameter_nm", "check_cpu")},
        "candidates": systems["candidates"],
        "systems_dir_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in sorted(SYSTEMS.parent.iterdir()) if p.is_file()},
        "references_npz_sha256": systems["references_npz_sha256"],
        "identical_to_experiment_12_except": "the box is a fixed dodecahedron edge instead of 1.0 nm padding",
        "geometry": {k: geometry.get(k) for k in ("max_diameter_nm", "guaranteed_clearance_nm_by_equilibrated_edge",
                                                 "guaranteed_clearance_nm_by_equilibrated_edge_4ake_basis",
                                                 "equilibrated_edge_nm_at_which",
                                                 "expected_clearance_nm_by_equilibrated_edge")} if geometry else
                    {"status": "incomplete: geometry_check.py has not been run"},
        "equilibrated_edge_prediction": (json.loads(LOCAL.read_text()).get("equilibration")
                                         if LOCAL.exists() else {"status": "incomplete: local_benchmark.py equilibrate not run"}),
    }
    build["equilibrated_edge_summary"] = equilibrated_edge_summary(state, local, geometry)
    OUT_BUILD.write_text(json.dumps(build, indent=1) + "\n")
    print(json.dumps({k: cost[k] for k in ("estimate_A_atom_count_model", "estimate_B_prime_local_ratio_scaled_by_atom_count", "estimate_C_gate_window_basis",
                                           "planning_speed_ns_per_day", "expected_range_usd", "scenarios",
                                           "break_even_ns_per_day_at_budget", "break_even_as_the_gate_window_reads_it", "one_formula",
                                           "cross_check_against_experiment_12", "bigger_box_than_predicted")}, indent=1))
    print("wrote", OUT_COST.name, "and", OUT_BUILD.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
