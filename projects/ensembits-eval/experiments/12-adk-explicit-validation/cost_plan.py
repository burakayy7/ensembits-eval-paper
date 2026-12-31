"""The Phase 1 cost arithmetic of experiment 12, written down so it can be rerun and argued with. Standard library only.

    python3 -I experiments/12-adk-explicit-validation/cost_plan.py

**Every speed here is an estimate, not a measurement on EC2 or on any GPU used by this repository.** The one anchor is the published OpenMM
CUDA benchmark in openmm/openmm issue 5576 (read 2026-12-26): NVIDIA L4, `mixed` precision, release-version ("master") column, amber20-dhfr
(23,558 atoms) 1,002.4 ns/day and amber20-factorix (90,906 atoms) 289.2 ns/day, both at 4 fs. A log-log line through those two points is
interpolated to the atom counts built here, then multiplied by 0.76 for three things that benchmark does not have: this experiment's 1.0 nm
cutoff (the benchmark's is 0.9 nm, about 0.8 on the direct-space part), the Monte Carlo barostat and the frame/checkpoint writing (about 0.95).
The 0.76 is my own product of those two guesses. The real number comes from the 5-minute gate in Phase 2, which uses the same formula with a
measured speed. g5 and g6e are priced only by their break-even speed against g6.xlarge: no published OpenMM figure for an A10G or an L40S was
found, and none is invented here.
"""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
systems = json.loads((PROJECT / "data" / "12-adk-explicit-validation" / "systems" / "systems.json").read_text())["states"]
ATOMS = {"4AKE": systems["4AKE"]["total_atoms"], "1AKE": systems["1AKE"]["total_atoms"], "LIVBP_open_1Z15": 47348, "LIVBP_closed_1Z16": 38410}
N1, V1, N2, V2 = 23558, 1002.4, 90906, 289.2
SLOPE = math.log(V2 / V1) / math.log(N2 / N1)
FACTOR = 0.76
OD = {"g6.xlarge": 0.8048, "g5.xlarge": 1.006, "g6e.xlarge": 1.861, "g6e.2xlarge": 2.24208}
NS_PER_STATE = 210.0                      # 3 replicas x 70 ns
OVERHEAD_HOURS = 0.4                      # boot, install (~4 min), gate (~6 min), upload; an estimate
EXTRAS = {"ebs_75GB_gp3": 0.133, "public_ipv4": 0.081, "s3_and_requests": 0.05}   # per ~16 h; EBS $0.08/GB-month, IPv4 $0.005/h, labelled estimates


def speed(atoms: int, scale: float = 1.0) -> float:
    return V1 * (atoms / N1) ** SLOPE * FACTOR * scale


def plan(states: tuple, scale: float = 1.0, rate: float = OD["g6.xlarge"]) -> dict:
    speeds = {s: speed(ATOMS[s], scale) for s in states}
    hours = sum(NS_PER_STATE / speeds[s] * 24 for s in states) + OVERHEAD_HOURS
    extras = sum(EXTRAS.values()) * hours / 16.0
    return {"ns_per_day": {s: round(v) for s, v in speeds.items()}, "hours": round(hours, 1), "compute_usd": round(hours * rate, 2),
            "all_in_usd": round(hours * rate + extras, 2)}


if __name__ == "__main__":
    out = {"anchor": {"L4_mixed_master_dhfr_23558": V1, "L4_mixed_master_factorix_90906": V2, "slope": round(SLOPE, 4), "factor": FACTOR},
           "atoms": ATOMS, "on_demand_usd_h": OD,
           "break_even_speed_vs_g6xlarge": {k: round(v / OD["g6.xlarge"], 2) for k, v in OD.items()},
           "adk": {f"speed x{s}": plan(("4AKE", "1AKE"), s) for s in (1.3, 1.0, 0.7, 0.5)},
           "livbp": {f"speed x{s}": plan(("LIVBP_open_1Z15", "LIVBP_closed_1Z16"), s) for s in (1.3, 1.0, 0.7)},
           "gate_formula_adk_central": round((420 / speed(ATOMS["4AKE"])) * 24 * OD["g6.xlarge"] + 0.5, 2),
           "slowest_4AKE_speed_that_still_passes_the_35_gate": round(420 * 24 * OD["g6.xlarge"] / (35 - 0.5), 1)}
    (PROJECT / "results" / "12-adk-explicit-validation" / "phase1_cost.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))
