"""Experiment 12b's analysis functions (folder `13-adk-1ake-largebox`): the frames as N/CA/C arrays, the start-frame gate G0, Layer A (C1, C2, R3, the
drift labels, the image-clearance columns) and Layer B (the Ensembits floors and held-out scores of one window of frames).

**This file is a copy of `experiments/12-adk-explicit-validation/analysis.py`, not an import of it** (a project experiment never imports another
experiment's module; `tools/check_layout.py` would not see the dependency either). What differs from that file, and nothing else does:

1. This docstring, and `MERGED` / `SOURCE_OF` / `BOX_EDGE_BUILT_NM` / `BOX_EDGE_PRODUCTION_NM`: the six replicas of this experiment come from two runs.
   `4AKE_r1..r3` are experiment 12's own frames (8.24 nm box as built, 8.09 nm in production); `1AKE_r1..r3` are experiment 12b's new frames
   (9.00 nm as built), with every simulation setting of experiment 12's 4AKE runs. Every row of every table says which.
2. `CLEAR_CLEAN_NM`, `CLEAR_CUTOFF_NM` and `clearance_label`: the registered clearance rule, which experiment 12 did not have (its image check was
   post-hoc and not registered). The rule is in README.md; `clearance_label` is the whole of it.
3. `layer_a` takes `clearance` and writes the clearance columns into every replica row and a `layer_b_status` into every horizon. With
   `clearance=None` the columns are `None` / `not_measured` -- never a zero, never a pass.

Everything else -- `kabsch_rmsd_many`, `radius_of_gyration`, `g0`, `per_frame_distances`, `drift_label`, `r3`, `chance_of`, `choices_for`,
`score_choice`, and every constant of experiment 12 -- is byte-identical to experiment 12's, so that the 4AKE half of the merged set reproduces
experiment 12's numbers exactly (`standin_test.py` proves it on a stand-in built from experiment 12's own frames).

Frame bookkeeping, stated once. The DCD of a replica holds 7,000 frames, frame i (0-based) at production time (i + 1) * 10 ps; the start structure
(`frame0.pdb`, t = 0, the end of the equilibration) is separate. A horizon is a slice of those 7,000 frames:

    H0.2 frames 0..19   H10 frames 0..999   H25 frames 0..2499   H70 frames 0..6999   B<k> frames 1000(k-1)..1000k-1

so H0.2 is the 20 frames from 10 to 200 ps (the README: "0 to 0.2 ns (20 frames)"); the start structure is the t = 0 frame of G0 only.
"""
from __future__ import annotations

import numpy as np

STRIDE_PS = 10.0
N_FRAMES = 7000
RESIDUES = 214
REPLICAS = ("4AKE_r1", "4AKE_r2", "4AKE_r3", "1AKE_r1", "1AKE_r2", "1AKE_r3")
STATE_OF = {"4AKE": "open", "1AKE": "closed"}
HORIZONS = {"H0.2": (0, 20), "H10": (0, 1000), "H25": (0, 2500), "H70": (0, 7000),
            **{f"B{k}": (1000 * (k - 1), 1000 * k) for k in range(1, 8)}}
G0_WITHIN_A = 2.0                  # README: frame 0 within 2.0 A of its own crystal (proposal registered with the freeze)
T_BAND_K = 2.0                     # R3: mean production temperature within 310 +/- 2 K
V_DRIFT = 0.03                     # R3: box volume, 60-70 ns against 10-20 ns, within 3% (the reading is in the README's changes)
LAST_NS = 1000                     # the drift rule's "last 10 ns": 1,000 frames

# -- what the merged six are (difference 1) ------------------------------------------------------------------------
NEW = ("1AKE_r1", "1AKE_r2", "1AKE_r3")                 # the replicas this experiment produced
SOURCE_OF = {n: ("12b" if n in NEW else "exp12") for n in REPLICAS}
BOX_EDGE_BUILT_NM = {"exp12": 8.237, "12b": None}       # 12b's is filled from its own systems.json by run.py; experiment 12's is in its systems.json
BOX_EDGE_PRODUCTION_NM = {"exp12": 8.09, "12b": None}   # the mean lattice edge measured in production, filled by run.py from the frames
MERGED = ("4AKE_r1..r3 are experiment 12's frames (rhombic dodecahedron, 8.237 nm as built); 1AKE_r1..r3 are experiment 12b's, in a box sized for the "
          "OPEN state instead of the closed one (the edges actually measured are in `provenance`), with identical settings: amber14 ff14SB + TIP3P, "
          "150 mM NaCl, 310 K LangevinMiddle 1/ps, PME, HBonds, 4 fs with hydrogen mass repartitioning, 160 ps restrained equilibration, 10 ps stride, "
          "3 x 70 ns, OpenMM 8.6.1 CUDA mixed on one g6.xlarge")

# -- the registered clearance rule (difference 2) ------------------------------------------------------------------
CLEAR_CLEAN_NM = 1.2               # at or above this, over ALL saved frames of the window: clean
CLEAR_CUTOFF_NM = 1.0              # the runner's nonbonded cutoff; below it, the window is `incomplete` for Layer B


def clearance_label(min_nm) -> str:
    """The registered rule, per replica and per window, on the MINIMUM heavy-atom image clearance over ALL saved frames of that window (not only
    the frames a frame choice gives the tokenizer):

        >= 1.2 nm                     clean
        >= 1.0 nm and < 1.2 nm        contact_warning -- scored, and labelled wherever the number appears
        <  1.0 nm (the cutoff)        incomplete      -- that replica's window is not scored for Layer B, and is not a zero either

    A window whose clearance has not been measured is `not_measured`, which is also not a pass."""
    if min_nm is None:
        return "not_measured"
    if min_nm >= CLEAR_CLEAN_NM:
        return "clean"
    if min_nm >= CLEAR_CUTOFF_NM:
        return "contact_warning"
    return "incomplete"


def label(name: str) -> tuple:
    """('4AKE_r2') -> ('open', 2): the state name experiment 05's functions use, and the replica number."""
    state, number = name.split("_r")
    return STATE_OF[state], int(number)


# -- the geometry --------------------------------------------------------------------------------------------------

def kabsch_rmsd_many(frames_ca: np.ndarray, reference: np.ndarray) -> np.ndarray:
    """(F, L, 3) and (L, 3) -> (F,) Ca RMSD in angstroms after one least-squares superposition of each frame on the reference, over every residue given.
    The singular-value form (no rotation matrix), with the reflection case handled: the same quantity as `pairs.ca_rmsd`, vectorised."""
    x = np.asarray(frames_ca, np.float64)
    y = np.asarray(reference, np.float64)
    x = x - x.mean(1, keepdims=True)
    y = y - y.mean(0, keepdims=True)
    h = np.einsum("fli,lj->fij", x, y)
    u, s, vt = np.linalg.svd(h)
    sign = np.sign(np.linalg.det(u) * np.linalg.det(vt))
    s[:, 2] *= sign
    e0 = (x ** 2).sum((1, 2)) + (y ** 2).sum()
    msd = np.maximum(e0 - 2.0 * s.sum(1), 0.0) / len(y)
    return np.sqrt(msd)


def radius_of_gyration(ca: np.ndarray) -> np.ndarray:
    """(F, L, 3) -> (F,) Ca radius of gyration in angstroms."""
    x = np.asarray(ca, np.float64)
    x = x - x.mean(1, keepdims=True)
    return np.sqrt((x ** 2).sum(2).mean(1))


# -- G0 ------------------------------------------------------------------------------------------------------------

def g0(frame0: dict, crystals: dict) -> dict:
    """frame0: replica name -> (L, 3, 3) at t = 0; crystals: '4AKE' / '1AKE' -> (L, 3, 3). Every Ca (the README's 7.13 A and 19.46 / 16.37 A are on all 214)."""
    out = {}
    for name, coords in frame0.items():
        own = name.split("_r")[0]
        other = "1AKE" if own == "4AKE" else "4AKE"
        d = {s: float(kabsch_rmsd_many(coords[None, :, 1], crystals[s][:, 1])[0]) for s in ("4AKE", "1AKE")}
        out[name] = {"rmsd_4AKE_A": d["4AKE"], "rmsd_1AKE_A": d["1AKE"], "rg_A": float(radius_of_gyration(coords[None, :, 1])[0]),
                     "nearer_own": bool(d[own] < d[other]), "own_A": d[own], "within_limit": bool(d[own] <= G0_WITHIN_A)}
        out[name]["passes"] = out[name]["nearer_own"] and out[name]["within_limit"]
    return out


# -- Layer A -------------------------------------------------------------------------------------------------------

def per_frame_distances(backbones: dict, crystals: dict, ends: int) -> dict:
    """Per replica, for all 7,000 frames: trimmed Ca RMSD to its own crystal and to the other (one fit over the residues but the first and last `ends`)."""
    out = {}
    for name, array in backbones.items():
        own = name.split("_r")[0]
        other = "1AKE" if own == "4AKE" else "4AKE"
        ca = array[:, ends:-ends, 1]
        out[name] = {"own": kabsch_rmsd_many(ca, crystals[own][ends:-ends, 1]), "other": kabsch_rmsd_many(ca, crystals[other][ends:-ends, 1])}
    return out


def drift_label(own: np.ndarray, other: np.ndarray, stay_own: float) -> dict:
    """README, drift rule: holds = C1 passes in the window (at least `stay_own` of its frames nearer its own crystal); crosses = at least `stay_own`
    of the frames of the window's last 10 ns (the whole window if shorter) nearer the other crystal; mixed = anything else."""
    nearer_own = float((own < other).mean())
    tail = slice(max(0, len(own) - LAST_NS), len(own))
    nearer_other_tail = float((other[tail] < own[tail]).mean())
    label_ = "holds" if nearer_own >= stay_own else "crosses" if nearer_other_tail >= stay_own else "mixed"
    return {"label": label_, "closer_to_own_start": nearer_own, "tail_closer_to_other": nearer_other_tail,
            "median_own_A": float(np.median(own)), "median_other_A": float(np.median(other)),
            "first_own_A": float(own[0]), "last_own_A": float(own[-1])}


def r3(tables: dict, completed: dict) -> dict:
    """R3, per replica: completed (7,000 frames, all segments), mean production temperature within 310 +/- 2 K, nothing non-finite,
    the mean box volume of 60-70 ns within 3% of that of 10-20 ns. `tables`: name -> dict of the per-frame columns as float arrays."""
    out = {}
    for name, t in tables.items():
        finite = all(bool(np.isfinite(v).all()) for v in t.values())
        mean_t = float(np.mean(t["T_K"]))
        v = t["volume_nm3"]
        v_early, v_late = float(v[1000:2000].mean()), float(v[6000:7000].mean())
        drift = v_late / v_early - 1.0
        out[name] = {"completed": bool(completed[name]), "mean_T_K": mean_t, "T_ok": bool(abs(mean_t - 310.0) <= T_BAND_K), "finite": finite,
                     "volume_10_20ns_nm3": v_early, "volume_60_70ns_nm3": v_late, "volume_change": drift, "volume_ok": bool(abs(drift) <= V_DRIFT),
                     "volume_full_range_over_mean_10_70ns": float((v[1000:].max() - v[1000:].min()) / v[1000:].mean()),
                     "passes": bool(completed[name] and abs(mean_t - 310.0) <= T_BAND_K and finite and abs(drift) <= V_DRIFT)}
    return out


def layer_a(backbones: dict, crystals: dict, tables: dict, completed: dict, mf, clearance: dict | None = None) -> dict:
    """G0 is separate. For every horizon: C1 and C2 by the repository's `mf.stay_apart` (constants unchanged), the per-replica drift labels from per-frame
    distances, the per-state 'held' flag, the clearance columns of the registered rule, and R3 once (it is about the whole run).

    `clearance`: replica -> {"windows": {horizon: {"min_nm": float}}, "source": str} as `run.py clearance` writes it, or None before it has been measured."""
    ends = mf.STAY_TRIM
    distances = per_frame_distances(backbones, crystals, ends)
    starts = {"open": crystals["4AKE"], "closed": crystals["1AKE"]}
    out = {"constants": {"STAY_OWN": mf.STAY_OWN, "STAY_GAP": mf.STAY_GAP, "STAY_START": mf.STAY_START, "STAY_TRIM": mf.STAY_TRIM},
           "clearance_rule": {"clean_at_or_above_nm": CLEAR_CLEAN_NM, "incomplete_below_nm": CLEAR_CUTOFF_NM,
                              "over": "the minimum heavy-atom image clearance of ALL saved frames of the window"},
           "horizons": {}, "r3": r3(tables, completed)}
    for horizon, (a, b) in HORIZONS.items():
        window = {label(n): backbones[n][a:b] for n in backbones}
        sa = mf.stay_apart(window, starts, {"platform": "pass"})            # C3 is not available here; the dummy verdict is ignored below
        labels = {n: drift_label(distances[n]["own"][a:b], distances[n]["other"][a:b], mf.STAY_OWN) for n in backbones}
        for n in backbones:                                                 # my per-frame numbers against the repository's, same definition
            theirs = sa["replicas"][f"{label(n)[0]}_r{label(n)[1]}"]["closer_to_own_start"]
            if abs(theirs - labels[n]["closer_to_own_start"]) > 1e-12:
                raise SystemExit(f"{horizon} {n}: closer_to_own_start {labels[n]['closer_to_own_start']} differs from mf.stay_apart's {theirs}")
        for n in backbones:                                                 # difference 3: the clearance columns, on every Layer A row
            measured = ((clearance or {}).get(n) or {}).get("windows", {}).get(horizon, {}).get("min_nm")
            labels[n]["source"] = SOURCE_OF.get(n, "unknown")
            labels[n]["clearance_min_nm"] = measured
            labels[n]["clearance"] = clearance_label(measured)
        held = {s: all(labels[n]["label"] == "holds" for n in labels if n.startswith(s)) for s in ("4AKE", "1AKE")}
        bad = [n for n in backbones if labels[n]["clearance"] == "incomplete"]
        unknown = [n for n in backbones if labels[n]["clearance"] == "not_measured"]
        warned = [n for n in backbones if labels[n]["clearance"] == "contact_warning"]
        out["horizons"][horizon] = {"frames": [a, b], "t_ps": [(a + 1) * STRIDE_PS, b * STRIDE_PS], "c1_own_side": sa["c1_own_side"], "c2_gap_kept": sa["c2_gap_kept"],
                                    "between_median_A": sa["between_median_A"], "within_median_A": sa["within_median_A"],
                                    "between_over_within": sa["between_over_within"], "start_rmsd_A": sa["start_rmsd_A"], "between_over_start": sa["between_over_start"],
                                    "replicas": labels, "state_held": held,
                                    "both_states_held": bool(held["4AKE"] and held["1AKE"]),
                                    "layer_b_status": ("not_measured" if unknown else "incomplete" if bad else "contact_warning" if warned else "clean"),
                                    "clearance_incomplete_replicas": bad, "clearance_warning_replicas": warned, "clearance_not_measured_replicas": unknown}
    return out


# -- Layer B -------------------------------------------------------------------------------------------------------

def chance_of(prepared: dict) -> float:
    tokens = np.concatenate([e.item.tokens0 for e in prepared.values()])
    usage = np.unique(tokens, return_counts=True)[1] / len(tokens)
    return float(1.0 - (usage ** 2).sum())


def choices_for(trajectory: np.ndarray, backbone, mf, with_seeds_zero_to_four: bool) -> dict:
    """Name -> frame indices within the window, for one replica: experiment 05's own choices by their own names (`mf.frame_choices`: P1, P5, P10, P10fps,
    P1d0..9, R1s1..5, R5s1..5, R10s1..5), plus the README's five random P = 10 sets with seeds 0 to 4 as `R10z0`..`R10z4`."""
    out = mf.frame_choices(trajectory)
    if with_seeds_zero_to_four:
        for seed in range(5):
            out[f"R10z{seed}"] = backbone.choose_frames(len(trajectory), 10, "random", seed)
    return out


def score_choice(measurer, prep, rvq, mf, trajectories: dict, choices: dict, name: str, key: str, frames_label: bool = True) -> dict:
    """One frame choice for six replicas: prepare, analyse (36 triples, 15 pairs), floors, held-out. `trajectories`: (state, k) -> array; `choices`: (state, k) -> name -> idx."""
    ens, state_of = {}, {}
    for (state, k), trajectory in trajectories.items():
        lab = f"{state}_r{k}"
        ens[lab] = prep.prepare(f"{key}/{lab}", trajectory, choices[(state, k)][name])
        state_of[lab] = state
    analysis = mf.analyse(measurer, ens, state_of, between_fn=rvq.between, measures=rvq.MEASURES)
    held, floor = mf.held_out(analysis, rvq.MEASURES), mf.floors(analysis, rvq.MEASURES)
    for m in rvq.MEASURES:                          # the six same-state pairs are open_r1-r2, r1-r3, r2-r3 then closed_r1-r2, r1-r3, r2-r3
        pair_means = floor[m]["same_pair_means"]
        if len(pair_means) != 6 or [tuple(sorted((x.split("_r")[0] for x in pair))) for pair in analysis.same_pairs] != [("open", "open")] * 3 + [("closed", "closed")] * 3:
            raise SystemExit("the same-state pairs are not three open then three closed")
        floor[m]["same_mean_open"], floor[m]["same_mean_closed"] = float(np.mean(pair_means[:3])), float(np.mean(pair_means[3:]))
    verdicts = {f"latent_vs_{c}": mf.verdict(mf.gap(held["latent"]["per_triple"], held[c]["per_triple"])) for c in ("flip", "flip2", "flip3", "codeword", "cw2", "cw3")}
    out = {"floors": floor, "held_out": held, "verdicts": verdicts, "chance_flip": chance_of(ens)}
    if frames_label:
        out["frames"] = {f"{state}_r{k}": [int(i) for i in choice[name]] for (state, k), choice in choices.items()}
    return out
