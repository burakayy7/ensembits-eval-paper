"""Multi-frame hinge benchmark: MD ensembles of two states, scored at 1, 5 and 10 frames.

    python -I run.py freeze        # record the README's hash, once, before any score
    python -I run.py runs          # find the sealed runs, hold them to the expected sizes -> runs.json
    python -I run.py separation    # did the states stay two states? No Ensembits. -> separation.result.json
    python -I run.py score         # the reproduction gate on AdK first, then every protein and frame choice
    python -I run.py report        # CSVs and report.md from the scores

Run as `python -I` from the project's own interpreter. The question, the definitions,
the decision rules and the predictions are in README.md, written before any frame of
the new simulations was looked at; `score` refuses to run if the frozen part of it
has changed.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import sys
import time
import warnings
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ROOT = PROJECT.parents[1]
sys.path.insert(0, str(PROJECT))

from ensembits_eval import backbone, baselines, frames, hingebench as hb, model, multiframe as mf, pairs, sweep, vendor   # noqa: E402

warnings.filterwarnings("ignore", message="All-NaN slice")

NAME = "05-multiframe-hinge-benchmark"
OUT = PROJECT / "results" / NAME
README = HERE / "README.md"
FROZEN = HERE / "preregistered.json"
STRUCTURES = HERE / "structures.json"
RUNS = HERE / "runs.json"
EXP03 = PROJECT / "results" / "03-baselines-and-hinge-panel" / "adk-md.result.json"
SEPARATION = OUT / "separation.result.json"
SCORES = OUT / "scores.result.json"
MARKER = "\n## Changes after this was frozen"
STATES = ("open", "closed")
REPLICAS = 3
GATE = 1e-6                                      # the reproduction gate, README

# protein -> (residues, atoms) the sealed ensembles must have (README; computed with PDBFixer before launch;
# adk: experiment 02's ensembles, 3,341 atoms)
EXPECTED = {"adk": (214, 3341), "lao": (238, 3649), "mbp": (370, 5737), "arf6": (164, 2675)}
ADK_RUNS = {"open": "run_0118_4ake_sample", "closed": "run_0119_1ake_sample"}
PROTEINS = ("adk", "lao", "mbp", "arf6")
TRIM_ENDS = 5                                    # residues left out of the classes at each end of the chain (README, "Changes")
LEAVE_OUT = {"mbp": (311, 312, 313, 314)}        # 1-based; 1ANF's distorted peptide, Ala312-Lys313, and one residue either side


class Problem(Exception):
    """A protein whose frames are not what the plan was to make: it is recorded and left out, not scored."""


def sha(text: bytes) -> str:
    return hashlib.sha256(text).hexdigest()


def frozen_text() -> bytes:
    text = README.read_text()
    if MARKER not in text:
        raise SystemExit(f"{README.name} has no '{MARKER.strip()}' heading; that is where the frozen part ends")
    return text.split(MARKER)[0].encode()


def write(path: Path, payload: dict):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=1, default=float) + "\n")
    print(f"wrote {path.relative_to(ROOT)}")


def assay_json(*args) -> dict | list:
    """Ask the platform with its own command line, the way a project may."""
    done = subprocess.run(["python3", "-m", "assay", *args], cwd=ROOT, capture_output=True, text=True)
    if done.returncode != 0:
        raise Problem(f"python3 -m assay {' '.join(args)}: {done.stderr.strip() or done.stdout.strip()}")
    return json.loads(done.stdout)


# -- freeze ------------------------------------------------------------------------

def freeze(_):
    if FROZEN.exists():
        raise SystemExit(f"{FROZEN.name} exists: the README was frozen at "
                         f"{json.loads(FROZEN.read_text())['frozen_utc']}; a change goes under the README's last heading")
    write(FROZEN, {"readme_sha256_above_the_changes_heading": sha(frozen_text()),
                   "frozen_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                   "note": "frozen before any frame of the new simulations was looked at and before any Ensembits score"})
    return 0


def check_frozen():
    if not FROZEN.exists():
        raise SystemExit("the README has not been frozen: run `run.py freeze` first")
    recorded = json.loads(FROZEN.read_text())["readme_sha256_above_the_changes_heading"]
    if sha(frozen_text()) != recorded:
        raise SystemExit("the frozen part of README.md has changed since it was frozen; "
                         "put the change under 'Changes after this was frozen', not above it")


# -- the runs ---------------------------------------------------------------------------

def find_runs(_):
    """Which sealed ensemble is each state of each protein. A protein whose runs are missing, doubled, of the wrong size or short
    of frames is recorded as `{"problem": ...}` and is `incomplete`; it is never scored or pooled, and the others go on."""
    structures = json.loads(STRUCTURES.read_text())
    out = {}
    for key in PROTEINS:
        out[key] = {}
        try:
            for state in STATES:
                if key == "adk":
                    run_id = ADK_RUNS[state]
                else:
                    found = assay_json("ensembles", "list", "--label", f"{key}_{state}", "--json")
                    found = [f for f in found if f.get("sealed", True)]
                    if len(found) != 1:
                        raise Problem(f"{len(found)} sealed ensembles labelled {key}_{state}; expected one "
                                      f"(has the run finished, or been run twice?)")
                    run_id = found[0]["run_id"]
                ens = frames.get(run_id, verdicts=("pass", "fail", "incomplete", "unknown"))
                record = assay_json("show", run_id, "--json")
                residues, atoms = EXPECTED[key]
                if (ens.residues, ens.atoms) != (residues, atoms):
                    raise Problem(f"{run_id}: {ens.residues} residues and {ens.atoms} atoms; expected {residues} and {atoms}. "
                                  f"One chain is what the plan was to simulate: refused.")
                if len(ens.members) != REPLICAS or {m.frames for m in ens.members} != {100}:
                    raise Problem(f"{run_id}: {len(ens.members)} replicas of {sorted({m.frames for m in ens.members})} frames; "
                                  f"expected {REPLICAS} of 100")
                source = structures[key]["states"][state]
                out[key][state] = {
                    "run": run_id, "entry": source["entry"], "chain": source["chain"], "start_file": source["input"],
                    "residues": ens.residues, "atoms": ens.atoms, "replicas": len(ens.members), "verdict": ens.verdict,
                    "spec_hash": ens.spec_hash, "code_rev": ens.code_rev, "wall_seconds": record.get("seconds"),
                    "metrics": {k: v for k, v in (record.get("metrics") or {}).items()},
                    "cite": ens.cite()}
                print(f"{key:5s} {state:6s} {run_id:30s} {ens.verdict:6s} {ens.residues} residues {ens.atoms} atoms "
                      f"{(record.get('seconds') or 0) / 60:5.1f} min")
        except (Problem, frames.ensembles.EnsembleError) as error:
            out[key] = {"problem": str(error)}
            print(f"{key:5s} incomplete \u2014 {error}")
    write(RUNS, out)
    return 0


def start_structure(entry: dict) -> np.ndarray:
    structure = backbone.read_pdb(ROOT / entry["start_file"], entry["chain"])
    if len(structure.coords) != 1:
        raise SystemExit(f"{entry['start_file']} has {len(structure.coords)} models")
    return structure.coords[0].astype(np.float32)


def load(key: str, runs: dict):
    """The ensembles of a protein, every frame of every replica, and the two start structures."""
    ensembles, trajectories, starts, verdicts = {}, {}, {}, {}
    for state in STATES:
        entry = runs[key][state]
        ens = frames.get(entry["run"], verdicts=("pass", "fail", "incomplete", "unknown"))
        ensembles[state], verdicts[state] = ens, ens.verdict
        starts[state] = start_structure(entry)
        if len(starts[state]) != ens.residues:
            raise SystemExit(f"{entry['run']}: the start structure has {len(starts[state])} residues, "
                             f"the ensemble {ens.residues}")
        for k, member in enumerate(ens.members[:REPLICAS], 1):
            trajectories[(state, k)] = backbone.load(ens, member)
    return ensembles, trajectories, starts, verdicts


# -- the separation check, no Ensembits ----------------------------------------------------------

def input_notes(key: str, runs: dict, ensembles: dict, trajectories: dict, starts: dict) -> dict:
    """Two things the independent check of the inputs said to look at, in the saved frames:
    the disulfides (are SG-SG distances those of a bond?) and, for MBP closed, the omega angle of
    Ala312-Lys313, which is distorted in 1ANF."""
    import mdtraj
    notes = {}
    for state in STATES:
        ens = ensembles[state]
        top = mdtraj.load_pdb(str(ens.topology)).topology
        sg = [a.index for a in top.atoms if a.name == "SG"]
        if len(sg) >= 2:
            traj = mdtraj.load_dcd(str(ens.members[0].path), top=str(ens.topology))
            pairs_ = [(i, j) for n, i in enumerate(sg) for j in sg[n + 1:]
                      if np.linalg.norm(traj.xyz[0, i] - traj.xyz[0, j]) < 0.3]
            if pairs_:
                d = np.linalg.norm(traj.xyz[:, [p[0] for p in pairs_]] - traj.xyz[:, [p[1] for p in pairs_]], axis=2) * 10
                notes.setdefault("disulfides", {})[state] = {
                    "pairs_within_3A_in_frame_0": [[top.atom(i).residue.resSeq, top.atom(j).residue.resSeq] for i, j in pairs_],
                    "sg_sg_median_A": [round(float(np.median(d[:, k])), 2) for k in range(len(pairs_))],
                    "sg_sg_max_A": [round(float(d[:, k].max()), 2) for k in range(len(pairs_))]}
    if key == "mbp":
        for state in STATES:
            traj = np.concatenate([trajectories[(state, k)] for k in range(1, REPLICAS + 1)])
            i = 311                                       # residue 312, 0-based; numbering 1-370 is contiguous
            omega = pairs._dihedral(traj[:, i, 1], traj[:, i, 2], traj[:, i + 1, 0], traj[:, i + 1, 1])
            notes.setdefault("omega_312_313_deg", {})[state] = {
                "start": float(pairs._dihedral(starts[state][i, 1], starts[state][i, 2], starts[state][i + 1, 0], starts[state][i + 1, 1])),
                "frames_median": float(np.median(omega)), "frames_min": float(omega.min()), "frames_max": float(omega.max())}
    return notes


def separation(_):
    runs = json.loads(RUNS.read_text())
    out, cites = {}, []
    print(f"{'protein':7s} {'status':38s} {'between':>8s} {'within':>7s} {'ratio':>6s} {'starts':>7s} {'own side (min over replicas)':>30s}")
    for key in PROTEINS:
        if "problem" in runs[key]:
            out[key] = {"status": "incomplete \u2014 frames missing or not what the plan made", "problem": runs[key]["problem"]}
            print(f"{key:7s} {out[key]['status']}: {runs[key]['problem']}")
            continue
        ensembles, trajectories, starts, verdicts = load(key, runs)
        result = mf.stay_apart(trajectories, starts, verdicts)
        result["input_notes"] = input_notes(key, runs, ensembles, trajectories, starts)
        out[key] = result
        cites += [ensembles[s].cite() for s in STATES]
        worst = min(v["closer_to_own_start"] for v in result["replicas"].values())
        print(f"{key:7s} {result['status']:38s} {result['between_median_A']:8.2f} {result['within_median_A']:7.2f} "
              f"{result['between_over_within']:6.2f} {result['start_rmsd_A']:7.2f} {worst:30.2f}")
    write(SEPARATION, {"experiment": NAME, "stage": "separation", "ensembles": cites,
                       "definition": "README, 'Did the two states stay two states?' as amended in 'Changes after this was frozen': "
                                     "Ca RMSD without the first and last 5 residues; C1 own side >= 90% of every replica's "
                                     "frames, C2 between >= 1.25 x within and >= 0.5 x the start RMSD (all 10 x 10 frame pairs "
                                     "of each replica pair), C3 platform verdict pass",
                       "thresholds": {"own": mf.STAY_OWN, "gap": mf.STAY_GAP, "start": mf.STAY_START, "trim_residues_each_end": mf.STAY_TRIM},
                       "proteins": out,
                       "not_shown": ["that a state that stayed apart for 0.2 ns would for longer",
                                     "anything about the open-closed transition"]})
    return 0


# -- the pair, as structures ----------------------------------------------------------------------------

def classes_of(starts: dict) -> dict:
    """Residue classes from the two start structures alone (`hingebench.geometry`, one frame each)."""
    a, b = starts["open"], starts["closed"]
    n = len(a)
    join = (np.linalg.norm(a[:-1, 2] - a[1:, 0], axis=-1) <= hb.BOND_MAX) & \
           (np.linalg.norm(b[:-1, 2] - b[1:, 0], axis=-1) <= hb.BOND_MAX)
    mask = np.ones(n, bool)
    mask[:-1] &= join
    mask[1:] &= join
    numbers = np.arange(1, n + 1)
    geometry = hb.geometry(hb.Pair(a, b, numbers, numbers, join, mask, None, "A", "A", n, n))
    arrays = geometry["arrays"]
    return {"hinge": arrays["hinge"], "unchanged": arrays["unchanged"], "rigid": arrays["rigid"],
            "nn_changed": arrays["nn_changed"], "sizes": geometry["summary"]["class_sizes"],
            "ca_rmsd_A": geometry["summary"]["ca_rmsd_aligned"], "nn_changed_fraction": geometry["summary"]["nn_changed_fraction"]}


def trimmed(classes: dict, key: str) -> dict:
    """The same classes without the first and last `TRIM_ENDS` residues and, for MBP, residues 311-314: an end of the chain
    turns in the start pair because it is free, and 1ANF's peptide at 312-313 is distorted in the entry, so neither says
    where a hinge is. Sizes are returned with them."""
    n = len(classes["hinge"])
    keep = np.ones(n, bool)
    keep[:TRIM_ENDS] = False
    keep[n - TRIM_ENDS:] = False
    for i in LEAVE_OUT.get(key, ()):
        keep[i - 1] = False
    out = {k: np.asarray(classes[k], bool) & keep for k in ("hinge", "unchanged", "rigid", "nn_changed")}
    out["sizes"] = {k: int(v.sum()) for k, v in out.items()}
    out["left_out"] = int((~keep).sum())
    return out


# -- the reproduction gate ---------------------------------------------------------------------------------

def reproduction_gate(measurer, prep, runs):
    """AdK at P = 1 and P = 10 from run_0118 and run_0119, against experiment 03's own result file."""
    old = json.loads(EXP03.read_text())["results"]
    ensembles, trajectories, starts, verdicts = load("adk", runs)
    choices = {k: mf.frame_choices(t) for k, t in trajectories.items()}
    out = {}
    for label, name in (("P=1", "P1"), ("P=10", "P10")):
        analysis = build("adk", trajectories, choices, name, prep, measurer)
        held, floor = mf.held_out(analysis), mf.floors(analysis)
        theirs = old[label]
        pairs_ = {"triples": (len(analysis.triples), theirs["triples"])}
        for mine_name, their_name in (("flip", "token"), ("latent", "latent"), ("codeword", "codeword"),
                                      ("jaccard", "jaccard"), ("descriptor", "descriptor")):
            pairs_[f"held-out {mine_name}"] = (held[mine_name]["score"], theirs["held_out"][their_name]["score"])
        for m in baselines.MEASURES:
            their_m = "flip" if m == "flip" else m
            pairs_[f"same-state mean {m}"] = (floor[m]["same_mean"], theirs["measures_between_vs_same"][their_m]["same_mean"])
            pairs_[f"between-state mean {m}"] = (floor[m]["between_mean"], theirs["measures_between_vs_same"][their_m]["between_mean"])
            pairs_[f"residue-level AUC {m}"] = (floor[m]["residue_auc"], theirs["measures_between_vs_same"][their_m]["auc_between_vs_same"])
        worst = max(abs(a - b) for a, b in pairs_.values())
        out[label] = {"largest_difference": float(worst), "against": EXP03.name,
                      "values": {k: {"now": float(a), "experiment_03": float(b)} for k, (a, b) in pairs_.items()}}
        print(f"  reproduction {label}: held-out latent {held['latent']['score']:.4f} "
              f"(experiment 03: {theirs['held_out']['latent']['score']:.4f}), "
              f"flip {held['flip']['score']:.4f}, jaccard {held['jaccard']['score']:.4f}, "
              f"descriptor {held['descriptor']['score']:.4f}; largest difference {worst:.1e}")
        if worst >= GATE:
            bad = {k: (a, b) for k, (a, b) in pairs_.items() if abs(a - b) >= GATE}
            raise SystemExit(f"the reproduction gate failed at {label} (largest difference {worst:.2e}, limit {GATE:.0e}); "
                             f"nothing else is scored.\n" + "\n".join(f"  {k}: now {a!r}, then {b!r}" for k, (a, b) in bad.items()))
    return out


def build(key: str, trajectories: dict, choices: dict, name: str, prep: mf.Preparer, measurer):
    """One protein at one frame choice: prepare its six ensembles and analyse them."""
    ensembles, state_of = {}, {}
    for (state, k), trajectory in trajectories.items():
        label = f"{state}_r{k}"
        ensembles[label] = prep.prepare(f"{key}/{label}", trajectory, choices[(state, k)][name])
        state_of[label] = state
    return mf.analyse(measurer, ensembles, state_of)


def choice_names():
    return ["P1", "P5", "P10", "P10fps"] + [f"P1d{k}" for k in range(10)] + [f"R{p}s{s}" for p in (1, 5, 10) for s in range(1, 6)]


def score(arguments):
    check_frozen()
    tok = model.Tokenizer(arguments.device)
    measurer = baselines.Measurer(tok)
    prep = mf.Preparer(measurer)
    runs = json.loads(RUNS.read_text())
    separated = json.loads(SEPARATION.read_text())["proteins"]
    print("the reproduction gate: AdK at P = 1 and P = 10 against experiment 03")
    started = time.time()
    reproduction = reproduction_gate(measurer, prep, runs)
    print(f"  passed in {time.time() - started:.0f} s\n")
    result = {"experiment": NAME, "stage": "score", "env": frames.env_digest(PROJECT), "model": vendor.model(),
              "device": arguments.device, "ensembles": [], "readme_sha256": sha(frozen_text()),
              "reproduces_experiment_03": reproduction, "decoder": "skipped", "proteins": {}}
    result["incomplete"] = {}
    for key in PROTEINS:
        if "problem" in runs[key]:
            result["incomplete"][key] = runs[key]["problem"]
            print(f"{key}: incomplete \u2014 {runs[key]['problem']}; not scored")
            continue
        ensembles, trajectories, starts, verdicts = load(key, runs)
        result["ensembles"] += [ensembles[s].cite() for s in STATES]
        classes = classes_of(starts)
        kept = trimmed(classes, key)
        print(f"{key}: {separated[key]['status']}; classes {classes['sizes']}; without the ends {kept['sizes']}")
        entry = {"status": separated[key]["status"], "residues": len(starts["open"]), "classes": classes["sizes"],
                 "classes_trimmed": kept["sizes"], "residues_left_out_of_classes": kept["left_out"],
                 "ca_rmsd_between_starts_A": classes["ca_rmsd_A"], "nn_changed_fraction": classes["nn_changed_fraction"],
                 "frames": {}, "choices": {}}
        choices = {k: mf.frame_choices(t) for k, t in trajectories.items()}
        for (state, k), idx in choices.items():
            entry["frames"][f"{state}_r{k}"] = {name: [int(i) for i in v] for name, v in idx.items()}
        for name in choice_names():
            began = time.time()
            analysis = build(key, trajectories, choices, name, prep, measurer)
            entry["choices"][name] = {
                "floors": mf.floors(analysis), "held_out": mf.held_out(analysis),
                "localisation": mf.localisation(analysis, kept["hinge"], kept["unchanged"]),
                "localisation_untrimmed": mf.localisation(analysis, classes["hinge"], classes["unchanged"]),
                "rigid": mf.rigid_leak(analysis, kept["rigid"]),
                "rigid_untrimmed": mf.rigid_leak(analysis, classes["rigid"])}
            if name in ("P1", "P5", "P10", "P10fps"):
                h = entry["choices"][name]["held_out"]
                print(f"  {name:7s} held-out " + "  ".join(f"{m} {h[m]['score']:.3f}" for m in mf.MEASURES) + f"   ({time.time() - began:.0f} s)")
        result["proteins"][key] = entry
    write(SCORES, result)
    return 0


# -- the report ----------------------------------------------------------------------------------------------

LIGANDS = {"adk": {"open": "none in 4AKE", "closed": "Ap5A (1AKE) not simulated; waters dropped"},
           "lao": {"open": "none in 2LAO", "closed": "lysine (HETATM LYS 240 in 1LST) not simulated"},
           "mbp": {"open": "none in 1OMP", "closed": "maltose (GLC B1, B2 in 1ANF) not simulated"},
           "arf6": {"open": "GDP, BME (covalent on Cys155), NH4 not simulated; residues 2-10 left out to match 2J5X",
                    "closed": "GSP and Mg2+ not simulated"}}
TITLES = {"adk": "AdK", "lao": "LAO", "mbp": "MBP", "arf6": "ARF6"}


def write_csv(path: Path, rows: list):
    if not rows:
        return
    columns = list(dict.fromkeys(k for r in rows for k in r))
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for r in rows:
            writer.writerow({k: ("" if r.get(k) is None else (f"{r[k]:.8g}" if isinstance(r.get(k), float) else r.get(k))) for k in columns})
    print(f"wrote {path.relative_to(ROOT)} ({len(rows)} rows)")


def manifest_rows(runs: dict, separated: dict, structures: dict) -> list:
    out = []
    for key in PROTEINS:
        if "problem" in runs[key]:
            out.append({"protein": key, "name": structures[key]["protein"], "stay_apart_status": separated[key]["status"],
                        "problem": runs[key]["problem"]})
            continue
        for state in STATES:
            entry, s = runs[key][state], structures[key]["states"][state]
            sep = separated[key]
            metrics = entry["metrics"]
            out.append({
                "protein": key, "name": structures[key]["protein"], "state": state, "entry": entry["entry"], "chain": entry["chain"],
                "residues": entry["residues"], "atoms": entry["atoms"], "expected_residues": EXPECTED[key][0], "expected_atoms": EXPECTED[key][1],
                "ligand_handling": LIGANDS[key][state], "closed_state_unliganded": state == "closed",
                "input_file": entry["start_file"], "input_sha256": s.get("sha256", "(experiment 02's data/inputs file)"),
                "plan": "plans/adk.toml" if key == "adk" else f"plans/hinge-{key}.toml",
                "run": entry["run"], "spec_hash": entry["spec_hash"], "code_rev": entry["code_rev"], "replicas": entry["replicas"],
                "frames_per_replica": 100, "platform_verdict": entry["verdict"],
                "native_contacts": metrics.get("native_contacts_fraction"), "ss_retained": metrics.get("ss_retained"),
                "rg_drift": metrics.get("rg_drift_fraction"), "ns_per_day": metrics.get("ns_per_day"),
                "wall_minutes": round(entry["wall_seconds"] / 60, 1) if entry.get("wall_seconds") else None,
                "stay_apart_status": sep["status"], "c1_own_side": sep["c1_own_side"], "c2_gap_kept": sep["c2_gap_kept"],
                "c3_platform_pass": sep["c3_platform_pass"], "between_median_A": sep["between_median_A"],
                "within_median_A": sep["within_median_A"], "start_rmsd_A": sep["start_rmsd_A"],
                "own_side_min": min(v["closer_to_own_start"] for k, v in sep["replicas"].items() if k.startswith(state))})
    return out


def tables(scores: dict, separated: dict, runs: dict, structures: dict) -> tuple:
    rows = sweep.verdict_rows(scores)
    robust = sweep.robust_rows(rows)
    macro = sweep.macro_rows(rows)
    P = scores["proteins"]
    shown = [k for k in PROTEINS if k in P]
    f, md = sweep.f, sweep.md
    t = {}

    def mark(k):
        return TITLES[k] + ("" if P[k]["status"] == "stayed apart" else " (not pooled)")

    t["manifest"] = md(["protein", "open → closed", "residues / atoms", "runs (open, closed)", "platform verdict", "wall min", "stay apart"],
                       [[TITLES[k], f"{runs[k]['open']['entry']} → {runs[k]['closed']['entry']}", f"{runs[k]['open']['residues']} / {runs[k]['open']['atoms']}",
                         f"{runs[k]['open']['run']}, {runs[k]['closed']['run']}", f"{runs[k]['open']['verdict']}, {runs[k]['closed']['verdict']}",
                         f"{(runs[k]['open']['wall_seconds'] or 0) / 60:.1f}, {(runs[k]['closed']['wall_seconds'] or 0) / 60:.1f}",
                         separated[k]["status"]] for k in shown])
    t["stay"] = md(["protein", "status", "between-state RMSD", "within-state RMSD", "ratio (need ≥ 1.25)", "start-to-start RMSD",
                    "between / start (need ≥ 0.5)", "own side, worst replica (need ≥ 0.90)", "C1", "C2", "C3"],
                   [[TITLES[k], separated[k]["status"], f(separated[k]["between_median_A"], 2), f(separated[k]["within_median_A"], 2),
                     f(separated[k]["between_over_within"], 2), f(separated[k]["start_rmsd_A"], 2), f(separated[k]["between_over_start"], 2),
                     f(min(v["closer_to_own_start"] for v in separated[k]["replicas"].values()), 2),
                     "yes" if separated[k]["c1_own_side"] else "NO", "yes" if separated[k]["c2_gap_kept"] else "NO",
                     "yes" if separated[k]["c3_platform_pass"] else "NO"] for k in shown])
    core = ("flip", "latent", "codeword", "jaccard", "descriptor", "angle", "z_pool")
    names = ("P1", "P5", "P10", "P10fps")

    def per_protein(getter, digits=3):
        return [[mark(k), m] + [f(getter(P[k]["choices"][n], m), digits) for n in names] for k in shown for m in core]

    head = ["protein", "measure", "P=1", "P=5", "P=10", "P=10 fps"]
    t["floor_same"] = md(head, per_protein(lambda c, m: c["floors"][m]["same_mean"]))
    t["floor_between"] = md(head, per_protein(lambda c, m: c["floors"][m]["between_mean"]))
    t["floor_ratio"] = md(head, per_protein(lambda c, m: c["floors"][m]["ratio"], 2))
    t["pair_auc"] = md(head, per_protein(lambda c, m: c["floors"][m]["pair_auc"], 2))
    t["pair_margin"] = md(head, per_protein(lambda c, m: c["floors"][m]["pair_margin"], 3))
    t["residue_auc"] = md(head, per_protein(lambda c, m: c["floors"][m]["residue_auc"], 3))
    t["heldout"] = md(head + ["Δ 1→10"],
                      [r + [f(P[k]["choices"]["P10"]["held_out"][m]["score"] - P[k]["choices"]["P1"]["held_out"][m]["score"], 3, True)]
                       for r, (k, m) in zip(per_protein(lambda c, m: c["held_out"][m]["score"]), [(k, m) for k in shown for m in core])])
    t["loc"] = md(head, per_protein(lambda c, m: c["localisation"][m]["auc_excess"], 2))
    t["loc_raw"] = md(head, per_protein(lambda c, m: c["localisation"][m]["auc"], 2))
    t["loc_untrimmed"] = md(head, per_protein(lambda c, m: c["localisation_untrimmed"][m]["auc_excess"], 2))
    t["rigid"] = md(head, per_protein(lambda c, m: c["rigid"][m]["auc"], 2))
    t["classes"] = md(["protein", "residues", "hinge (≥30°) all / without ends", "backbone-unchanged (<10°) all / without ends",
                       "strictly rigid all / without ends", "NN-changed", "Cα RMSD between starts"],
                      [[TITLES[k], P[k]["residues"], f"{P[k]['classes']['hinge']} / {P[k]['classes_trimmed']['hinge']}",
                        f"{P[k]['classes']['unchanged']} / {P[k]['classes_trimmed']['unchanged']}",
                        f"{P[k]['classes']['rigid']} / {P[k]['classes_trimmed']['rigid']}", P[k]["classes"]["nn_changed"],
                        f(P[k]["ca_rmsd_between_starts_A"], 2)] for k in shown])

    index = {(r["protein"], r["lead"], r["test"], r["comparator"], r["at"], r["basis"]): r for r in rows + robust}

    def cell(k, lead, test, comparator, at, basis="robust"):
        r = index[(k, lead, test, comparator, at, basis)]
        flag = (", ceiling" if r["ceiling"] else "") + (", unstable" if r.get("downgraded") else "")
        return f"{r['verdict']} ({r['mean_gap']:+.3f}{flag})"

    def seeds(k, lead, test, comparator, at):
        return "/".join(index[(k, lead, test, comparator, at, b)]["verdict"] for b in sweep.SEED_BASES)

    t["v1"] = md(["protein", "latent minus", "P=1", "P=5", "P=10", "P=10 fps alone"],
                 [[mark(k), c, cell(k, "latent", "level", c, "P1"), cell(k, "latent", "level", c, "P5"), cell(k, "latent", "level", c, "P10"),
                   cell(k, "latent", "level", c, "P10", "fps")] for k in shown for c in ("flip", "jaccard", "descriptor", "z_pool", "codeword", "angle")])
    t["v2"] = md(["protein", "Δ latent minus Δ", "label that survives a change of frames (gap of the even choice)", "even", "fps",
                  "P=1 averaged over ten draws", "five random sets"],
                 [[mark(k), c, cell(k, "latent", "delta", c, "1->10"), cell(k, "latent", "delta", c, "1->10", "even"),
                   cell(k, "latent", "delta", c, "1->10", "fps"), cell(k, "latent", "delta", c, "1->10", sweep.AVG),
                   seeds(k, "latent", "delta", c, "1->10")] for k in shown for c in ("flip", "jaccard", "descriptor", "z_pool", "codeword", "angle")])
    t["v2b"] = md(["protein", "Δ … minus Δ", "label that survives a change of frames", "even", "fps", "P=1 averaged over ten draws", "five random sets"],
                  [[mark(k), f"{lead} − {c}", cell(k, lead, "delta", c, "1->10"), cell(k, lead, "delta", c, "1->10", "even"),
                    cell(k, lead, "delta", c, "1->10", "fps"), cell(k, lead, "delta", c, "1->10", sweep.AVG), seeds(k, lead, "delta", c, "1->10")]
                   for k in shown for lead in sweep.V2B_LEADS for c in sweep.V2B_COMPARATORS])

    def macro_table(scope, preregistered_only=True):
        selected = [m for m in macro if m["scope"] == scope and m["basis"] == "robust" and (m["preregistered"] or not preregistered_only)]
        return md(["verdict", "lead", "comparator", "at", "macro gap (even)", "label that survives a change of frames", "even choice alone",
                   "proteins", "adds / reflects / loses (even)", "ceiling in n proteins", "per-protein mean gap (even)", "other bases"],
                  [[("level" if m["test"] == "level" else "Δ 1→10"), m["lead"], m["comparator"], m["at"], f(m["macro_gap"], 3, True),
                    m["verdict"], m["even_verdict"], m["proteins"], f"{m['adds']} / {m['reflects']} / {m['loses']}",
                    m["ceiling_proteins"], m["per_protein_mean_gap"], m["other_bases"]] for m in selected])

    t["macro_blind"] = macro_table("blind")
    t["macro_all"] = macro_table("all")
    t["macro_blind_other"] = macro_table("blind", False)
    rescue = sweep.rescue_rows(scores)
    t["rescue"] = md(["protein", "measure", "pair-level AUC P=1", "P=5", "P=10", "P=10 fps", "P=10 random sets (min–max)", "P=1 ten draws (min–max)",
                      "margin P=1", "margin P=10", "label", "consistent with fps and random sets"],
                     [[mark(r["protein"]), r["measure"], f(r["pair_auc_P1"], 2), f(r["pair_auc_P5"], 2), f(r["pair_auc_P10"], 2),
                       f(r["pair_auc_P10_fps"], 2), f"{f(r['pair_auc_P10_random_min'], 2)}–{f(r['pair_auc_P10_random_max'], 2)}",
                       f"{f(r['pair_auc_P1_ten_draws_min'], 2)}–{f(r['pair_auc_P1_ten_draws_max'], 2)}",
                       f(r["pair_margin_P1"], 3, True), f(r["pair_margin_P10"], 3, True), r["label"], "yes" if r["consistent"] else "NO"]
                      for r in rescue if r["measure"] in ("latent", "flip", "jaccard", "descriptor", "z_pool")])
    agreement = sweep.agreement_rows(scores, rows)
    t["agreement"] = md(["protein", "largest held-out difference, even vs fps", "measure", "within 0.03", "V1 verdicts at P=10, even / fps", "all agree"],
                        [[TITLES[a["protein"]], f(a["largest_heldout_difference"], 3), a["measure"], "yes" if a["within_tolerance"] else "NO",
                          a["v1_even_vs_fps"], "yes" if a["v1_agree"] else "NO"] for a in agreement])
    summary = sweep.macro_summary(scores)

    def macro_cell(scope, name, m, field, digits=3):
        row = next((x for x in summary if x["scope"] == scope and x["frames"] == name and x["measure"] == m), None)
        if row is None or row[field] is None:
            return "n/a"
        return f"{row[field]:.{digits}f} ({row[field + '_min']:.{digits}f}–{row[field + '_max']:.{digits}f}; n={row[field + '_n']})"

    for scope in sweep.SCOPES:
        for field, label, digits in (("same_state_mean", "floor", 3), ("heldout_score", "heldout", 3), ("pair_level_auc", "pair", 2),
                                     ("localisation_auc_excess", "loc", 2), ("localisation_auc", "locraw", 2),
                                     ("rigid_core_auc", "rigid", 2), ("between_over_same", "ratio", 2)):
            t[f"macro_{label}_{scope}"] = md(["measure (macro of the proteins that stayed apart; range, n)", "P=1", "P=5", "P=10", "P=10 fps"],
                                             [[m] + [macro_cell(scope, n, m, field, digits) for n in names] for m in core])
    return t, rows, robust, macro, rescue, agreement, summary


def report(_):
    scores = json.loads(SCORES.read_text())
    separated = json.loads(SEPARATION.read_text())["proteins"]
    runs = json.loads(RUNS.read_text())
    structures = json.loads(STRUCTURES.read_text())
    t, rows, robust, macro, rescue, agreement, summary = tables(scores, separated, runs, structures)
    write_csv(OUT / "manifest.csv", manifest_rows(runs, separated, structures))
    write_csv(OUT / "per_protein_p_sweep.csv", sweep.sweep_rows(scores))
    write_csv(OUT / "per_protein_frame_robustness.csv", sweep.robustness_rows(scores))
    write_csv(OUT / "verdicts.csv", rows + robust)
    write_csv(OUT / "verdicts_macro.csv", macro)
    write_csv(OUT / "macro_summary.csv", summary)
    write_csv(OUT / "rescue.csv", rescue)
    write_csv(OUT / "even_vs_fps.csv", agreement)
    text_file = HERE / "report_text.md"
    if text_file.exists():
        import re
        text = text_file.read_text()
        for name in sorted(t, key=len, reverse=True):
            text = text.replace("{{" + name + "}}", t[name])
        missing = re.findall(r"\{\{[a-z_0-9]+\}\}", text)
        if missing:
            raise SystemExit(f"report_text.md has markers with no table: {sorted(set(missing))}")
        (OUT / "report.md").write_text(text)
        print(f"wrote {(OUT / 'report.md').relative_to(ROOT)}")
    else:
        (OUT / "tables.md").write_text("\n\n".join(f"## {name}\n\n{table}" for name, table in t.items()) + "\n")
        print(f"wrote {(OUT / 'tables.md').relative_to(ROOT)} (no report_text.md yet)")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage", choices=("freeze", "runs", "separation", "score", "report"))
    parser.add_argument("--device", default="cpu")
    arguments = parser.parse_args(argv)
    try:
        return {"freeze": freeze, "runs": find_runs, "separation": separation, "score": score,
                "report": report}[arguments.stage](arguments)
    except Problem as error:
        raise SystemExit(str(error))


if __name__ == "__main__":
    sys.exit(main())
