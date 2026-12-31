"""Liganded hinge: MBP's closed state with its maltose, scored the way experiment 05 scored its proteins.

    python -I run.py freeze        # record the README's hash, once, before any score
    python -I run.py runs          # find the two sealed runs, hold them to the expected sizes -> runs.json
    python -I run.py separation    # did the states stay two states, and did the maltose stay in its site? No Ensembits.
    python -I run.py score         # the reproduction gate on experiment 05's ARF6, then MBP at every frame choice
    python -I run.py report        # CSVs and report.md, with experiment 05's other proteins beside MBP

Run as `python -I` from the project's own interpreter. The question, the rules and the predictions are in
README.md, written before any frame of the new simulations was opened; `score` refuses to run if the frozen part
of it has changed. The classes, the frame choices, the scoring and the report tables are experiment 05's
(`experiments/05-multiframe-hinge-benchmark/run.py`) with the protein list reduced to MBP and its two runs
changed; the reproduction gate is what shows the copy gives experiment 05's numbers.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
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

from ensembits_eval import backbone, baselines, frames, hingebench as hb, model, multiframe as mf, sweep, vendor   # noqa: E402

warnings.filterwarnings("ignore", message="All-NaN slice")

NAME = "07-liganded-hinges"
OUT = PROJECT / "results" / NAME
EXP05_EXP = PROJECT / "experiments" / "05-multiframe-hinge-benchmark"
EXP05 = PROJECT / "results" / "05-multiframe-hinge-benchmark"
README = HERE / "README.md"
FROZEN = HERE / "preregistered.json"
STRUCTURES = HERE / "structures.json"
RUNS = HERE / "runs.json"
SEPARATION = OUT / "separation.result.json"
SCORES = OUT / "scores.result.json"
MARKER = "\n## Changes after this was frozen"
STATES = ("open", "closed")
REPLICAS = 3
GATE = 1e-6                                      # the reproduction gate, README
LABELS = {"open": "mbp_open_b", "closed": "mbp_closed_maltose"}          # the structure's file stem is the run's label
EXPECTED = {"open": (370, 5737), "closed": (373, 5782)}                  # residues, atoms: README, measured before launch
LIGANDS = ("ROH", "4GA", "0GA")                                           # the non-protein residues the closed run keeps
START_FILES = {"open": "data/inputs/ensembits-eval-07/mbp_open_b.pdb", "closed": "data/inputs/ensembits-eval-07/mbp_closed_maltose.pdb"}
TRIM_ENDS = 5                                    # residues left out of the classes at each end of the chain (experiment 05)
LEAVE_OUT = (311, 312, 313, 314)                 # 1-based; 1ANF's distorted peptide, Ala312-Lys313, and one residue either side
SITE_CUTOFF = 4.5                                # A: protein residues with an atom this close to the maltose in the start define its site
MASS = {"C": 12.011, "O": 15.999}


class Problem(Exception):
    """A state whose frames are not what the plan was to make: it is recorded and left out, not scored."""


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
    """Which sealed ensemble is each state. A state that is missing, doubled, of the wrong size or short of frames is
    recorded as `{"problem": ...}`; MBP is then `incomplete` and nothing is scored."""
    structures = json.loads(STRUCTURES.read_text())
    out = {}
    try:
        for state in STATES:
            found = [f for f in assay_json("ensembles", "list", "--label", LABELS[state], "--json") if f.get("sealed", True)]
            if len(found) != 1:
                raise Problem(f"{len(found)} sealed ensembles labelled {LABELS[state]}; expected one "
                              f"(has the run finished, or been run twice?)")
            run_id = found[0]["run_id"]
            ens = frames.get(run_id, verdicts=("pass", "fail", "incomplete", "unknown"))
            record = assay_json("show", run_id, "--json")
            if (ens.residues, ens.atoms) != EXPECTED[state]:
                raise Problem(f"{run_id}: {ens.residues} residues and {ens.atoms} atoms; expected {EXPECTED[state][0]} and "
                              f"{EXPECTED[state][1]}. Refused.")
            if len(ens.members) != REPLICAS or {m.frames for m in ens.members} != {100}:
                raise Problem(f"{run_id}: {len(ens.members)} replicas of {sorted({m.frames for m in ens.members})} frames; "
                              f"expected {REPLICAS} of 100")
            kept = sorted({name.strip() for f in (record.get("findings") or [])
                           for hit in [re.search(r"kept \d+ carbohydrate residues? \(([^)]*)\)", f.get("text", ""))] if hit
                           for name in hit.group(1).split(",")})
            if kept != (sorted(LIGANDS) if state == "closed" else []):
                raise Problem(f"{run_id}: the run kept {kept or 'no carbohydrate residues'}; the plan was to keep "
                              f"{sorted(LIGANDS) if state == 'closed' else 'none'}. Refused.")
            source = structures["closed_with_maltose" if state == "closed" else "open"]
            out[state] = {"run": run_id, "entry": source["entry"], "chain": "A", "start_file": START_FILES[state],
                          "residues": ens.residues, "atoms": ens.atoms, "replicas": len(ens.members), "verdict": ens.verdict,
                          "spec_hash": ens.spec_hash, "code_rev": ens.code_rev, "wall_seconds": record.get("seconds"),
                          "metrics": dict(record.get("metrics") or {}), "kept_ligand_residues": kept,
                          "cite": ens.cite()}
            print(f"mbp {state:6s} {run_id:32s} {ens.verdict:6s} {ens.residues} residues {ens.atoms} atoms "
                  f"{(record.get('seconds') or 0) / 60:5.1f} min")
    except (Problem, frames.ensembles.EnsembleError) as error:
        out = {"problem": str(error)}
        print(f"mbp incomplete \u2014 {error}")
    write(RUNS, out)
    return 0


def start_structure(entry: dict) -> np.ndarray:
    structure = backbone.read_pdb(ROOT / entry["start_file"], entry["chain"])
    if len(structure.coords) != 1:
        raise SystemExit(f"{entry['start_file']} has {len(structure.coords)} models")
    return structure.coords[0].astype(np.float32)


def load(runs: dict):
    """The two ensembles, every frame of every replica (protein backbone only), and the two start structures."""
    ensembles, trajectories, starts, verdicts = {}, {}, {}, {}
    for state in STATES:
        entry = runs[state]
        ens = frames.get(entry["run"], verdicts=("pass", "fail", "incomplete", "unknown"))
        ensembles[state], verdicts[state] = ens, ens.verdict
        starts[state] = start_structure(entry)
        for k, member in enumerate(ens.members[:REPLICAS], 1):
            trajectories[(state, k)] = backbone.load(ens, member, ligands=LIGANDS if state == "closed" else ())
        if len(starts[state]) != trajectories[(state, 1)].shape[1]:
            raise SystemExit(f"{entry['run']}: the start structure has {len(starts[state])} residues, "
                             f"the frames {trajectories[(state, 1)].shape[1]}")
    return ensembles, trajectories, starts, verdicts


# -- the separation check, no Ensembits ----------------------------------------------------------

def omega_notes(trajectories: dict, starts: dict) -> dict:
    """1ANF's Ala312-Lys313 peptide is distorted in the entry (omega 99.9 deg); what it does in the frames."""
    from ensembits_eval import pairs
    notes = {}
    i = 311                                          # residue 312, 0-based; numbering 1-370 is contiguous
    for state in STATES:
        traj = np.concatenate([trajectories[(state, k)] for k in range(1, REPLICAS + 1)])
        omega = pairs._dihedral(traj[:, i, 1], traj[:, i, 2], traj[:, i + 1, 0], traj[:, i + 1, 1])
        notes[state] = {"start": float(pairs._dihedral(starts[state][i, 1], starts[state][i, 2], starts[state][i + 1, 0], starts[state][i + 1, 1])),
                        "frames_median": float(np.median(omega)), "frames_min": float(omega.min()), "frames_max": float(omega.max())}
    return notes


def maltose_site(ens) -> dict:
    """Descriptive (README): per replica and frame, the distance between the maltose's heavy-atom centre of mass and the
    centroid of the C-alphas of the protein residues within SITE_CUTOFF of it in the start. Independent of how a frame is
    rotated or translated. The start value is the same distance in the input file."""
    import mdtraj
    top = mdtraj.load_pdb(str(ens.topology)).topology
    ligand = [a.index for a in top.atoms if a.residue.name in LIGANDS and a.element.symbol != "H"]
    protein_res = [r for r in top.residues if r.is_protein]
    ca = {i: next(a.index for a in r.atoms if a.name == "CA") for i, r in enumerate(protein_res)}
    masses = np.array([MASS[top.atom(i).element.symbol] for i in ligand])
    # the site, from the start file: protein residues (by position in the chain) with a heavy atom within SITE_CUTOFF of the maltose
    protein_atoms, ligand_xyz, order = [], [], {}
    for line in (ROOT / START_FILES["closed"]).read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            if line.startswith("HETATM"):
                ligand_xyz.append(xyz)
            else:
                number = int(line[22:26])
                order.setdefault(number, len(order))
                protein_atoms.append((order[number], xyz))
    ligand_xyz = np.array(ligand_xyz)
    site = sorted({idx for idx, xyz in protein_atoms if np.min(np.linalg.norm(ligand_xyz - np.array(xyz), axis=1)) < SITE_CUTOFF})
    ca_start = {}
    for line in (ROOT / START_FILES["closed"]).read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            ca_start[order[int(line[22:26])]] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    mass_start = np.array([MASS[(l[76:78].strip())] for l in (ROOT / START_FILES["closed"]).read_text().splitlines() if l.startswith("HETATM")])
    com0 = (ligand_xyz * mass_start[:, None]).sum(0) / mass_start.sum()
    start = float(np.linalg.norm(com0 - np.mean([ca_start[i] for i in site], axis=0)))
    out = {"site_residues": len(site), "site_cutoff_A": SITE_CUTOFF, "start_distance_A": start, "replicas": {}}
    for k, member in enumerate(ens.members[:REPLICAS], 1):
        traj = mdtraj.load_dcd(str(member.path), top=str(ens.topology))
        xyz = traj.xyz * 10.0
        com = (xyz[:, ligand] * masses[None, :, None]).sum(1) / masses.sum()
        centre = xyz[:, [ca[i] for i in site]].mean(1)
        d = np.linalg.norm(com - centre, axis=1)
        out["replicas"][f"r{k}"] = {"median_A": float(np.median(d)), "max_A": float(d.max()), "min_A": float(d.min()),
                                    "median_minus_start_A": float(np.median(d) - start)}
    out["within_2A_of_start_in_every_replica"] = all(abs(v["median_minus_start_A"]) <= 2.0 for v in out["replicas"].values())
    return out


def separation(_):
    runs = json.loads(RUNS.read_text())
    if "problem" in runs:
        write(SEPARATION, {"experiment": NAME, "stage": "separation", "ensembles": [],
                           "no_frames_because": "a run was missing or not what the plan made: " + runs["problem"],
                           "status": "incomplete \u2014 frames missing or not what the plan made", "problem": runs["problem"]})
        print("incomplete:", runs["problem"])
        return 0
    ensembles, trajectories, starts, verdicts = load(runs)
    result = mf.stay_apart(trajectories, starts, verdicts)
    result["omega_312_313_deg"] = omega_notes(trajectories, starts)
    result["maltose_site"] = maltose_site(ensembles["closed"])
    worst = min(v["closer_to_own_start"] for v in result["replicas"].values())
    print(f"{result['status']}: between {result['between_median_A']:.2f} A, within {result['within_median_A']:.2f} A, "
          f"ratio {result['between_over_within']:.2f}, start {result['start_rmsd_A']:.2f} A, own side worst {worst:.2f}")
    for name, v in sorted(result["replicas"].items()):
        print(f"  {name:10s} closer to own start {v['closer_to_own_start']:.2f}")
    site = result["maltose_site"]
    print(f"  maltose site ({site['site_residues']} residues): start {site['start_distance_A']:.2f} A; " +
          "; ".join(f"{k} median {v['median_A']:.2f} max {v['max_A']:.2f}" for k, v in site["replicas"].items()) +
          f"; within 2 A of start in every replica: {site['within_2A_of_start_in_every_replica']}")
    write(SEPARATION, {"experiment": NAME, "stage": "separation", "ensembles": [ensembles[s].cite() for s in STATES],
                       "definition": "README, 'Did the two states stay two states?': experiment 05's rule unchanged "
                                     "(multiframe.stay_apart): Ca RMSD without the first and last 5 residues; C1 own side >= 90% of every "
                                     "replica's frames, C2 between >= 1.25 x within and >= 0.5 x the start RMSD (all 10 x 10 frame pairs of each "
                                     "replica pair), C3 platform verdict pass",
                       "thresholds": {"own": mf.STAY_OWN, "gap": mf.STAY_GAP, "start": mf.STAY_START, "trim_residues_each_end": mf.STAY_TRIM},
                       "protein": result,
                       "not_shown": ["that a state that stayed apart for 0.2 ns would for longer", "anything about the open-closed transition",
                                     "that the maltose pose or its binding is right"]})
    return 0


# -- the pair, as structures (experiment 05's, for MBP) -----------------------------------------------

def classes_of(starts: dict) -> dict:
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


def trimmed(classes: dict, leave_out=()) -> dict:
    n = len(classes["hinge"])
    keep = np.ones(n, bool)
    keep[:TRIM_ENDS] = False
    keep[n - TRIM_ENDS:] = False
    for i in leave_out:
        keep[i - 1] = False
    out = {k: np.asarray(classes[k], bool) & keep for k in ("hinge", "unchanged", "rigid", "nn_changed")}
    out["sizes"] = {k: int(v.sum()) for k, v in out.items()}
    out["left_out"] = int((~keep).sum())
    return out


def build(key: str, trajectories: dict, choices: dict, name: str, prep: mf.Preparer, measurer):
    ensembles, state_of = {}, {}
    for (state, k), trajectory in trajectories.items():
        label = f"{state}_r{k}"
        ensembles[label] = prep.prepare(f"{key}/{label}", trajectory, choices[(state, k)][name])
        state_of[label] = state
    return mf.analyse(measurer, ensembles, state_of)


def choice_names():
    return ["P1", "P5", "P10", "P10fps"] + [f"P1d{k}" for k in range(10)] + [f"R{p}s{s}" for p in (1, 5, 10) for s in range(1, 6)]


def exp05_load(key: str):
    """Experiment 05's own ensembles of a protein (its runs.json), for the reproduction gate."""
    runs = json.loads((EXP05_EXP / "runs.json").read_text())[key]
    ensembles, trajectories, starts, verdicts = {}, {}, {}, {}
    for state in STATES:
        entry = runs[state]
        ens = frames.get(entry["run"], verdicts=("pass", "fail", "incomplete", "unknown"))
        ensembles[state], verdicts[state] = ens, ens.verdict
        starts[state] = start_structure(entry)
        for k, member in enumerate(ens.members[:REPLICAS], 1):
            trajectories[(state, k)] = backbone.load(ens, member)
    return ensembles, trajectories, starts, verdicts


def reproduction_gate(measurer, prep):
    """ARF6 at P = 1 and P = 10 from experiment 05's own runs, against experiment 05's stored scores."""
    old = json.loads((EXP05 / "scores.result.json").read_text())["proteins"]["arf6"]["choices"]
    ensembles, trajectories, starts, verdicts = exp05_load("arf6")
    choices = {k: mf.frame_choices(t) for k, t in trajectories.items()}
    out = {}
    for name in ("P1", "P10"):
        analysis = build("arf6", trajectories, choices, name, prep, measurer)
        held, floor = mf.held_out(analysis), mf.floors(analysis)
        pairs_ = {}
        for m in mf.MEASURES:
            pairs_[f"held-out {m}"] = (held[m]["score"], old[name]["held_out"][m]["score"])
            pairs_[f"same-state mean {m}"] = (floor[m]["same_mean"], old[name]["floors"][m]["same_mean"])
            pairs_[f"between-state mean {m}"] = (floor[m]["between_mean"], old[name]["floors"][m]["between_mean"])
            pairs_[f"residue-level AUC {m}"] = (floor[m]["residue_auc"], old[name]["floors"][m]["residue_auc"])
        worst = max(abs(a - b) for a, b in pairs_.values())
        out[name] = {"largest_difference": float(worst), "against": "results/05-multiframe-hinge-benchmark/scores.result.json (ARF6)",
                     "values": {k: {"now": float(a), "experiment_05": float(b)} for k, (a, b) in pairs_.items()}}
        print(f"  reproduction {name}: ARF6 held-out latent {held['latent']['score']:.4f} (experiment 05: "
              f"{old[name]['held_out']['latent']['score']:.4f}); largest difference {worst:.1e} over {len(pairs_)} numbers")
        if worst >= GATE:
            bad = {k: (a, b) for k, (a, b) in pairs_.items() if abs(a - b) >= GATE}
            raise SystemExit(f"the reproduction gate failed at {name} (largest difference {worst:.2e}, limit {GATE:.0e}); nothing else is scored.\n"
                             + "\n".join(f"  {k}: now {a!r}, then {b!r}" for k, (a, b) in bad.items()))
    return out, [e.cite() for e in ensembles.values()]


def score(arguments):
    check_frozen()
    runs = json.loads(RUNS.read_text())
    if "problem" in runs:
        raise SystemExit(f"MBP is incomplete ({runs['problem']}); nothing is scored")
    separated = json.loads(SEPARATION.read_text())["protein"]
    if separated["status"] != "stayed apart":
        raise SystemExit(f"MBP is `{separated['status']}`. The README scores it only if it stayed apart, and says what happens otherwise "
                         f"(it stays incomplete, no rerun, no rule change); nothing is scored. `run.py report` writes the report from the separation.")
    tok = model.Tokenizer(arguments.device)
    measurer = baselines.Measurer(tok)
    prep = mf.Preparer(measurer)
    print("the reproduction gate: experiment 05's ARF6 at P = 1 and P = 10")
    started = time.time()
    reproduction, gate_cites = reproduction_gate(measurer, prep)
    print(f"  passed in {time.time() - started:.0f} s\n")
    ensembles, trajectories, starts, verdicts = load(runs)
    classes = classes_of(starts)
    kept = trimmed(classes, LEAVE_OUT)
    print(f"mbp: {separated['status']}; classes {classes['sizes']}; without the ends {kept['sizes']}")
    entry = {"status": separated["status"], "residues": len(starts["open"]), "classes": classes["sizes"], "classes_trimmed": kept["sizes"],
             "residues_left_out_of_classes": kept["left_out"], "ca_rmsd_between_starts_A": classes["ca_rmsd_A"],
             "nn_changed_fraction": classes["nn_changed_fraction"], "frames": {}, "choices": {}}
    choices = {k: mf.frame_choices(t) for k, t in trajectories.items()}
    for (state, k), idx in choices.items():
        entry["frames"][f"{state}_r{k}"] = {name: [int(i) for i in v] for name, v in idx.items()}
    for name in choice_names():
        began = time.time()
        analysis = build("mbp", trajectories, choices, name, prep, measurer)
        entry["choices"][name] = {
            "floors": mf.floors(analysis), "held_out": mf.held_out(analysis),
            "localisation": mf.localisation(analysis, kept["hinge"], kept["unchanged"]),
            "localisation_untrimmed": mf.localisation(analysis, classes["hinge"], classes["unchanged"]),
            "rigid": mf.rigid_leak(analysis, kept["rigid"]), "rigid_untrimmed": mf.rigid_leak(analysis, classes["rigid"])}
        if name in ("P1", "P5", "P10", "P10fps"):
            h = entry["choices"][name]["held_out"]
            print(f"  {name:7s} held-out " + "  ".join(f"{m} {h[m]['score']:.3f}" for m in mf.MEASURES) + f"   ({time.time() - began:.0f} s)")
    write(SCORES, {"experiment": NAME, "stage": "score", "env": frames.env_digest(PROJECT), "model": vendor.model(), "device": arguments.device,
                   "ensembles": [ensembles[s].cite() for s in STATES] + gate_cites, "readme_sha256": sha(frozen_text()),
                   "reproduces_experiment_05": reproduction, "decoder": "skipped", "proteins": {"mbp": entry}})
    return 0


# -- the report ----------------------------------------------------------------------------------------------

TITLES = {"adk": "AdK", "arf6": "ARF6", "mbp": "MBP + maltose (this experiment)", "lao": "LAO, no lysine (Exp 05)",
          "mbp05": "MBP, no maltose (Exp 05)"}
ORDER = ("adk", "arf6", "mbp", "lao", "mbp05")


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


def manifest_rows(runs: dict, sep: dict) -> list:
    out = []
    for state in STATES:
        entry = runs[state]
        metrics = entry["metrics"]
        out.append({"protein": "mbp", "state": state, "entry": entry["entry"], "chain": "A", "residues": entry["residues"], "atoms": entry["atoms"],
                    "expected_residues": EXPECTED[state][0], "expected_atoms": EXPECTED[state][1],
                    "ligand_handling": "maltose kept, GLYCAM_06j-1 (ROH, 4GA, 0GA)" if state == "closed" else "none in 1OMP",
                    "input_file": entry["start_file"], "run": entry["run"], "spec_hash": entry["spec_hash"], "code_rev": entry["code_rev"],
                    "replicas": entry["replicas"], "frames_per_replica": 100, "platform_verdict": entry["verdict"],
                    "native_contacts": metrics.get("native_contacts_fraction"), "ss_retained": metrics.get("ss_retained"),
                    "rg_drift": metrics.get("rg_drift_fraction"), "ns_per_day": metrics.get("ns_per_day"),
                    "wall_minutes": round(entry["wall_seconds"] / 60, 1) if entry.get("wall_seconds") else None,
                    "stay_apart_status": sep["status"], "c1_own_side": sep["c1_own_side"], "c2_gap_kept": sep["c2_gap_kept"],
                    "c3_platform_pass": sep["c3_platform_pass"], "between_median_A": sep["between_median_A"],
                    "within_median_A": sep["within_median_A"], "start_rmsd_A": sep["start_rmsd_A"],
                    "own_side_min": min(v["closer_to_own_start"] for k, v in sep["replicas"].items() if k.startswith(state))})
    return out


def combined():
    """Experiment 05's stored scores and separation for AdK, ARF6, LAO and its MBP, and this experiment's MBP."""
    old = json.loads((EXP05 / "scores.result.json").read_text())
    old_sep = json.loads((EXP05 / "separation.result.json").read_text())["proteins"]
    new = json.loads(SCORES.read_text())
    new_sep = json.loads(SEPARATION.read_text())["protein"]
    scores = {"proteins": {"adk": old["proteins"]["adk"], "arf6": old["proteins"]["arf6"], "mbp": new["proteins"]["mbp"],
                           "lao": old["proteins"]["lao"], "mbp05": old["proteins"]["mbp"]}}
    separated = {"adk": old_sep["adk"], "arf6": old_sep["arf6"], "mbp": new_sep, "lao": old_sep["lao"], "mbp05": old_sep["mbp"]}
    return scores, separated


def stay_tables(separated: dict, runs: dict, shown: list) -> dict:
    """The tables that need the separation and nothing else: what ran, whether the states stayed apart (experiment 05's
    proteins beside this experiment's MBP), per replica against experiment 05's MBP, and where the maltose was."""
    f, md = sweep.f, sweep.md
    t = {}
    t["manifest"] = md(["state", "entry", "residues / atoms", "run", "platform verdict", "wall min", "kept ligand residues"],
                       [[s, runs[s]["entry"], f"{runs[s]['residues']} / {runs[s]['atoms']}", runs[s]["run"], runs[s]["verdict"],
                         f"{(runs[s]['wall_seconds'] or 0) / 60:.1f}", ", ".join(runs[s]["kept_ligand_residues"]) or "none"]
                        for s in STATES])
    t["stay"] = md(["protein", "status", "between-state RMSD", "within-state RMSD", "ratio (need \u2265 1.25)", "start-to-start RMSD",
                    "between / start (need \u2265 0.5)", "own side, worst replica (need \u2265 0.90)", "C1", "C2", "C3"],
                   [[TITLES[k], separated[k]["status"], f(separated[k]["between_median_A"], 2), f(separated[k]["within_median_A"], 2),
                     f(separated[k]["between_over_within"], 2), f(separated[k]["start_rmsd_A"], 2), f(separated[k]["between_over_start"], 2),
                     f(min(v["closer_to_own_start"] for v in separated[k]["replicas"].values()), 2),
                     "yes" if separated[k]["c1_own_side"] else "NO", "yes" if separated[k]["c2_gap_kept"] else "NO",
                     "yes" if separated[k]["c3_platform_pass"] else "NO"] for k in shown])
    before, now = separated["mbp05"]["replicas"], separated["mbp"]["replicas"]
    t["own_side"] = md(["replica", "share of frames closer to own start: experiment 05 (no maltose)", "this experiment (with maltose)",
                        "median RMSD to own start, now (A)", "median RMSD to the other state's start, now (A)"],
                       [[name, f(before[name]["closer_to_own_start"], 2), f(now[name]["closer_to_own_start"], 2),
                         f(now[name]["median_from_own_start_A"], 2), f(now[name]["median_from_other_start_A"], 2)] for name in sorted(now)])
    site = separated["mbp"]["maltose_site"]
    t["maltose"] = md(["replica", "median distance, maltose to site (A)", "smallest", "largest", "median minus start"],
                      [[name, f(v["median_A"], 2), f(v["min_A"], 2), f(v["max_A"], 2), f(v["median_minus_start_A"], 2, True)]
                       for name, v in site["replicas"].items()] + [["start (input file)", f(site["start_distance_A"], 2), "", "", ""]])
    return t


def combined_separation() -> dict:
    old_sep = json.loads((EXP05 / "separation.result.json").read_text())["proteins"]
    new_sep = json.loads(SEPARATION.read_text())["protein"]
    return {"adk": old_sep["adk"], "arf6": old_sep["arf6"], "mbp": new_sep, "lao": old_sep["lao"], "mbp05": old_sep["mbp"]}


def tables(scores: dict, separated: dict, runs: dict) -> tuple:
    rows = sweep.verdict_rows(scores)
    robust = sweep.robust_rows(rows)
    macro = sweep.macro_rows(rows)
    P = scores["proteins"]
    shown = [k for k in ORDER if k in P]
    f, md = sweep.f, sweep.md
    t = {}

    def mark(k):
        return TITLES[k] + ("" if P[k]["status"] == "stayed apart" else " (not pooled)")

    t.update(stay_tables(separated, runs, shown))
    core = ("flip", "latent", "codeword", "jaccard", "descriptor", "angle", "z_pool")
    names = ("P1", "P5", "P10", "P10fps")

    def per_protein(getter, digits=3):
        return [[mark(k), m] + [f(getter(P[k]["choices"][n], m), digits) for n in names] for k in shown for m in core]

    head = ["protein", "measure", "P=1", "P=5", "P=10", "P=10 fps"]
    t["floor_same"] = md(head, per_protein(lambda c, m: c["floors"][m]["same_mean"]))
    t["floor_between"] = md(head, per_protein(lambda c, m: c["floors"][m]["between_mean"]))
    t["floor_ratio"] = md(head, per_protein(lambda c, m: c["floors"][m]["ratio"], 2))
    t["pair_auc"] = md(head, per_protein(lambda c, m: c["floors"][m]["pair_auc"], 2))
    t["residue_auc"] = md(head, per_protein(lambda c, m: c["floors"][m]["residue_auc"], 3))
    t["heldout"] = md(head + ["\u0394 1\u219210"],
                      [r + [f(P[k]["choices"]["P10"]["held_out"][m]["score"] - P[k]["choices"]["P1"]["held_out"][m]["score"], 3, True)]
                       for r, (k, m) in zip(per_protein(lambda c, m: c["held_out"][m]["score"]), [(k, m) for k in shown for m in core])])
    t["loc"] = md(head, per_protein(lambda c, m: c["localisation"][m]["auc_excess"], 2))
    t["rigid"] = md(head, per_protein(lambda c, m: c["rigid"][m]["auc"], 2))
    t["classes"] = md(["protein", "residues", "hinge (\u226530\u00b0) all / without ends", "backbone-unchanged (<10\u00b0) all / without ends",
                       "strictly rigid all / without ends", "NN-changed", "C\u03b1 RMSD between starts"],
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
    t["v2"] = md(["protein", "\u0394 latent minus \u0394", "label that survives a change of frames (gap of the even choice)", "even", "fps",
                  "P=1 averaged over ten draws", "five random sets"],
                 [[mark(k), c, cell(k, "latent", "delta", c, "1->10"), cell(k, "latent", "delta", c, "1->10", "even"),
                   cell(k, "latent", "delta", c, "1->10", "fps"), cell(k, "latent", "delta", c, "1->10", sweep.AVG),
                   seeds(k, "latent", "delta", c, "1->10")] for k in shown for c in ("flip", "jaccard", "descriptor", "z_pool", "codeword", "angle")])
    t["v2b"] = md(["protein", "\u0394 \u2026 minus \u0394", "label that survives a change of frames", "even", "fps", "P=1 averaged over ten draws", "five random sets"],
                  [[mark(k), f"{lead} \u2212 {c}", cell(k, lead, "delta", c, "1->10"), cell(k, lead, "delta", c, "1->10", "even"),
                    cell(k, lead, "delta", c, "1->10", "fps"), cell(k, lead, "delta", c, "1->10", sweep.AVG), seeds(k, lead, "delta", c, "1->10")]
                   for k in shown for lead in sweep.V2B_LEADS for c in sweep.V2B_COMPARATORS])

    def macro_table(scope):
        selected = [m for m in macro if m["scope"] == scope and m["basis"] == "robust" and m["preregistered"]]
        return md(["verdict", "lead", "comparator", "at", "macro gap (even)", "label that survives a change of frames", "even choice alone",
                   "proteins", "adds / reflects / loses (even)", "ceiling in n proteins", "per-protein mean gap (even)", "other bases"],
                  [[("level" if m["test"] == "level" else "\u0394 1\u219210"), m["lead"], m["comparator"], m["at"], f(m["macro_gap"], 3, True),
                    m["verdict"], m["even_verdict"], m["proteins"], f"{m['adds']} / {m['reflects']} / {m['loses']}",
                    m["ceiling_proteins"], m["per_protein_mean_gap"], m["other_bases"]] for m in selected])

    t["macro_blind"] = macro_table("blind")
    t["macro_all"] = macro_table("all")
    rescue = sweep.rescue_rows(scores)
    t["rescue"] = md(["protein", "measure", "pair-level AUC P=1", "P=5", "P=10", "P=10 fps", "P=10 random sets (min\u2013max)", "P=1 ten draws (min\u2013max)",
                      "margin P=1", "margin P=10", "label", "consistent with fps and random sets"],
                     [[mark(r["protein"]), r["measure"], f(r["pair_auc_P1"], 2), f(r["pair_auc_P5"], 2), f(r["pair_auc_P10"], 2),
                       f(r["pair_auc_P10_fps"], 2), f"{f(r['pair_auc_P10_random_min'], 2)}\u2013{f(r['pair_auc_P10_random_max'], 2)}",
                       f"{f(r['pair_auc_P1_ten_draws_min'], 2)}\u2013{f(r['pair_auc_P1_ten_draws_max'], 2)}",
                       f(r["pair_margin_P1"], 3, True), f(r["pair_margin_P10"], 3, True), r["label"], "yes" if r["consistent"] else "NO"]
                      for r in rescue if r["measure"] in ("latent", "flip", "jaccard", "descriptor", "z_pool")])
    summary = sweep.macro_summary(scores)
    return t, rows, robust, macro, rescue, summary


def report(_):
    runs = json.loads(RUNS.read_text())
    if not SCORES.exists():
        separated = combined_separation()
        t = stay_tables(separated, runs, [k for k in ORDER if k in separated])
        write_csv(OUT / "manifest.csv", manifest_rows(runs, separated["mbp"]))
        text = (HERE / "report_text.md").read_text()
        for name in sorted(t, key=len, reverse=True):
            text = text.replace("{{" + name + "}}", t[name])
        import re
        missing = re.findall(r"\{\{[a-z_0-9]+\}\}", text)
        if missing:
            raise SystemExit(f"report_text.md has markers with no table: {sorted(set(missing))}")
        (OUT / "report.md").write_text(text)
        print(f"wrote {(OUT / 'report.md').relative_to(ROOT)} (no scores: MBP did not stay apart, so none were made)")
        return 0
    scores, separated = combined()
    t, rows, robust, macro, rescue, summary = tables(scores, separated, runs)
    write_csv(OUT / "per_protein_p_sweep.csv", sweep.sweep_rows(scores))
    write_csv(OUT / "verdicts.csv", rows + robust)
    write_csv(OUT / "verdicts_macro.csv", macro)
    write_csv(OUT / "macro_summary.csv", summary)
    write_csv(OUT / "rescue.csv", rescue)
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
