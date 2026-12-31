"""More movers: LIVBP, EF-Tu, ArgK and PGK (and MurD, if it was run), simulated as experiment 05 simulated its proteins, scored the same way.

    python -I run.py freeze        # record the README's hash, once, before any score
    python -I run.py runs          # find each protein's two sealed runs, hold them to the expected sizes -> runs.json
    python -I run.py separation    # did the states stay two states? No Ensembits. -> separation.result.json
    python -I run.py score         # the reproduction gate on experiment 05's ARF6, then every protein that stayed apart
    python -I run.py sweep         # Part C: experiment 06's lambda sweep over every protein that stayed apart (AdK, ARF6 and the new ones)
    python -I run.py contrasts     # Part C: the four contrasts and their labels, by experiment 06's rules
    python -I run.py report        # CSVs and report.md, with experiment 05's AdK and ARF6 beside the new proteins

Run as `python -I` from the project's own interpreter. The question, the rules and the predictions are in README.md,
written before any frame of the new simulations was opened; `score` refuses to run if the frozen part of it has
changed. The classes, the frame choices, the scoring and the report tables are experiment 05's
(`experiments/05-multiframe-hinge-benchmark/run.py`) and experiment 07's (this file's parent), with the protein list
and the runs changed; the reproduction gate is what shows the copy gives experiment 05's numbers.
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
from scipy import stats

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ROOT = PROJECT.parents[1]
sys.path.insert(0, str(PROJECT))

from ensembits_eval import backbone, baselines, frames, hingebench as hb, model, multiframe as mf, sweep as sweep_module, vendor   # noqa: E402

warnings.filterwarnings("ignore", message="All-NaN slice")

NAME = "08-more-movers"
OUT = PROJECT / "results" / NAME
EXP05_EXP = PROJECT / "experiments" / "05-multiframe-hinge-benchmark"
EXP05 = PROJECT / "results" / "05-multiframe-hinge-benchmark"
EXP07 = PROJECT / "results" / "07-liganded-hinges"
README = HERE / "README.md"
FROZEN = HERE / "preregistered.json"
STRUCTURES = HERE / "structures.json"
EXPECTED_FILE = HERE / "expected.json"
RUNS = HERE / "runs.json"
SEPARATION = OUT / "separation.result.json"
SCORES = OUT / "scores.result.json"
MARKER = "\n## Changes after this was frozen"
STATES = ("open", "closed")
REPLICAS = 3
GATE = 1e-6                                      # the reproduction gate, README
PROTEINS = ("livbp", "eftu", "argk", "pgk")
OPTIONAL = ("murd",)                              # run only if fewer than three of PROTEINS stayed apart (README, "Changes after this was frozen")
ALL = PROTEINS + OPTIONAL
TRIM_ENDS = 5                                    # residues left out of the classes at each end of the chain (experiment 05)
# livbp: the sizes the pre-flight gave for experiment 05's files (5,163 atoms in both states); the others: `expected.json`
LIVBP_EXPECTED = (344, 5163)


def present(table: dict) -> list:
    """The proteins that were run, in panel order: an optional protein that was not run is not in the tables, rather than incomplete."""
    return [k for k in ALL if k in table]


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


def expected_size(key: str) -> tuple:
    if key == "livbp":
        return LIVBP_EXPECTED
    e = json.loads(EXPECTED_FILE.read_text())[key]
    if e["open"]["residues"] != e["closed"]["residues"] or e["open"]["atoms"] != e["closed"]["atoms"]:
        raise SystemExit(f"{key}: the two states were expected to have different sizes")
    return e["open"]["residues"], e["open"]["atoms"]


# -- the runs ---------------------------------------------------------------------------

def find_runs(_):
    """Which sealed ensemble is each state of each protein. A protein whose runs are missing, doubled, of the wrong size or
    short of frames is recorded as `{"problem": ...}` and is `incomplete`; it is never scored or pooled, and the others go on."""
    structures = json.loads(STRUCTURES.read_text())
    out = {}
    for key in ALL:
        if key in OPTIONAL and not any(assay_json("ensembles", "list", "--label", f"{key}_{s}", "--json") for s in STATES):
            print(f"{key:6s} not run (optional; README, 'Changes after this was frozen')")
            continue
        out[key] = {}
        try:
            for state in STATES:
                found = [f for f in assay_json("ensembles", "list", "--label", f"{key}_{state}", "--json") if f.get("sealed", True)]
                if len(found) != 1:
                    raise Problem(f"{len(found)} sealed ensembles labelled {key}_{state}; expected one "
                                  f"(has the run finished, or been run twice?)")
                run_id = found[0]["run_id"]
                ens = frames.get(run_id, verdicts=("pass", "fail", "incomplete", "unknown"))
                record = assay_json("show", run_id, "--json")
                residues, atoms = expected_size(key)
                if (ens.residues, ens.atoms) != (residues, atoms):
                    raise Problem(f"{run_id}: {ens.residues} residues and {ens.atoms} atoms; expected {residues} and {atoms}. Refused.")
                if len(ens.members) != REPLICAS or {m.frames for m in ens.members} != {100}:
                    raise Problem(f"{run_id}: {len(ens.members)} replicas of {sorted({m.frames for m in ens.members})} frames; expected {REPLICAS} of 100")
                source = structures[key]["states"][state]
                wanted = len(source["built_ids"])
                said = [int(hit.group(1)) for f in (record.get("findings") or [])
                        for hit in [re.search(r"PDBFixer built (\d+) missing residues", f.get("text", ""))] if hit]
                if (said[0] if said else 0) != wanted:
                    raise Problem(f"{run_id}: the platform built {said[0] if said else 0} missing residues; the plan was {wanted}. Refused.")
                out[key][state] = {
                    "run": run_id, "entry": source["entry"], "chain": "A", "start_file": source["input"],
                    "residues": ens.residues, "atoms": ens.atoms, "replicas": len(ens.members), "verdict": ens.verdict,
                    "spec_hash": ens.spec_hash, "code_rev": ens.code_rev, "wall_seconds": record.get("seconds"),
                    "metrics": dict(record.get("metrics") or {}), "built_loop_residues": wanted, "cite": ens.cite()}
                print(f"{key:6s} {state:6s} {run_id:30s} {ens.verdict:6s} {ens.residues} residues {ens.atoms} atoms "
                      f"{wanted} built {(record.get('seconds') or 0) / 60:5.1f} min")
        except (Problem, frames.ensembles.EnsembleError) as error:
            out[key] = {"problem": str(error)}
            print(f"{key:6s} incomplete \u2014 {error}")
    write(RUNS, out)
    return 0


def start_structure(entry: dict) -> np.ndarray:
    structure = backbone.read_pdb(ROOT / entry["start_file"], entry["chain"])
    if len(structure.coords) != 1:
        raise SystemExit(f"{entry['start_file']} has {len(structure.coords)} models")
    return structure.coords[0].astype(np.float32)


def load(key: str, runs: dict):
    """The ensembles of a protein, every frame of every replica (protein backbone only, a built loop left out), and the
    two start structures; residue i of every array is residue i of the start."""
    structures = json.loads(STRUCTURES.read_text())[key]["states"]
    ensembles, trajectories, starts, verdicts = {}, {}, {}, {}
    for state in STATES:
        entry = runs[key][state]
        ens = frames.get(entry["run"], verdicts=("pass", "fail", "incomplete", "unknown"))
        ensembles[state], verdicts[state] = ens, ens.verdict
        starts[state] = start_structure(entry)
        numbers = structures[state]["numbers"] if structures[state]["built_ids"] else None
        if len(starts[state]) != len(structures[state]["numbers"]):
            raise SystemExit(f"{entry['run']}: the start structure has {len(starts[state])} residues, the plan {len(structures[state]['numbers'])}")
        for k, member in enumerate(ens.members[:REPLICAS], 1):
            trajectories[(state, k)] = backbone.load(ens, member, numbers=numbers)
        if trajectories[(state, 1)].shape[1] != len(starts[state]):
            raise SystemExit(f"{entry['run']}: the frames have {trajectories[(state, 1)].shape[1]} residues, the start {len(starts[state])}")
    return ensembles, trajectories, starts, verdicts


# -- the separation check, no Ensembits ----------------------------------------------------------

def separation(_):
    runs = json.loads(RUNS.read_text())
    out, cites = {}, []
    print(f"{'protein':7s} {'status':38s} {'between':>8s} {'within':>7s} {'ratio':>6s} {'starts':>7s} {'own side (min over replicas)':>30s}")
    for key in present(runs):
        if "problem" in runs[key]:
            out[key] = {"status": "incomplete \u2014 frames missing or not what the plan made", "problem": runs[key]["problem"]}
            print(f"{key:7s} {out[key]['status']}: {runs[key]['problem']}")
            continue
        ensembles, trajectories, starts, verdicts = load(key, runs)
        result = mf.stay_apart(trajectories, starts, verdicts)
        out[key] = result
        cites += [ensembles[s].cite() for s in STATES]
        worst = min(v["closer_to_own_start"] for v in result["replicas"].values())
        print(f"{key:7s} {result['status']:38s} {result['between_median_A']:8.2f} {result['within_median_A']:7.2f} "
              f"{result['between_over_within']:6.2f} {result['start_rmsd_A']:7.2f} {worst:30.2f}")
        for name, v in sorted(result["replicas"].items()):
            print(f"          {name:10s} closer to own start {v['closer_to_own_start']:.2f}")
    write(SEPARATION, {"experiment": NAME, "stage": "separation", "ensembles": cites,
                       "definition": "README, 'Did the two states stay two states?': experiment 05's rule unchanged (multiframe.stay_apart): "
                                     "Ca RMSD without the first and last 5 residues; C1 own side >= 90% of every replica's frames, C2 between >= 1.25 x "
                                     "within and >= 0.5 x the start RMSD (all 10 x 10 frame pairs of each replica pair), C3 platform verdict pass",
                       "thresholds": {"own": mf.STAY_OWN, "gap": mf.STAY_GAP, "start": mf.STAY_START, "trim_residues_each_end": mf.STAY_TRIM},
                       "proteins": out,
                       "not_shown": ["that a state that stayed apart for 0.2 ns would for longer", "anything about the open-closed transition",
                                     "that a built loop is right"]})
    return 0


# -- the pair, as structures (experiment 05's) -------------------------------------------------------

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


def trimmed(classes: dict) -> dict:
    n = len(classes["hinge"])
    keep = np.ones(n, bool)
    keep[:TRIM_ENDS] = False
    keep[n - TRIM_ENDS:] = False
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
    separated = json.loads(SEPARATION.read_text())["proteins"]
    todo = [k for k in present(runs) if "problem" not in runs[k] and separated[k]["status"] == "stayed apart"]
    for k in present(runs):
        if k not in todo:
            print(f"{k}: {separated[k]['status']}; not scored (the README scores only a protein that stayed apart)")
    if not todo:
        raise SystemExit("no new protein stayed apart; nothing is scored (README, 'What would count as an answer')")
    tok = model.Tokenizer(arguments.device)
    measurer = baselines.Measurer(tok)
    prep = mf.Preparer(measurer)
    print("the reproduction gate: experiment 05's ARF6 at P = 1 and P = 10")
    started = time.time()
    reproduction, gate_cites = reproduction_gate(measurer, prep)
    print(f"  passed in {time.time() - started:.0f} s\n")
    result = {"experiment": NAME, "stage": "score", "env": frames.env_digest(PROJECT), "model": vendor.model(), "device": arguments.device,
              "ensembles": list(gate_cites), "readme_sha256": sha(frozen_text()), "reproduces_experiment_05": reproduction,
              "decoder": "skipped", "proteins": {}}
    for key in todo:
        ensembles, trajectories, starts, verdicts = load(key, runs)
        result["ensembles"] += [ensembles[s].cite() for s in STATES]
        classes = classes_of(starts)
        kept = trimmed(classes)
        print(f"{key}: {separated[key]['status']}; classes {classes['sizes']}; without the ends {kept['sizes']}")
        entry = {"status": separated[key]["status"], "residues": len(starts["open"]), "classes": classes["sizes"], "classes_trimmed": kept["sizes"],
                 "residues_left_out_of_classes": kept["left_out"], "ca_rmsd_between_starts_A": classes["ca_rmsd_A"],
                 "nn_changed_fraction": classes["nn_changed_fraction"], "frames": {}, "choices": {}}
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
                "rigid": mf.rigid_leak(analysis, kept["rigid"]), "rigid_untrimmed": mf.rigid_leak(analysis, classes["rigid"])}
            if name in ("P1", "P5", "P10", "P10fps"):
                h = entry["choices"][name]["held_out"]
                print(f"  {name:7s} held-out " + "  ".join(f"{m} {h[m]['score']:.3f}" for m in mf.MEASURES) + f"   ({time.time() - began:.0f} s)")
        result["proteins"][key] = entry
        write(SCORES, result)                                  # after each protein, so a long run is not all lost
    return 0


# -- the report ----------------------------------------------------------------------------------------------

TITLES = {"adk": "AdK (Exp 05)", "arf6": "ARF6 (Exp 05)", "livbp": "LIVBP", "eftu": "EF-Tu", "argk": "ArgK", "pgk": "PGK", "murd": "MurD",
          "lao": "LAO, no lysine (Exp 05)", "mbp": "MBP, no maltose (Exp 05)", "mbp_maltose": "MBP + maltose (Exp 07)"}
ORDER = ("adk", "arf6", "livbp", "eftu", "argk", "pgk", "murd", "lao", "mbp", "mbp_maltose")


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


def combined_separation() -> dict:
    old = json.loads((EXP05 / "separation.result.json").read_text())["proteins"]
    exp07 = json.loads((EXP07 / "separation.result.json").read_text())["protein"]
    new = json.loads(SEPARATION.read_text())["proteins"]
    out = {"adk": old["adk"], "arf6": old["arf6"], "lao": old["lao"], "mbp": old["mbp"], "mbp_maltose": exp07}
    out.update({k: v for k, v in new.items()})
    return out


def stay_tables(separated: dict, runs: dict, shown: list) -> dict:
    f, md = sweep_module.f, sweep_module.md
    t = {}
    rows = []
    for k in present(runs):
        if "problem" in runs[k]:
            rows.append([TITLES[k], "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", runs[k]["problem"][:120]])
            continue
        for s in STATES:
            e = runs[k][s]
            rows.append([TITLES[k], s, e["entry"], f"{e['residues']} / {e['atoms']}", e["built_loop_residues"], e["run"], e["verdict"],
                         f"{(e['wall_seconds'] or 0) / 60:.1f}"])
    t["manifest"] = md(["protein", "state", "entry", "residues / atoms", "loop residues built (left out of the backbone)", "run", "platform verdict", "wall min"], rows)
    t["stay"] = md(["protein", "status", "between-state RMSD", "within-state RMSD", "ratio (need \u2265 1.25)", "start-to-start RMSD",
                    "between / start (need \u2265 0.5)", "own side, worst replica (need \u2265 0.90)", "C1", "C2", "C3"],
                   [[TITLES[k], separated[k]["status"], f(separated[k].get("between_median_A"), 2), f(separated[k].get("within_median_A"), 2),
                     f(separated[k].get("between_over_within"), 2), f(separated[k].get("start_rmsd_A"), 2), f(separated[k].get("between_over_start"), 2),
                     f(min(v["closer_to_own_start"] for v in separated[k]["replicas"].values()), 2) if "replicas" in separated[k] else "\u2014",
                     *(("yes" if separated[k][c] else "NO") if c in separated[k] else "\u2014" for c in ("c1_own_side", "c2_gap_kept", "c3_platform_pass"))]
                    for k in shown])
    names = sorted({n for k in present(runs) if "replicas" in separated[k] for n in separated[k]["replicas"]})
    new = [k for k in present(runs) if "replicas" in separated[k]]
    t["own_side"] = md(["replica"] + [TITLES[k] for k in new],
                       [[n] + [f(separated[k]["replicas"][n]["closer_to_own_start"], 2) for k in new] for n in names])
    return t


def combined() -> tuple:
    """Experiment 05's stored scores for AdK and ARF6, and this experiment's for every new protein that stayed apart."""
    old = json.loads((EXP05 / "scores.result.json").read_text())["proteins"]
    new = json.loads(SCORES.read_text())["proteins"] if SCORES.exists() else {}
    return {"proteins": {"adk": old["adk"], "arf6": old["arf6"], **new}}, combined_separation()


def tables(scores: dict, separated: dict, runs: dict) -> tuple:
    rows = sweep_module.verdict_rows(scores)
    robust = sweep_module.robust_rows(rows)
    macro = sweep_module.macro_rows(rows)
    P = scores["proteins"]
    shown = [k for k in ORDER if k in P]
    f, md = sweep_module.f, sweep_module.md
    t = stay_tables(separated, runs, [k for k in ORDER if k in separated])
    core = ("flip", "latent", "codeword", "jaccard", "descriptor", "angle", "z_pool")
    names = ("P1", "P5", "P10", "P10fps")

    def per_protein(getter, digits=3):
        return [[TITLES[k], m] + [f(getter(P[k]["choices"][n], m), digits) for n in names] for k in shown for m in core]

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
        return "/".join(index[(k, lead, test, comparator, at, b)]["verdict"] for b in sweep_module.SEED_BASES)

    t["v1"] = md(["protein", "latent minus", "P=1", "P=5", "P=10", "P=10 fps alone"],
                 [[TITLES[k], c, cell(k, "latent", "level", c, "P1"), cell(k, "latent", "level", c, "P5"), cell(k, "latent", "level", c, "P10"),
                   cell(k, "latent", "level", c, "P10", "fps")] for k in shown for c in ("flip", "jaccard", "descriptor", "z_pool", "codeword", "angle")])
    t["v2"] = md(["protein", "\u0394 latent minus \u0394", "label that survives a change of frames (gap of the even choice)", "even", "fps",
                  "P=1 averaged over ten draws", "five random sets"],
                 [[TITLES[k], c, cell(k, "latent", "delta", c, "1->10"), cell(k, "latent", "delta", c, "1->10", "even"),
                   cell(k, "latent", "delta", c, "1->10", "fps"), cell(k, "latent", "delta", c, "1->10", sweep_module.AVG),
                   seeds(k, "latent", "delta", c, "1->10")] for k in shown for c in ("flip", "jaccard", "descriptor", "z_pool", "codeword", "angle")])
    t["v2b"] = md(["protein", "\u0394 \u2026 minus \u0394", "label that survives a change of frames", "even", "fps", "P=1 averaged over ten draws", "five random sets"],
                  [[TITLES[k], f"{lead} \u2212 {c}", cell(k, lead, "delta", c, "1->10"), cell(k, lead, "delta", c, "1->10", "even"),
                    cell(k, lead, "delta", c, "1->10", "fps"), cell(k, lead, "delta", c, "1->10", sweep_module.AVG), seeds(k, lead, "delta", c, "1->10")]
                   for k in shown for lead in sweep_module.V2B_LEADS for c in sweep_module.V2B_COMPARATORS])

    def macro_table(scope):
        selected = [m for m in macro if m["scope"] == scope and m["basis"] == "robust" and m["preregistered"]]
        return md(["verdict", "lead", "comparator", "at", "macro gap (even)", "label that survives a change of frames", "even choice alone",
                   "proteins", "adds / reflects / loses (even)", "ceiling in n proteins", "per-protein mean gap (even)", "other bases"],
                  [[("level" if m["test"] == "level" else "\u0394 1\u219210"), m["lead"], m["comparator"], m["at"], f(m["macro_gap"], 3, True),
                    m["verdict"], m["even_verdict"], m["proteins"], f"{m['adds']} / {m['reflects']} / {m['loses']}",
                    m["ceiling_proteins"], m["per_protein_mean_gap"], m["other_bases"]] for m in selected])

    t["macro_blind"] = macro_table("blind")
    t["macro_all"] = macro_table("all")
    rescue = sweep_module.rescue_rows(scores)
    t["rescue"] = md(["protein", "measure", "pair-level AUC P=1", "P=5", "P=10", "P=10 fps", "P=10 random sets (min\u2013max)", "P=1 ten draws (min\u2013max)",
                      "margin P=1", "margin P=10", "label", "consistent with fps and random sets"],
                     [[TITLES[r["protein"]], r["measure"], f(r["pair_auc_P1"], 2), f(r["pair_auc_P5"], 2), f(r["pair_auc_P10"], 2),
                       f(r["pair_auc_P10_fps"], 2), f"{f(r['pair_auc_P10_random_min'], 2)}\u2013{f(r['pair_auc_P10_random_max'], 2)}",
                       f"{f(r['pair_auc_P1_ten_draws_min'], 2)}\u2013{f(r['pair_auc_P1_ten_draws_max'], 2)}",
                       f(r["pair_margin_P1"], 3, True), f(r["pair_margin_P10"], 3, True), r["label"], "yes" if r["consistent"] else "NO"]
                      for r in rescue if r["measure"] in ("latent", "flip", "jaccard", "descriptor", "z_pool")])
    summary = sweep_module.macro_summary(scores)
    return t, rows, robust, macro, rescue, summary


def manifest_rows(runs: dict, separated: dict) -> list:
    out = []
    for key in present(runs):
        if "problem" in runs[key]:
            out.append({"protein": key, "stay_apart_status": separated[key]["status"], "problem": runs[key]["problem"]})
            continue
        sep = separated[key]
        for state in STATES:
            e = runs[key][state]
            m = e["metrics"]
            out.append({"protein": key, "state": state, "entry": e["entry"], "residues": e["residues"], "atoms": e["atoms"],
                        "built_loop_residues": e["built_loop_residues"], "input_file": e["start_file"], "run": e["run"],
                        "spec_hash": e["spec_hash"], "code_rev": e["code_rev"], "replicas": e["replicas"], "frames_per_replica": 100,
                        "platform_verdict": e["verdict"], "native_contacts": m.get("native_contacts_fraction"), "ss_retained": m.get("ss_retained"),
                        "rg_drift": m.get("rg_drift_fraction"), "ns_per_day": m.get("ns_per_day"),
                        "wall_minutes": round(e["wall_seconds"] / 60, 1) if e.get("wall_seconds") else None,
                        "stay_apart_status": sep["status"], "c1_own_side": sep["c1_own_side"], "c2_gap_kept": sep["c2_gap_kept"],
                        "c3_platform_pass": sep["c3_platform_pass"], "between_median_A": sep["between_median_A"],
                        "within_median_A": sep["within_median_A"], "start_rmsd_A": sep["start_rmsd_A"],
                        "own_side_min": min(v["closer_to_own_start"] for k, v in sep["replicas"].items() if k.startswith(state))})
    return out


def report(_):
    runs = json.loads(RUNS.read_text())
    separated = combined_separation()
    write_csv(OUT / "manifest.csv", manifest_rows(runs, {k: separated[k] for k in present(runs)}))
    if not SCORES.exists():
        t = stay_tables(separated, runs, [k for k in ORDER if k in separated])
    else:
        scores, separated = combined()
        t, rows, robust, macro, rescue, summary = tables(scores, separated, runs)
        write_csv(OUT / "per_protein_p_sweep.csv", sweep_module.sweep_rows(scores))
        write_csv(OUT / "verdicts.csv", rows + robust)
        write_csv(OUT / "verdicts_macro.csv", macro)
        write_csv(OUT / "macro_summary.csv", summary)
        write_csv(OUT / "rescue.csv", rescue)
        if SWEEP.exists() and CONTRASTS_OUT.exists():
            swept, decided = json.loads(SWEEP.read_text()), json.loads(CONTRASTS_OUT.read_text())
            t.update(sweep_tables(swept, decided))
            long_rows = [{"checkpoint": tag, "lambda": e["lambda"], "protein": key, "P": name, "measure": m, "held_out": v["held_out"],
                          "same_state_mean": v["same_mean"], "between_state_mean": v["between_mean"], "pair_auc": v["pair_auc"],
                          "residue_auc": v["residue_auc"]}
                         for tag, e in swept["checkpoints"].items() for key, choices in e["proteins"].items()
                         for name, measures in choices.items() for m, v in measures.items()]
            write_csv(OUT / "lambda_sweep.csv", long_rows)
            write_csv(OUT / "lambda_contrasts.csv",
                      [{"checkpoint": tag, "lambda": swept["checkpoints"][tag]["lambda"], "protein": key,
                        "Q_latent_minus_flip": c["Q"]["mean"], "Q_label": c["Q"]["verdict"], "W_zpool_minus_latent": c["W"]["mean"],
                        "W_label": c["W"]["verdict"], "F_flip_floor_P10": c["F"], "G_latent_gain_P1_to_P10": c["G"]}
                       for tag, per in decided["values"].items() for key, c in per.items()])
    text_file = HERE / "report_text.md"
    if text_file.exists():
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


# -- Part C: experiment 06's lambda sweep over the larger pool ---------------------------------------------------------
# The procedure and the decision rules are experiment 06's (its README, Part B), unchanged; where its rule says "in both
# proteins" this reads "in every protein of the sweep" (this README, Part C). The checkpoints are experiment 06's own
# files, verified by its `checkpoints` stage (data/06-paper-closure/ckpt, results/06-paper-closure/checkpoints.json).

EXP06 = PROJECT / "results" / "06-paper-closure"
CKPT_DATA = PROJECT / "data" / "06-paper-closure" / "ckpt"
CHECKPOINT_RECORD = EXP06 / "checkpoints.json"
SWEEP = OUT / "sweep.result.json"
CONTRASTS_OUT = OUT / "contrasts.result.json"
SCORES_FILE = SCORES
CHECKPOINT_LIST = [(0.0, "lam0"), (0.05, "lam0p05"), (0.1, "e0"), (0.25, "lam0p25"), (0.5, "lam0p5"), (1.0, "lam1"),
                   (5.0, "lam5"), (10.0, "lam10"), (50.0, "lam50"), (100.0, "lam100"), (500.0, "lam500")]
EXTRA_LIST = [(None, "nosftd")]
PINNED_TAG = "lam10"
PINNED_BEST_SHA = "f2023eb670c8d230350a1365aeec62d4d712dce91338442399087178a61d39b4"     # vendor.py: the checkpoint the whole project uses
SWEEP_CHOICES = ("P1", "P5", "P10")
NO_WEIGHTS = ("jaccard", "descriptor", "angle")                  # must be identical under every checkpoint
LOW_LAMBDA = (0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 5.0)
CONTRAST_MARGIN = 0.05
CONTRASTS = ("Q", "W", "F", "G")
OLD_PROTEINS = ("adk", "arf6")                                    # experiment 05's: frames from its runs, gate 2 against its scores


def tokenizer_for(tag: str, record: dict):
    folder = CKPT_DATA / f"ensembits_bm_{tag}_rv"
    if not folder.is_dir():
        raise SystemExit(f"{folder.relative_to(ROOT)} is missing: run experiment 06's `checkpoints` stage")
    return model.Tokenizer("cpu", checkpoint=(folder, record[tag]["sha256"]["best.pt"]))


def sweep_pool() -> list:
    """Every protein that stayed apart: experiment 05's AdK and ARF6, then this experiment's, in panel order."""
    runs = json.loads(RUNS.read_text())
    separated = json.loads(SEPARATION.read_text())["proteins"]
    new = [k for k in present(runs) if "problem" not in runs[k] and separated[k]["status"] == "stayed apart"]
    if not new:
        raise SystemExit("no new protein stayed apart: Part C is not run (README, 'What would count as an answer')")
    return list(OLD_PROTEINS) + new


def sweep(_):
    check_frozen()
    if not CHECKPOINT_RECORD.is_file():
        raise SystemExit("results/06-paper-closure/checkpoints.json is missing: run experiment 06's `checkpoints` stage")
    record = json.loads(CHECKPOINT_RECORD.read_text())
    if record[PINNED_TAG]["sha256"]["best.pt"] != PINNED_BEST_SHA:
        raise SystemExit(f"the lam10 checkpoint is not the pinned one ({record[PINNED_TAG]['sha256']['best.pt'][:12]}\u2026): not the pinned model")
    runs = json.loads(RUNS.read_text())
    old = json.loads((EXP05 / "scores.result.json").read_text())["proteins"]
    new_scores = json.loads(SCORES_FILE.read_text())["proteins"]
    pool = sweep_pool()
    print("the proteins of the sweep:", ", ".join(pool))
    data, cites = {}, []
    for key in pool:
        if key in OLD_PROTEINS:
            ensembles, trajectories, starts, verdicts = exp05_load(key)
        else:
            ensembles, trajectories, starts, verdicts = load(key, runs)
        cites += [ensembles[s].cite() for s in STATES]
        data[key] = (trajectories, {k: mf.frame_choices(t) for k, t in trajectories.items()})
    result = {"experiment": NAME, "stage": "sweep", "env": frames.env_digest(PROJECT), "device": "cpu", "readme_sha256": sha(frozen_text()),
              "ensembles": cites, "proteins": pool, "choices": list(SWEEP_CHOICES), "checkpoints": {}, "gate_2": None,
              "identical_without_weights": None,
              "from": "the checkpoints of results/06-paper-closure/checkpoints.json; the rules of experiments/06-paper-closure/README.md, Part B"}
    for weight, tag in CHECKPOINT_LIST + EXTRA_LIST:
        began = time.time()
        tok = tokenizer_for(tag, record)
        measurer = baselines.Measurer(tok)
        prep = mf.Preparer(measurer)
        entry = {"lambda": weight, "tag": tag, "proteins": {}}
        for key in pool:
            trajectories, choices = data[key]
            entry["proteins"][key] = {}
            for name in SWEEP_CHOICES:
                analysis = build(key, trajectories, choices, name, prep, measurer)
                held, floor = mf.held_out(analysis), mf.floors(analysis)
                entry["proteins"][key][name] = {
                    m: {"held_out": held[m]["score"], "per_triple": held[m]["per_triple"],
                        "same_mean": floor[m]["same_mean"], "between_mean": floor[m]["between_mean"],
                        "pair_auc": floor[m]["pair_auc"], "residue_auc": floor[m]["residue_auc"]} for m in mf.MEASURES}
        result["checkpoints"][tag] = entry
        print(f"  {tag:8s} ({time.time() - began:4.0f} s)  P10 held-out latent  " +
              "  ".join(f"{k} {entry['proteins'][k]['P10']['latent']['held_out']:.3f}" for k in pool), flush=True)
        if tag == PINNED_TAG:                                       # gate 2: against the scores these frames already have
            worst, rows = 0.0, {}
            for key in pool:
                reference = (old if key in OLD_PROTEINS else new_scores)[key]["choices"]
                for name in SWEEP_CHOICES:
                    theirs = reference[name]
                    for m in mf.MEASURES:
                        mine = entry["proteins"][key][name][m]
                        pairs_ = {"held_out": (mine["held_out"], theirs["held_out"][m]["score"]),
                                  "same_mean": (mine["same_mean"], theirs["floors"][m]["same_mean"]),
                                  "between_mean": (mine["between_mean"], theirs["floors"][m]["between_mean"]),
                                  "pair_auc": (mine["pair_auc"], theirs["floors"][m]["pair_auc"]),
                                  "residue_auc": (mine["residue_auc"], theirs["floors"][m]["residue_auc"])}
                        for field, (a, b) in pairs_.items():
                            worst = max(worst, abs(a - b))
                            rows[f"{key}/{name}/{m}/{field}"] = abs(a - b)
            result["gate_2"] = {"largest_difference": worst, "limit": GATE, "numbers": len(rows),
                                "against": "experiment 05's scores for AdK and ARF6, this experiment's scores.result.json for the others"}
            print(f"gate 2 (lambda = 10 against the scores these frames already have, {len(rows)} numbers): largest difference {worst:.1e}")
            if worst >= GATE:
                write(SWEEP, result)
                raise SystemExit(f"gate 2 failed: {worst:.2e} >= {GATE:.0e}; nothing else is read from this sweep")
    identical = {}
    base = result["checkpoints"][PINNED_TAG]["proteins"]
    for m in NO_WEIGHTS:
        diffs = []
        for tag in result["checkpoints"]:
            for key in pool:
                for name in SWEEP_CHOICES:
                    a, b = result["checkpoints"][tag]["proteins"][key][name][m], base[key][name][m]
                    diffs.append(max(abs(np.array(a["per_triple"]) - np.array(b["per_triple"])).max(),
                                     abs(a["same_mean"] - b["same_mean"]), abs(a["between_mean"] - b["between_mean"])))
        identical[m] = {"largest_difference_across_checkpoints": float(max(diffs)), "bit_identical": bool(max(diffs) == 0.0)}
    result["identical_without_weights"] = identical
    write(SWEEP, result)
    print("measures that use no weights, largest difference across the checkpoints: "
          + ", ".join(f"{m} {v['largest_difference_across_checkpoints']:.1e}" for m, v in identical.items()))
    if not all(v["bit_identical"] for v in identical.values()):
        raise SystemExit("a measure that uses no checkpoint weights differs between checkpoints: something other than the checkpoint "
                         "changed; the run is not interpreted")
    return 0


def contrast_values(entry: dict) -> dict:
    """Per protein, the four contrasts of one checkpoint. Q and W are `multiframe.verdict` on the 36 per-triple gaps at P10."""
    out = {}
    for key, choices in entry["proteins"].items():
        ten, one = choices["P10"], choices["P1"]
        out[key] = {
            "Q": mf.verdict(mf.gap(ten["latent"]["per_triple"], ten["flip"]["per_triple"])),
            "W": mf.verdict(mf.gap(ten["z_pool"]["per_triple"], ten["latent"]["per_triple"])),
            "F": ten["flip"]["same_mean"],
            "G": ten["latent"]["held_out"] - one["latent"]["held_out"]}
    return out


def decide(sweep_result: dict) -> dict:
    """Experiment 06's rule (its `decide`), over every protein of the sweep: per checkpoint and protein whether it differs from
    lambda = 10, then `depends on lambda` (at least 4 of the 7 checkpoints with lambda <= 5 differ in every protein, in the same
    direction for F and G), `does not depend on lambda` (none of the 10 others differs in any protein) or `mixed`."""
    checkpoints_ = sweep_result["checkpoints"]
    proteins = sweep_result["proteins"]
    table = {tag: contrast_values(entry) for tag, entry in checkpoints_.items()}
    out = {"values": table, "contrasts": {}}
    for c in CONTRASTS:
        different, signs = {}, {}
        for tag in checkpoints_:
            if tag == PINNED_TAG:
                continue
            different[tag], signs[tag] = {}, {}
            for key in proteins:
                here, base = table[tag][key][c], table[PINNED_TAG][key][c]
                if c in ("Q", "W"):
                    different[tag][key] = here["verdict"] != base["verdict"]
                    signs[tag][key] = None
                else:
                    delta = here - base
                    different[tag][key] = bool(abs(delta) >= CONTRAST_MARGIN)
                    signs[tag][key] = int(np.sign(delta))

        def differs_in_every(tag):
            everywhere = all(different[tag][k] for k in proteins)
            if c in ("F", "G") and everywhere:
                everywhere = len({signs[tag][k] for k in proteins}) == 1
            return everywhere

        lows = [tag for weight, tag in CHECKPOINT_LIST if weight in LOW_LAMBDA]
        others = [tag for weight, tag in CHECKPOINT_LIST if tag != PINNED_TAG]
        n_low = sum(differs_in_every(tag) for tag in lows)
        any_difference = any(different[tag][k] for tag in others for k in proteins)
        label = "depends on lambda" if n_low >= 4 else ("does not depend on lambda" if not any_difference else "mixed")
        rho = {}
        for key in proteins:
            pairs_ = [(w, table[tag][key][c]["mean"] if c in ("Q", "W") else table[tag][key][c]) for w, tag in CHECKPOINT_LIST if w > 0]
            rho[key] = float(stats.spearmanr(np.log([w for w, _ in pairs_]), [v for _, v in pairs_])[0])
        out["contrasts"][c] = {
            "verdict": label, "low_lambda_different_in_every_protein": n_low, "of": len(lows),
            "any_checkpoint_differs_in_any_protein": any_difference, "different": different, "spearman_with_log_lambda": rho,
            "proteins_that_differ_per_checkpoint": {tag: sum(v.values()) for tag, v in different.items()},     # descriptive
            "nosftd_different": different.get("nosftd")}
    return out


def contrasts(_):
    check_frozen()
    result = json.loads(SWEEP.read_text())
    decided = decide(result) | {"experiment": NAME, "stage": "contrasts", "ensembles": result["ensembles"], "proteins": result["proteins"],
                                "readme_sha256": sha(frozen_text()), "from": "results/08-more-movers/sweep.result.json"}
    write(CONTRASTS_OUT, decided)
    for c, v in decided["contrasts"].items():
        print(f"  {c}: {v['verdict']} ({v['low_lambda_different_in_every_protein']} of {v['of']} low-lambda checkpoints differ in every protein; "
              f"rho with log lambda {', '.join(f'{k} {r:+.2f}' for k, r in v['spearman_with_log_lambda'].items())})")
    return 0


def sweep_tables(sweep_result: dict, decided: dict) -> dict:
    """The tables of Part C: the four verdicts, then each contrast's values by checkpoint and protein, and the absolute scores."""
    f, md = sweep_module.f, sweep_module.md
    pool = sweep_result["proteins"]
    out = {}
    out["lam_verdicts"] = md(
        ["contrast", "what it is", "label (experiment 06's rule, every protein of the sweep)", "low-\u03bb checkpoints (of 7) that differ from \u03bb = 10 in every protein",
         "some checkpoint differs in some protein", "Spearman with log \u03bb, per protein", "nosftd differs from \u03bb = 10 in"],
        [[c, {"Q": "held-out latent \u2212 held-out flip (label)", "W": "held-out z_pool \u2212 held-out latent (label)",
              "F": "same-state mean of flip at P = 10 (the floor)", "G": "held-out latent, P = 10 minus P = 1"}[c],
          v["verdict"], f"{v['low_lambda_different_in_every_protein']} of {v['of']}", "yes" if v["any_checkpoint_differs_in_any_protein"] else "no",
          "; ".join(f"{TITLES.get(k, k)} {r:+.2f}" for k, r in v["spearman_with_log_lambda"].items()),
          ", ".join(TITLES.get(k, k) for k, d in (v["nosftd_different"] or {}).items() if d) or "none"]
         for c, v in decided["contrasts"].items()])
    tags = [tag for _, tag in CHECKPOINT_LIST] + [tag for _, tag in EXTRA_LIST]
    lam = {tag: (w if w is not None else None) for w, tag in CHECKPOINT_LIST + EXTRA_LIST}

    def row(tag, getter, digits=3):
        return [tag, "\u2014" if lam[tag] is None else f"{lam[tag]:g}"] + [getter(decided["values"][tag][k]) for k in pool]

    head = ["checkpoint", "\u03bb"] + [TITLES.get(k, k) for k in pool]
    out["lam_q"] = md(head, [row(t, lambda v: f"{v['Q']['verdict']} ({v['Q']['mean']:+.3f})") for t in tags])
    out["lam_w"] = md(head, [row(t, lambda v: f"{v['W']['verdict']} ({v['W']['mean']:+.3f})") for t in tags])
    out["lam_f"] = md(head, [row(t, lambda v: f(v["F"], 3)) for t in tags])
    out["lam_g"] = md(head, [row(t, lambda v: f(v["G"], 3, True)) for t in tags])
    for m in ("latent", "flip", "z_pool"):
        out[f"lam_abs_{m}"] = md(head, [[t, "\u2014" if lam[t] is None else f"{lam[t]:g}"] +
                                         [f(sweep_result["checkpoints"][t]["proteins"][k]["P10"][m]["held_out"], 3) for k in pool] for t in tags])
    out["lam_differ_count"] = md(
        ["checkpoint", "\u03bb"] + [f"{c}: proteins that differ from \u03bb = 10" for c in CONTRASTS],
        [[t, "\u2014" if lam[t] is None else f"{lam[t]:g}"] +
         [f"{decided['contrasts'][c]['proteins_that_differ_per_checkpoint'][t]} of {len(pool)}" for c in CONTRASTS] for t in tags if t != PINNED_TAG])
    return out


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage", choices=("freeze", "runs", "separation", "score", "sweep", "contrasts", "report"))
    parser.add_argument("--device", default="cpu")
    arguments = parser.parse_args(argv)
    try:
        return {"freeze": freeze, "runs": find_runs, "separation": separation, "score": score,
                "sweep": sweep, "contrasts": contrasts, "report": report}[arguments.stage](arguments)
    except Problem as error:
        raise SystemExit(str(error))


if __name__ == "__main__":
    sys.exit(main())
