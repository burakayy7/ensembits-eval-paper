"""Paper closure: the other published checkpoints, the slot-0 sensitivity, and the audit tables.

    python -I run.py freeze        # record the README's hash, once, before any score
    python -I run.py checkpoints   # hash and load the authors' other checkpoints; gate 1
    python -I run.py sweep         # Part B: AdK and ARF6 at P = 1, 5, 10 under every checkpoint; gate 2
    python -I run.py exp04         # Part B: Experiment 04's ten pairs (and all of its pairs) under every checkpoint; gate 3
    python -I run.py slot0         # Part C2: the neighbour sets with and without the residue itself
    python -I run.py report        # CSVs and report.md from those

Run as `python -I` from the project's own interpreter. The question, the decision rules
and the predictions are in README.md, written before any score of this experiment;
every scoring stage refuses to run if the frozen part of it has changed. The tokenizer
is the authors' own code; other checkpoints go through `model.Tokenizer(checkpoint=...)`,
which refuses a file whose hash is not the one recorded by `checkpoints`.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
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

from ensembits_eval import backbone, baselines, frames, hingebench as hb, model, multiframe as mf, vendor   # noqa: E402

warnings.filterwarnings("ignore", message="All-NaN slice")

NAME = "06-paper-closure"
OUT = PROJECT / "results" / NAME
DATA = PROJECT / "data" / NAME
README = HERE / "README.md"
FROZEN = HERE / "preregistered.json"
MARKER = "\n## Changes after this was frozen"
CHECKPOINTS = OUT / "checkpoints.json"
SWEEP = OUT / "sweep.result.json"
EXP04_OUT = OUT / "exp04.result.json"
SLOT0 = OUT / "slot0.result.json"
EXP05 = PROJECT / "results" / "05-multiframe-hinge-benchmark"
EXP05_RUNS = PROJECT / "experiments" / "05-multiframe-hinge-benchmark" / "runs.json"
EXP05_STRUCTURES = PROJECT / "experiments" / "05-multiframe-hinge-benchmark" / "structures.json"
EXP04 = PROJECT / "results" / "04-single-chain-hinge-benchmark"
STATES = ("open", "closed")
REPLICAS = 3
GATE = 1e-6
THETA = 30.0                                           # Experiment 04's hinge threshold (its scores' `definitions`)
TRIM_ENDS = 5
LEAVE_OUT = {"mbp": (311, 312, 313, 314)}
# weight (the SFTD weight, `args.consistency_mse_weight`), folder tag under output/ensembits_bm_<tag>_rv/
CHECKPOINT_LIST = [(0.0, "lam0"), (0.05, "lam0p05"), (0.1, "e0"), (0.25, "lam0p25"), (0.5, "lam0p5"), (1.0, "lam1"),
                   (5.0, "lam5"), (10.0, "lam10"), (50.0, "lam50"), (100.0, "lam100"), (500.0, "lam500")]
EXTRA_LIST = [(None, "nosftd")]
PINNED_TAG = "lam10"
SWEEP_PROTEINS = ("adk", "arf6")
SWEEP_CHOICES = ("P1", "P5", "P10")
FIVE = baselines.MEASURES                              # flip, latent, codeword, jaccard, descriptor
NO_WEIGHTS = ("jaccard", "descriptor", "angle")       # must be identical under every checkpoint
SENSITIVE = 0.02                                       # README C2: a held-out score or AUC moving by this much is flagged
CLASS_SENSITIVE = 0.10


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha_file(path: Path) -> str:
    return sha(Path(path).read_bytes())


def write(path: Path, payload, quiet=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=1, default=float) + "\n")
    if not quiet:
        print(f"wrote {path.relative_to(ROOT)}")


def frozen_text() -> bytes:
    text = README.read_text()
    if MARKER not in text:
        raise SystemExit(f"{README.name} has no '{MARKER.strip()}' heading; that is where the frozen part ends")
    return text.split(MARKER)[0].encode()


def freeze(_):
    if FROZEN.exists():
        raise SystemExit(f"{FROZEN.name} exists: the README was frozen at "
                         f"{json.loads(FROZEN.read_text())['frozen_utc']}; a change goes under the README's last heading")
    write(FROZEN, {"readme_sha256_above_the_changes_heading": sha(frozen_text()),
                   "frozen_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                   "covers": "Parts B and C (the lambda sweep, the slot-0 sensitivity, the audit and the tables)",
                   "note": "frozen before any score of this experiment; the C1 summary (agent recomputation) had been read"})
    return 0


def check_frozen():
    if not FROZEN.exists():
        raise SystemExit("the README has not been frozen: run `run.py freeze` first")
    recorded = json.loads(FROZEN.read_text())["readme_sha256_above_the_changes_heading"]
    if sha(frozen_text()) != recorded:
        raise SystemExit("the frozen part of README.md has changed since it was frozen; "
                         "put the change under 'Changes after this was frozen', not above it")


# -- the checkpoints -------------------------------------------------------------------

def member(tag: str) -> str:
    return f"ensembits_bm_{tag}_rv"


def checkpoint_dir(tag: str) -> Path:
    if (DATA / "ckpt" / member(tag)).is_dir():
        return DATA / "ckpt" / member(tag)
    raise SystemExit(f"{member(tag)} has not been fetched into {DATA.relative_to(ROOT)}/ckpt")


def fetched_record() -> dict:
    out = {}
    for path in sorted((DATA / "ckpt").glob("_fetched*.json")):
        out.update(json.loads(path.read_text()))
    return out


def checkpoints(_):
    """Hash every file, check each folder name against its config's own weight, load each one with the authors'
    loader, and run gate 1: the archive's lambda = 10 is byte-identical to the pinned checkpoint."""
    fetched = fetched_record()
    pinned = vendor.checkpoint()
    record = {}
    for weight, tag in CHECKPOINT_LIST + EXTRA_LIST:
        directory = checkpoint_dir(tag)
        files = {f: sha_file(directory / f) for f in ("best.pt", "config.json", "stats.npz")}
        config = json.loads((directory / "config.json").read_text())
        args = config["args"]
        found = float(args["consistency_mse_weight"])
        if weight is not None and abs(found - weight) > 1e-12:
            raise SystemExit(f"{member(tag)} is named for lambda = {weight} but its config says {found}")
        tok = model.Tokenizer("cpu", checkpoint=(directory, files["best.pt"]))
        z = fetched.get(member(tag), {})
        record[tag] = {"member": f"output/{member(tag)}", "lambda_config": found, "lambda_named": weight,
                       "sha256": files, "bytes": {f: (directory / f).stat().st_size for f in files},
                       "zip_crc32": {f: z.get(f, {}).get("zip_crc32") for f in files},
                       "archive_offset": {f: z.get(f, {}).get("zip_offset") for f in files},
                       "architecture": {"tokenizer": type(tok.model).__name__, "levels": tok.model.n_levels,
                                        "codebooks": list(tok.sizes), "input_dim": config["input_dim"],
                                        "latent_dim": config["latent_dim"]},
                       "training": {"best_val_recon": config.get("best_val_recon"), "total_epochs": config.get("total_epochs"),
                                    "random_p_range": args.get("random_p_range"),
                                    "codebook_update_effective": config.get("codebook_update_effective")}}
        print(f"  {tag:8s} lambda {found:<6g} best.pt {files['best.pt'][:12]}  epochs {config.get('total_epochs')}  "
              f"val recon {config.get('best_val_recon'):.3f}  ({type(tok.model).__name__}, {tok.model.n_levels} levels)")
    gate_best = record[PINNED_TAG]["sha256"]["best.pt"] == vendor.BEST_PT_SHA256
    gate_stats = record[PINNED_TAG]["sha256"]["stats.npz"] == sha_file(pinned / "stats.npz")
    gate_config = json.loads((checkpoint_dir(PINNED_TAG) / "config.json").read_text())["input_dim"] == \
        json.loads((pinned / "config.json").read_text())["input_dim"]
    record["_gate_1"] = {"archive_lam10_best_pt_equals_pinned": gate_best, "stats_equal": gate_stats,
                         "pinned_best_pt_sha256": vendor.BEST_PT_SHA256, "config_input_dim_equal": gate_config}
    record["_source"] = {"doi": "10.5281/zenodo.23936269", "archive_sha256_as_published_by_the_authors":
                         "844dcd53671c6204a6fb7bc6eaf2ff1b5399770afeda69c96fc40bee8aea787c",
                         "archive_size_bytes": 25517306185, "zenodo_md5": "2a7ab380fb37fe004999a24fd18095ed",
                         "how_read": "HTTP range requests against the zip; the zip's CRC-32 of each member is checked "
                                     "on read; the archive as a whole was not downloaded and its hash not verified here",
                         "vendor_commit": vendor.COMMIT}
    write(CHECKPOINTS, record)
    print(f"gate 1: lam10 best.pt byte-identical to the pinned checkpoint: {gate_best}; stats equal: {gate_stats}")
    if not gate_best:
        print("  the archive's lambda = 10 is NOT the pinned file: Part B is then about a different model "
              "(README, gate 1), and the report must say so")
    return 0


def recorded_checkpoint() -> dict:
    if not CHECKPOINTS.is_file():
        raise SystemExit("run `run.py checkpoints` first")
    return json.loads(CHECKPOINTS.read_text())


def tokenizer_for(tag: str, record: dict):
    entry = record[tag]
    return model.Tokenizer("cpu", checkpoint=(checkpoint_dir(tag), entry["sha256"]["best.pt"]))


# -- frames of Experiment 05 ----------------------------------------------------------------

def start_structure(entry: dict) -> np.ndarray:
    structure = backbone.read_pdb(ROOT / entry["start_file"], entry["chain"])
    if len(structure.coords) != 1:
        raise SystemExit(f"{entry['start_file']} has {len(structure.coords)} models")
    return structure.coords[0].astype(np.float32)


def load(key: str, runs: dict):
    """The ensembles of a protein, every frame of every replica, and the two start structures (Experiment 05's own loader)."""
    ensembles, trajectories, starts = {}, {}, {}
    for state in STATES:
        entry = runs[key][state]
        ens = frames.get(entry["run"], verdicts=("pass", "fail", "incomplete", "unknown"))
        ensembles[state] = ens
        starts[state] = start_structure(entry)
        for k, m in enumerate(ens.members[:REPLICAS], 1):
            trajectories[(state, k)] = backbone.load(ens, m)
    return ensembles, trajectories, starts


def build(key: str, trajectories: dict, choices: dict, name: str, prep: mf.Preparer, measurer):
    ensembles, state_of = {}, {}
    for (state, k), trajectory in trajectories.items():
        label = f"{state}_r{k}"
        ensembles[label] = prep.prepare(f"{key}/{label}", trajectory, choices[(state, k)][name])
        state_of[label] = state
    return mf.analyse(measurer, ensembles, state_of)


def exp05_scores() -> dict:
    return json.loads((EXP05 / "scores.result.json").read_text())


# -- Part B: the sweep ------------------------------------------------------------------------

def sweep(_):
    check_frozen()
    record = recorded_checkpoint()
    runs = json.loads(EXP05_RUNS.read_text())
    old = exp05_scores()
    data = {}
    cites = []
    for key in SWEEP_PROTEINS:
        ensembles, trajectories, starts = load(key, runs)
        cites += [ensembles[s].cite() for s in STATES]
        data[key] = (trajectories, {k: mf.frame_choices(t) for k, t in trajectories.items()})
    result = {"experiment": NAME, "stage": "sweep", "env": frames.env_digest(PROJECT), "device": "cpu",
              "readme_sha256": sha(frozen_text()), "ensembles": cites, "proteins": list(SWEEP_PROTEINS),
              "choices": list(SWEEP_CHOICES), "checkpoints": {}, "gate_2": None, "identical_without_weights": None}
    gate_worst = 0.0
    for weight, tag in CHECKPOINT_LIST + EXTRA_LIST:
        began = time.time()
        tok = tokenizer_for(tag, record)
        measurer = baselines.Measurer(tok)
        prep = mf.Preparer(measurer)
        entry = {"lambda": weight, "tag": tag, "proteins": {}}
        for key in SWEEP_PROTEINS:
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
        shown = entry["proteins"]["adk"]["P10"]
        print(f"  {tag:8s} ({time.time() - began:4.0f} s)  AdK P10 held-out  latent {shown['latent']['held_out']:.3f}  "
              f"flip {shown['flip']['held_out']:.3f}  z_pool {shown['z_pool']['held_out']:.3f}  "
              f"jaccard {shown['jaccard']['held_out']:.3f}  flip floor {shown['flip']['same_mean']:.3f}", flush=True)
        if tag == PINNED_TAG:                                           # gate 2: against Experiment 05's own scores
            worst, rows = 0.0, {}
            for key in SWEEP_PROTEINS:
                for name in SWEEP_CHOICES:
                    theirs = old["proteins"][key]["choices"][name]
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
            gate_worst = worst
            result["gate_2"] = {"largest_difference": worst, "limit": GATE, "numbers": len(rows),
                                "against": "results/05-multiframe-hinge-benchmark/scores.result.json"}
            print(f"gate 2 (lambda = 10 against Experiment 05, {len(rows)} numbers): largest difference {worst:.1e}")
            if worst >= GATE:
                write(SWEEP, result)
                raise SystemExit(f"gate 2 failed: {worst:.2e} >= {GATE:.0e}; nothing else is read from this sweep")
    # the three measures that do not use a checkpoint's weights: identical everywhere or the run is not about the checkpoint
    identical = {}
    base = result["checkpoints"][PINNED_TAG]["proteins"]
    for m in NO_WEIGHTS:
        diffs = []
        for tag in result["checkpoints"]:
            for key in SWEEP_PROTEINS:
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
        raise SystemExit("a measure that uses no checkpoint weights differs between checkpoints (README, Part B): "
                         "something other than the checkpoint changed; the run is not interpreted")
    return 0


# -- Part B: Experiment 04's pairs under every checkpoint ------------------------------------

def exp04_pairs():
    """The scored pairs of Experiment 04 and the ten-pair subset the README fixes by rule."""
    frozen = json.loads((PROJECT / "experiments" / "04-single-chain-hinge-benchmark" / "frozen.json").read_text())
    manifest_path = EXP04 / "pairs_manifest.csv"
    if sha_file(manifest_path) != frozen["sha256"]:
        raise SystemExit("Experiment 04's manifest is not the frozen one")
    scores = json.loads((EXP04 / "scores.result.json").read_text())
    rows = {r["pair_id"]: r for r in csv.DictReader(open(manifest_path, newline=""))}
    scored = {pid: r for pid, r in scores["pairs"].items() if r["status"] == "scored"}
    xray = {pid: r for pid, r in scored.items() if r["subgroup"] == "xray"}
    movers = {r["cluster30"] for r in xray.values() if r["role"] == "mover"}
    controls = {r["cluster30"] for r in xray.values() if r["role"] == "control"}
    shared = movers & controls
    candidates = sorted(((int(rows[pid]["residues_aligned"]), pid) for pid, r in xray.items()
                         if r["role"] == "mover" and r["cluster30"] in shared))
    chosen = candidates[:5]
    expected = {"mov-xray-adk-classic-4ake-1ake", "mov-xray-lao-2lao-1lst", "mov-xray-glua2-1fto-1ftj",
                "mov-xray-dapf-1gqz-2gke", "mov-xray-ggbp-2fw0-2fvy"}          # README: what the rule gives on 2026-12-22
    if {pid for _, pid in chosen} != expected:
        raise SystemExit(f"the subset rule gives {sorted(pid for _, pid in chosen)}, not the five the README names")
    subset = []
    for _, pid in chosen:
        cluster = xray[pid]["cluster30"]
        ctr = [c for c, r in xray.items() if r["role"] == "control" and r["cluster30"] == cluster]
        if len(ctr) != 1:
            raise SystemExit(f"{pid}: {len(ctr)} control pairs in its cluster; the README says one")
        subset += [pid, ctr[0]]
    return scores, rows, subset


def measure_pair(measurer, pair, g):
    values = hb.measure(measurer, pair)
    mask = pair.mask
    arrays = g["arrays"]
    out = {"whole": {m: hb.summarise(values[m], mask)["mean"] for m in FIVE},
           "hinge_vs_unchanged": hb.localisation(values, arrays["hinge"], arrays["unchanged"]),
           "moving_vs_rigid": hb.localisation(values, arrays["moving"], arrays["rigid"]),
           "rigid_core": hb.rigid_core({m: values[m] for m in FIVE}, arrays["rigid"])}
    return out


def clean_loc(loc: dict) -> dict:
    """Per measure AUC of a localisation record, or None where it is not estimable."""
    if not loc.get("estimable", True):
        return {m: None for m in FIVE}
    measures = loc.get("measures", loc)
    return {m: (measures[m]["auc"] if m in measures else None) for m in FIVE}


def exp04(_):
    check_frozen()
    record = recorded_checkpoint()
    scores, rows, subset = exp04_pairs()
    pairs, geoms = {}, {}
    began = time.time()
    for pid, row in rows.items():
        if pid not in scores["pairs"] or scores["pairs"][pid]["status"] != "scored":
            continue
        for key in ("a", "b"):
            if sha_file(PROJECT / row[f"file_{key}"]) != row[f"sha256_{key}"]:
                raise SystemExit(f"{row[f'file_{key}']} is not the file the manifest was made from")
        pair = hb.build_pair(PROJECT / row["file_a"], row["chain_a"], PROJECT / row["file_b"], row["chain_b"])
        pairs[pid] = pair
        geoms[pid] = hb.geometry(pair, THETA)
    print(f"{len(pairs)} pairs built in {time.time() - began:.0f} s; subset of {len(subset)}: {', '.join(subset)}")
    result = {"experiment": NAME, "stage": "exp04", "env": frames.env_digest(PROJECT), "device": "cpu",
              "readme_sha256": sha(frozen_text()), "ensembles": [],
              "no_frames_because": "static structures from the PDB, one frame each; not frames of a simulation",
              "subset": subset, "subset_rule": "README, Part B, Experiment 04 subset",
              "roles": {pid: scores["pairs"][pid]["role"] for pid in pairs}, "checkpoints": {}, "gate_3": None}
    for weight, tag in CHECKPOINT_LIST + EXTRA_LIST:
        tok = tokenizer_for(tag, record)
        measurer = baselines.Measurer(tok)
        entry = {"lambda": weight, "tag": tag, "pairs": {}}
        for pid, pair in pairs.items():
            entry["pairs"][pid] = measure_pair(measurer, pair, geoms[pid])
        result["checkpoints"][tag] = entry
        shown = [entry["pairs"][pid]["whole"] for pid in subset[::2]]
        print(f"  {tag:8s} mean whole-protein change over the five subset movers: latent "
              f"{np.mean([s['latent'] for s in shown]):.3f}  flip {np.mean([s['flip'] for s in shown]):.3f}", flush=True)
    worst, count = 0.0, 0
    for pid in pairs:
        mine, theirs = result["checkpoints"][PINNED_TAG]["pairs"][pid], scores["pairs"][pid]
        for m in FIVE:
            worst = max(worst, abs(mine["whole"][m] - theirs["whole"][m]["mean"]))
            count += 1
        for kind in ("hinge_vs_unchanged", "moving_vs_rigid"):
            a, b = clean_loc(mine[kind]), clean_loc(theirs["localisation"][kind])
            for m in FIVE:
                if (a[m] is None) != (b[m] is None):
                    worst = max(worst, 1.0)
                elif a[m] is not None:
                    worst = max(worst, abs(a[m] - b[m]))
                count += 1
    result["gate_3"] = {"largest_difference": worst, "limit": GATE, "numbers": count,
                        "against": "results/04-single-chain-hinge-benchmark/scores.result.json"}
    write(EXP04_OUT, result)
    print(f"gate 3 (lambda = 10 against Experiment 04, {count} numbers over {len(pairs)} pairs): largest difference {worst:.1e}")
    if worst >= GATE:
        raise SystemExit(f"gate 3 failed: {worst:.2e} >= {GATE:.0e}")
    return 0


# -- Part C2: slot 0 ---------------------------------------------------------------------------

def classes_of(starts: dict, include_self: bool) -> dict:
    """Experiment 05's `classes_of`, with the neighbour sets of the class definition with or without the residue itself."""
    a, b = starts["open"], starts["closed"]
    n = len(a)
    join = (np.linalg.norm(a[:-1, 2] - a[1:, 0], axis=-1) <= hb.BOND_MAX) & (np.linalg.norm(b[:-1, 2] - b[1:, 0], axis=-1) <= hb.BOND_MAX)
    mask = np.ones(n, bool)
    mask[:-1] &= join
    mask[1:] &= join
    numbers = np.arange(1, n + 1)
    geometry = hb.geometry(hb.Pair(a, b, numbers, numbers, join, mask, None, "A", "A", n, n), include_self=include_self)
    arrays = geometry["arrays"]
    return {k: arrays[k] for k in ("hinge", "unchanged", "rigid", "nn_changed")} | {"sizes": geometry["summary"]["class_sizes"]}


def trimmed(classes: dict, key: str) -> dict:
    n = len(classes["hinge"])
    keep = np.ones(n, bool)
    keep[:TRIM_ENDS] = False
    keep[n - TRIM_ENDS:] = False
    for i in LEAVE_OUT.get(key, ()):
        keep[i - 1] = False
    out = {k: np.asarray(classes[k], bool) & keep for k in ("hinge", "unchanged", "rigid", "nn_changed")}
    out["sizes"] = {k: int(v.sum()) for k, v in out.items()}
    return out


def slot0(_):
    check_frozen()
    runs = json.loads(EXP05_RUNS.read_text())
    old = exp05_scores()
    tok = model.Tokenizer("cpu")                                   # the pinned checkpoint: only slot 0 changes
    result = {"experiment": NAME, "stage": "slot0", "env": frames.env_digest(PROJECT), "device": "cpu",
              "readme_sha256": sha(frozen_text()), "model": vendor.model(), "ensembles": [], "exp05": {}, "exp04": {}}
    gate = 0.0
    for key in ("adk", "lao", "mbp", "arf6"):
        if "problem" in runs[key]:
            continue
        ensembles, trajectories, starts = load(key, runs)
        result["ensembles"] += [ensembles[s].cite() for s in STATES]
        choices = {k: mf.frame_choices(t) for k, t in trajectories.items()}
        result["exp05"][key] = {}
        for include_self in (True, False):
            label = "with_self" if include_self else "without_self"
            measurer = baselines.Measurer(tok, include_self=include_self)
            prep = mf.Preparer(measurer)
            classes = classes_of(starts, include_self)
            kept = trimmed(classes, key)
            entry = {"classes_trimmed": kept["sizes"], "classes_untrimmed": classes["sizes"], "choices": {}}
            for name in SWEEP_CHOICES:
                analysis = build(key, trajectories, choices, name, prep, measurer)
                held, floor = mf.held_out(analysis), mf.floors(analysis)
                loc, leak = mf.localisation(analysis, kept["hinge"], kept["unchanged"]), mf.rigid_leak(analysis, kept["rigid"])
                entry["choices"][name] = {
                    "held_out": {m: {"score": held[m]["score"], "per_triple": held[m]["per_triple"]} for m in mf.MEASURES},
                    "floors": {m: {k: floor[m][k] for k in ("same_mean", "between_mean", "pair_auc", "residue_auc")} for m in mf.MEASURES},
                    "localisation": loc, "rigid": leak}
            ten, one = entry["choices"]["P10"]["held_out"], entry["choices"]["P1"]["held_out"]
            entry["labels"] = {
                "V1_latent_minus_jaccard_at_P10": mf.verdict(mf.gap(ten["latent"]["per_triple"], ten["jaccard"]["per_triple"])),
                "V2_latent_gain_minus_jaccard_gain": mf.verdict(mf.delta_gap(ten, one, "latent", "jaccard"))}
            result["exp05"][key][label] = entry
            if include_self:                                         # gate 4: the unchanged choice reproduces Experiment 05
                for name in SWEEP_CHOICES:
                    theirs = old["proteins"][key]["choices"][name]
                    for m in mf.MEASURES:
                        gate = max(gate, abs(entry["choices"][name]["held_out"][m]["score"] - theirs["held_out"][m]["score"]),
                                   abs(entry["choices"][name]["floors"][m]["same_mean"] - theirs["floors"][m]["same_mean"]))
                        for field in ("auc", "ratio"):
                            a, b = entry["choices"][name]["rigid"][m][field], theirs["rigid"][m][field]
                            if (a is None) != (b is None):
                                gate = max(gate, 1.0)
                            elif a is not None:
                                gate = max(gate, abs(a - b))
                if entry["classes_trimmed"] != old["proteins"][key]["classes_trimmed"]:
                    raise SystemExit(f"{key}: trimmed classes with the residue itself are not Experiment 05's")
        print(f"  {key}: rigid {result['exp05'][key]['with_self']['classes_trimmed']['rigid']} -> "
              f"{result['exp05'][key]['without_self']['classes_trimmed']['rigid']}; held-out jaccard at P10 "
              f"{result['exp05'][key]['with_self']['choices']['P10']['held_out']['jaccard']['score']:.3f} -> "
              f"{result['exp05'][key]['without_self']['choices']['P10']['held_out']['jaccard']['score']:.3f}", flush=True)
    result["gate_4"] = {"largest_difference": gate, "limit": GATE,
                        "what": "with the residue in its own set, Experiment 05's held-out, floors and rigid-core numbers"}
    print(f"gate 4 (slot 0 included reproduces Experiment 05): largest difference {gate:.1e}")
    if gate >= GATE:
        write(SLOT0, result)
        raise SystemExit("gate 4 failed")
    # Experiment 04
    scores, rows, subset = exp04_pairs()
    for include_self in (True, False):
        label = "with_self" if include_self else "without_self"
        measurer = baselines.Measurer(tok, include_self=include_self)
        result["exp04"][label] = {}
        for pid, row in rows.items():
            if pid not in scores["pairs"] or scores["pairs"][pid]["status"] != "scored":
                continue
            pair = hb.build_pair(PROJECT / row["file_a"], row["chain_a"], PROJECT / row["file_b"], row["chain_b"])
            g = hb.geometry(pair, THETA, include_self=include_self)
            one = measure_pair(measurer, pair, g)
            one["class_sizes"] = g["summary"]["class_sizes"]
            one["role"], one["subgroup"], one["cluster30"] = scores["pairs"][pid]["role"], scores["pairs"][pid]["subgroup"], scores["pairs"][pid]["cluster30"]
            result["exp04"][label][pid] = one
        print(f"  Experiment 04, {label}: {len(result['exp04'][label])} pairs", flush=True)
    gate = 0.0
    for pid, one in result["exp04"]["with_self"].items():
        theirs = scores["pairs"][pid]
        for m in FIVE:
            gate = max(gate, abs(one["whole"][m] - theirs["whole"][m]["mean"]))
        if one["class_sizes"] != theirs["geometry"]["class_sizes"]:
            raise SystemExit(f"{pid}: class sizes with the residue itself differ from Experiment 04's")
    result["gate_4b"] = {"largest_difference": gate, "limit": GATE, "what": "Experiment 04 whole-protein means with the residue in its own set"}
    print(f"gate 4b (Experiment 04): largest difference {gate:.1e}")
    write(SLOT0, result)
    if gate >= GATE:
        raise SystemExit("gate 4b failed")
    return 0



# -- the decision rules of README, Part B, applied to a sweep -------------------------------------

LOW_LAMBDA = (0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 5.0)
CONTRAST_MARGIN = 0.05
CONTRASTS = ("Q", "W", "F", "G")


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
    """For each contrast: per checkpoint and protein whether it differs from lambda = 10 as README defines it, then the
    verdict (`depends on lambda`, `does not depend on lambda`, `mixed`) and the Spearman correlation with log lambda."""
    checkpoints_ = sweep_result["checkpoints"]
    proteins = sweep_result["proteins"]
    table = {tag: contrast_values(entry) for tag, entry in checkpoints_.items()}
    out = {"values": table, "contrasts": {}}
    for c in CONTRASTS:
        different, signs = {}, {}
        for tag, entry in checkpoints_.items():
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
        def differs_in_both(tag):
            both = all(different[tag][k] for k in proteins)
            if c in ("F", "G") and both:
                both = len({signs[tag][k] for k in proteins}) == 1
            return both
        lows = [tag for weight, tag in CHECKPOINT_LIST if weight in LOW_LAMBDA]
        others = [tag for weight, tag in CHECKPOINT_LIST if tag != PINNED_TAG]
        n_low = sum(differs_in_both(tag) for tag in lows)
        any_difference = any(different[tag][k] for tag in others for k in proteins)
        if n_low >= 4:
            label = "depends on lambda"
        elif not any_difference:
            label = "does not depend on lambda"
        else:
            label = "mixed"
        rho = {}
        for key in proteins:
            pairs_ = [(w, table[tag][key][c]["mean"] if c in ("Q", "W") else table[tag][key][c])
                      for w, tag in CHECKPOINT_LIST if w > 0]
            rho[key] = float(stats.spearmanr(np.log([w for w, _ in pairs_]), [v for _, v in pairs_])[0])
        out["contrasts"][c] = {"verdict": label, "low_lambda_different_in_both": n_low, "of": len(lows),
                               "any_checkpoint_differs_in_any_protein": any_difference,
                               "different": different, "spearman_with_log_lambda": rho,
                               "nosftd_different": different.get("nosftd")}
    return out


def contrasts(_):
    result = json.loads(SWEEP.read_text())
    decided = decide(result) | {"experiment": NAME, "stage": "contrasts", "ensembles": result["ensembles"], "readme_sha256": sha(frozen_text()),
                                "from": "results/06-paper-closure/sweep.result.json"}
    write(OUT / "contrasts.result.json", decided)
    for c, v in decided["contrasts"].items():
        print(f"  {c}: {v['verdict']} ({v['low_lambda_different_in_both']} of {v['of']} low-lambda checkpoints differ in both proteins; "
              f"rho with log lambda {', '.join(f'{k} {r:+.2f}' for k, r in v['spearman_with_log_lambda'].items())})")
    return 0




# -- Part C2, the other reading: 16 others (post hoc, README "Changes after this was frozen", item 1) ---------------

SLOT0B = OUT / "slot0b.result.json"


def classes_of_k(starts: dict, include_self: bool, neighbours: int) -> dict:
    a, b = starts["open"], starts["closed"]
    n = len(a)
    join = (np.linalg.norm(a[:-1, 2] - a[1:, 0], axis=-1) <= hb.BOND_MAX) & (np.linalg.norm(b[:-1, 2] - b[1:, 0], axis=-1) <= hb.BOND_MAX)
    mask = np.ones(n, bool)
    mask[:-1] &= join
    mask[1:] &= join
    numbers = np.arange(1, n + 1)
    geometry = hb.geometry(hb.Pair(a, b, numbers, numbers, join, mask, None, "A", "A", n, n), include_self=include_self, neighbours=neighbours)
    arrays = geometry["arrays"]
    return {k: arrays[k] for k in ("hinge", "unchanged", "rigid", "nn_changed")} | {"sizes": geometry["summary"]["class_sizes"]}


def slot0b(_):
    """Slot 0 taken out and 16 others kept (17 nearest, the residue removed): one more neighbour than the model's descriptor sees.
    Same quantities as `slot0`; the with-residue arm is read from slot0.result.json (it is gate-4 reproduced there)."""
    check_frozen()
    base = json.loads(SLOT0.read_text())
    runs = json.loads(EXP05_RUNS.read_text())
    tok = model.Tokenizer("cpu")
    result = {"experiment": NAME, "stage": "slot0b", "env": frames.env_digest(PROJECT), "device": "cpu", "post_hoc": True,
              "readme_sha256": sha(frozen_text()), "model": vendor.model(), "variant": "16 others (17 nearest, the residue removed)",
              "ensembles": [], "exp05": {}, "exp04": {}}
    for key in ("adk", "lao", "mbp", "arf6"):
        if "problem" in runs[key]:
            continue
        ensembles, trajectories, starts = load(key, runs)
        result["ensembles"] += [ensembles[s].cite() for s in STATES]
        choices = {k: mf.frame_choices(t) for k, t in trajectories.items()}
        measurer = baselines.Measurer(tok, include_self=False, neighbours=baselines.NEIGHBOURS + 1)
        prep = mf.Preparer(measurer)
        classes = classes_of_k(starts, False, baselines.NEIGHBOURS + 1)
        kept = trimmed(classes, key)
        entry = {"classes_trimmed": kept["sizes"], "classes_untrimmed": classes["sizes"], "choices": {}}
        for name in SWEEP_CHOICES:
            analysis = build(key, trajectories, choices, name, prep, measurer)
            held, floor = mf.held_out(analysis), mf.floors(analysis)
            loc, leak = mf.localisation(analysis, kept["hinge"], kept["unchanged"]), mf.rigid_leak(analysis, kept["rigid"])
            entry["choices"][name] = {
                "held_out": {m: {"score": held[m]["score"], "per_triple": held[m]["per_triple"]} for m in mf.MEASURES},
                "floors": {m: {k: floor[m][k] for k in ("same_mean", "between_mean", "pair_auc", "residue_auc")} for m in mf.MEASURES},
                "localisation": loc, "rigid": leak}
        ten, one = entry["choices"]["P10"]["held_out"], entry["choices"]["P1"]["held_out"]
        entry["labels"] = {
            "V1_latent_minus_jaccard_at_P10": mf.verdict(mf.gap(ten["latent"]["per_triple"], ten["jaccard"]["per_triple"])),
            "V2_latent_gain_minus_jaccard_gain": mf.verdict(mf.delta_gap(ten, one, "latent", "jaccard"))}
        result["exp05"][key] = {"with_self": base["exp05"][key]["with_self"], "without_self": entry}
        print(f"  {key}: rigid {base['exp05'][key]['with_self']['classes_trimmed']['rigid']} -> {kept['sizes']['rigid']}; "
              f"hinge {base['exp05'][key]['with_self']['classes_trimmed']['hinge']} -> {kept['sizes']['hinge']}; held-out jaccard at P10 "
              f"{base['exp05'][key]['with_self']['choices']['P10']['held_out']['jaccard']['score']:.3f} -> "
              f"{entry['choices']['P10']['held_out']['jaccard']['score']:.3f}", flush=True)
    scores, rows, subset = exp04_pairs()
    measurer = baselines.Measurer(tok, include_self=False, neighbours=baselines.NEIGHBOURS + 1)
    out = {}
    for pid, row in rows.items():
        if pid not in scores["pairs"] or scores["pairs"][pid]["status"] != "scored":
            continue
        pair = hb.build_pair(PROJECT / row["file_a"], row["chain_a"], PROJECT / row["file_b"], row["chain_b"])
        g = hb.geometry(pair, THETA, include_self=False, neighbours=baselines.NEIGHBOURS + 1)
        one = measure_pair(measurer, pair, g)
        one["class_sizes"] = g["summary"]["class_sizes"]
        one["role"], one["subgroup"], one["cluster30"] = scores["pairs"][pid]["role"], scores["pairs"][pid]["subgroup"], scores["pairs"][pid]["cluster30"]
        out[pid] = one
    result["exp04"] = {"with_self": base["exp04"]["with_self"], "without_self": out}
    write(SLOT0B, result)
    print(f"  Experiment 04: {len(out)} pairs")
    return 0


# -- the report: tables from the stored results (presentation only; nothing here scores anything) ------------

def write_csv(path: Path, rows: list):
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: ("" if v is None else v) for k, v in row.items()})
    print(f"wrote {path.relative_to(ROOT)} ({len(rows)} rows)")


def sweep_rows(result: dict, decided: dict) -> tuple:
    long_rows, contrast_rows = [], []
    for tag, entry in result["checkpoints"].items():
        for key, choices in entry["proteins"].items():
            for name, measures in choices.items():
                for m, v in measures.items():
                    long_rows.append({"checkpoint": tag, "lambda": entry["lambda"], "protein": key, "P": name, "measure": m,
                                      "held_out": v["held_out"], "same_state_mean": v["same_mean"],
                                      "between_state_mean": v["between_mean"], "pair_auc": v["pair_auc"],
                                      "residue_auc": v["residue_auc"]})
            c = decided["values"][tag][key]
            contrast_rows.append({"checkpoint": tag, "lambda": entry["lambda"], "protein": key,
                                  "Q_latent_minus_flip": c["Q"]["mean"], "Q_label": c["Q"]["verdict"],
                                  "W_zpool_minus_latent": c["W"]["mean"], "W_label": c["W"]["verdict"],
                                  "W_min_triple": c["W"]["min"], "W_max_triple": c["W"]["max"],
                                  "F_flip_floor_P10": c["F"], "G_latent_gain_P1_to_P10": c["G"]})
    return long_rows, contrast_rows


def exp04_rows(result: dict) -> list:
    roles = result["roles"]
    scopes = (("subset of ten", result["subset"]), ("all 92 scored", list(roles)))
    out = []
    for tag, entry in result["checkpoints"].items():
        for scope, pids in scopes:
            movers = [p for p in pids if roles[p] == "mover"]
            controls = [p for p in pids if roles[p] == "control"]
            for m in FIVE:
                whole_m = [entry["pairs"][p]["whole"][m] for p in movers]
                whole_c = [entry["pairs"][p]["whole"][m] for p in controls]
                hinge = [clean_loc(entry["pairs"][p]["hinge_vs_unchanged"])[m] for p in movers]
                moving = [clean_loc(entry["pairs"][p]["moving_vs_rigid"])[m] for p in movers]
                ok_h, ok_m = [x for x in hinge if x is not None], [x for x in moving if x is not None]
                out.append({"checkpoint": tag, "lambda": entry["lambda"], "scope": scope, "measure": m,
                            "movers": len(movers), "controls": len(controls),
                            "mover_mean_whole_protein_change": float(np.mean(whole_m)),
                            "control_mean_whole_protein_change": float(np.mean(whole_c)),
                            "mover_vs_control_auc": baselines.auc(np.array(whole_m), np.array(whole_c)),
                            "hinge_vs_unchanged_mean_auc": float(np.mean(ok_h)) if ok_h else None,
                            "hinge_vs_unchanged_estimable": len(ok_h),
                            "moving_vs_rigid_mean_auc": float(np.mean(ok_m)) if ok_m else None,
                            "moving_vs_rigid_estimable": len(ok_m)})
    return out


def slot0_rows(result: dict, variant: str = "15 others") -> tuple:
    """Every Experiment 05 number that slot 0 could move, both ways, the difference, and whether it is flagged; and the same for 04."""
    rows, flags = [], []

    def add(group, where, quantity, a, b, kind):
        if a is None or b is None:
            return
        d = b - a
        flagged = (abs(d) >= SENSITIVE) if kind == "score" else (abs(d) >= CLASS_SENSITIVE * max(abs(a), 1.0))
        row = {"variant": variant, "experiment": group, "where": where, "quantity": quantity, "with_residue_itself": a, "without": b,
               "difference": d, "kind": kind, "flagged": bool(flagged)}
        rows.append(row)
        if flagged:
            flags.append(row)

    for key, both in result["exp05"].items():
        w, o = both["with_self"], both["without_self"]
        for kind_, name in (("classes_trimmed", "class size, trimmed"), ("classes_untrimmed", "class size")):
            for cls in w[kind_]:
                add("05", key, f"{name}: {cls}", float(w[kind_][cls]), float(o[kind_][cls]), "count")
        for P in SWEEP_CHOICES:
            a, b = w["choices"][P], o["choices"][P]
            for m in mf.MEASURES:
                add("05", f"{key} {P}", f"held-out {m}", a["held_out"][m]["score"], b["held_out"][m]["score"], "score")
                add("05", f"{key} {P}", f"same-state mean {m}", a["floors"][m]["same_mean"], b["floors"][m]["same_mean"], "score")
                add("05", f"{key} {P}", f"pair AUC {m}", a["floors"][m]["pair_auc"], b["floors"][m]["pair_auc"], "score")
                for field in ("auc", "ratio"):
                    add("05", f"{key} {P}", f"rigid-core {field} {m}", a["rigid"][m][field], b["rigid"][m][field], "score")
                add("05", f"{key} {P}", f"localisation excess AUC {m}", a["localisation"][m]["auc_excess"], b["localisation"][m]["auc_excess"], "score")
        for label in w["labels"]:
            lw, lo = w["labels"][label], o["labels"][label]
            rows.append({"variant": variant, "experiment": "05", "where": f"{key} P10 / P10-P1", "quantity": f"label {label}",
                         "with_residue_itself": lw["verdict"], "without": lo["verdict"],
                         "difference": lo["mean"] - lw["mean"], "kind": "label", "flagged": lw["verdict"] != lo["verdict"]})
            if lw["verdict"] != lo["verdict"]:
                flags.append(rows[-1])
    # Experiment 04: class totals, and means and AUCs over pairs
    w4, o4 = result["exp04"]["with_self"], result["exp04"]["without_self"]
    for cls in ("moving", "rigid", "nn_changed", "hinge"):
        add("04", "all 92 pairs", f"class size summed over pairs: {cls}", float(sum(p["class_sizes"][cls] for p in w4.values())),
            float(sum(p["class_sizes"][cls] for p in o4.values())), "count")
    for scope, pick in (("X-ray", lambda p: p["subgroup"] == "xray"), ("all 92", lambda p: True)):
        mover_ids = [i for i, p in w4.items() if p["role"] == "mover" and pick(p)]
        control_ids = [i for i, p in w4.items() if p["role"] == "control" and pick(p)]
        for m in FIVE:
            a = [w4[i]["whole"][m] for i in mover_ids], [w4[i]["whole"][m] for i in control_ids]
            b = [o4[i]["whole"][m] for i in mover_ids], [o4[i]["whole"][m] for i in control_ids]
            add("04", f"{scope} ({len(mover_ids)} movers, {len(control_ids)} controls)", f"mover-vs-control AUC, whole protein, {m}",
                baselines.auc(np.array(a[0]), np.array(a[1])), baselines.auc(np.array(b[0]), np.array(b[1])), "score")
            add("04", scope, f"mean whole-protein change over movers, {m}", float(np.mean(a[0])), float(np.mean(b[0])), "score")
            for kind_ in ("hinge_vs_unchanged", "moving_vs_rigid"):
                for sets, tag in ((w4, "a"), (o4, "b")):
                    pass
                x = [clean_loc(w4[i][kind_])[m] for i in mover_ids]
                y = [clean_loc(o4[i][kind_])[m] for i in mover_ids]
                both_ok = [(u, v) for u, v in zip(x, y) if u is not None and v is not None]
                if both_ok:
                    add("04", f"{scope}, {len(both_ok)} movers estimable under both", f"mean {kind_} AUC, {m}",
                        float(np.mean([u for u, _ in both_ok])), float(np.mean([v for _, v in both_ok])), "score")
        for kind_ in ("hinge_vs_unchanged", "moving_vs_rigid"):
            n_a = sum(1 for i in mover_ids if clean_loc(w4[i][kind_])["latent"] is not None)
            n_b = sum(1 for i in mover_ids if clean_loc(o4[i][kind_])["latent"] is not None)
            add("04", scope, f"movers where {kind_} is estimable", float(n_a), float(n_b), "count")
    return rows, flags


def report(_):
    sweep_result = json.loads(SWEEP.read_text())
    decided = decide(sweep_result)
    write(OUT / "contrasts.result.json", decided | {"experiment": NAME, "stage": "contrasts", "ensembles": sweep_result["ensembles"],
                                                    "readme_sha256": sha(frozen_text()), "from": "results/06-paper-closure/sweep.result.json"}, quiet=True)
    long_rows, contrast_rows = sweep_rows(sweep_result, decided)
    write_csv(OUT / "lambda_sweep.csv", long_rows)
    write_csv(OUT / "lambda_contrasts.csv", contrast_rows)
    write_csv(OUT / "exp04_by_lambda.csv", exp04_rows(json.loads(EXP04_OUT.read_text())))
    rows, flags = slot0_rows(json.loads(SLOT0.read_text()), "15 others (pre-registered)")
    if SLOT0B.is_file():
        more, more_flags = slot0_rows(json.loads(SLOT0B.read_text()), "16 others (post hoc)")
        rows, flags = rows + more, flags + more_flags
    write_csv(OUT / "slot0_sensitivity.csv", rows)
    write_csv(OUT / "slot0_flagged.csv", flags)
    print(f"slot 0: {len(rows)} quantities compared, {len(flags)} flagged")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="stage", required=True)
    for name, fn in (("freeze", freeze), ("checkpoints", checkpoints), ("sweep", sweep), ("exp04", exp04), ("slot0", slot0), ("slot0b", slot0b), ("contrasts", contrasts), ("report", report)):
        sub.add_parser(name).set_defaults(func=fn)
    arguments = parser.parse_args(argv)
    return arguments.func(arguments)


if __name__ == "__main__":
    sys.exit(main())
