"""Experiment 10: one ATLAS chain (2wzb_A, human PGK1, closed state) against experiment 08's implicit-solvent closed-state floor.

    python -I run.py freeze        # record the README's hash, once, before any frame is opened
    python -I run.py extract       # copy the topology and the three replicas into raw/, hash them, write frames.npz (no tokenizer)
    python -I run.py nostart       # the sensitivity frames: the same rule applied to frames 1..1000, without the start structure (note 4)
    python -I run.py freezedata    # record the hashes of frames.npz and the code, once, after the independent check, before any score
    python -I run.py score         # floors in ATLAS and in implicit solvent, the two gates, the reading, the predictions

Run as `python -I` from the project's own interpreter (`.venvs/ensembits-eval/bin/python`), from the project directory. The question, the
rule and the predictions are in README.md, written before any ATLAS frame was opened; every stage after `freeze` refuses to run if the
frozen part of it has changed. Experiment 09's scripts are loaded by path and not changed.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import shutil
import subprocess
import sys
import time
import warnings
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ROOT = PROJECT.parents[1]
sys.path.insert(0, str(PROJECT))
warnings.filterwarnings("ignore", message="All-NaN slice")
warnings.filterwarnings("ignore", message="Mean of empty slice")

NAME = "10-atlas-pgk-pilot"
CHAIN = "2wzb_A"
E09 = HERE.parent / "09-arxiv-closure"
ATLAS = PROJECT / "data" / "09-arxiv-closure" / "atlas"
PACKAGE = ATLAS / f"{CHAIN}_analysis"
CHAIN_DIR = ATLAS / CHAIN
DATA = PROJECT / "data" / NAME
OUT = PROJECT / "results" / NAME
README = HERE / "README.md"
FROZEN = HERE / "preregistered.json"
DATA_FROZEN = HERE / "data_frozen.json"
MARKER = "\n## Changes after this was frozen"
ZIP = Path.home() / "Downloads" / f"{CHAIN}_analysis.zip"
ZIP_SHA256 = "b3c2127e23cc16cd34adef9f16917bd239a4094edf19a0ccf4f9e77816ac7422"

LABELLED = ("flip", "flip3", "latent", "z_pool", "jaccard")
EXTRA = ("codeword", "cw3", "descriptor")
LEVELS = (("P1", 1), ("P5", 5), ("P10", 10))
TRIM = 5
HEADLINE = (("P10", "flip"), ("P10", "latent"))
GATE_IMPLICIT = 1e-6
GATE_PART3 = 1e-6                                   # was 1e-9 when frozen; README note 6


# -- the freeze ---------------------------------------------------------------------------------------------------

def sha(data) -> str:
    return hashlib.sha256(data if isinstance(data, bytes) else Path(data).read_bytes()).hexdigest()


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def frozen_text() -> bytes:
    text = README.read_text()
    if MARKER not in text:
        raise SystemExit(f"{README.name} has no '{MARKER.strip()}' heading; that is where the frozen part ends")
    return text.split(MARKER)[0].encode()


def write(path: Path, payload) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=1, default=float) + "\n")
    print(f"wrote {path.relative_to(ROOT)}")


def read(path: Path):
    return json.loads(Path(path).read_text())


def check_frozen() -> None:
    if not FROZEN.exists():
        raise SystemExit("the README has not been frozen: run `run.py freeze` first")
    if sha(frozen_text()) != read(FROZEN)["readme_sha256_above_the_changes_heading"]:
        raise SystemExit("the frozen part of README.md has changed since it was frozen; "
                         "put the change under 'Changes after this was frozen', not above it")


def freeze() -> int:
    if FROZEN.exists():
        raise SystemExit(f"{FROZEN.name} exists: the README was frozen at {read(FROZEN)['frozen_utc']}")
    write(FROZEN, {"readme_sha256_above_the_changes_heading": sha(frozen_text()), "frozen_utc": now(),
                   "note": "frozen before any frame of the ATLAS trajectories was opened and before any Ensembits score of them; "
                           "the only trajectory-derived numbers seen were the first two rows of 2wzb_A_RMSD.tsv (README, 'What was looked at')"})
    return 0


def data_files() -> list:
    return [CHAIN_DIR / "frames.npz", CHAIN_DIR / "frames_nostart.npz", E09 / "atlas_prep" / "extract_frames.py", E09 / "atlas_prep" / "hash_downloads.py",
            ATLAS / "atlas_download_manifest.json", E09 / "part3.py", HERE / "run.py"]


def freeze_data() -> int:
    check_frozen()
    if DATA_FROZEN.exists():
        raise SystemExit(f"{DATA_FROZEN.name} exists (frozen {read(DATA_FROZEN)['frozen_utc']})")
    missing = [str(p) for p in data_files() if not p.exists()]
    if missing:
        raise SystemExit(f"cannot freeze: missing {missing}; run `extract` first")
    write(DATA_FROZEN, {"readme_sha256_above_the_changes_heading": sha(frozen_text()), "frozen_utc": now(),
                        "zip_sha256_as_downloaded": ZIP_SHA256,
                        "files": {str(p.relative_to(PROJECT)): sha(p) for p in sorted(data_files())},
                        "note": "frames.npz and the code, frozen after the README and after the independent recomputation of frames.npz, "
                                "before any score that reads them"})
    return 0


def check_data() -> dict:
    if not DATA_FROZEN.exists():
        raise SystemExit("the data have not been frozen: run `run.py freezedata` first")
    recorded = read(DATA_FROZEN)
    for rel, digest in recorded["files"].items():
        path = PROJECT / rel
        if not path.exists() or sha(path) != digest:
            raise SystemExit(f"{rel} is not the file that was frozen in {DATA_FROZEN.name}")
    return recorded


# -- extract: copy, hash, frames.npz (no tokenizer) ------------------------------------------------------------------

def extract() -> int:
    check_frozen()
    if ZIP.exists():
        got = sha(ZIP)
        if got != ZIP_SHA256:
            raise SystemExit(f"{ZIP} has SHA-256 {got}, not the {ZIP_SHA256} the README names")
        print(f"zip SHA-256 matches the README: {got[:16]}...")
    else:
        print(f"{ZIP} is not there any more; the README's hash of it cannot be re-checked")
    raw = CHAIN_DIR / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    for name in (f"{CHAIN}.pdb", f"{CHAIN}_R1.xtc", f"{CHAIN}_R2.xtc", f"{CHAIN}_R3.xtc"):
        source, target = PACKAGE / name, raw / name
        if not source.exists():
            raise SystemExit(f"{source} is missing")
        if target.exists():
            if sha(target) != sha(source):
                raise SystemExit(f"{target} exists and differs from {source}")
        else:
            shutil.copy2(source, target)
    DATA.mkdir(parents=True, exist_ok=True)
    for script, arguments in (("hash_downloads.py", []),
                              ("extract_frames.py", [str(CHAIN_DIR), "--report", str(DATA / "extract_report.json")])):
        done = subprocess.run([sys.executable, "-I", str(E09 / "atlas_prep" / script), *arguments], cwd=str(PROJECT))
        if done.returncode:
            raise SystemExit(f"{script} stopped with {done.returncode}")
    return 0


def nostart() -> int:
    """Frames 1..1000 of each replica (frame 0 is the start structure, bit-identical in the three replicas), with the README's rule
    applied to those 1,000 frames: `choose_frames(1000, P, "even")` shifted by one. Same atoms, same units, same decoder as extract_frames.py,
    and the frames it shares with frames.npz are held bit-equal to it."""
    check_frozen()
    import mdtraj

    ef = load_module("e10_extract_frames", E09 / "atlas_prep" / "extract_frames.py")
    topology_path = CHAIN_DIR / "raw" / f"{CHAIN}.pdb"
    per_residue, _ = ef.backbone_indices(mdtraj.load_topology(str(topology_path)))
    flat = sorted({index for row in per_residue for index in row})
    position = {index: slot for slot, index in enumerate(flat)}
    picks = np.array([[position[index] for index in row] for row in per_residue], dtype=int)
    z = np.load(CHAIN_DIR / "frames.npz", allow_pickle=False)
    original = json.loads(str(z["frame_indices"]))["replicas"]
    out, indices, compared = {}, {}, 0
    for k in (1, 2, 3):
        trajectory = mdtraj.load(str(CHAIN_DIR / "raw" / f"{CHAIN}_R{k}.xtc"), top=str(topology_path), atom_indices=flat)
        angstrom = trajectory.xyz.astype(np.float32) * 10.0
        if angstrom.shape[0] != 1001:
            raise SystemExit(f"R{k} has {angstrom.shape[0]} frames, not 1001")
        indices[f"r{k}"] = {}
        for p in (1, 5, 10):
            chosen = np.array(ef.choose_frames(angstrom.shape[0] - 1, p)) + 1
            block = angstrom[chosen][:, picks].astype(np.float32)
            key = f"r{k}" if p == 10 else f"r{k}_p{p}"
            out[key] = block
            indices[f"r{k}"][f"P{p}"] = [int(i) for i in chosen]
            stored = z[key]
            for slot, frame in enumerate(original[f"r{k}"][f"P{p}"]):
                if frame in indices[f"r{k}"][f"P{p}"]:
                    other = indices[f"r{k}"][f"P{p}"].index(frame)
                    if not np.array_equal(stored[slot], block[other]):
                        raise SystemExit(f"R{k} P{p} frame {frame} differs between frames.npz and the no-start frames")
                    compared += 1
    out["frame_indices"] = json.dumps({"rule": "choose_frames(1000, P, 'even') on frames 1..1000, plus one", "replicas": indices})
    np.savez_compressed(CHAIN_DIR / "frames_nostart.npz", **out)
    print(f"wrote {CHAIN}/frames_nostart.npz; {compared} frames it shares with frames.npz are bit-equal; indices {indices['r1']}")
    return 0


# -- score ---------------------------------------------------------------------------------------------------------

def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def chance_of(prepared: dict) -> float:
    tokens = np.concatenate([e.item.tokens0 for e in prepared.values()])
    usage = np.unique(tokens, return_counts=True)[1] / len(tokens)
    return float(1.0 - (usage ** 2).sum())


def pair_set(rvq, measurer, prepared: dict) -> dict:
    return {f"r{a}-r{b}": rvq.between(measurer, prepared[a], prepared[b]) for a, b in combinations((1, 2, 3), 2)}


def summarise(pairs: dict, chance: float, measures) -> dict:
    out = {"pair_floors": {pair: {m: float(np.nanmean(v[m])) for m in measures} for pair, v in pairs.items()},
           "chance_flip": chance, "floor": {}}
    for m in measures:
        out["floor"][m] = float(np.nanmean([float(np.nanmean(v[m])) for v in pairs.values()]))
    return out


def label_of(atlas: list, implicit: list) -> str:
    if min(atlas) > max(implicit):
        return "above"
    if max(atlas) < min(implicit):
        return "below"
    return "overlapping"


def resolved_mask() -> tuple:
    """The `gap` column of the package's corresp.tsv, one row per topology residue, held to the topology first."""
    rows = list(csv.DictReader(open(PACKAGE / f"{CHAIN}_corresp.tsv", newline=""), delimiter="\t"))
    z = np.load(CHAIN_DIR / "frames.npz", allow_pickle=False)
    numbers, sequence = z["numbers"], str(z["sequence"])
    if len(rows) != len(numbers) or not np.array_equal(numbers, np.arange(1, len(rows) + 1)):
        raise SystemExit(f"corresp.tsv has {len(rows)} rows but the topology numbers are {numbers[:3]}..{numbers[-3:]} ({len(numbers)})")
    letters = "".join(r["UnP_seq"] for r in rows)
    if letters != sequence:
        raise SystemExit("the UnP_seq column of corresp.tsv is not the topology's sequence")
    keep = np.array([int(r["gap"]) == 0 for r in rows])
    modelled = [int(i) + 1 for i in np.where(~keep)[0]]
    return keep, modelled


def spearman_rows(per_residue: dict, rmsf: np.ndarray) -> dict:
    from scipy.stats import spearmanr
    n = len(rmsf)
    inside = np.zeros(n, bool)
    inside[TRIM:n - TRIM] = True
    out = {}
    for name, _ in LEVELS:
        for m in LABELLED:
            v = per_residue[name][m]
            ok = inside & np.isfinite(v) & np.isfinite(rmsf)
            if ok.sum() >= 30 and np.ptp(v[ok]) > 0:
                rho, p_value = spearmanr(v[ok], rmsf[ok])
                out[f"{name}:{m}"] = {"rho": float(rho), "residues": int(ok.sum())}
            else:
                out[f"{name}:{m}"] = None
    return out


def score() -> int:
    check_frozen()
    recorded = check_data()
    from ensembits_eval import baselines, frames, model, multiframe as mf, rvq, vendor

    c09 = load_module("e10_c09_common", E09 / "common.py")
    p1 = load_module("e10_c09_part1", E09 / "part1.py")
    p3 = load_module("e10_c09_part3", E09 / "part3.py")
    tok = model.Tokenizer("cpu")
    measurer = baselines.Measurer(tok)
    began = time.time()
    measures = LABELLED + EXTRA

    # ---- the new code against experiment 09's frozen Part 3 function (whole chain, fresh preparer) ----
    gate_prep = mf.Preparer(measurer)
    part3 = p3.floors_for_chain(c09, measurer, gate_prep, CHAIN)

    z = np.load(CHAIN_DIR / "frames.npz", allow_pickle=False)
    keep, modelled = resolved_mask()
    rmsf_all = np.mean([z[f"rmsf_r{k}"] for k in (1, 2, 3)], axis=0)

    z_ns = np.load(CHAIN_DIR / "frames_nostart.npz", allow_pickle=False)
    atlas, per_residue, chances, rho = ({"whole": {}, "resolved": {}, "resolved_nostart": {}}, {"whole": {}, "resolved": {}, "resolved_nostart": {}}, {}, {})
    prep = mf.Preparer(measurer)
    for setname, mask in (("whole", None), ("resolved", keep), ("resolved_nostart", keep)):
        source = z_ns if setname == "resolved_nostart" else z
        for name, p in LEVELS:
            prepared = {}
            for k in (1, 2, 3):
                array = source[f"r{k}"] if name == "P10" else source[f"r{k}_p{p}"]
                if array.shape[0] != p:
                    raise SystemExit(f"r{k}: {array.shape[0]} frames for {name}")
                array = array if mask is None else np.ascontiguousarray(array[:, mask])
                prepared[k] = prep.prepare(f"{CHAIN}/{setname}/r{k}/{name}", array, list(range(p)))
            pairs = pair_set(rvq, measurer, prepared)
            atlas[setname][name] = summarise(pairs, chance_of(prepared), measures)
            per_residue[setname][name] = {m: np.nanmean(np.array([v[m] for v in pairs.values()]), axis=0) for m in LABELLED}
        sub = rmsf_all if mask is None else rmsf_all[mask]
        rho[setname] = spearman_rows(per_residue[setname], sub)
        print(f"ATLAS {setname}: {len(sub)} residues scored ({time.time() - began:.0f} s)", flush=True)

    worst3 = 0.0
    for name, _ in LEVELS:
        for m in measures:
            worst3 = max(worst3, abs(part3["levels"][name]["floor"][m] - atlas["whole"][name]["floor"][m]))
        worst3 = max(worst3, abs(part3["levels"][name]["chance_flip"] - atlas["whole"][name]["chance_flip"]))
        for m in LABELLED:
            theirs, mine = part3["rmsf"]["rho"].get(f"{name}:{m}"), rho["whole"][f"{name}:{m}"]
            if (theirs is None) != (mine is None):
                raise SystemExit(f"Part 3 and the pilot disagree on whether {name}:{m} has a correlation")
            if theirs:
                worst3 = max(worst3, abs(theirs["rho"] - mine["rho"]))
    print(f"gate: whole-chain floors, chance levels and correlations against part3.floors_for_chain, worst difference {worst3:.2e}")
    if worst3 > GATE_PART3:
        raise SystemExit(f"the pilot's whole-chain numbers differ from experiment 09's Part 3 function by {worst3:.2e}")

    # ---- the implicit-solvent closed state, recomputed from experiment 08's sealed ensembles ----
    ensembles, trajectories, starts, status = p1.load_protein(c09, "pgk")
    stored = c09.read(c09.OUT / "rvq_md_scores.result.json")["proteins"]["pgk"]["choices"]
    choices = {k: mf.frame_choices(t) for k, t in trajectories.items()}
    implicit, worst_implicit = {}, 0.0
    for name, p in LEVELS:
        prepared = {k: prep.prepare(f"pgk/closed_r{k}", trajectories[("closed", k)], choices[("closed", k)][name]) for k in (1, 2, 3)}
        pairs = pair_set(rvq, measurer, prepared)
        implicit[name] = summarise(pairs, chance_of(prepared), measures)
        floors = stored[name]["floors"]
        for m in rvq.MEASURES:
            for index, pair in enumerate(pairs, start=3):
                worst_implicit = max(worst_implicit, abs(float(np.nanmean(pairs[pair][m])) - floors[m]["same_pair_means"][index]))
        implicit[name]["stored_open_pair_floors"] = {m: floors[m]["same_pair_means"][:3] for m in measures}
        implicit[name]["frames_per_replica"] = {f"closed_r{k}": [int(i) for i in choices[("closed", k)][name]] for k in (1, 2, 3)}
    print(f"gate: implicit closed pairs against rvq_md_scores.result.json[3:6] (all {len(rvq.MEASURES)} measures, P = 1, 5, 10), "
          f"worst difference {worst_implicit:.2e}")
    if worst_implicit > GATE_IMPLICIT:
        raise SystemExit(f"the recomputed implicit closed-state floors differ from the stored ones by {worst_implicit:.2e}")

    # ---- the reading ----
    reading = {}
    for name, _ in LEVELS:
        for m in LABELLED:
            a = [atlas["resolved"][name]["pair_floors"][pair][m] for pair in sorted(atlas["resolved"][name]["pair_floors"])]
            b = [implicit[name]["pair_floors"][pair][m] for pair in sorted(implicit[name]["pair_floors"])]
            reading[f"{name}:{m}"] = {"label": label_of(a, b), "atlas_pairs": a, "implicit_closed_pairs": b,
                                      "atlas_floor": float(np.mean(a)), "implicit_closed_floor": float(np.mean(b)),
                                      "ratio_atlas_over_implicit": float(np.mean(a) / np.mean(b)),
                                      "whole_chain_atlas_floor": atlas["whole"][name]["floor"][m]}
    reading_nostart = {}
    for name, _ in LEVELS:
        for m in LABELLED:
            a = [atlas["resolved_nostart"][name]["pair_floors"][pair][m] for pair in sorted(atlas["resolved_nostart"][name]["pair_floors"])]
            b = reading[f"{name}:{m}"]["implicit_closed_pairs"]
            reading_nostart[f"{name}:{m}"] = {"label": label_of(a, b), "atlas_pairs": a, "atlas_floor": float(np.mean(a)),
                                              "ratio_atlas_over_implicit": float(np.mean(a) / np.mean(b)),
                                              "label_as_registered": reading[f"{name}:{m}"]["label"],
                                              "agrees_with_registered": label_of(a, b) == reading[f"{name}:{m}"]["label"]}
    falls = {m: {"P10_below_P1": bool(atlas["resolved"]["P10"]["floor"][m] < atlas["resolved"]["P1"]["floor"][m]),
                 "P5_below_P1": bool(atlas["resolved"]["P5"]["floor"][m] < atlas["resolved"]["P1"]["floor"][m]),
                 "implicit_P10_below_P1": bool(implicit["P10"]["floor"][m] < implicit["P1"]["floor"][m])} for m in LABELLED}
    tracks = {m: (rho["resolved"][f"P10:{m}"] or {}).get("rho") for m in LABELLED}

    predictions = {
        "1_flip_P10": {"observed": reading["P10:flip"]["label"], "probability_I_gave_it": {"above": .50, "overlapping": .40, "below": .10}[reading["P10:flip"]["label"]]},
        "2_latent_P10": {"observed": reading["P10:latent"]["label"], "probability_I_gave_it": {"above": .55, "overlapping": .35, "below": .10}[reading["P10:latent"]["label"]]},
        "3_falls_with_P_all_five": {"observed": all(v["P10_below_P1"] for v in falls.values()), "probability_I_gave_true": 0.85},
        "4_rmsf_rho_at_least_0.3_for_three_or_more": {"observed": sum(1 for v in tracks.values() if v is not None and v >= 0.3) >= 3,
                                                      "count": sum(1 for v in tracks.values() if v is not None and v >= 0.3), "probability_I_gave_true": 0.50},
        "5_whole_vs_resolved_flip_P10_within_0.03": {"observed": bool(abs(atlas["whole"]["P10"]["floor"]["flip"] - atlas["resolved"]["P10"]["floor"]["flip"]) < 0.03),
                                                     "difference": atlas["whole"]["P10"]["floor"]["flip"] - atlas["resolved"]["P10"]["floor"]["flip"], "probability_I_gave_true": 0.70},
        "6_chance_flip_above_0.8_at_every_P": {"observed": bool(all(atlas["resolved"][n]["chance_flip"] > 0.8 for n, _ in LEVELS)),
                                               "chance_flip": {n: atlas["resolved"][n]["chance_flip"] for n, _ in LEVELS}, "probability_I_gave_true": 0.70}}

    # ---- context read only now: ATLAS's own RMSD table, per replica ----
    table = np.genfromtxt(PACKAGE / f"{CHAIN}_RMSD.tsv", delimiter="\t", skip_header=1)
    rmsd = {f"R{k}": {"mean_A": float(table[:, k].mean()), "last_A": float(table[-1, k]), "max_A": float(table[:, k].max()), "rows": int(len(table))} for k in (1, 2, 3)}

    result = {"experiment": NAME, "stage": "score", "env": frames.env_digest(PROJECT), "model": vendor.model(), "device": "cpu",
              "ensembles": [ensembles["closed"].cite()], "implicit_reference_status": status,
              "no_frames_because": "the ATLAS trajectories (explicit solvent, DSIMB) are not sealed ensembles of this platform; their hashes are in "
                                   "data/09-arxiv-closure/atlas/atlas_download_manifest.json and data_frozen.json; only the implicit-solvent reference "
                                   "is a sealed ensemble (experiment 08, PGK closed)",
              "readme_sha256_above_the_changes_heading": sha(frozen_text()), "data_frozen": recorded,
              "chain": CHAIN, "residues": {"topology": int(len(keep)), "resolved": int(keep.sum()), "modelled_numbers": modelled},
              "n_frames": [int(x) for x in z["n_frames"]], "frame_indices": json.loads(str(z["frame_indices"])),
              "gates": {"part3_function_worst_difference": worst3, "implicit_closed_pairs_worst_difference": worst_implicit},
              "atlas": atlas, "implicit_closed": implicit, "reading": reading, "reading_without_start_frame": reading_nostart, "falls_with_P": falls, "rmsf_rho_resolved": rho["resolved"],
              "rmsf_rho_whole": rho["whole"], "predictions": predictions, "atlas_rmsd_context": rmsd}
    write(OUT / "atlas_pgk_pilot.result.json", result)

    rows = []
    for name, _ in LEVELS:
        for m in measures:
            row = {"frames": name, "measure": m,
                   "implicit_closed_floor": implicit[name]["floor"][m],
                   "atlas_resolved_floor": atlas["resolved"][name]["floor"][m], "atlas_whole_floor": atlas["whole"][name]["floor"][m]}
            row.update({f"implicit_{pair}": implicit[name]["pair_floors"][pair][m] for pair in sorted(implicit[name]["pair_floors"])})
            row.update({f"atlas_{pair}": atlas["resolved"][name]["pair_floors"][pair][m] for pair in sorted(atlas["resolved"][name]["pair_floors"])})
            row["label"] = reading.get(f"{name}:{m}", {}).get("label", "")
            row["ratio"] = reading.get(f"{name}:{m}", {}).get("ratio_atlas_over_implicit", "")
            row["rho_rmsf_resolved"] = (rho["resolved"].get(f"{name}:{m}") or {}).get("rho", "")
            rows.append(row)
    path = OUT / "atlas_pgk_pilot.csv"
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader()
        for r in rows:
            writer.writerow({k: (f"{v:.8g}" if isinstance(v, float) else v) for k, v in r.items()})
    print(f"wrote {path.relative_to(ROOT)} ({len(rows)} rows)")
    for key in ("P10:flip", "P10:latent"):
        r = reading[key]
        print(f"{key}: {r['label']}  atlas {r['atlas_floor']:.3f} {['%.3f' % x for x in r['atlas_pairs']]}  implicit closed {r['implicit_closed_floor']:.3f} "
              f"{['%.3f' % x for x in r['implicit_closed_pairs']]}  ratio {r['ratio_atlas_over_implicit']:.2f}")
    for key in ("P10:flip", "P10:latent"):
        r = reading_nostart[key]
        print(f"{key} without the start frame: {r['label']} (registered: {r['label_as_registered']})  atlas {r['atlas_floor']:.3f}  ratio {r['ratio_atlas_over_implicit']:.2f}")
    print(f"done in {time.time() - began:.0f} s")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage", choices=("freeze", "extract", "nostart", "freezedata", "score"))
    arguments = parser.parse_args(argv)
    return {"freeze": freeze, "extract": extract, "nostart": nostart, "freezedata": freeze_data, "score": score}[arguments.stage]()


if __name__ == "__main__":
    sys.exit(main())
