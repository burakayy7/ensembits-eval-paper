"""Experiment 12, the stages after the run.

    python3 -I run.py freeze        # done 2026-12-26: the SHA-256 of README.md above its "Changes after this was frozen" heading, once
    python3 -I run.py check         # fails if the frozen part of README.md has changed
    .venvs/ensembits-eval/bin/python -I run.py extract      # the six replicas as N/CA/C arrays, hashed, with sanity checks; no tokenizer
    .venvs/ensembits-eval/bin/python -I run.py physical     # G0, Layer A (C1, C2, R3, drift labels), the traces; no tokenizer
    .venvs/ensembits-eval/bin/python -I run.py freezedata   # the hashes of the arrays and of the code, once, after the independent check, before any Ensembits score
    .venvs/ensembits-eval/bin/python -I run.py score        # Layer B (Ensembits), the reproduction gate first

The scoring code (`analysis.py`, this file) was written after the frames existed and is frozen by its own hash by `freezedata`, as README.md says and as
experiments 09 and 10 did. Run the stages from the repository root. The frames are not a platform ensemble (they came from an AWS instance), so a
result carries `ensembles = []` and says why in `no_frames_because`.
"""
from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import sys
import time
import warnings
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ROOT = PROJECT.parents[1]
sys.path.insert(0, str(PROJECT))
warnings.filterwarnings("ignore", message="All-NaN slice")
warnings.filterwarnings("ignore", message="Mean of empty slice")

NAME = "12-adk-explicit-validation"
README = HERE / "README.md"
FROZEN = HERE / "preregistered.json"
DATA_FROZEN = HERE / "data_frozen.json"
MARKER = "\n## Changes after this was frozen"
DATA = PROJECT / "data" / NAME
RAW = DATA / "frames" / "raw"
FINAL = DATA / "frames" / "final"
SYSTEMS = DATA / "systems"
BACKBONES = DATA / "frames_backbone.npz"
OUT = PROJECT / "results" / NAME
E09 = HERE.parent / "09-arxiv-closure"
GATE = 1e-6                                           # the reproduction gate: experiment 09's stored AdK numbers reproduced within this
HEADLINE_CHOICES = ("P1", "P5", "P10", "P10fps")
SEEDS_ZERO_TO_FOUR = tuple(f"R10z{k}" for k in range(5))
VARIANT = {"HID": "H", "HIE": "H", "HIP": "H", "HIS": "H", "CYX": "C", "CYM": "C", "ASH": "D", "GLH": "E", "LYN": "K"}


# -- the freeze (stdlib only) ---------------------------------------------------------------------------------------

def sha(data) -> str:
    return hashlib.sha256(data if isinstance(data, bytes) else Path(data).read_bytes()).hexdigest()


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def read(path: Path):
    return json.loads(Path(path).read_text())


def write(path: Path, payload) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=1, default=float) + "\n")
    print(f"wrote {path.relative_to(ROOT)}")


def frozen_text() -> bytes:
    text = README.read_text()
    if MARKER not in text:
        raise SystemExit(f"README.md has no '{MARKER.strip()}' heading; that is where the frozen part ends")
    return text.split(MARKER)[0].encode()


def check() -> int:
    if not FROZEN.exists():
        print("not frozen: README.md is a draft")
        return 1
    recorded = read(FROZEN)["readme_sha256_above_the_changes_heading"]
    if sha(frozen_text()) != recorded:
        print("the frozen part of README.md has changed since it was frozen; put the change under 'Changes after this was frozen'")
        return 1
    print("README.md frozen part intact:", recorded)
    return 0


def check_frozen() -> None:
    if check():
        raise SystemExit("the README is not frozen, or its frozen part has changed")


def freeze() -> int:
    if FROZEN.exists():
        raise SystemExit(f"{FROZEN.name} exists: the README was frozen at {read(FROZEN)['frozen_utc']}")
    write(FROZEN, {"readme_sha256_above_the_changes_heading": sha(frozen_text()), "frozen_utc": now(),
                   "note": "frozen before any instance was launched and before any frame of 4AKE or 1AKE in explicit solvent existed"})
    return 0


def code_files() -> list:
    return [HERE / "analysis.py", HERE / "run.py", HERE / "report.py", HERE / "package_dataset.py"]


def data_files() -> list:
    return [BACKBONES, DATA / "extract_report.json"]


def freeze_data() -> int:
    check_frozen()
    if DATA_FROZEN.exists():
        raise SystemExit(f"{DATA_FROZEN.name} exists (frozen {read(DATA_FROZEN)['frozen_utc']})")
    missing = [str(p) for p in data_files() if not p.exists()]
    if missing:
        raise SystemExit(f"cannot freeze: missing {missing}; run `extract` first")
    write(DATA_FROZEN, {"readme_sha256_above_the_changes_heading": sha(frozen_text()), "frozen_utc": now(),
                        "files": {str(p.relative_to(PROJECT)): sha(p) for p in sorted(data_files() + code_files())},
                        "note": "the backbone arrays and the code, frozen after the README and after the independent recomputation, before any Ensembits score"})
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


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def load_analysis():
    return sys.modules.get("e12_analysis") or load_module("e12_analysis", HERE / "analysis.py")


# -- extract ----------------------------------------------------------------------------------------------------------

def replica_dir(name: str) -> Path:
    return RAW / f"{name}.d" / name


def read_table(name: str):
    import numpy as np
    rows = []
    for table in sorted(replica_dir(name).glob("seg_*.tsv")):
        rows += list(csv.DictReader(open(table, newline=""), delimiter="\t"))
    columns = ("t_ps", "rmsd_4ake_A", "rmsd_1ake_A", "rg_ca_A", "T_K", "potential_kJ_mol", "volume_nm3")
    return {c: np.array([float(r[c]) for r in rows]) for c in columns}


def crystals():
    from ensembits_eval import backbone
    systems = read(SYSTEMS / "systems.json")["states"]
    out, sequences = {}, {}
    for state in ("4AKE", "1AKE"):
        entry = systems[state]
        path = ROOT / entry["input"]
        if sha(path) != entry["input_sha256"]:
            raise SystemExit(f"{path} is not the file the systems were built from")
        structure = backbone.read_pdb(path, entry["chain"])
        if structure.coords.shape != (1, 214, 3, 3):
            raise SystemExit(f"{path}: {structure.coords.shape}")
        out[state], sequences[state] = structure.coords[0].astype("float32"), str(structure.sequence)
    if sequences["4AKE"] != sequences["1AKE"]:
        raise SystemExit("the two crystals have different sequences")
    return out, sequences["4AKE"]


def extract() -> int:
    check_frozen()
    import mdtraj as md
    import numpy as np
    an = load_analysis()
    from ensembits_eval.backbone import ONE_LETTER

    began = time.time()
    xtals, sequence = crystals()
    summary = read(FINAL / "summary.json")
    out = {"crystal_4AKE": xtals["4AKE"], "crystal_1AKE": xtals["1AKE"], "sequence": np.array(sequence)}
    report = {"experiment": NAME, "created_utc": now(), "sequence": sequence, "replicas": {}}
    for name in an.REPLICAS:
        folder = replica_dir(name)
        segments = sorted(folder.glob("seg_*.dcd"))
        if len(segments) != 70:
            raise SystemExit(f"{name}: {len(segments)} DCD segments")
        if sha(FINAL / f"{name}.tar") != summary["replicas"][name]["tar_sha256"]:
            raise SystemExit(f"{name}: the tar is not the one the instance recorded")
        trajectory = md.load([str(s) for s in segments], top=str(folder / "frame0.pdb"))
        start = md.load(str(folder / "frame0.pdb"))
        residues = list(trajectory.topology.residues)
        if len(residues) != an.RESIDUES or trajectory.n_frames != an.N_FRAMES or start.n_frames != 1:
            raise SystemExit(f"{name}: {len(residues)} residues, {trajectory.n_frames} frames, {start.n_frames} start frames")
        letters = "".join(VARIANT.get(r.name, ONE_LETTER.get(r.name, "?")) for r in residues)
        if letters != sequence:
            raise SystemExit(f"{name}: the topology's sequence is not the crystals'")
        index = np.zeros((an.RESIDUES, 3), int)
        for i, residue in enumerate(residues):
            for j, atom_name in enumerate(("N", "CA", "C")):
                found = [a.index for a in residue.atoms if a.name == atom_name]
                if len(found) != 1:
                    raise SystemExit(f"{name}: residue {i + 1} has {len(found)} atoms named {atom_name}")
                index[i, j] = found[0]
        array = (trajectory.xyz[:, index.reshape(-1)].reshape(an.N_FRAMES, an.RESIDUES, 3, 3) * np.float32(10.0)).astype(np.float32)
        zero = (start.xyz[:, index.reshape(-1)].reshape(1, an.RESIDUES, 3, 3) * np.float32(10.0)).astype(np.float32)[0]
        if not np.isfinite(array).all() or not np.isfinite(zero).all():
            raise SystemExit(f"{name}: a non-finite coordinate")
        bond = lambda x, i, j: np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1)                       # noqa: E731
        n_ca, ca_c = bond(array, 0, 1), bond(array, 1, 2)
        ca_ca = np.linalg.norm(array[:, 1:, 1] - array[:, :-1, 1], axis=-1)
        sane = {"N_CA_A": [float(n_ca.min()), float(n_ca.max())], "CA_C_A": [float(ca_c.min()), float(ca_c.max())],
                "consecutive_CA_A": [float(ca_ca.min()), float(ca_ca.max())]}
        # a wrapped or broken frame has a bond of nanometres; thermal extremes over 1.5 million bonds reach about 1.3 to 1.7 A
        if not (1.2 < sane["N_CA_A"][0] and sane["N_CA_A"][1] < 1.8 and 1.2 < sane["CA_C_A"][0] and sane["CA_C_A"][1] < 1.9
                and 2.5 < sane["consecutive_CA_A"][0] and sane["consecutive_CA_A"][1] < 4.3):
            raise SystemExit(f"{name}: a backbone bond is out of range, so a frame is broken or wrapped: {sane}")
        table = read_table(name)
        if len(table["t_ps"]) != an.N_FRAMES or table["t_ps"][0] != 10.0 or table["t_ps"][-1] != 70000.0:
            raise SystemExit(f"{name}: the per-frame table is not 7,000 rows from 10 to 70,000 ps")
        out[name], out[f"{name}_frame0"] = array, zero
        report["replicas"][name] = {"frames": an.N_FRAMES, "residues": an.RESIDUES, "tar_sha256": summary["replicas"][name]["tar_sha256"],
                                    "dcd_segments_sha256": hashlib.sha256("".join(f"{s.name} {sha(s)}\n" for s in segments).encode()).hexdigest(),
                                    "frame0_pdb_sha256": sha(folder / "frame0.pdb"), "backbone_bond_ranges": sane,
                                    "box_edge_nm_first_last": [float(trajectory.unitcell_lengths[0, 0]), float(trajectory.unitcell_lengths[-1, 0])]}
        print(f"{name}: {array.shape}, bonds {sane}", flush=True)
    DATA.mkdir(parents=True, exist_ok=True)
    np.savez(BACKBONES, **out)
    report["backbones_npz_sha256"] = sha(BACKBONES)
    write(DATA / "extract_report.json", report)
    print(f"extract done in {time.time() - began:.0f} s")
    return 0


def load_arrays():
    import numpy as np
    an = load_analysis()
    z = np.load(BACKBONES, allow_pickle=False)
    backbones = {n: z[n] for n in an.REPLICAS}
    frame0 = {n: z[f"{n}_frame0"] for n in an.REPLICAS}
    xtals = {"4AKE": z["crystal_4AKE"], "1AKE": z["crystal_1AKE"]}
    return backbones, frame0, xtals


# -- physical: G0, Layer A, the traces --------------------------------------------------------------------------------

def physical() -> int:
    check_frozen()
    import numpy as np
    an = load_analysis()
    from ensembits_eval import frames, multiframe as mf

    backbones, frame0, xtals = load_arrays()
    summary = read(FINAL / "summary.json")
    tables = {n: read_table(n) for n in an.REPLICAS}
    completed = {n: bool(summary["replicas"][n]["segments"] == 70 and len(tables[n]["t_ps"]) == an.N_FRAMES) for n in an.REPLICAS}
    gate = an.g0(frame0, xtals)
    crystal_gap = float(an.kabsch_rmsd_many(xtals["4AKE"][None, :, 1], xtals["1AKE"][:, 1])[0])
    layer = an.layer_a(backbones, xtals, tables, completed, mf)

    # the table's own RMSD columns (computed on the instance, all 214 Ca) against this module's, from the saved backbones
    refs = np.load(SYSTEMS / "references.npz", allow_pickle=False)
    worst = 0.0
    for n in an.REPLICAS:
        for column, state in (("rmsd_4ake_A", "4AKE"), ("rmsd_1ake_A", "1AKE")):
            mine = an.kabsch_rmsd_many(backbones[n][:, :, 1], xtals[state][:, 1])
            worst = max(worst, float(np.abs(mine - tables[n][column]).max()))
    rg = {n: float(np.abs(an.radius_of_gyration(backbones[n][:, :, 1]) - tables[n]["rg_ca_A"]).max()) for n in an.REPLICAS}
    print(f"the instance's RMSD columns against the saved backbones: worst difference {worst:.4f} A; worst Rg difference {max(rg.values()):.4f} A")

    result = {"experiment": NAME, "stage": "physical", "env": frames.env_digest(PROJECT), "ensembles": [],
              "no_frames_because": "the frames came from a GPU instance on AWS, not from the platform's openmm.sample; their hashes are in data_frozen.json "
                                   "and results/12-adk-explicit-validation/extract_report.json",
              "readme_sha256_above_the_changes_heading": sha(frozen_text()), "crystal_ca_rmsd_A": crystal_gap,
              "crystal_rg_A": {s: float(an.radius_of_gyration(xtals[s][None, :, 1])[0]) for s in ("4AKE", "1AKE")},
              "g0": gate, "layer_a": layer, "table_vs_backbones_worst_rmsd_difference_A": worst, "table_vs_backbones_worst_rg_difference_A": max(rg.values())}
    write(OUT / "physical.result.json", result)

    # small tables: G0, Layer A per horizon and replica, and the 1 ns block means of the traces
    with open(OUT / "g0.csv", "w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["replica", "rmsd_4AKE_A", "rmsd_1AKE_A", "rg_A", "nearer_own", "within_2.0A", "G0"])
        for n, v in gate.items():
            w.writerow([n, f"{v['rmsd_4AKE_A']:.3f}", f"{v['rmsd_1AKE_A']:.3f}", f"{v['rg_A']:.3f}", v["nearer_own"], v["within_limit"], v["passes"]])
    with open(OUT / "layer_a.csv", "w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["horizon", "replica", "label", "closer_to_own_start", "tail_closer_to_other", "median_own_A", "median_other_A", "C1_all_replicas", "C2", "between_over_within", "between_over_start", "state_held"])
        for h, v in layer["horizons"].items():
            for n, r in v["replicas"].items():
                w.writerow([h, n, r["label"], f"{r['closer_to_own_start']:.4f}", f"{r['tail_closer_to_other']:.4f}", f"{r['median_own_A']:.3f}", f"{r['median_other_A']:.3f}",
                            v["c1_own_side"], v["c2_gap_kept"], f"{v['between_over_within']:.3f}", f"{v['between_over_start']:.3f}", v["state_held"][n.split('_r')[0]]])
    with open(OUT / "traces_1ns.csv", "w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["replica", "block_end_ns", "rmsd_4AKE_A", "rmsd_1AKE_A", "rg_A", "T_K", "volume_nm3"])
        for n in an.REPLICAS:
            for b in range(70):
                s = slice(100 * b, 100 * b + 100)
                w.writerow([n, b + 1] + [f"{tables[n][c][s].mean():.4f}" for c in ("rmsd_4ake_A", "rmsd_1ake_A", "rg_ca_A", "T_K", "volume_nm3")])
    print(f"crystals {crystal_gap:.3f} A apart; G0: " + ", ".join(f"{n} {'pass' if v['passes'] else 'FAIL'}" for n, v in gate.items()))
    for h, v in layer["horizons"].items():
        print(f"{h:5s} C1 {v['c1_own_side']!s:5s} C2 {v['c2_gap_kept']!s:5s} b/w {v['between_over_within']:.2f} b/s {v['between_over_start']:.2f} | " +
              " ".join(f"{n}:{r['label'][:3]}" for n, r in v["replicas"].items()))
    print("R3:", {n: v["passes"] for n, v in layer["r3"].items()})
    return 0


def slim(result: dict, keep: bool) -> dict:
    """What a result file keeps of one frame choice: every floor and held-out summary, and the per-triple lists only for the two headline measures of the headline choices."""
    held = {m: {k: v for k, v in h.items() if k != "per_triple" or (keep and m in ("latent", "flip"))} for m, h in result["held_out"].items()}
    return {"floors": result["floors"], "held_out": held, "verdicts": result["verdicts"], "chance_flip": result["chance_flip"],
            **({"frames": result["frames"]} if keep and "frames" in result else {})}


def score() -> int:
    check_frozen()
    recorded = check_data()
    import numpy as np
    an = load_analysis()
    from ensembits_eval import backbone, baselines, frames, model, multiframe as mf, rvq, vendor

    began = time.time()
    c09 = load_module("e12_c09_common", E09 / "common.py")
    p1 = load_module("e12_c09_part1", E09 / "part1.py")
    tok = model.Tokenizer("cpu")
    measurer = baselines.Measurer(tok)
    prep = mf.Preparer(measurer)

    # ---- the reproduction gate: this code path on experiment 05's implicit-solvent AdK frames against experiment 09's stored numbers ----
    ensembles05, trajectories05, _starts, _status = p1.load_protein(c09, "adk")
    stored = c09.read(c09.OUT / "rvq_md_scores.result.json")["proteins"]["adk"]["choices"]
    choices05 = {k: mf.frame_choices(t) for k, t in trajectories05.items()}
    worst = 0.0
    for name in HEADLINE_CHOICES:
        r = an.score_choice(measurer, prep, rvq, mf, trajectories05, choices05, name, f"gate/{name}", frames_label=False)
        for m in rvq.MEASURES:
            for field in ("same_mean", "between_mean", "pair_auc", "residue_auc"):
                worst = max(worst, abs(r["floors"][m][field] - stored[name]["floors"][m][field]))
            worst = max(worst, abs(r["held_out"][m]["score"] - stored[name]["held_out"][m]["score"]))
        print(f"gate {name}: worst difference so far {worst:.2e} ({time.time() - began:.0f} s)", flush=True)
    if worst > GATE:
        raise SystemExit(f"the reproduction gate failed: this code path differs from experiment 09's stored AdK numbers by {worst:.2e} (limit {GATE:g}); nothing else is scored")

    # ---- the explicit-solvent windows ----
    backbones, _frame0, _xtals = load_arrays()
    result = {"experiment": NAME, "stage": "score", "env": frames.env_digest(PROJECT), "model": vendor.model(), "device": "cpu",
              "ensembles": [], "no_frames_because": "the frames came from a GPU instance on AWS, not from the platform's openmm.sample; the implicit-solvent AdK "
                                                    "ensembles of experiment 05 are used only for the reproduction gate and are cited here",
              "gate_ensembles": [e.cite() for e in ensembles05.values()],
              "readme_sha256_above_the_changes_heading": sha(frozen_text()), "data_frozen": recorded, "measures": list(rvq.MEASURES),
              "reproduction_gate": {"against": "results/09-arxiv-closure/rvq_md_scores.result.json, proteins.adk.choices", "choices": list(HEADLINE_CHOICES),
                                    "fields": "same_mean, between_mean, pair_auc, residue_auc and held-out score of all 11 measures", "largest_difference": worst, "limit": GATE},
              "windows": {}}
    out_path = OUT / "scores.result.json"
    for horizon, (a, b) in an.HORIZONS.items():
        block = horizon.startswith("B")
        trajectories = {an.label(n): backbones[n][a:b] for n in an.REPLICAS}
        choices = {k: an.choices_for(t, backbone, mf, with_seeds_zero_to_four=not block) for k, t in trajectories.items()}
        names = ["P1"] if block else list(next(iter(choices.values())))
        entry = {"frames": [a, b], "choices": {}}
        for name in names:
            entry["choices"][name] = slim(an.score_choice(measurer, prep, rvq, mf, trajectories, choices, name, horizon), keep=name in HEADLINE_CHOICES or block)
            if name in HEADLINE_CHOICES:
                h = entry["choices"][name]["held_out"]
                print(f"{horizon:5s} {name:7s} held-out latent {h['latent']['score']:.3f} flip {h['flip']['score']:.3f}   "
                      f"floor flip {entry['choices'][name]['floors']['flip']['same_mean']:.3f} ({time.time() - began:.0f} s)", flush=True)
        result["windows"][horizon] = entry
        write(out_path, result)                                  # after every window, so a long run is not all lost

    rows = []
    for horizon, entry in result["windows"].items():
        for name, c in entry["choices"].items():
            for m in rvq.MEASURES:
                f, h = c["floors"][m], c["held_out"][m]
                rows.append({"horizon": horizon, "choice": name, "measure": m, "same_mean_open": f["same_mean_open"], "same_mean_closed": f["same_mean_closed"],
                             "same_mean": f["same_mean"], "between_mean": f["between_mean"], "ratio": f["ratio"], "pair_auc": f["pair_auc"], "residue_auc": f["residue_auc"],
                             "held_out": h["score"], "held_out_min": h["min"], "held_out_max": h["max"], "chance_flip": c["chance_flip"]})
    with open(OUT / "scores.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        for r in rows:
            writer.writerow({k: (f"{v:.8g}" if isinstance(v, float) else v) for k, v in r.items()})
    print(f"wrote {(OUT / 'scores.csv').relative_to(ROOT)} ({len(rows)} rows); done in {time.time() - began:.0f} s")
    return 0


def main(argv=None) -> int:
    stages = {"freeze": freeze, "check": check, "extract": extract, "physical": physical, "freezedata": freeze_data, "score": score}
    command = (argv or sys.argv[1:] or [""])[0]
    return stages.get(command, lambda: print(__doc__) or 2)()


if __name__ == "__main__":
    sys.exit(main())
