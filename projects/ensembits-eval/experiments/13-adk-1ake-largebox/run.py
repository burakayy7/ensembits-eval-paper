"""Experiment 12b (folder `13-adk-1ake-largebox`), the stages after the run: apo 1AKE again, 3 x 70 ns, every simulation setting of experiment 12's
clean 4AKE runs, in a box of 9.00 nm (built) instead of 6.775 nm, scored **merged** with experiment 12's 4AKE replicas.

    python3 -I run.py freeze        # once, before the instance is launched: the SHA-256 of README.md above its "Changes after this was frozen"
                                    #   heading, of the code that produces numbers and of the five system files that are run
    python3 -I run.py check         # fails if the frozen part of README.md, the number-producing code or a system file has changed; a change
                                    #   to report.py, md/run_explicit.py or aws/* is printed to be documented and does not fail
    .venvs/ensembits-eval/bin/python -I run.py extract     # the three new 1AKE replicas as N/CA/C arrays, hashed, with sanity checks; no tokenizer
    .venvs/ensembits-eval/bin/python -I run.py clearance   # the registered image-clearance measurement, all saved frames; no tokenizer
    .venvs/ensembits-eval/bin/python -I run.py physical    # G0, Layer A (C1, C2, R3, drift labels, clearance columns) for the merged six; no tokenizer
    .venvs/ensembits-eval/bin/python -I run.py freezedata  # the hashes of the arrays and of the code, once, after the independent check, before any Ensembits score
    .venvs/ensembits-eval/bin/python -I run.py score       # Layer B (Ensembits): the reproduction gate first, then the clearance gate
    .venvs/ensembits-eval/bin/python -I run.py report      # tables, the nine-row prediction ledger and the two figures (report.py)

**This file is a copy of `experiments/12-adk-explicit-validation/run.py`, not an import of it** (a project experiment never imports another
experiment's module). What differs, and nothing else does:

1. This docstring; `NAME`; the `E12*` paths; `NEW` (the three replicas this experiment produced).
2. **The merged six.** `load_arrays` reads this experiment's `frames_backbone.npz` for 1AKE and **experiment 12's** for 4AKE. Experiment 12's half is
   hash-checked there against its own `data_frozen.json`, so the 4AKE half cannot drift; this experiment's own npz is hash-checked by `check_data`,
   which `score` calls and `physical` does not (Layer A is computed before `freezedata`, by design). `crystals` comes from experiment 12's frozen arrays too, and is
   re-derived from the input PDB files and compared when this experiment's `systems/systems.json` exists, so the two halves share one reference exactly.
   `read_table` reads experiment 12's packaged per-frame tables (hash-checked against its `dataset/manifest.json`) for 4AKE and this run's `seg_*.tsv`
   for 1AKE. Every result row carries `source` = `exp12` or `12b`.
3. **`clearance`, a new stage**, and the registered clearance gate in `score`: a window with a replica under 1.0 nm is `incomplete` for Layer B, not
   scored and not zero (`analysis.clearance_label` is the rule). `extract` also checks the production box edge against the registered range.
4. `freezedata` hashes `image_check.py` instead of `package_dataset.py` (this experiment has no packaging step of its own).
5. `report` is a stage here, so that one command runs `report.py` against the same output directory.
6. The flags `--standin`, `--out DIR`, `--no-clearance-gate` and `--force`, for `standin_test.py`: they move every output into a scratch directory, mark
   it `test_only`, and are refused if the directory is this experiment's `results/`. Nothing a real run writes goes through them.
7. **`freeze` records code and system hashes, not only the README's.** Experiment 12's `freeze` hashed its README alone, and the hash of the code it
   scored with was recorded only afterwards, by `freezedata`. Here `preregistered.json` also carries `code_sha256` (the four number-producing files and
   the four that are documented only) and `systems_sha256` (the five files of the built system), so the code that produces every number is pinned
   **before** the instance is launched. `freezedata` still records the data and the code hashes again once the frames exist.

The scoring code (`analysis.py`, this file) is written before the frames exist this time (experiment 12's was written after) and is frozen by its own
hash at the launch freeze and again by `freezedata`. Run the stages from the repository root. The frames are not a platform ensemble (they came
from an AWS instance), so a result carries `ensembles = []` and says why in `no_frames_because`.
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

NAME = "13-adk-1ake-largebox"
E12_NAME = "12-adk-explicit-validation"
README = HERE / "README.md"
FROZEN = HERE / "preregistered.json"
MARKER = "\n## Changes after this was frozen"
E12 = HERE.parent / E12_NAME
E12_DATA = PROJECT / "data" / E12_NAME
E12_OUT = PROJECT / "results" / E12_NAME
E09 = HERE.parent / "09-arxiv-closure"
GATE = 1e-6                                           # the reproduction gate: experiment 09's stored AdK numbers reproduced within this
HEADLINE_CHOICES = ("P1", "P5", "P10", "P10fps")
SEEDS_ZERO_TO_FOUR = tuple(f"R10z{k}" for k in range(5))
VARIANT = {"HID": "H", "HIE": "H", "HIP": "H", "HIS": "H", "CYX": "C", "CYM": "C", "ASH": "D", "GLH": "E", "LYN": "K"}
BOX_PRODUCTION_NM = (8.75, 9.00)                      # difference 3: the registered range of the mean production lattice edge (9.00 nm as built; 8.8963 nm measured locally after equilibration; 8.75 is the runner's box-gate floor)

# -- where this run writes (difference 6; a real run never moves these) ----------------------------------------------
STANDIN = False
NO_CLEARANCE_GATE = False
FORCE = False
VERIFY = False
DATA = PROJECT / "data" / NAME
OUT = PROJECT / "results" / NAME
DATA_FROZEN = HERE / "data_frozen.json"


def paths() -> None:
    """Re-point DATA / OUT / DATA_FROZEN after the flags have been read."""
    global DATA, OUT, DATA_FROZEN, RAW, FINAL, SYSTEMS, BACKBONES
    DATA = PROJECT / "data" / NAME / "standin" if STANDIN else PROJECT / "data" / NAME
    if STANDIN:
        DATA_FROZEN = OUT / "data_frozen.json"
    RAW, FINAL, SYSTEMS = DATA / "frames" / "raw", DATA / "frames" / "final", DATA / "systems"
    BACKBONES = DATA / "frames_backbone.npz"


RAW = DATA / "frames" / "raw"
FINAL = DATA / "frames" / "final"
SYSTEMS = DATA / "systems"
BACKBONES = DATA / "frames_backbone.npz"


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
    print(f"wrote {path.relative_to(ROOT) if ROOT in path.parents else path}")


def frozen_text() -> bytes:
    text = README.read_text()
    if MARKER not in text:
        raise SystemExit(f"README.md has no '{MARKER.strip()}' heading; that is where the frozen part ends")
    return text.split(MARKER)[0].encode()


# -- what the launch freeze covers besides the README (stricter than experiment 12, which hashed its code only after the frames existed) ----
# NUMBER_PRODUCING: a change here changes a number this experiment reports, so `check` fails and `score` refuses until the file is put back.
# DOCUMENTED_ONLY: the report, the runner and the launch scripts. Experiment 12 learned that editing report.py after a freeze is routine
# (it did exactly that), and by scoring time the runner and the aws scripts are history: a change is printed and must be written down
# under "Changes after this was frozen", but it does not stop the pipeline.
NUMBER_PRODUCING = ("analysis.py", "run.py", "image_check.py", "predictions_registered.json")
DOCUMENTED_ONLY = ("report.py", "md/run_explicit.py", "aws/launch.sh", "aws/user_data.sh",
                   # the dataset the run leaves behind: its format and the I/O test of its writers. Documented only, because a
                   # change to either changes no number this experiment reports -- but it must be written down.
                   "DATASET_SCHEMA.md", "dataset_io_test.py")
SYSTEM_FILES = ("systems.json", "1AKE_box.json", "1AKE_solvated.pdb", "references.npz", "start_ca.npz")


def code_hashes() -> dict:
    """The code and the pre-registered ledger, read from the files now. `md/` and `aws/` are included because what they do is the experiment."""
    return {name: sha(HERE / name) for name in sorted(NUMBER_PRODUCING + DOCUMENTED_ONLY)}


def systems_hashes() -> dict:
    """The five files of `data/<NAME>/systems/` the run and the scoring read: the built system, its box, the crystal references and the
    start C-alphas, plus the manifest that names them. `Modeller.addSolvent` is not deterministic, so the system that was hashed is the one
    that is run, and nothing may rebuild it. (`candidates.json` is build provenance only and is not read by the runner or the scorer.)"""
    return {name: sha(SYSTEMS / name) for name in SYSTEM_FILES if (SYSTEMS / name).exists()}


def check() -> int:
    if not FROZEN.exists():
        print("not frozen: README.md is a draft (preregistered.json does not exist yet)")
        return 1
    frozen = read(FROZEN)
    recorded = frozen["readme_sha256_above_the_changes_heading"]
    bad = sha(frozen_text()) != recorded
    if bad:
        print("the frozen part of README.md has changed since it was frozen; put the change under 'Changes after this was frozen'")
    else:
        print("README.md frozen part intact:", recorded)
    now_code, now_systems = code_hashes(), systems_hashes()
    for label, stored, current, directory in (("code", frozen.get("code_sha256") or {}, now_code, HERE),
                                              ("system", frozen.get("systems_sha256") or {}, now_systems, SYSTEMS)):
        for name, digest in sorted(stored.items()):
            if name not in current:
                print(f"{label} {name}: MISSING since freeze")
                bad = True
            elif current[name] == digest:
                print(f"{label} {name}: intact {digest[:16]}")
            elif label == "code" and name in DOCUMENTED_ONLY:
                print(f"{label} {name}: CHANGED since freeze: document it under 'Changes after this was frozen' "
                      f"({digest[:16]} -> {current[name][:16]})")
            else:
                print(f"{label} {name}: CHANGED since freeze and it produces numbers ({digest[:16]} -> {current[name][:16]})")
                bad = True
    return 1 if bad else 0


def check_frozen() -> None:
    if STANDIN:
        print("standin: the README freeze is not checked and nothing written is a result of this experiment")
        return
    if check():
        raise SystemExit("the pre-registration does not hold: the README is not frozen, or its frozen part, the number-producing code or a "
                         "system file has changed since the freeze (the lines above say which)")


def readme_sha() -> str | None:
    """The hash a result records. None while the README is still a draft, which only `--standin` allows."""
    return None if STANDIN and not FROZEN.exists() else sha(frozen_text())


def freeze() -> int:
    if FROZEN.exists():
        raise SystemExit(f"{FROZEN.name} exists: the README was frozen at {read(FROZEN)['frozen_utc']}")
    missing = [name for name in SYSTEM_FILES if not (SYSTEMS / name).exists()]
    if missing:
        raise SystemExit(f"cannot freeze: {missing} are not in data/{NAME}/systems; the system that is run is the one that is hashed here")
    write(FROZEN, {"readme_sha256_above_the_changes_heading": sha(frozen_text()), "frozen_utc": now(),
                   "code_sha256": code_hashes(), "systems_sha256": systems_hashes(),
                   "number_producing": list(NUMBER_PRODUCING), "documented_only": list(DOCUMENTED_ONLY),
                   "what_the_hashes_mean": ("the code and the system as they were at launch. A later change to analysis.py, run.py, "
                                            "image_check.py, predictions_registered.json or a system file makes `run.py check` exit "
                                            "non-zero and `score` refuse; a later change to report.py, md/run_explicit.py or the aws "
                                            "scripts is printed by `check` and is to be written down under 'Changes after this was "
                                            "frozen'. `freezedata` records the data and the code hashes again after the frames exist."),
                   "note": "frozen before any instance was launched and before any frame of apo 1AKE in the larger box existed"})
    return 0


def code_files() -> list:
    return [HERE / "analysis.py", HERE / "run.py", HERE / "report.py", HERE / "image_check.py"]


def data_files() -> list:
    return [BACKBONES, DATA / "extract_report.json"]


def freeze_data() -> int:
    check_frozen()
    if DATA_FROZEN.exists() and not FORCE:
        raise SystemExit(f"{DATA_FROZEN} exists (frozen {read(DATA_FROZEN)['frozen_utc']}); pass --force only if you mean to replace it")
    missing = [str(p.relative_to(PROJECT)) for p in data_files() if not p.exists()]
    if missing:
        raise SystemExit(f"cannot freeze: missing {missing}; run `extract` first")
    write(DATA_FROZEN, {"readme_sha256_above_the_changes_heading": readme_sha(), "frozen_utc": now(), "test_only": STANDIN,
                        "files": {str(p.relative_to(PROJECT)): sha(p) for p in sorted(data_files() + code_files())},
                        "note": "the new 1AKE backbone arrays and the code, frozen after the README and after the independent recomputation, before any Ensembits score"})
    return 0


def check_data() -> dict:
    if not DATA_FROZEN.exists():
        raise SystemExit("the data have not been frozen: run `run.py freezedata` first")
    recorded = read(DATA_FROZEN)
    for rel, digest in recorded["files"].items():
        path = PROJECT / rel
        if not path.exists() or sha(path) != digest:
            raise SystemExit(f"{rel} is not the file that was frozen in {DATA_FROZEN}")
    return recorded


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def load_analysis():
    return sys.modules.get("e12b_analysis") or load_module("e12b_analysis", HERE / "analysis.py")


# -- experiment 12's half, read-only and hash-checked (difference 2) ---------------------------------------------------

def e12_frozen(relative: str) -> Path:
    """A file of experiment 12 that this experiment reads, refused unless its SHA-256 is the one experiment 12 froze."""
    recorded = read(E12 / "data_frozen.json")["files"]
    if relative not in recorded:
        raise SystemExit(f"{relative} is not in experiment 12's data_frozen.json")
    path = PROJECT / relative
    if not path.exists() or sha(path) != recorded[relative]:
        raise SystemExit(f"{relative} is not the file experiment 12 froze; the 4AKE half of the merged set cannot be read")
    return path


def e12_dataset(relative: str) -> Path:
    """A file of experiment 12's packaged dataset, refused unless its SHA-256 is the one in that dataset's manifest."""
    manifest = read(E12_DATA / "dataset" / "manifest.json")["files"]
    if relative not in manifest:
        raise SystemExit(f"{relative} is not in experiment 12's dataset manifest")
    path = E12_DATA / "dataset" / relative
    if not path.exists() or sha(path) != manifest[relative]["sha256"]:
        raise SystemExit(f"dataset/{relative} is not the file experiment 12's manifest records")
    return path


def e12_backbones():
    import numpy as np
    return np.load(e12_frozen(f"data/{E12_NAME}/frames_backbone.npz"), allow_pickle=False)


# -- extract ----------------------------------------------------------------------------------------------------------

def replica_dir(name: str) -> Path:
    return RAW / f"{name}.d" / name


def read_table(name: str):
    """Difference 2: 12b's own `seg_*.tsv`, or, for a 4AKE replica, experiment 12's packaged per-frame table (identical columns, hash-checked)."""
    import numpy as np
    an = load_analysis()
    columns = ("t_ps", "rmsd_4ake_A", "rmsd_1ake_A", "rg_ca_A", "T_K", "potential_kJ_mol", "volume_nm3")
    if an.SOURCE_OF[name] == "exp12":
        rows = list(csv.DictReader(open(e12_dataset(f"{name}_frames.tsv"), newline=""), delimiter="\t"))
    else:
        rows = []
        for table in sorted(replica_dir(name).glob("seg_*.tsv")):
            rows += list(csv.DictReader(open(table, newline=""), delimiter="\t"))
    return {c: np.array([float(r[c]) for r in rows]) for c in columns}


def crystals():
    """Difference 2: the two crystal references are experiment 12's frozen ones, so the merged set has one reference. When this experiment's own
    `systems/systems.json` exists, each state it names is read again from `data/inputs/` and refused if it differs by anything at all."""
    import numpy as np
    from ensembits_eval import backbone
    z = e12_backbones()
    out = {state: z[f"crystal_{state}"] for state in ("4AKE", "1AKE")}
    checked = {}
    if (SYSTEMS / "systems.json").exists():
        for state, entry in read(SYSTEMS / "systems.json")["states"].items():
            path = ROOT / entry["input"]
            if sha(path) != entry["input_sha256"]:
                raise SystemExit(f"{entry['input']} is not the file this experiment's systems were built from")
            structure = backbone.read_pdb(path, entry["chain"])
            if structure.coords.shape != (1, 214, 3, 3):
                raise SystemExit(f"{entry['input']}: {structure.coords.shape}")
            again = structure.coords[0].astype("float32")
            worst = float(np.abs(again - out[state]).max())
            if worst != 0.0:
                raise SystemExit(f"{state}: this experiment's crystal reference differs from experiment 12's frozen one by {worst} A")
            checked[state] = entry["input_sha256"]
    return out, checked


def extract() -> int:
    check_frozen()
    import mdtraj as md
    import numpy as np
    an = load_analysis()
    from ensembits_eval.backbone import ONE_LETTER

    began = time.time()
    xtals, checked = crystals()
    sequence = str(read(E12_DATA / "extract_report.json")["sequence"])
    summary = read(FINAL / "summary.json")
    out = {"crystal_4AKE": xtals["4AKE"], "crystal_1AKE": xtals["1AKE"], "sequence": np.array(sequence)}
    report = {"experiment": NAME, "created_utc": now(), "sequence": sequence, "test_only": STANDIN,
              "crystal_references": f"experiment 12's frozen frames_backbone.npz; input PDB files re-read and identical for {sorted(checked) or 'no state (systems.json absent)'}",
              "replicas": {}}
    for name in an.NEW:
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
        edge = float(np.linalg.norm(trajectory.unitcell_vectors[:, 0], axis=1).mean())       # difference 3: the box this experiment exists for
        if not BOX_PRODUCTION_NM[0] <= edge <= BOX_PRODUCTION_NM[1]:
            message = f"{name}: mean production lattice edge {edge:.3f} nm is outside the registered range {BOX_PRODUCTION_NM} nm"
            if not STANDIN:
                raise SystemExit(message)
            print(f"standin: {message} (not enforced; the stand-in is experiment 12's small box)", flush=True)
        out[name], out[f"{name}_frame0"] = array, zero
        report["replicas"][name] = {"source": "12b", "frames": an.N_FRAMES, "residues": an.RESIDUES, "tar_sha256": summary["replicas"][name]["tar_sha256"],
                                   "dcd_segments_sha256": hashlib.sha256("".join(f"{s.name} {sha(s)}\n" for s in segments).encode()).hexdigest(),
                                   "frame0_pdb_sha256": sha(folder / "frame0.pdb"), "backbone_bond_ranges": sane,
                                   "box_edge_nm_first_last": [float(trajectory.unitcell_lengths[0, 0]), float(trajectory.unitcell_lengths[-1, 0])],
                                   "box_edge_nm_production_mean": edge}
        print(f"{name}: {array.shape}, bonds {sane}, mean edge {edge:.3f} nm", flush=True)
    DATA.mkdir(parents=True, exist_ok=True)
    np.savez(BACKBONES, **out)
    report["backbones_npz_sha256"] = sha(BACKBONES)
    write(DATA / "extract_report.json", report)
    print(f"extract done in {time.time() - began:.0f} s")
    return 0


def load_arrays():
    """Difference 2: the merged six. 1AKE from this experiment's own arrays, 4AKE from experiment 12's frozen ones.

    Only the 4AKE half is hash-checked here (`e12_frozen` refuses experiment 12's npz unless its SHA-256 is the one experiment 12 froze), so
    the half this experiment cannot change cannot drift. This experiment's own npz is hash-checked by `check_data()`, which `score` calls and
    `physical` does not -- Layer A is computed before `freezedata` exists, by design (reading 5 of README.md), so there is nothing to check
    against at that point. The two crystal references are compared element by element below, in both stages.
    """
    import numpy as np
    an = load_analysis()
    mine = np.load(BACKBONES, allow_pickle=False)
    theirs = e12_backbones()
    pick = {n: (mine if an.SOURCE_OF[n] == "12b" else theirs) for n in an.REPLICAS}
    backbones = {n: pick[n][n] for n in an.REPLICAS}
    frame0 = {n: pick[n][f"{n}_frame0"] for n in an.REPLICAS}
    xtals = {"4AKE": theirs["crystal_4AKE"], "1AKE": theirs["crystal_1AKE"]}
    for state in ("4AKE", "1AKE"):                       # the two halves must share one reference, or no number of the merge is comparable
        worst = float(np.abs(mine[f"crystal_{state}"] - xtals[state]).max())
        if worst != 0.0:
            raise SystemExit(f"crystal_{state} differs between this experiment's arrays and experiment 12's by {worst} A")
    return backbones, frame0, xtals


def provenance() -> dict:
    """Measured, not asserted: the box edges come from this run's own `extract_report.json` and from experiment 12's `systems.json`."""
    an = load_analysis()
    extracted = read(DATA / "extract_report.json")["replicas"] if (DATA / "extract_report.json").exists() else {}
    built = read(SYSTEMS / "systems.json")["states"]["1AKE"]["box_edge_nm"] if (SYSTEMS / "systems.json").exists() else None
    return {"merged": an.MERGED, "source_of_replica": dict(an.SOURCE_OF), "test_only": STANDIN,
            "exp12_frames_backbone_npz_sha256": read(E12 / "data_frozen.json")["files"][f"data/{E12_NAME}/frames_backbone.npz"],
            "4AKE_box_edge_nm": {"built": read(E12_DATA / "systems" / "systems.json")["states"]["4AKE"]["box_edge_nm"], "production_mean": 8.09},
            "1AKE_box_edge_nm": {"built": built, "production_mean": {n: v["box_edge_nm_production_mean"] for n, v in extracted.items()},
                                 "registered_production_range": list(BOX_PRODUCTION_NM)},
            "note": "every simulation setting is experiment 12's; only the 1AKE box is larger, and 1AKE's own small-box replicas of experiment 12 are not part of this merge"}


# -- clearance: the registered image check over all saved frames (difference 3) ----------------------------------------

def clearance() -> int:
    check_frozen()
    an = load_analysis()
    ic = load_module("e12b_image_check", HERE / "image_check.py")
    began = time.time()
    mine = ic.measure(an.NEW, verify=VERIFY, data=DATA)
    stored = read(E12_OUT / "image_check.result.json")["replicas"]
    theirs = {}
    for name in an.REPLICAS:
        if an.SOURCE_OF[name] != "exp12":
            continue
        s = stored[name]
        windows = {}
        for w, v in s["windows"].items():
            # experiment 12 recorded the 1.0 nm share only. When the window never comes within 1.2 nm, the 1.2 nm columns follow from its minimum;
            # when it does, they are not in the stored result and are `incomplete` here, never a zero.
            clean = v["min_nm"] >= an.CLEAR_CLEAN_NM
            windows[w] = {"frames": v["frames"], "frames_measured": v["frames"], "min_nm": v["min_nm"],
                          "frames_below_1.0_nm": v["frames_within_cutoff"], "share_below_1.0_nm": v["share_within_cutoff"],
                          **({"frames_below_1.2_nm": 0, "share_below_1.2_nm": 0.0, "first_below_1.2_nm_ns": None, "first_below_1.0_nm_ns": None}
                             if clean else {"incomplete": "experiment 12's stored result does not hold the 1.2 nm columns of a window that comes within 1.2 nm"})}
        theirs[name] = {"replica": name, "source": "exp12", "read_from": f"results/{E12_NAME}/image_check.result.json",
                        "frames_checked": s["frames_checked"], "lattice_vector_mean_nm": s["lattice_vector_mean_nm"],
                        "min_nm": s["min_nm"], "min_at_ns": s["min_at_ns"],
                        "first_frame_within_cutoff_ns": s["first_frame_within_cutoff_ns"],
                        "first_frame_below_1.2_nm_ns": None if s["min_nm"] >= an.CLEAR_CLEAN_NM else "incomplete (not in experiment 12's stored result)",
                        "first_frame_nearer_other_crystal_ns": s["first_frame_nearer_other_crystal_ns"],
                        "windows": windows, "frames_given_to_the_tokenizer": s["frames_given_to_the_tokenizer"]}
    replicas = {n: (mine[n] if n in mine else theirs[n]) for n in an.REPLICAS}
    result = {"experiment": NAME, "stage": "clearance", "ensembles": [], "test_only": STANDIN,
              "no_frames_because": "the frames came from a GPU instance on AWS, not from the platform's openmm.sample; their hashes are in extract_report.json",
              "readme_sha256_above_the_changes_heading": readme_sha(), "provenance": provenance(),
              "rule": an.clearance_label.__doc__, "clean_at_or_above_nm": an.CLEAR_CLEAN_NM, "incomplete_below_nm": an.CLEAR_CUTOFF_NM,
              "verified_against_124_shifts": VERIFY, "replicas": replicas,
              "labels": {n: {w: an.clearance_label(replicas[n]["windows"][w]["min_nm"]) for w in an.HORIZONS} for n in an.REPLICAS}}
    write(OUT / "clearance.result.json", result)
    with open(OUT / "clearance.csv", "w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["replica", "source", "box_edge_nm", "min_nm", "min_at_ns", "first_below_1.2_nm_ns", "first_below_1.0_nm_ns",
                    "share_below_1.2_nm", "share_below_1.0_nm"] + [f"{h}_min_nm" for h in an.HORIZONS] + [f"{h}_label" for h in an.HORIZONS])
        for n in an.REPLICAS:
            v, h70 = replicas[n], replicas[n]["windows"]["H70"]
            w.writerow([n, v["source"], v["lattice_vector_mean_nm"], v["min_nm"], v["min_at_ns"], v.get("first_frame_below_1.2_nm_ns"),
                        v["first_frame_within_cutoff_ns"], h70.get("share_below_1.2_nm", "incomplete"), h70.get("share_below_1.0_nm", "incomplete")]
                       + [replicas[n]["windows"][h]["min_nm"] for h in an.HORIZONS] + [result["labels"][n][h] for h in an.HORIZONS])
    print(f"wrote {(OUT / 'clearance.csv')}")
    for n in an.REPLICAS:
        v = replicas[n]
        print(f"{n:8s} {v['source']:5s} closest {v['min_nm']:.3f} nm at {v['min_at_ns']} ns | " +
              " ".join(f"{h}:{result['labels'][n][h][:5]}" for h in ("H0.2", "H10", "H25", "H70")))
    print(f"clearance done in {time.time() - began:.0f} s")
    return 0


def clearance_labels() -> dict:
    """replica -> horizon -> label, from the clearance stage's own result (the one source of the gate)."""
    an = load_analysis()
    path = OUT / "clearance.result.json"
    if not path.exists():
        if NO_CLEARANCE_GATE:
            return {}
        raise SystemExit(f"{path} does not exist: run `run.py clearance` first, or pass --no-clearance-gate (a test switch only)")
    stored = read(path)
    return {n: {h: an.clearance_label(v["windows"][h]["min_nm"]) for h in an.HORIZONS} for n, v in stored["replicas"].items()}


# -- physical: G0, Layer A, the traces --------------------------------------------------------------------------------

def physical() -> int:
    check_frozen()
    import numpy as np
    an = load_analysis()
    from ensembits_eval import frames, multiframe as mf

    backbones, frame0, xtals = load_arrays()
    summary = read(FINAL / "summary.json")
    e12_summary = read(e12_dataset("run_summary.json"))
    tables = {n: read_table(n) for n in an.REPLICAS}
    completed = {n: bool((summary if an.SOURCE_OF[n] == "12b" else e12_summary)["replicas"][n]["segments"] == 70
                         and len(tables[n]["t_ps"]) == an.N_FRAMES) for n in an.REPLICAS}
    gate = an.g0(frame0, xtals)
    crystal_gap = float(an.kabsch_rmsd_many(xtals["4AKE"][None, :, 1], xtals["1AKE"][:, 1])[0])
    measured = (OUT / "clearance.result.json")
    clear = read(measured)["replicas"] if measured.exists() else None
    layer = an.layer_a(backbones, xtals, tables, completed, mf, clear)

    # the table's own RMSD columns (computed on the instance, all 214 Ca) against this module's, from the saved backbones
    worst = 0.0
    for n in an.REPLICAS:
        for column, state in (("rmsd_4ake_A", "4AKE"), ("rmsd_1ake_A", "1AKE")):
            mine = an.kabsch_rmsd_many(backbones[n][:, :, 1], xtals[state][:, 1])
            worst = max(worst, float(np.abs(mine - tables[n][column]).max()))
    rg = {n: float(np.abs(an.radius_of_gyration(backbones[n][:, :, 1]) - tables[n]["rg_ca_A"]).max()) for n in an.REPLICAS}
    print(f"the instance's RMSD columns against the saved backbones: worst difference {worst:.4f} A; worst Rg difference {max(rg.values()):.4f} A")

    result = {"experiment": NAME, "stage": "physical", "env": frames.env_digest(PROJECT), "ensembles": [], "test_only": STANDIN,
              "no_frames_because": "the frames came from a GPU instance on AWS, not from the platform's openmm.sample; their hashes are in data_frozen.json "
                                   f"and data/{NAME}/extract_report.json, and the 4AKE half's in experiment 12's data_frozen.json",
              "readme_sha256_above_the_changes_heading": readme_sha(), "provenance": provenance(), "crystal_ca_rmsd_A": crystal_gap,
              "crystal_rg_A": {s: float(an.radius_of_gyration(xtals[s][None, :, 1])[0]) for s in ("4AKE", "1AKE")},
              "clearance_measured": bool(clear), "g0": gate, "layer_a": layer,
              "table_vs_backbones_worst_rmsd_difference_A": worst, "table_vs_backbones_worst_rg_difference_A": max(rg.values())}
    write(OUT / "physical.result.json", result)

    # small tables: G0, Layer A per horizon and replica, and the 1 ns block means of the traces
    with open(OUT / "g0.csv", "w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["replica", "source", "rmsd_4AKE_A", "rmsd_1AKE_A", "rg_A", "nearer_own", "within_2.0A", "G0"])
        for n, v in gate.items():
            w.writerow([n, an.SOURCE_OF[n], f"{v['rmsd_4AKE_A']:.3f}", f"{v['rmsd_1AKE_A']:.3f}", f"{v['rg_A']:.3f}", v["nearer_own"], v["within_limit"], v["passes"]])
    with open(OUT / "layer_a.csv", "w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["horizon", "replica", "source", "label", "closer_to_own_start", "tail_closer_to_other", "median_own_A", "median_other_A",
                    "clearance_min_nm", "clearance", "C1_all_replicas", "C2", "between_over_within", "between_over_start", "state_held", "layer_b_status"])
        for h, v in layer["horizons"].items():
            for n, r in v["replicas"].items():
                w.writerow([h, n, r["source"], r["label"], f"{r['closer_to_own_start']:.4f}", f"{r['tail_closer_to_other']:.4f}", f"{r['median_own_A']:.3f}",
                            f"{r['median_other_A']:.3f}", "incomplete" if r["clearance_min_nm"] is None else f"{r['clearance_min_nm']:.3f}", r["clearance"],
                            v["c1_own_side"], v["c2_gap_kept"], f"{v['between_over_within']:.3f}", f"{v['between_over_start']:.3f}",
                            v["state_held"][n.split('_r')[0]], v["layer_b_status"]])
    with open(OUT / "traces_1ns.csv", "w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["replica", "source", "block_end_ns", "rmsd_4AKE_A", "rmsd_1AKE_A", "rg_A", "T_K", "volume_nm3"])
        for n in an.REPLICAS:
            for b in range(70):
                s = slice(100 * b, 100 * b + 100)
                w.writerow([n, an.SOURCE_OF[n], b + 1] + [f"{tables[n][c][s].mean():.4f}" for c in ("rmsd_4ake_A", "rmsd_1ake_A", "rg_ca_A", "T_K", "volume_nm3")])
    print(f"crystals {crystal_gap:.3f} A apart; G0: " + ", ".join(f"{n} {'pass' if v['passes'] else 'FAIL'}" for n, v in gate.items()))
    for h, v in layer["horizons"].items():
        print(f"{h:5s} C1 {v['c1_own_side']!s:5s} C2 {v['c2_gap_kept']!s:5s} b/w {v['between_over_within']:.2f} b/s {v['between_over_start']:.2f} "
              f"| Layer B {v['layer_b_status']:15s} | " + " ".join(f"{n}:{r['label'][:3]}" for n, r in v["replicas"].items()))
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
    labels = clearance_labels()                       # difference 3: read before anything is scored, so a window is never scored and then withdrawn
    c09 = load_module("e12b_c09_common", E09 / "common.py")
    p1 = load_module("e12b_c09_part1", E09 / "part1.py")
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
    result = {"experiment": NAME, "stage": "score", "env": frames.env_digest(PROJECT), "model": vendor.model(), "device": "cpu", "test_only": STANDIN,
              "ensembles": [], "no_frames_because": "the frames came from a GPU instance on AWS, not from the platform's openmm.sample; the implicit-solvent AdK "
                                                    "ensembles of experiment 05 are used only for the reproduction gate and are cited here",
              "gate_ensembles": [e.cite() for e in ensembles05.values()],
              "readme_sha256_above_the_changes_heading": readme_sha(), "provenance": provenance(), "data_frozen": recorded, "measures": list(rvq.MEASURES),
              "reproduction_gate": {"against": "results/09-arxiv-closure/rvq_md_scores.result.json, proteins.adk.choices", "choices": list(HEADLINE_CHOICES),
                                    "fields": "same_mean, between_mean, pair_auc, residue_auc and held-out score of all 11 measures", "largest_difference": worst, "limit": GATE},
              "clearance_gate": {"rule": an.clearance_label.__doc__, "applied": not NO_CLEARANCE_GATE, "labels": labels},
              "windows": {}}
    out_path = OUT / "scores.result.json"
    for horizon, (a, b) in an.HORIZONS.items():
        block = horizon.startswith("B")
        bad = sorted(n for n in an.REPLICAS if labels.get(n, {}).get(horizon) == "incomplete")
        warned = sorted(n for n in an.REPLICAS if labels.get(n, {}).get(horizon) == "contact_warning")
        unknown = sorted(n for n in an.REPLICAS if labels.get(n, {}).get(horizon, "not_measured") == "not_measured")
        status = "not_measured" if unknown else "incomplete" if bad else "contact_warning" if warned else "clean"
        entry = {"frames": [a, b], "clearance": {"status": status, "incomplete_replicas": bad, "contact_warning_replicas": warned,
                                                 "not_measured_replicas": unknown}, "choices": {}}
        if bad and not NO_CLEARANCE_GATE:
            entry["layer_b"] = "incomplete"
            entry["because"] = (f"{', '.join(bad)} come within {an.CLEAR_CUTOFF_NM} nm of their own periodic image somewhere in this window, so the registered "
                                "clearance rule makes this window incomplete for Layer B: the six replicas are scored together, and a floor that mixes a "
                                "replica interacting with its own image is not a same-state floor. Not scored, and not a zero.")
            result["windows"][horizon] = entry
            print(f"{horizon:5s} Layer B incomplete: {', '.join(bad)} under {an.CLEAR_CUTOFF_NM} nm", flush=True)
            write(out_path, result)
            continue
        trajectories = {an.label(n): backbones[n][a:b] for n in an.REPLICAS}
        choices = {k: an.choices_for(t, backbone, mf, with_seeds_zero_to_four=not block) for k, t in trajectories.items()}
        names = ["P1"] if block else list(next(iter(choices.values())))
        entry["layer_b"] = "scored" + ("" if status == "clean" else f" ({status})")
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
                rows.append({"horizon": horizon, "choice": name, "measure": m, "clearance": entry["clearance"]["status"],
                             "same_mean_open": f["same_mean_open"], "same_mean_closed": f["same_mean_closed"],
                             "same_mean": f["same_mean"], "between_mean": f["between_mean"], "ratio": f["ratio"], "pair_auc": f["pair_auc"], "residue_auc": f["residue_auc"],
                             "held_out": h["score"], "held_out_min": h["min"], "held_out_max": h["max"], "chance_flip": c["chance_flip"]})
    with open(OUT / "scores.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        for r in rows:
            writer.writerow({k: (f"{v:.8g}" if isinstance(v, float) else v) for k, v in r.items()})
    print(f"wrote {(OUT / 'scores.csv')} ({len(rows)} rows); done in {time.time() - began:.0f} s")
    return 0


def report() -> int:
    """Difference 5: one command for the tables, the prediction ledger and the figures, against the same output directory."""
    module = load_module("e12b_report", HERE / "report.py")
    return module.main(out=OUT, test_only=STANDIN)


def main(argv=None) -> int:
    global STANDIN, NO_CLEARANCE_GATE, FORCE, VERIFY, OUT
    argv = list(argv if argv is not None else sys.argv[1:])
    STANDIN = "--standin" in argv
    NO_CLEARANCE_GATE = "--no-clearance-gate" in argv
    FORCE = "--force" in argv
    VERIFY = "--verify" in argv
    words = list(argv)
    if "--out" in words:
        at = words.index("--out")
        if at + 1 >= len(words):
            raise SystemExit("--out needs a directory")
        OUT = Path(words[at + 1]).resolve()
        if OUT == (PROJECT / "results" / NAME).resolve():
            raise SystemExit(f"--out must not be results/{NAME}: it is for a scratch directory, and what it writes is marked test_only")
        OUT.mkdir(parents=True, exist_ok=True)
        del words[at:at + 2]
    if STANDIN and OUT == PROJECT / "results" / NAME:
        raise SystemExit("--standin needs --out: a stand-in never writes into this experiment's results")
    paths()
    stages = {"freeze": freeze, "check": check, "extract": extract, "clearance": clearance, "physical": physical,
              "freezedata": freeze_data, "score": score, "report": report}
    command = ([a for a in words if not a.startswith("--")] or [""])[0]
    return stages.get(command, lambda: print(__doc__) or 2)()


if __name__ == "__main__":
    sys.exit(main())
