"""Experiment 12: turn the six downloaded replicas into a dataset that other tools can read, the way MD datasets are usually shipped.

    .venvs/ensembits-eval/bin/python -I experiments/12-adk-explicit-validation/package_dataset.py

Reads `data/12-adk-explicit-validation/frames/raw/<name>.d/<name>/` (the unpacked, hash-verified tars from the instance) and writes
`data/12-adk-explicit-validation/dataset/`:

    <name>.pdb              the protein at the end of the equilibration (t = 0 of production), with the periodic box in CRYST1: the topology
    <name>.xtc              the 7,000 production frames, 10 ps apart (t = 10 ... 70,000 ps), protein only, box per frame, one file per replica
    <name>_frames.tsv       one row per frame: frame, t_ps, RMSD to 4AKE and 1AKE (A), radius of gyration (A), T, potential energy, box volume
    <name>_equilibration.tsv  the 160 ps of equilibration, one row per ps (for completeness; not part of the production frames)
    restart/<name>_final.chk   OpenMM checkpoint of the whole solvated system at 70 ns (positions, velocities, box); same OpenMM version to load
    systems/                the solvated start of each state (what was run) and its box
    manifest.json           SHA-256 and size of every file, and where the numbers came from
    DATACARD.md             what is in it, what is not, and how to read it

XTC keeps coordinates to 0.001 nm (0.01 A); the lossless float32 frames are the DCD segments in `frames/raw/`. The script checks the XTC against
the DCD frame by frame and refuses if they differ by more than the XTC's own rounding. Nothing here is scored.
"""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
FRAMES = PROJECT / "data" / "12-adk-explicit-validation" / "frames"
RAW = FRAMES / "raw"
SYSTEMS = PROJECT / "data" / "12-adk-explicit-validation" / "systems"
OUT = PROJECT / "data" / "12-adk-explicit-validation" / "dataset"
ORDER = ("4AKE_r1", "4AKE_r2", "4AKE_r3", "1AKE_r1", "1AKE_r2", "1AKE_r3")
BUNDLE_SHA256 = "1dfad86ed34a8832d8845c17139085718e4e40816aaa7f824f2e9e00c5f8541a"      # the bundle the instance ran (launch.sh output)
NM_TOLERANCE = 6e-4                                                                    # XTC stores 0.001 nm: half a unit plus float error


def sha(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> int:
    import mdtraj as md

    if OUT.exists() and any(OUT.iterdir()):
        raise SystemExit(f"{OUT} is not empty; remove it first (it is derived data, the tars are the record)")
    (OUT / "restart").mkdir(parents=True, exist_ok=True)
    (OUT / "systems").mkdir(parents=True, exist_ok=True)
    summary = json.loads((FRAMES / "final" / "summary.json").read_text())
    files, per_replica = {}, {}

    for name in ORDER:
        source = RAW / f"{name}.d" / name
        segments = sorted(source.glob("seg_*.dcd"))
        tables = sorted(source.glob("seg_*.tsv"))
        if len(segments) != 70 or len(tables) != 70:
            raise SystemExit(f"{name}: {len(segments)} DCD and {len(tables)} TSV segments, not 70")
        rows = []
        for table in tables:
            rows += list(csv.DictReader(open(table, newline=""), delimiter="\t"))
        times = np.array([float(r["t_ps"]) for r in rows])
        if len(rows) != 7000 or not np.allclose(np.diff(times), 10.0) or times[0] != 10.0 or times[-1] != 70000.0:
            raise SystemExit(f"{name}: the per-frame table is not 7,000 rows from 10 to 70,000 ps in steps of 10")
        trajectory = md.load([str(s) for s in segments], top=str(source / "frame0.pdb"))
        if trajectory.n_frames != 7000 or trajectory.n_atoms != 3341 or trajectory.n_residues != 214:
            raise SystemExit(f"{name}: {trajectory.n_frames} frames, {trajectory.n_atoms} atoms, {trajectory.n_residues} residues")
        if trajectory.unitcell_lengths is None or not np.isfinite(trajectory.xyz).all():
            raise SystemExit(f"{name}: no box, or a non-finite coordinate")
        trajectory.time = times                                  # the DCD segments restart their clock; the table has the real one

        shutil.copy2(source / "frame0.pdb", OUT / f"{name}.pdb")
        trajectory.save_xtc(str(OUT / f"{name}.xtc"))
        back = md.load(str(OUT / f"{name}.xtc"), top=str(OUT / f"{name}.pdb"))
        worst = float(np.abs(back.xyz - trajectory.xyz).max())
        if back.n_frames != 7000 or worst > NM_TOLERANCE:
            raise SystemExit(f"{name}: the XTC differs from the DCD by {worst:.2e} nm over {back.n_frames} frames")
        if not np.allclose(back.time, times):
            raise SystemExit(f"{name}: the XTC time axis is not the table's")

        with open(OUT / f"{name}_frames.tsv", "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            keep = ("t_ps", "rmsd_4ake_A", "rmsd_1ake_A", "rg_ca_A", "T_K", "potential_kJ_mol", "volume_nm3")
            writer.writerow(("frame",) + keep)
            for index, row in enumerate(rows, start=1):
                writer.writerow((index,) + tuple(row[k] for k in keep))
        shutil.copy2(source / "log_equil.tsv", OUT / f"{name}_equilibration.tsv")
        shutil.copy2(source / "ckpt_0070.chk", OUT / "restart" / f"{name}_final.chk")
        per_replica[name] = {"frames": 7000, "atoms": 3341, "residues": 214, "xtc_vs_dcd_worst_nm": worst,
                             "box_edge_nm_first_last": [float(trajectory.unitcell_lengths[0, 0]), float(trajectory.unitcell_lengths[-1, 0])],
                             "tar_sha256": summary["replicas"][name]["tar_sha256"], "wall_s_on_instance": summary["replicas"][name]["wall_s"]}
        print(f"{name}: 7000 frames, XTC vs DCD worst {worst:.1e} nm, box {per_replica[name]['box_edge_nm_first_last']}", flush=True)

    for state in ("4AKE", "1AKE"):
        for suffix in ("_solvated.pdb", "_box.json"):
            shutil.copy2(SYSTEMS / f"{state}{suffix}", OUT / "systems" / f"{state}{suffix}")
    shutil.copy2(SYSTEMS / "systems.json", OUT / "systems" / "systems.json")
    shutil.copy2(FRAMES / "final" / "bench.json", OUT / "bench.json")
    shutil.copy2(FRAMES / "final" / "summary.json", OUT / "run_summary.json")
    shutil.copy2(HERE / "md" / "run_explicit.py", OUT / "run_explicit.py")

    (OUT / "DATACARD.md").write_text(DATACARD)
    manifest = {"experiment": "12-adk-explicit-validation",
                "readme_sha256_above_the_changes_heading": json.loads((HERE / "preregistered.json").read_text())["readme_sha256_above_the_changes_heading"],
                "runner_sha256": sha(HERE / "md" / "run_explicit.py"), "bundle_sha256_on_the_instance": BUNDLE_SHA256,
                "engine": {"openmm": "8.6.1", "platform": "CUDA", "precision": "mixed", "gpu": "NVIDIA L4 (g6.xlarge, On-Demand, us-east-1)"},
                "replicas": per_replica,
                "files": {str(p.relative_to(OUT)): {"sha256": sha(p), "bytes": p.stat().st_size}
                          for p in sorted(OUT.rglob("*")) if p.is_file()}}
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    total = sum(v["bytes"] for v in manifest["files"].values())
    print(f"wrote {len(manifest['files'])} files, {total / 1e6:.0f} MB, to {OUT.relative_to(PROJECT)}")
    return 0


DATACARD = """# AdK in explicit solvent: 4AKE and 1AKE, three replicas of 70 ns each

Adenylate kinase (*E. coli*, chain A, 214 residues). **4AKE** is the open crystal state, **1AKE** the closed one (its inhibitor Ap5A removed, so this is the *apo* closed
state). Each state was simulated three times, 70 ns per replica, 420 ns in all, in explicit TIP3P water.

## What is saved

| per replica (`4AKE_r1` ... `1AKE_r3`) | |
|---|---|
| `<name>.pdb` | the protein at the end of the 160 ps equilibration (production t = 0), 3,341 atoms with hydrogens, box in `CRYST1`. **Use it as the topology for the XTC.** |
| `<name>.xtc` | **7,000 conformations**, one every **10 ps**, from t = 10 ps to t = 70,000 ps. Protein only. The periodic box of every frame is stored. |
| `<name>_frames.tsv` | one row per XTC frame: Calpha RMSD to the 4AKE and the 1AKE crystals (A, superposed on all 214 Calpha), Calpha radius of gyration (A), temperature (K), potential energy (kJ/mol), box volume (nm^3) |
| `<name>_equilibration.tsv` | the equilibration, one row per ps, with the restraint constant that was applied |
| `restart/<name>_final.chk` | OpenMM checkpoint of the whole solvated system at 70 ns, with velocities; loads only in OpenMM 8.6.x with the matching system |

Shared: `systems/` (the solvated start of each state, its box vectors and `systems.json` with their hashes), `bench.json` (the speed and 4 fs stability gate, measured on the GPU),
`run_summary.json`, `run_explicit.py` (the exact runner), `manifest.json` (SHA-256 of every file).

## What is NOT saved

* **Water and ions.** Only the protein was written during the run. The solvated start and the final checkpoint are the only places the solvent is.
* **Velocities and forces** along the trajectory (only in the final checkpoint). **Frames closer than 10 ps** apart. **Anything before t = 10 ps** except the start structure and the equilibration table.
* **A ligand.** There is none in either state.

## How it was made

OpenMM 8.6.1, CUDA mixed precision. amber14 ff14SB protein with TIP3P (`amber14/protein.ff14SB.xml`, `amber14/tip3p.xml`), rhombic-dodecahedron box with 1.0 nm padding, 150 mM NaCl plus
neutralising ions, 310 K (LangevinMiddle, 1/ps), 1 bar (Monte Carlo barostat, every 25 steps), PME, bonds to hydrogen constrained, hydrogen mass repartitioned to 4 amu, **4 fs** step.
Equilibration 160 ps with a heavy-atom restraint stepped down and then released. Seeds 1201-1203 (4AKE) and 1301-1303 (1AKE). One solvated start per state, so replicas differ in velocities
and thermostat noise, not in start. 4AKE: 37,202 atoms in the box; 1AKE: 19,959. Pre-registered in `README.md` of the experiment (hash in `manifest.json`).

## Read this before using the frames

* **The first ~0.2 ns of each replica is still relaxing after the restraint was released.** It is kept; drop it if you want an equilibrated ensemble.
* **The closed state is the apo state.** In the 1AKE crystal the closed form is held by Ap5A, which is not here. A closed-state replica that opens is physics of this model, not an error in the file.
* **Frames are not centred or aligned**; the protein can sit anywhere in its box and is whole (not wrapped). Align before comparing coordinates.
* The XTC rounds coordinates to 0.001 nm (checked against the lossless DCD frame by frame, `manifest.json`). 70 ns of three replicas samples neither the full open-closed transition nor a
  converged equilibrium; read the time series, not only the average.
"""


if __name__ == "__main__":
    sys.exit(main())
