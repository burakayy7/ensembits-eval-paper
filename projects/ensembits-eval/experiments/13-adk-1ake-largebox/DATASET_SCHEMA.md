# What experiment 12b writes, and how to read it

**Draft, 2026-12-27. Nothing has run yet**: no instance has been launched, so no file described here exists. This is the promise the
runner (`md/run_explicit.py`) is written to keep, and `dataset_io_test.py` plus the instance's own bench-stage self-test
(`extras_selftest`) are what check that it keeps it. Sizes are **estimated** from the atom counts and the registered lengths; they are
marked where they appear.

This experiment runs apo adenylate kinase (1AKE chain A, Ap5A and the crystal waters removed) in explicit TIP3P water, three replicas of
70 ns, and it keeps enough per frame that the trajectories can be a dataset and not only the input of this experiment's own scoring.
README.md is the experiment; this file is the format.

## The shape of it

One directory per replica (`1AKE_r1`, `1AKE_r2`, `1AKE_r3`), tarred uncompressed as `<replica>.tar` and uploaded to
`s3://<bucket>/exp12/12b/<replica>.tar`. Inside a tar every path is `<replica>/<file>`. Production runs in **70 segments of 1 ns**, and
`NNNN` in a file name is the segment number, `0001` to `0070`. Frame *i* (0-based) of segment *k* is production time
`(k - 1) * 1000 + (i + 1) * 10` picoseconds; frame 0 of the whole run is at 10 ps, not 0 ps, and `frame0.pdb` (t = 0, the end of the
equilibration) is a separate file and not one of the 7,000 frames.

| file | one per | what is in it | shape and units | size per replica (estimated) |
|---|---|---|---|---|
| `seg_NNNN.dcd` | segment | **protein positions**, all 3,341 atoms including hydrogens, every 10 ps, with the frame's own box vectors | DCD, 100 frames of 3,341 atoms, nm (DCD stores Å; a reader converts) | 0.28 GB |
| `seg_NNNN.tsv` | segment | per-frame metrics: `stage`, `t_ps`, `k_restraint`, `rmsd_4ake_A`, `rmsd_1ake_A`, `rg_ca_A`, `T_K`, `potential_kJ_mol`, `volume_nm3` | tab-separated, 100 rows and a header | under 1 MB |
| `extra_NNNN.npz` | segment | **protein velocities and forces** and the two energies, at **every** 10 ps frame | see "extra_NNNN.npz" below | 0.56 GB |
| `full_NNNN.dcd` | segment | **full-system positions** — protein, water and ions — every 100 ps, with box vectors | DCD, 10 frames of 49,302 atoms | 0.41 GB |
| `full_NNNN.npz` | segment | **full-system velocities and forces** at the same frames as `full_NNNN.dcd` | see "full_NNNN.npz" below | 0.83 GB |
| `ckpt_NNNN.chk` | segment | OpenMM checkpoint at the **end** of segment NNNN: positions, velocities and the random state of the integrator and the barostat. `ckpt_0000.chk` is the end of the equilibration | OpenMM binary | 0.61 GB (71 files of about 8.6 MB) |
| `system.xml`, `integrator.xml` | replica | the serialised `System` (every force, every parameter, every constraint) and `Integrator` | OpenMM `XmlSerializer` | about 12.5 MB |
| `protein_topology.pdb` | replica | the protein topology and start positions in the atom order the protein files use | PDB | under 1 MB |
| `frame0.pdb` | replica | the structure at the end of the equilibration, t = 0 of production | PDB, 3,341 atoms | under 1 MB |
| `log_equil.tsv` | replica | the 160 ps equilibration, one row a picosecond, the columns of `seg_NNNN.tsv` | tab-separated, 161 rows | under 1 MB |
| `clearance.tsv` | replica | the live periodic-image clearance: `t_ps`, `clearance_nm`, `box_edge_nm`, `protein_diameter_nm`, `shift_range`, `shifts_examined`, `seconds` | tab-separated, about 700 rows | under 1 MB |
| `status.json` | replica | the stage, the segments done, the wall clock of each, the SHA-256 of **every** per-segment file, the clearance minima and the run's metadata | JSON | under 1 MB |

**About 2.7 GB per replica and about 8.1 GB for the three** (estimated: the four trajectory rows from the atom counts above, the
checkpoint row calibrated from experiment 12's measured tars at 0.166 to 0.182 KB an atom, the serialised system measured by the
independent reviewer). On the instance the peak is about **16.2 GB** — three replica directories and three tars at once, before the last
upload finishes — against a **150 GB** volume with about 98 GB free. (It was 75 GB until 2026-12-28, when attempt 1 measured only
**22.77 GB** free of it — the AMI occupies about 52 GB — and the runner's free-space gate stopped the run at exit 9 after two minutes, for
about $0.07; README.md, "Changes after this was frozen", has the account.) The gate (`--min-free-gb`, default 25 GB) still checks the figure
at the bench stage and still aborts rather than assume. Beside the tars, in the same S3
prefix: `bench.json` (the gate, including `disk_free_gb`, `extras_selftest` and the measured `extras_overhead_fraction`), `summary.json`
(every replica's tar size, SHA-256 and the free space after its upload), `run.log`, `bootstrap.log`, `clearance_<replica>.tsv` and
`s3_probe.txt`.

## `extra_NNNN.npz` — the protein, every frame

Uncompressed `np.savez`, so `numpy` alone reads it. `np.load(path)` gives six arrays; `F` = 100 frames a segment, `Np` = 3,341.

| key | dtype | shape | unit |
|---|---|---|---|
| `t_ps` | float64 | (F,) | picoseconds of production, the same `t_ps` as `seg_NNNN.tsv` |
| `box_vectors_nm` | float64 | (F, 3, 3) | nm; row 0 is **a**, row 1 **b**, row 2 **c** |
| `potential_kj_mol` | float64 | (F,) | kJ/mol, the whole system |
| `kinetic_kj_mol` | float64 | (F,) | kJ/mol (read the note on velocities below) |
| `protein_velocities_nm_ps` | float32 | (F, Np, 3) | nm/ps |
| `protein_forces_kj_mol_nm` | float32 | (F, Np, 3) | kJ/mol/nm |

## `full_NNNN.npz` — every atom, every 100 ps

| key | dtype | shape | unit |
|---|---|---|---|
| `t_ps` | float64 | (Ff,) | picoseconds; `Ff` = 10 a segment at `--full-frame-ps` 100 |
| `box_vectors_nm` | float64 | (Ff, 3, 3) | nm |
| `velocities_nm_ps` | float32 | (Ff, N, 3) | nm/ps; `N` = 49,302, every atom |
| `forces_kj_mol_nm` | float32 | (Ff, N, 3) | kJ/mol/nm |

Positions of those same frames are in `full_NNNN.dcd`, frame for frame and in the same order.

## Atom order

One order everywhere: the order of `data/13-adk-1ake-largebox/systems/1AKE_solvated.pdb`, which is also the order of the `System` in
`system.xml` and of `full_NNNN.dcd`. **The 3,341 protein atoms come first**, then 15,291 waters, then 46 Na and 42 Cl. The protein files
(`seg_NNNN.dcd`, `protein_velocities_nm_ps`, `protein_forces_kj_mol_nm`, `protein_topology.pdb`, `frame0.pdb`) are exactly those first
3,341 atoms, in that order; the runner asserts it at build time and the bench-stage self-test checks the atom counts of both DCD files.
So `full_NNNN.npz["velocities_nm_ps"][:, :3341]` and `extra_NNNN.npz["protein_velocities_nm_ps"]` index the same atoms.

## Four things to know before using it

**The velocities are half-step velocities.** `LangevinMiddleIntegrator` implements the LFMiddle discretization: positions are reported
at integer steps and velocities at the half step between them. A kinetic energy computed from `protein_velocities_nm_ps` (or from
`velocities_nm_ps`) is therefore not the instantaneous kinetic energy at the position frame, and `kinetic_kj_mol` — which is OpenMM's
own, from the same half-step velocities — is the same quantity, not a correction of it. This is also one of the two untested candidate
causes of the +0.3% mean kinetic temperature that README.md discloses; **nothing here claims it is the cause.** For anything that needs
velocities at the integer step, resample from a checkpoint; for a thermostatted ensemble average it does not matter much, but say which
you used.

**Coordinates are as OpenMM reports them, and they are not wrapped.** `enforcePeriodicBox` is never set, so a molecule is whole and a
protein may sit outside the primary cell. Each frame carries its own box vectors (NPT changes them), so use the frame's own vectors and
not a single cell for the run. The live clearance monitor refuses to measure at all if two consecutive Cα atoms come out more than 1.0 nm
apart, which is the check that these positions are not wrapped.

**Consecutive frames are not independent samples.** Three 70 ns trajectories at 10 ps spacing are three correlated walks, not 21,000
draws. Split by **replica** or by **time block**, never by frame: a random frame split leaks the neighbouring frame into both halves.
The three replicas share one solvated start and consecutive seeds (1401, 1402, 1403), so they are not fully independent either; what
separates them is three 160 ps restrained equilibrations and the thermostat's random stream.

**A checkpoint is not portable.** `ckpt_NNNN.chk` is OpenMM's binary checkpoint, and OpenMM only guarantees it can be reloaded by the
same OpenMM version on the same platform and hardware (here: OpenMM 8.6.1, CUDA, mixed precision, one NVIDIA L4). Treat it as an exact
restart point for a rerun of this setup, not as an archival format. `system.xml` and `integrator.xml` **are** portable, and together
with `1AKE_solvated.pdb` they rebuild the setup anywhere.

## What is not saved, and what that would have cost

* **Full-system positions at every 10 ps** rather than every 100 ps: about **4 GB more per replica** (estimated), 12 GB more in all, which
  would take the peak on disk past the free-space gate's 25 GB and would need that gate's figure raised with it. Not chosen;
  `--full-frame-ps 10` would do it, and the decision is open until the freeze.
* **Solvent positions, velocities and forces between the 100 ps frames** — the same choice read the other way round.
* **Anything from experiment 12's 4AKE replicas but the protein positions every 10 ps.** Those three replicas ran on 2026-12-26, before
  any of this existed: they have no velocities, no forces, no full-system frames and only their last two checkpoints. The merged set of
  this experiment is therefore **asymmetric as a dataset** — 1AKE has the extras and 4AKE does not. Re-running 4AKE in the same box with
  the extras would cost about **$12 more** (estimated; README.md, "Where it sits", decision 3) and was not chosen.
* **The trajectory of the equilibration.** `log_equil.tsv` has its metrics every picosecond, but no frames: the 160 ps equilibration is
  restrained and is not production.

## Provenance, and what pins it

Every replica's tar carries what is needed to say where it came from: `status.json` names the seed, the time step, the frame and segment
lengths, the clearance settings and the platform (OpenMM version, CUDA, precision, device name); `system.xml` and `integrator.xml` are
the exact objects that were integrated; `protein_topology.pdb` and `frame0.pdb` are the structures. Outside the tar, in this repository:
`data/13-adk-1ake-largebox/systems/systems.json` records the input PDB and its SHA-256 (`data/inputs/1ake.pdb`,
`651e952f55f1317f...`), the force field files (`amber14/protein.ff14SB.xml`, `amber14/tip3p.xml`), the water model, the salt and the box;
`results/13-adk-1ake-largebox/stage1_files.sha256` has the SHA-256 of every file of this experiment; and `preregistered.json`, written by
`run.py freeze` before the launch, pins the README, the code and the five system files by hash. `env/requirements-md.txt` pins
`openmm[cuda12]==8.6.1` and `numpy==2.4.6`, which is what fixes the physics — not the AMI, whose id and date `aws/last_launch.json`
records anyway.

## Reading a replica, start to finish

```python
import json, tarfile, numpy as np                     # mdtraj (or MDAnalysis) for the DCD files

with tarfile.open("1AKE_r1.tar") as tar:
    tar.extractall("where/you/want")                  # about 2.7 GB (estimated)

status = json.load(open("where/you/want/1AKE_r1/status.json"))
assert status["stage"] == "complete" and status["segments_done"] == 70
assert not status.get("extras_failed"), status["extras_failed"]   # a segment whose extras failed is named here

with np.load("where/you/want/1AKE_r1/extra_0001.npz") as data:
    t = data["t_ps"]                                  # 10, 20, ... 1000
    v = data["protein_velocities_nm_ps"]              # (100, 3341, 3) nm/ps, half-step (see above)
    f = data["protein_forces_kj_mol_nm"]              # (100, 3341, 3) kJ/mol/nm
    box = data["box_vectors_nm"]                      # (100, 3, 3) nm, this frame's own cell
```

The SHA-256 of every per-segment file is in `status.json` under `segment_sha256`, keyed by file name, and the SHA-256 of each tar is in
`summary.json` (S3 verified it on upload and the checklist re-checks it after the download). A file whose hash does not match is not
this dataset.

## If something is missing

The dataset writers are **fail-soft in production**: if one fails, the failure is logged as `EXTRAS_FAILED seg N: <reason>`, recorded
under `status["extras_failed"]` (and `extras_setup_failed` for `system.xml` and friends) and repeated in `summary.json`, and the run
goes on — the protein frames, the metrics, the checkpoints, the clearance gate and the box gate keep their own semantics, so a dataset
problem never costs the experiment its answer. They are **fail-hard at the bench stage**: `extras_selftest` writes three
production-like frames with these same functions on the real system, reads them back and checks the shapes, the atom counts and
finiteness; if that fails the run stops at the gate with `bench.json` carrying `extras_selftest: false` and the reason, exit code 8,
before a single production hour. So an absent `extra_*.npz` or `full_*.npz` always has a named reason somewhere, and silence is not one
of the ways it can go wrong.

One case is worth stating on its own, because it is the expected one rather than a failure: **a segment that the clearance monitor or
an error stopped part-way has no npz files**. The two npz of a segment are written when the segment completes, so a replica that ends
at `FLAG_PBC` (clearance under 1.0 nm) or at a fatal error leaves its last, unfinished segment as `seg_NNNN.dcd.part` and
`full_NNNN.dcd.part` — flushed and readable, and kept in `flagged_<replica>.tar` or `partial_<replica>.tar` — and **no**
`extra_NNNN.npz` or `full_NNNN.npz` for that one segment. `status.json` says `FLAG_PBC` or names the error, and every completed segment
before it has its full set. In the 9.00 nm box a clearance flag would need a conformation larger than any ever measured for this
protein (README.md), so this is a path that exists rather than one that is expected to be taken.
