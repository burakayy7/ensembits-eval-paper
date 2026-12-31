#!/usr/bin/env python3
"""Experiment 12b (folder 13-adk-1ake-largebox): explicit-solvent adenylate kinase, apo 1AKE (closed) only, three replicas, 70 ns each,
in a box large enough for the open state.

This is experiment 12's `md/run_explicit.py` with the smallest changes that the rerun needs. **Every physical setting is identical** to
experiment 12's 4AKE runs (force field, water, salt, temperature, thermostat and its friction, barostat and its interval, PME and its
cutoff and tolerance, constraints, hydrogen mass, time step, equilibration schedule, frame spacing, segment length) -- the +1 K offset of
experiment 12's mean kinetic temperature is disclosed there and is **not** changed here, because a run with a different integrator setting
could not be merged with experiment 12's 4AKE frames. `physics_parity.py` beside this file proves the two systems and integrators are
built the same, and `results/13-adk-1ake-largebox/runner_diff_vs_exp12.txt` is the line-by-line diff.

What is new, and why:
  * **one state**, 1AKE, three replicas in order r1, r2, r3, seeds 1401/1402/1403 (new system, new experiment, new documented seeds);
  * a **live periodic-image clearance monitor** (`clearance.tsv`, `--clearance-ps`), because experiment 12 found out only afterwards that
    its 1AKE box was too small: the protein touched its own image from about 5 ns on and every claim past that point had to be withdrawn.
    It warns below `--pbc-warn-nm` and **flags and stops the replica below `--pbc-abort-nm`** (the runner's own nonbonded cutoff), so that
    the instance does not spend hours on a contaminated replica;
  * a **box gate** straight after the equilibration: the equilibrated box edge must be at least `--box-gate-min-edge-nm` (8.75 nm, the size
    this experiment is designed around), or the replica does not start production;
  * a **free-space gate** at the bench stage (`--min-free-gb`, 25 GB): the volume must have room for what this run writes -- about 2.7 GB a
    replica plus its tar, about 16.2 GB at once (estimated) -- or production does not start (exit 9). Experiment 12 never measured the AMI's
    own free share of the volume, so this is checked rather than assumed, and the figure it saw is recorded in `bench.json` and after
    every upload in `summary.json`;
  * **the dataset outputs** (`--full-frame-ps`, `--no-extras-npz`), new on 2026-12-27 because these frames are also meant to be a training
    set: every checkpoint is kept, full-system positions go to `full_NNNN.dcd` and full-system velocities and forces to `full_NNNN.npz`
    every `--full-frame-ps`, the protein's velocities, forces and energies go to `extra_NNNN.npz` at every frame, and `system.xml`,
    `integrator.xml` and `protein_topology.pdb` are written once per replica. **Output only**: no force, step, seed, thermostat, barostat
    or box changes, which is why `physics_parity.py` is still EQUAL. The writers are fail-soft in production (a failure is logged as
    `EXTRAS_FAILED`, recorded in `status.json` and `summary.json`, and the run continues) and fail-hard at the bench stage, where
    `extras_selftest` exercises the same writers on the real system before any production hour and exits 8 if they do not hold up;
  * the budget is `--budget-usd` 15 for `--total-ns` 210, at the all-in hourly rate (instance + EBS + IPv4; S3 is the flat `--overhead-usd`),
    and the gate's projection divides its own timed speed by `--gate-to-production` (1.05) before costing the run, because a gate window
    reads faster than production sustains (experiment 12 measured 534.7/508.34 = 1.052 for 4AKE and 859.6/829.54 = 1.036 for 1AKE).

    run_explicit.py all     --systems DIR --out DIR [--s3-bucket B --s3-prefix P] [--terminate-on-exit]
    run_explicit.py bench   ...   the 5-minute throughput and 4 fs sanity gate, then stop
    run_explicit.py produce ...   the interleaved production, no gate

What it does, in order (README.md of this experiment is the specification; this file does not change it):

  bench   For 1AKE: the full equilibration, then a timed 4 fs window (mixed precision on CUDA), then 10 ps at 2 fs, 10 at 4 fs, 10 at 4 fs
          and 10 at 2 fs from the same state to compare mean temperature and mean potential energy. real_total_cost is computed with
          **the one formula this experiment uses everywhere** (`cost_plan.py` is the same arithmetic):

              production_speed = ns_per_day_4fs_timed / gate_to_production
              cost = (total_ns / production_speed * 24 + overhead_hours) * (hourly_rate + extras) + overhead_usd

          and **the run is abandoned, logs uploaded and the machine switched off when it exceeds the budget or when 4 fs is not stable**.
          If the box gate stops the benchmark replica's equilibration, `bench.json` is still written and uploaded, with `passes: false` and
          the box gate's own numbers, before the run stops.
  produce For each replica in the order given (default 1AKE_r1, 1AKE_r2, 1AKE_r3): minimise, heat, a heavy-atom-restrained equilibration
          released in steps, the box gate, then 70 ns of production at 4 fs in segments of 1 ns. Each segment is a protein-only DCD of 100
          frames (every 10 ps), a metrics file (RMSD to both crystals, radius of gyration, temperature, energy, volume, one line per frame)
          and a checkpoint. The image clearance is measured every 100 ps and at the end of every segment. A finished replica is tarred,
          uploaded with a SHA-256 the server verifies, read back with `head-object` and compared, and only then is the next replica started.

Resume: a replica's `status.json` names the last complete segment N; `ckpt_NNNN.chk` is the state at its end. A segment is complete only
when its DCD has been renamed from `.part`, its metrics written, its checkpoint renamed into place and `status.json` rewritten, in that
order. Anything past N is deleted on restart, by one index rule over `seg_*`, `ckpt_*`, `full_*` and `extra_*` (`Replica.stale_candidates`),
so a resumed replica never keeps a half-written or stale file. Equilibration is not resumed: an interrupted one starts again from the
solvated start.
A replica stopped by the clearance monitor or the box gate is **not** resumed: its status says FLAG_PBC or FLAG_BOX and the run ends.

Spot is not supported on purpose (the account's Spot quota is zero): there is no checkpoint sync to S3, so a reclaimed instance loses
the replica in progress. Finished replicas are already in S3.

Test hooks, environment variables only used by the tests in this repository: RUNNER_SHUTDOWN_CMD, RUNNER_DEADMAN_CMD, RUNNER_TEST_IGNORE_STABILITY, and the
option --fail-after-segment.
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import json
import math
import os
import platform as pyplatform
import shutil
import struct
import subprocess
import sys
import tarfile
import time
import traceback
from pathlib import Path

import numpy as np
import openmm
from openmm import app, unit

# ----------------------------------------------------------------------------------------------------------------- constants
FF_FILES = ("amber14/protein.ff14SB.xml", "amber14/tip3p.xml")
TEMPERATURE_K = 310.0
PRESSURE_BAR = 1.0
FRICTION_PER_PS = 1.0
CUTOFF_NM = 1.0
EWALD_TOLERANCE = 5e-4
HYDROGEN_MASS_AMU = 4.0
BAROSTAT_EVERY = 25
SOLVENT_RESIDUES = ("HOH", "NA", "CL")
DEFAULT_ORDER = "1AKE_r1,1AKE_r2,1AKE_r3"
STATES = ("1AKE",)
# The equilibration, as (label, timestep fs, temperature K, restraint k kJ/mol/nm^2, picoseconds). k multiplies d^2, as in the platform's
# adapter. Heating at 2 fs from 50 K in a minimised box, then 4 fs, then the restraint released in steps and finally removed.
EQUIL_SCHEDULE = (
    ("heat50", 2.0, 50.0, 1000.0, 5.0), ("heat100", 2.0, 100.0, 1000.0, 5.0), ("heat150", 2.0, 150.0, 1000.0, 5.0),
    ("heat200", 2.0, 200.0, 1000.0, 5.0), ("heat250", 2.0, 250.0, 1000.0, 5.0), ("heat310", 2.0, 310.0, 1000.0, 5.0),
    ("hold1000", 4.0, 310.0, 1000.0, 50.0),
    ("release300", 4.0, 310.0, 300.0, 20.0), ("release100", 4.0, 310.0, 100.0, 20.0),
    ("release30", 4.0, 310.0, 30.0, 20.0), ("release10", 4.0, 310.0, 10.0, 20.0),
)
# The one S3 prefix this experiment may write to. Experiment 12's objects live beside it under `exp12/` and must never be touched; the
# instance role cannot be changed (its policy allows `exp12/*`), so 12b writes under `exp12/12b/` and the runner refuses anything else.
S3_PREFIX = "exp12/12b"
LOG = None


def log(message: str) -> None:
    line = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + " " + message
    print(line, flush=True)
    if LOG is not None:
        with open(LOG, "a") as handle:
            handle.write(line + "\n")


def fsync_path(path: Path) -> None:
    fd = os.open(str(path), os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def durable_replace(tmp: Path, final: Path) -> None:
    """Flush the file, rename it into place, flush the directory: after a power-class crash either the old file or the whole new one is there."""
    fsync_path(tmp)
    os.replace(tmp, final)
    fsync_path(final.parent)


def write_json(path: Path, obj) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1, sort_keys=True))
    durable_replace(tmp, path)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


class PBCFlag(Exception):
    """The protein came closer to its own periodic image than the nonbonded cutoff: this replica is contaminated and is not retried."""


class BoxGate(Exception):
    """The equilibrated box is too small for the diameter the open state is known to reach: production is not started."""


class ExtrasSelfTest(Exception):
    """The dataset writers (the full-system frames, the velocity and force arrays) failed their check on the real system at the bench
    stage, before any production hour was spent. The run stops: a dataset this experiment promises would otherwise be missing."""


class DiskFree(Exception):
    """The volume has less free space than the three replicas and their tars need. Raised at the bench stage, before the timed window
    and before the self-test writes anything, so that a run cannot spend twelve hours and then fail to write its last replica."""


def free_gb(path) -> float:
    """Free space on the filesystem holding `path`, in GB (10^9 bytes, the unit AWS prices volumes in). Its own function so that a test
    can monkeypatch `shutil.disk_usage` and exercise both sides of the gate without an OpenMM context."""
    return shutil.disk_usage(str(path)).free / 1e9


# ------------------------------------------------------------------------------------------- the dataset writers (output only)
# Everything in this block writes files. None of it touches a force, a step, a seed, a thermostat, a barostat or a box, which is why
# `physics_parity.py` stays EQUAL with these writers in place: the extras are output, not physics. They exist because the frames of
# this run are also meant to be a training dataset, not only the input of this experiment's own scoring.
def write_npz_durable(path: Path, **arrays) -> None:
    """`np.savez` (uncompressed, so a reader needs nothing but numpy) to `<path>.part`, fsynced, then renamed into place.

    Separate from its caller on purpose: a test can exercise it with synthetic arrays and no OpenMM context at all.
    """
    part = Path(str(path) + ".part")
    with open(part, "wb") as handle:
        np.savez(handle, **arrays)
        handle.flush()
        os.fsync(handle.fileno())
    durable_replace(part, path)


# The keys, dtypes and units of the two npz files. `DATASET_SCHEMA.md` in this folder is the long version of this table and
# `check_npz_file` below is the executable one. `n` is n_protein for `extra_NNNN.npz` and every atom for `full_NNNN.npz`.
EXTRA_KEYS = {
    "t_ps": ("float64", 1, "production time of each frame, picoseconds, the same t as seg_NNNN.tsv"),
    "box_vectors_nm": ("float64", 3, "the frame's own periodic box, nm, (frames, 3, 3), rows a, b, c"),
    "potential_kj_mol": ("float64", 1, "potential energy of the whole system, kJ/mol"),
    "kinetic_kj_mol": ("float64", 1, "kinetic energy, kJ/mol, from the integrator's half-step velocities (DATASET_SCHEMA.md)"),
    "protein_velocities_nm_ps": ("float32", 3, "protein-atom velocities, nm/ps, (frames, n_protein, 3), the atom order of seg_NNNN.dcd"),
    "protein_forces_kj_mol_nm": ("float32", 3, "protein-atom forces, kJ/mol/nm, (frames, n_protein, 3), the same atom order"),
}
FULL_KEYS = {
    "t_ps": ("float64", 1, "production time of each saved full-system frame, picoseconds"),
    "box_vectors_nm": ("float64", 3, "the frame's own periodic box, nm, (frames, 3, 3)"),
    "velocities_nm_ps": ("float32", 3, "every atom's velocity, nm/ps, (frames, atoms, 3), the order of 1AKE_solvated.pdb"),
    "forces_kj_mol_nm": ("float32", 3, "every atom's force, kJ/mol/nm, (frames, atoms, 3), the same order"),
}


def extra_arrays(t_ps, box_vectors_nm, potential_kj_mol, kinetic_kj_mol, velocities, forces) -> dict:
    """The arrays `extra_NNNN.npz` holds (protein atoms, every frame), with the dtypes the schema promises. Pure numpy."""
    return {"t_ps": np.asarray(t_ps, dtype=np.float64),
            "box_vectors_nm": np.asarray(box_vectors_nm, dtype=np.float64),
            "potential_kj_mol": np.asarray(potential_kj_mol, dtype=np.float64),
            "kinetic_kj_mol": np.asarray(kinetic_kj_mol, dtype=np.float64),
            "protein_velocities_nm_ps": np.asarray(velocities, dtype=np.float32),
            "protein_forces_kj_mol_nm": np.asarray(forces, dtype=np.float32)}


def full_arrays(t_ps, box_vectors_nm, velocities, forces) -> dict:
    """The arrays `full_NNNN.npz` holds (every atom, every full-system frame). Positions of the same frames are in `full_NNNN.dcd`."""
    return {"t_ps": np.asarray(t_ps, dtype=np.float64),
            "box_vectors_nm": np.asarray(box_vectors_nm, dtype=np.float64),
            "velocities_nm_ps": np.asarray(velocities, dtype=np.float32),
            "forces_kj_mol_nm": np.asarray(forces, dtype=np.float32)}


def read_dcd_header(path: Path) -> dict:
    """Frame and atom counts from a DCD's own header, with no third-party reader.

    The CHARMM layout `app.DCDFile` writes: a 4-byte record length, then `CORD` and twenty int32 of which the first is NSET (the
    frame count, which DCDFile seeks back and rewrites as models are added), that record's closing length, a title record, and a
    record holding NATOM.
    """
    with open(path, "rb") as handle:
        first = handle.read(4)
        if len(first) < 4:
            raise ValueError(f"{path.name}: shorter than a DCD header")
        header = handle.read(struct.unpack("<i", first)[0])
        if header[:4] != b"CORD":
            raise ValueError(f"{path.name}: not a DCD file (no CORD marker)")
        frames = struct.unpack("<i", header[4:8])[0]
        handle.read(4)                                                 # the control record's closing length
        handle.read(struct.unpack("<i", handle.read(4))[0])            # the title record
        handle.read(4)
        handle.read(4)                                                 # the length of the record that holds NATOM
        atoms = struct.unpack("<i", handle.read(4))[0]
    return {"frames": int(frames), "atoms": int(atoms)}


def check_npz_file(path: Path, schema: dict, frames: int, atoms: int) -> dict:
    """Read one of the npz files back and hold it against its schema: the keys, their dtypes, their shapes, and finiteness.

    Raises with a sentence naming what is wrong; returns the shapes it found, for the record. Used by the bench-stage self-test on
    the instance and by the local I/O tests, which is the point of it being a plain function over a file.
    """
    with np.load(path) as data:
        found = sorted(data.files)
        if found != sorted(schema):
            raise ValueError(f"{path.name}: keys {found} against the schema's {sorted(schema)}")
        shapes = {}
        for key, (dtype, rank, _) in schema.items():
            array = data[key]
            shapes[key] = list(array.shape)
            if array.dtype.name != dtype:
                raise ValueError(f"{path.name}: {key} is {array.dtype.name}, not {dtype}")
            if not np.isfinite(array).all():
                raise ValueError(f"{path.name}: {key} holds a non-finite value")
            want = [frames] if rank == 1 else ([frames, 3, 3] if key == "box_vectors_nm" else [frames, atoms, 3])
            if shapes[key] != want:
                raise ValueError(f"{path.name}: {key} has shape {shapes[key]}, not {want}")
    return shapes


# ----------------------------------------------------------------------------------------------------------------- geometry
def kabsch_rmsd(p: np.ndarray, q: np.ndarray) -> float:
    """RMSD of p onto q after the best rigid superposition, with no rotation matrix: from the singular values."""
    p0, q0 = p - p.mean(0), q - q.mean(0)
    u, s, vt = np.linalg.svd(p0.T @ q0)
    d = np.sign(np.linalg.det(u @ vt))
    e = (p0 ** 2).sum() + (q0 ** 2).sum() - 2.0 * (s[0] + s[1] + d * s[2])
    return float(math.sqrt(max(e, 0.0) / len(p)))


def radius_of_gyration(p: np.ndarray) -> float:
    p0 = p - p.mean(0)
    return float(math.sqrt((p0 ** 2).sum(1).mean()))


# ----------------------------------------------------------------------------------------------------------- periodic images
# The whole point of this experiment. `experiments/12-adk-explicit-validation/image_check.py` measures the same quantity after the fact with
# mdtraj and a scipy k-d tree over the 26 first-neighbour lattice shifts; this runner must stay standalone (numpy and openmm only), so the
# search is written out here, and it does not take the first-neighbour shortcut on trust: the shift range is derived from the box itself
# (any lattice shift n with |n.B| - diameter > best cannot hold a nearer pair, and |n.B| >= smallest singular value of B times |n|, so only
# |n| <= (best + diameter) / sigma_min has to be looked at). `clearance_monitor_test.py` checks the result against image_check.py's own
# numbers on experiment 12's frames and against an unpruned search over all 124 shifts of -2..2.
_HALF_FIRST = tuple((i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) > (0, 0, 0))
_BLOCK = 256                                   # rows of the pairwise distance block; 256 x 1,656 x 3 doubles is about 10 MB


def _pair_min(a: np.ndarray, b: np.ndarray, best: float) -> float:
    """The smallest distance between two point sets, in blocks, never worse than `best`."""
    limit = best * best
    for lo in range(0, len(a), _BLOCK):
        d2 = float((((a[lo:lo + _BLOCK, None, :] - b[None, :, :]) ** 2).sum(-1)).min())
        if d2 < limit:
            limit = d2
    return math.sqrt(limit)


def _pair_max(a: np.ndarray, b: np.ndarray, best: float) -> float:
    limit = best * best
    for lo in range(0, len(a), _BLOCK):
        d2 = float((((a[lo:lo + _BLOCK, None, :] - b[None, :, :]) ** 2).sum(-1)).max())
        if d2 > limit:
            limit = d2
    return math.sqrt(limit)


def heavy_diameter(x: np.ndarray) -> float:
    """The exact largest distance between two of the points. Two passes give a real pair distance `est`; the diameter can only be beaten by a
    pair with at least one point at `est`/2 or more from the centre, which is a handful of points, so the exact answer is cheap."""
    centre = x.mean(0)
    from_centre = ((x - centre) ** 2).sum(1)
    far = x[int(np.argmax(from_centre))]
    from_far = ((x - far) ** 2).sum(1)
    est = math.sqrt(float(from_far.max()))
    rim = x[np.sqrt(from_centre) >= est / 2.0]
    return _pair_max(rim, x, est) if len(rim) else est


def image_clearance(x: np.ndarray, box: np.ndarray, shift_range: int = 0) -> dict:
    """Shortest distance between a point and any point of any periodic image of the same (whole) point set.

    x: the protein's heavy atoms in nm, as the integrator keeps them (not wrapped, so the molecule is whole). box: the three lattice
    vectors as rows, in nm. shift_range: the tests force a range; 0 derives it from the box. Exact, not sampled.
    """
    x = np.ascontiguousarray(np.asarray(x, dtype=np.float64))
    box = np.asarray(box, dtype=np.float64)
    centre = x.mean(0)
    radius = math.sqrt(float(((x - centre) ** 2).sum(1).max()))
    diameter = heavy_diameter(x)
    # A first upper bound from every n-th atom over the 13 first-neighbour shifts (a shift and its negative give the same distance, so half
    # of the 26 is the whole of it). It is a distance between two real atoms, so nothing nearer is ever pruned away by it.
    coarse = x[:: max(1, len(x) // 200)]
    best = math.inf
    for offset in np.asarray(_HALF_FIRST, dtype=np.float64) @ box:
        best = _pair_min(coarse + offset, coarse, best)
    sigma_min = float(np.linalg.svd(box, compute_uv=False).min())
    needed = max(1, int(math.floor((best + diameter) / sigma_min))) if sigma_min > 0 else 1
    reach = shift_range or needed
    if reach > 3:
        raise RuntimeError(f"the box needs lattice shifts out to {reach} cells: it is far too small for this molecule")
    shifts = np.array([(i, j, k) for i in range(-reach, reach + 1) for j in range(-reach, reach + 1)
                       for k in range(-reach, reach + 1) if (i, j, k) > (0, 0, 0)], dtype=np.float64)
    offsets = shifts @ box
    norms = np.linalg.norm(offsets, axis=1)
    examined = 0
    for index in np.argsort(norms):
        if norms[index] - diameter > best:                      # |x_i + s - x_j| >= |s| - diameter, so this shift cannot beat the best
            continue
        offset = offsets[index]
        here = ((x - (centre - offset)) ** 2).sum(1) <= (best + radius) ** 2      # atoms whose image can come within `best` of this copy
        there = ((x - (centre + offset)) ** 2).sum(1) <= (best + radius) ** 2     # and the atoms of this copy they can come near
        if not here.any() or not there.any():
            continue
        examined += 1
        best = _pair_min(x[here] + offset, x[there], best)
    return {"clearance_nm": best, "diameter_nm": diameter, "radius_nm": radius, "shift_range": reach,
            "shift_range_needed": needed, "shifts_examined": examined, "shifts_enumerated": len(shifts),
            "box_edge_nm": float(np.linalg.norm(box[0])), "sigma_min_nm": sigma_min}


# ----------------------------------------------------------------------------------------------------------------- the system
class Replica:
    """One simulation: the solvated system of a state, a seed, and everything needed to write its frames."""

    def __init__(self, args, state: str, number: int):
        self.args, self.state, self.number = args, state, number
        self.name = f"{state}_r{number}"
        self.seed = args.seed_base + (0 if state == "4AKE" else 100) + number
        self.dir = Path(args.out) / self.name
        systems = Path(args.systems)
        info = json.loads((systems / "systems.json").read_text())["states"][state]
        self.n_protein = int(info["protein_atoms_with_hydrogens"])
        pdb = app.PDBFile(str(systems / f"{state}_solvated.pdb"))
        box = json.loads((systems / f"{state}_box.json").read_text())["box_vectors_nm"]
        self.box = [openmm.Vec3(*row) for row in box]
        self.topology = pdb.topology
        self.topology.setPeriodicBoxVectors(tuple(self.box) * unit.nanometer)
        self.positions = pdb.positions
        refs = np.load(systems / "references.npz")
        self.ref_4ake, self.ref_1ake = refs["ca_4ake_nm"], refs["ca_1ake_nm"]
        atoms = list(self.topology.atoms())
        self.ca_index = [a.index for a in atoms[: self.n_protein] if a.name == "CA"]
        if len(self.ca_index) != len(self.ref_4ake):
            raise RuntimeError(f"{state}: {len(self.ca_index)} C-alpha atoms against {len(self.ref_4ake)} reference residues")
        self.heavy = [a.index for a in atoms[: self.n_protein] if a.element is not None and a.element.symbol != "H"]
        keep = [r for r in self.topology.residues() if r.name not in SOLVENT_RESIDUES]
        mod = app.Modeller(self.topology, self.positions)
        mod.delete([r for r in mod.topology.residues() if r.name in SOLVENT_RESIDUES])
        self.protein_topology = mod.topology
        self.protein_topology.setPeriodicBoxVectors(tuple(self.box) * unit.nanometer)
        self.protein_positions = mod.positions
        if self.protein_topology.getNumAtoms() != self.n_protein or len(keep) != 214:
            raise RuntimeError("the protein is not the first atoms of the solvated file")
        self.sim = None
        self.box_gate_result = None
        self.clearance_warnings = 0
        self.clearance_min_nm = math.inf
        self.clearance_seconds = 0.0
        self.clearance_calls = 0
        self.extras_setup_failed = None

    # -- construction
    def build(self):
        a = self.args
        forcefield = app.ForceField(*FF_FILES)
        system = forcefield.createSystem(self.topology, nonbondedMethod=app.PME, nonbondedCutoff=CUTOFF_NM * unit.nanometer,
                                         constraints=app.HBonds, rigidWater=True,
                                         hydrogenMass=HYDROGEN_MASS_AMU * unit.amu, ewaldErrorTolerance=EWALD_TOLERANCE)
        restraint = openmm.CustomExternalForce("k_restraint*periodicdistance(x,y,z,x0,y0,z0)^2")
        restraint.addGlobalParameter("k_restraint", 0.0)
        for name in ("x0", "y0", "z0"):
            restraint.addPerParticleParameter(name)
        for index in self.heavy:
            restraint.addParticle(index, [c for c in self.positions[index].value_in_unit(unit.nanometer)])
        system.addForce(restraint)
        barostat = openmm.MonteCarloBarostat(PRESSURE_BAR * unit.bar, 50.0 * unit.kelvin, BAROSTAT_EVERY)
        barostat.setRandomNumberSeed(self.seed + 7)
        system.addForce(barostat)
        integrator = openmm.LangevinMiddleIntegrator(50.0 * unit.kelvin, FRICTION_PER_PS / unit.picosecond, 0.002 * unit.picoseconds)
        integrator.setRandomNumberSeed(self.seed)
        platform = openmm.Platform.getPlatformByName(a.platform)
        props = {}
        if a.platform == "CUDA":
            props = {"Precision": a.precision, "DeviceIndex": "0"}
        self.sim = app.Simulation(self.topology, system, integrator, platform, props)
        self.sim.context.setPeriodicBoxVectors(*self.box)
        self.sim.context.setPositions(self.positions)
        self.n_constraints = system.getNumConstraints()
        self.dof = 3 * system.getNumParticles() - self.n_constraints - 3
        self.write_setup()                              # output only, and only if this replica already has a directory
        return self

    def platform_description(self) -> dict:
        ctx, plat = self.sim.context, self.sim.context.getPlatform()
        info = {"platform": plat.getName(), "openmm": openmm.__version__, "python": pyplatform.python_version(),
                "numpy": np.__version__, "atoms": ctx.getSystem().getNumParticles(), "constraints": self.n_constraints}
        for prop in plat.getPropertyNames():
            if prop in ("DeviceName", "Precision", "CudaCompiler", "DeviceIndex", "Threads"):
                try:
                    info[prop] = plat.getPropertyValue(ctx, prop)
                except Exception:
                    pass
        return info

    # -- measurement
    def measure(self, t_ps: float, stage: str, k: float, with_extras: bool = False) -> tuple:
        """`with_extras` additionally asks the state for velocities and forces, and is set **only in production** (and in the bench
        stage's self-test of the same code path). The equilibration, every column of the TSV and every existing number are unchanged
        by it: it widens the state request, nothing else."""
        extra = {"getVelocities": True, "getForces": True} if with_extras else {}
        st = self.sim.context.getState(getPositions=True, getEnergy=True, **extra)
        xyz = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        if not np.isfinite(xyz).all():
            raise RuntimeError(f"{self.name}: non-finite positions at {t_ps} ps ({stage})")
        ca = xyz[self.ca_index]
        temp = 2.0 * st.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole) / (self.dof * 0.0083144626)
        row = (stage, round(t_ps, 3), k, round(10 * kabsch_rmsd(ca, self.ref_4ake), 4), round(10 * kabsch_rmsd(ca, self.ref_1ake), 4),
               round(10 * radius_of_gyration(ca), 4), round(temp, 2),
               round(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole), 1),
               round(st.getPeriodicBoxVolume().value_in_unit(unit.nanometer ** 3), 3))
        return row, st

    HEADER = "stage\tt_ps\tk_restraint\trmsd_4ake_A\trmsd_1ake_A\trg_ca_A\tT_K\tpotential_kJ_mol\tvolume_nm3\n"
    CLEARANCE_HEADER = ("t_ps\tclearance_nm\tbox_edge_nm\tprotein_diameter_nm\tshift_range\tshifts_examined\tseconds\n")

    def set_temperature(self, kelvin: float) -> None:
        self.sim.integrator.setTemperature(kelvin * unit.kelvin)
        self.sim.context.setParameter(openmm.MonteCarloBarostat.Temperature(), kelvin)

    # -- the dataset extras, per replica and per segment (output only; fail-soft, and never a reason to stop production)
    def write_setup(self) -> None:
        """Once per replica, at build time: the serialised `System` and `Integrator` and the protein topology as a PDB, so that the
        exact setup can be rebuilt from the replica's tar alone. Written only when the replica's directory already exists --
        `physics_parity.py` builds a `Replica` without one and must not get a side effect -- and a failure here is logged, not raised."""
        if not self.dir.exists():
            return
        try:
            for name, text in (("system.xml", openmm.XmlSerializer.serialize(self.sim.context.getSystem())),
                               ("integrator.xml", openmm.XmlSerializer.serialize(self.sim.integrator))):
                tmp = self.dir / (name + ".tmp")
                tmp.write_text(text)
                durable_replace(tmp, self.dir / name)
            tmp = self.dir / "protein_topology.pdb.tmp"
            with open(tmp, "w") as handle:
                app.PDBFile.writeFile(self.protein_topology, self.protein_positions, handle, keepIds=True)
            durable_replace(tmp, self.dir / "protein_topology.pdb")
        except Exception as error:                                     # output only: it must not stop a run that can still produce frames
            log(f"EXTRAS_FAILED setup {self.name}: {error}")
            self.extras_setup_failed = str(error)

    def extras_fail(self, state: dict, reason: str) -> None:
        """Record that the extras of this segment failed, close and remove a half-written full-system DCD, and go on."""
        state["failed"] = reason
        log(f"EXTRAS_FAILED seg {state['seg']}: {reason}")
        handle, part = state.get("handle"), state.get("part")
        state["handle"] = None
        try:
            if handle is not None:
                handle.close()
            if part is not None and Path(part).exists():
                Path(part).unlink()
        except Exception as error:
            log(f"EXTRAS_FAILED seg {state['seg']}: could not clean up after the failure either: {error}")

    def extras_begin(self, seg: int, frames_per_segment: int, steps_per_frame: int):
        """Open this segment's `full_NNNN.dcd` and start the accumulators. `None` when every extra is switched off."""
        a = self.args
        every = max(1, int(round(a.full_frame_ps / a.frame_ps))) if a.full_frame_ps > 0 else 0
        state = {"seg": seg, "failed": None, "handle": None, "part": None, "dcd": None, "every": every,
                 "npz": bool(a.extras_npz), "full_frames": 0,
                 "t": [], "box": [], "pe": [], "ke": [], "vel": [], "frc": [],
                 "full_t": [], "full_box": [], "full_vel": [], "full_frc": []}
        if not every and not state["npz"]:
            return None
        if every:
            try:
                part = self.dir / f"full_{seg:04d}.dcd.part"
                handle = open(part, "wb")
                state["handle"], state["part"] = handle, part
                state["dcd"] = app.DCDFile(handle, self.topology, a.timestep_fs / 1000.0 * unit.picoseconds,
                                           firstStep=((seg - 1) * frames_per_segment + every) * steps_per_frame,
                                           interval=every * steps_per_frame)
            except Exception as error:
                self.extras_fail(state, f"could not open the full-system DCD: {error}")
        return state

    def wants_extras(self, state) -> bool:
        """Whether `measure` should ask this frame's state for velocities and forces."""
        return bool(state is not None and not state["failed"])

    def extras_frame(self, state, frame: int, t_ps: float, st) -> None:
        """One frame's worth of extras, from the state `measure` already fetched. Never raises: a failure disables the extras of this
        segment and the protein DCD, the metrics, the clearance gate and the checkpoint carry on exactly as before."""
        if state is None or state["failed"]:
            return
        try:
            box = np.array([[c for c in v.value_in_unit(unit.nanometer)] for v in st.getPeriodicBoxVectors()], dtype=np.float64)
            velocities = st.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond)
            forces = st.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
            if state["npz"]:
                state["t"].append(t_ps)
                state["box"].append(box)
                state["pe"].append(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
                state["ke"].append(st.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole))
                state["vel"].append(np.asarray(velocities[: self.n_protein], dtype=np.float32))
                state["frc"].append(np.asarray(forces[: self.n_protein], dtype=np.float32))
            if state["every"] and frame % state["every"] == 0:
                positions = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
                state["dcd"].writeModel(positions * unit.nanometer, periodicBoxVectors=st.getPeriodicBoxVectors())
                state["full_frames"] += 1
                state["full_t"].append(t_ps)
                state["full_box"].append(box)
                state["full_vel"].append(np.asarray(velocities, dtype=np.float32))
                state["full_frc"].append(np.asarray(forces, dtype=np.float32))
        except Exception as error:
            self.extras_fail(state, f"frame {frame}: {error}")

    def extras_flush_and_close(self, state) -> None:
        """Flush and fsync the full-system DCD and close it, leaving the `.part` in place. Called from a `finally`, so that a
        PBCFlag raised mid-segment still leaves a readable partial file for `package(include_partial=True)`."""
        if state is None or state.get("handle") is None:
            return
        try:
            state["handle"].flush()
            os.fsync(state["handle"].fileno())
            state["handle"].close()
        except Exception as error:
            log(f"EXTRAS_FAILED seg {state['seg']}: closing the full-system DCD: {error}")
            state["failed"] = state["failed"] or f"closing the full-system DCD: {error}"
        state["handle"] = None

    def extras_finish(self, state, seg: int, status: dict) -> None:
        """Rename the closed `full_NNNN.dcd` into place, write `full_NNNN.npz` and `extra_NNNN.npz`, and record their SHA-256 in
        `status['segment_sha256']` beside the protein DCD's. Fail-soft: a failure is recorded in `status['extras_failed']`."""
        if state is None:
            return
        if not state["failed"]:
            try:
                if state["part"] is not None:
                    final = self.dir / f"full_{seg:04d}.dcd"
                    durable_replace(Path(state["part"]), final)
                    status["segment_sha256"][final.name] = sha256_file(final)
                    path = self.dir / f"full_{seg:04d}.npz"
                    write_npz_durable(path, **full_arrays(state["full_t"], state["full_box"], state["full_vel"], state["full_frc"]))
                    status["segment_sha256"][path.name] = sha256_file(path)
                if state["npz"]:
                    path = self.dir / f"extra_{seg:04d}.npz"
                    write_npz_durable(path, **extra_arrays(state["t"], state["box"], state["pe"], state["ke"],
                                                           state["vel"], state["frc"]))
                    status["segment_sha256"][path.name] = sha256_file(path)
            except Exception as error:
                self.extras_fail(state, f"writing the files of segment {seg}: {error}")
        if state["failed"]:
            status.setdefault("extras_failed", {})[str(seg)] = state["failed"]

    # -- the periodic-image monitor
    def clearance(self, t_ps: float, xyz_protein: np.ndarray, box, stage: str) -> dict:
        """Measure the clearance to the nearest periodic image, write the line, warn, and raise PBCFlag below the cutoff.

        `xyz_protein` is the protein's own atoms in nm as the integrator keeps them (the same array that goes into the DCD), so no state is
        fetched twice; `self.heavy` indexes into it because every heavy atom of the protein is one of its first atoms.
        """
        t0 = time.perf_counter()
        xyz_protein = np.asarray(xyz_protein, dtype=np.float64)
        # The measurement is only meaningful on a whole molecule. OpenMM does not wrap the positions it is asked for (no
        # enforcePeriodicBox), and this chain has no missing residue, so every consecutive C-alpha pair is about 0.38 nm apart; a jump of a
        # box length would mean the frames are wrapped and every clearance below would be a fiction.
        step = np.linalg.norm(np.diff(xyz_protein[self.ca_index], axis=0), axis=1)
        if float(step.max()) > 1.0:
            raise RuntimeError(f"{self.name}: at {t_ps} ps two consecutive C-alpha atoms are {float(step.max()):.2f} nm apart: the "
                               f"positions are wrapped and the periodic-image clearance cannot be measured on them")
        x = xyz_protein[self.heavy]
        vectors = np.array([[v.x, v.y, v.z] for v in box.value_in_unit(unit.nanometer)] if hasattr(box, "value_in_unit")
                           else [[v.x, v.y, v.z] for v in box], dtype=np.float64)
        out = image_clearance(x, vectors)
        seconds = time.perf_counter() - t0
        self.clearance_seconds += seconds
        self.clearance_calls += 1
        self.clearance_min_nm = min(self.clearance_min_nm, out["clearance_nm"])
        line = (f"{round(t_ps, 3)}\t{out['clearance_nm']:.4f}\t{out['box_edge_nm']:.4f}\t{out['diameter_nm']:.4f}\t"
                f"{out['shift_range']}\t{out['shifts_examined']}\t{seconds:.3f}\n")
        path = self.dir / "clearance.tsv"
        if not path.exists():
            path.write_text(self.CLEARANCE_HEADER)
        with open(path, "a") as handle:
            handle.write(line)
            handle.flush()
            os.fsync(handle.fileno())
        if out["clearance_nm"] < self.args.pbc_abort_nm:
            self.clearance_warnings += 1
            log(f"{self.name}: FLAG_PBC at {t_ps:.0f} ps ({stage}): the nearest periodic image is {out['clearance_nm']:.3f} nm away, "
                f"under the {self.args.pbc_abort_nm} nm nonbonded cutoff; protein diameter {out['diameter_nm']:.2f} nm, "
                f"box edge {out['box_edge_nm']:.3f} nm. This replica is contaminated from here on and is stopped.")
            raise PBCFlag(f"{self.name} at {t_ps:.0f} ps: image clearance {out['clearance_nm']:.3f} nm < {self.args.pbc_abort_nm} nm")
        if out["clearance_nm"] < self.args.pbc_warn_nm:
            self.clearance_warnings += 1
            log(f"{self.name}: periodic-image clearance {out['clearance_nm']:.3f} nm at {t_ps:.0f} ps ({stage}), under the "
                f"{self.args.pbc_warn_nm} nm warning level; protein diameter {out['diameter_nm']:.2f} nm, box edge {out['box_edge_nm']:.3f} nm")
        return out

    # -- equilibration
    def equilibrate(self) -> dict:
        a = self.args
        scale = a.equil_scale
        log_path = self.dir / "log_equil.tsv"
        started = time.time()
        sim, ctx, integ = self.sim, self.sim.context, self.sim.integrator
        ctx.setParameter("k_restraint", 1000.0)
        self.set_temperature(50.0)
        sim.minimizeEnergy(tolerance=10.0 * unit.kilojoule_per_mole / unit.nanometer, maxIterations=int(5000 * max(scale, 0.02)))
        ctx.setVelocitiesToTemperature(50.0 * unit.kelvin, self.seed)
        rows, t_ps = [], 0.0
        with open(log_path, "w") as handle:
            handle.write(self.HEADER)
            row, _ = self.measure(0.0, "minimised", 1000.0)
            handle.write("\t".join(map(str, row)) + "\n")
            rows.append(row)
            for label, dt_fs, kelvin, k, ps in EQUIL_SCHEDULE:
                integ.setStepSize(dt_fs * unit.femtoseconds)
                self.set_temperature(kelvin)
                ctx.setParameter("k_restraint", k)
                steps_per_ps = max(1, int(round(1000.0 / dt_fs)))
                n_ps = max(1, int(round(ps * scale)))
                for _ in range(n_ps):
                    integ.step(steps_per_ps)
                    t_ps += 1.0
                    row, st = self.measure(t_ps, label, k)
                    handle.write("\t".join(map(str, row)) + "\n")
                    rows.append(row)
                    if not all(np.isfinite(row[3:])):
                        raise RuntimeError(f"{self.name}: a non-finite value during {label} at {t_ps} ps")
        ctx.setParameter("k_restraint", 0.0)
        integ.setStepSize(a.timestep_fs * unit.femtoseconds)
        self.set_temperature(TEMPERATURE_K)
        # The structure production starts from: protein only, with the same atom order as every frame that follows.
        st = ctx.getState(getPositions=True, getEnergy=True)
        xyz = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)[: self.n_protein]
        with open(self.dir / "frame0.pdb", "w") as handle:
            app.PDBFile.writeFile(self.protein_topology, xyz * unit.nanometer, handle, keepIds=True)
        ca = xyz[self.ca_index]
        last = rows[-1]
        meta = {"equilibration_ps_restrained": t_ps, "equilibration_wall_s": round(time.time() - started, 1),
                "frame0_rmsd_4ake_A": round(10 * kabsch_rmsd(ca, self.ref_4ake), 4),
                "frame0_rmsd_1ake_A": round(10 * kabsch_rmsd(ca, self.ref_1ake), 4),
                "frame0_rg_ca_A": round(10 * radius_of_gyration(ca), 4),
                "crystal_to_crystal_rmsd_A": round(10 * kabsch_rmsd(self.ref_4ake, self.ref_1ake), 4),
                "last_logged_T_K": last[6], "frame0_pdb_sha256": sha256_file(self.dir / "frame0.pdb")}
        log(f"{self.name}: equilibrated {t_ps:.0f} ps in {meta['equilibration_wall_s']} s; frame 0 is "
            f"{meta['frame0_rmsd_4ake_A']} A from 4AKE and {meta['frame0_rmsd_1ake_A']} A from 1AKE, Rg {meta['frame0_rg_ca_A']} A")
        meta["box_gate"] = self.box_gate(st, xyz)
        return meta

    def box_gate(self, st, xyz_protein: np.ndarray) -> dict:
        """After the NPT equilibration has shrunk the box: is the cell still as big as this experiment was designed around?

        It is the check experiment 12 did not have, and it is deliberately a plain minimum edge rather than an edge-minus-diameter rule.
        The diameters measured over all of experiment 12's frames (`results/13-adk-1ake-largebox/phase1_geometry.json`) are 7.2908 nm at most
        in the clean 4AKE replicas and 7.4392 nm in 1AKE_r1, which was itself in contact with its own image. The edge is what the design fixes:

            8.75 - 7.2908 (clean 4AKE maximum)          = 1.4592 nm worst case
            8.75 - 7.4392 (the contaminated 1AKE maximum) = 1.3108 nm

        so an equilibrated edge of 8.75 nm keeps the guaranteed worst case **above the 1.2 nm clean line** against every diameter measured
        anywhere in experiment 12, and not merely above the 1.0 nm flag as the first draft's 8.40 nm floor did for the smaller 8.60 nm build
        (0.96 nm against 7.4392 nm). The live monitor measures the real distance from there on. The 9.00 nm build equilibrated to 8.8963 nm in
        a local full-schedule run on another platform (mean of the last 20 ps; measured, `results/13-adk-1ake-largebox/phase1_local.json`), and
        a water-volume fit through experiment 12's two measured equilibrated volumes gives 8.8987 nm. Compared like for like -- the local mean
        of the last 20 ps against experiment 12's own mean of the last 20 ps from its `*_equilibration.tsv` -- that local method read 8.0844
        against 8.0915 nm for 4AKE (-0.088 %) and 6.5474 against 6.5464 nm for the small 1AKE box (+0.016 %), so about 0.09 % is the
        platform-to-platform difference this prediction carries. The 8.0844 nm figure was computed from that run's own log on 2026-12-27 and
        recorded in `results/13-adk-1ake-largebox/phase1_local.json`; **its source file is now 0 bytes**, truncated when the local re-timing
        job was stopped at the user's request, and it cannot be reproduced without re-running that job, which has been ruled out. Nothing is
        reconstructed; experiment 12's own side of the comparison is intact. The 8.75 nm floor sits 1.64 % below the 8.8963 nm that was measured, about
        eighteen times that difference (it is also many standard deviations of the 0.0045 nm NPT fluctuation, but the systematic margin is the
        one that matters). The clearance of frame 0 is measured and logged beside it.
        """
        a = self.args
        first = self.clearance(0.0, xyz_protein, st.getPeriodicBoxVectors(), "frame0")
        edge = first["box_edge_nm"]
        gate = {"equilibrated_box_edge_nm": round(edge, 4), "required_min_edge_nm": a.box_gate_min_edge_nm,
                "frame0_clearance_nm": round(first["clearance_nm"], 4), "frame0_diameter_nm": round(first["diameter_nm"], 4),
                "passes": bool(edge >= a.box_gate_min_edge_nm)}
        self.box_gate_result = gate                     # so `bench` can write bench.json even when the gate raises
        log(f"{self.name}: box gate: equilibrated edge {edge:.3f} nm against the required minimum {a.box_gate_min_edge_nm} nm; "
            f"frame 0 clearance {first['clearance_nm']:.3f} nm (this frame is {first['diameter_nm']:.2f} nm across); "
            f"passes={gate['passes']}")
        if not gate["passes"]:
            raise BoxGate(f"{self.name}: the equilibrated box edge is {edge:.3f} nm, under the {a.box_gate_min_edge_nm} nm this "
                          f"experiment is designed around; production not started")
        return gate

    # -- production
    def stale_candidates(self) -> list:
        """Every per-segment file the resume rule may have to delete, by the one index convention `<prefix>_NNNN.<ext>`:
        `seg_*` (the protein DCD and its metrics), `ckpt_*` (the restart states), and the dataset extras `full_*` and `extra_*`.
        A file whose index is past the last complete segment, or any `.part`, is removed before a replica resumes, so a resumed
        replica never keeps a half-written or stale one."""
        return (list(self.dir.glob("seg_*")) + list(self.dir.glob("ckpt_*"))
                + list(self.dir.glob("full_*")) + list(self.dir.glob("extra_*")))

    def produce(self, fail_after_segment: int = 0) -> dict:
        a = self.args
        self.dir.mkdir(parents=True, exist_ok=True)
        status_path = self.dir / "status.json"
        status = json.loads(status_path.read_text()) if status_path.exists() else {}
        steps_per_frame = int(round(a.frame_ps * 1000.0 / a.timestep_fs))
        frames_per_segment = int(round(a.segment_ps / a.frame_ps))
        n_segments = int(round(a.production_ps / a.segment_ps))
        frames_per_clearance = max(1, int(round(a.clearance_ps / a.frame_ps)))
        done = int(status.get("segments_done", 0))
        t_start = time.time()
        if status.get("stage") == "complete" and done == n_segments:
            log(f"{self.name}: already complete")
            return status
        if status.get("stage") in ("FLAG_PBC", "FLAG_BOX"):
            raise (PBCFlag if status["stage"] == "FLAG_PBC" else BoxGate)(
                f"{self.name}: {status['stage']} was already recorded ({status.get('flag_detail')}); this replica is not resumed")
        self.build()
        meta = status.get("meta")
        if done == 0:
            for stale in self.stale_candidates():
                stale.unlink()
            meta = self.equilibrate()
            meta["platform"] = self.platform_description()
            meta["seed"] = self.seed
            meta["timestep_fs"] = a.timestep_fs
            meta["frame_ps"], meta["segment_ps"], meta["production_ps"] = a.frame_ps, a.segment_ps, a.production_ps
            meta["clearance_ps"], meta["pbc_warn_nm"], meta["pbc_abort_nm"] = a.clearance_ps, a.pbc_warn_nm, a.pbc_abort_nm
            ckpt = self.dir / "ckpt_0000.chk"
            self.sim.saveCheckpoint(str(ckpt) + ".tmp")
            durable_replace(Path(str(ckpt) + ".tmp"), ckpt)
            status = {"stage": "production", "segments_done": 0, "meta": meta, "segment_wall_s": [], "segment_sha256": {},
                      "segment_clearance_min_nm": {}, "clearance_warnings": 0}
            write_json(status_path, status)
        else:
            for stale in self.stale_candidates():
                index = int(stale.name.split("_")[1].split(".")[0])
                if index > done or stale.name.endswith(".part"):
                    stale.unlink()
            self.sim.loadCheckpoint(str(self.dir / f"ckpt_{done:04d}.chk"))
            self.sim.integrator.setStepSize(a.timestep_fs * unit.femtoseconds)
            self.set_temperature(TEMPERATURE_K)
            self.sim.context.setParameter("k_restraint", 0.0)
            self.clearance_warnings = int(status.get("clearance_warnings", 0))
            self.clearance_min_nm = float(status.get("clearance_min_nm", math.inf))   # the minimum is over the whole replica, not this run
            status.setdefault("segment_clearance_min_nm", {})
            log(f"{self.name}: resuming after segment {done} of {n_segments}")
        for seg in range(done + 1, n_segments + 1):
            t0 = time.time()
            part = self.dir / f"seg_{seg:04d}.dcd.part"
            rows, segment_clearance = [], math.inf
            extras = self.extras_begin(seg, frames_per_segment, steps_per_frame)
            try:
                with open(part, "wb") as handle:
                    dcd = app.DCDFile(handle, self.protein_topology, a.timestep_fs / 1000.0 * unit.picoseconds,
                                      firstStep=((seg - 1) * frames_per_segment + 1) * steps_per_frame, interval=steps_per_frame)
                    for frame in range(1, frames_per_segment + 1):
                        self.sim.integrator.step(steps_per_frame)
                        t_ps = (seg - 1) * a.segment_ps + frame * a.frame_ps
                        row, st = self.measure(t_ps, "production", 0.0, with_extras=self.wants_extras(extras))
                        if not all(np.isfinite(row[3:])):
                            raise RuntimeError(f"{self.name}: a non-finite value at {t_ps} ps")
                        xyz = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)[: self.n_protein]
                        dcd.writeModel(xyz * unit.nanometer, periodicBoxVectors=st.getPeriodicBoxVectors())
                        rows.append(row)
                        self.extras_frame(extras, frame, t_ps, st)      # output only, and it never raises
                        if frame % frames_per_clearance == 0 or frame == frames_per_segment:
                            # Below the cutoff this raises PBCFlag; closing the file on the way out flushes the frames written so far, and
                            # package(include_partial=True) keeps them.
                            out = self.clearance(t_ps, xyz, st.getPeriodicBoxVectors(), "production")
                            segment_clearance = min(segment_clearance, out["clearance_nm"])
                    handle.flush()
                    os.fsync(handle.fileno())
            finally:
                # However this segment ends -- normally, on a PBCFlag, or on an error -- the full-system DCD is flushed and closed, so
                # that the `.part` a flagged or partial tar carries is readable.
                self.extras_flush_and_close(extras)
            final = self.dir / f"seg_{seg:04d}.dcd"
            durable_replace(part, final)
            tsv = self.dir / f"seg_{seg:04d}.tsv"
            tsv_tmp = self.dir / f"seg_{seg:04d}.tsv.tmp"
            tsv_tmp.write_text(self.HEADER + "".join("\t".join(map(str, r)) + "\n" for r in rows))
            durable_replace(tsv_tmp, tsv)
            ckpt = self.dir / f"ckpt_{seg:04d}.chk"
            tmp = self.dir / f"ckpt_{seg:04d}.chk.tmp"
            self.sim.saveCheckpoint(str(tmp))
            durable_replace(tmp, ckpt)
            wall = time.time() - t0
            status["segments_done"] = seg
            status["segment_wall_s"].append(round(wall, 2))
            status["segment_sha256"][final.name] = sha256_file(final)
            status["segment_clearance_min_nm"][str(seg)] = round(segment_clearance, 4)
            status["clearance_warnings"] = self.clearance_warnings
            status["clearance_min_nm"] = round(self.clearance_min_nm, 4)
            self.extras_finish(extras, seg, status)        # renames full_NNNN.dcd, writes the two npz, hashes them; fail-soft
            if self.extras_setup_failed:
                status["extras_setup_failed"] = self.extras_setup_failed
            status["stage"] = "complete" if seg == n_segments else "production"
            write_json(status_path, status)
            # Every checkpoint is kept, on purpose: with 70 of them a reader has an exact full-system restart state at every
            # nanosecond, which is part of what this run is meant to leave behind. Experiment 12 kept only the last two.
            ns_day = a.segment_ps / 1000.0 / wall * 86400.0
            last = rows[-1]
            log(f"{self.name}: segment {seg}/{n_segments} {wall:.1f} s ({ns_day:.0f} ns/day); t={last[1]} ps "
                f"rmsd4AKE {last[3]} A rmsd1AKE {last[4]} A Rg {last[5]} A T {last[6]} K image {segment_clearance:.3f} nm")
            if fail_after_segment and seg == fail_after_segment:
                raise RuntimeError(f"--fail-after-segment {seg}: the test hook stops here")
        status["wall_s_this_invocation"] = round(time.time() - t_start, 1)
        status["clearance_seconds_total"] = round(self.clearance_seconds, 2)
        status["clearance_calls"] = self.clearance_calls
        write_json(status_path, status)
        return status

    def flag(self, stage: str, detail: str) -> None:
        """Record on disk that this replica was stopped by a gate, so that nothing resumes it."""
        status_path = self.dir / "status.json"
        status = json.loads(status_path.read_text()) if status_path.exists() else {}
        status["stage"] = stage
        status["flag_detail"] = detail
        status["clearance_warnings"] = self.clearance_warnings
        if self.clearance_min_nm < math.inf:
            status["clearance_min_nm"] = round(self.clearance_min_nm, 4)
        self.dir.mkdir(parents=True, exist_ok=True)
        write_json(status_path, status)

    def package(self, include_partial: bool = False) -> Path:
        """One uncompressed tar per replica: everything in its directory except `.tmp` (and `.part`, unless a flagged or partial upload asks
        for it). That is the protein frames and metrics, the full-system frames, the velocity and force arrays, **every** checkpoint, the
        serialised system and integrator, the protein topology, the clearance and equilibration logs and `status.json` -- about 2.7 GB per
        replica at the registered lengths (estimated; see README.md, "What is saved (the dataset)")."""
        tar_path = Path(self.args.out) / f"{self.name}.tar"
        with tarfile.open(tar_path, "w") as tar:
            for item in sorted(self.dir.iterdir()):
                if item.suffix == ".tmp" or (item.suffix == ".part" and not include_partial):
                    continue
                tar.add(item, arcname=f"{self.name}/{item.name}")
        return tar_path


# ----------------------------------------------------------------------------------------------------------------- S3
def aws(*cmd, check=True, timeout=600):
    return subprocess.run(["aws", *cmd], capture_output=True, text=True, check=check, timeout=timeout)


def s3_probe(args) -> None:
    """Before anything is spent on a GPU hour: can this machine's role WRITE to the bucket, and does S3 verify a checksum it is given?
    The input bundle was only read, so reading proves nothing about the one thing the whole run depends on."""
    payload = Path(args.out) / "s3_probe.txt"
    payload.write_text("experiment 12b write probe " + time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + "\n")
    s3_put_verified(args, payload, "s3_probe.txt", max_seconds=300)


def s3_put_verified(args, path: Path, key: str, max_seconds: float = 2 * 3600) -> dict:
    """Upload with a client-computed SHA-256 the server checks, then read the object's metadata back and compare. Retries for up to
    two hours, because a finished replica is worth more than the instance-hours spent waiting; the dead-man timer ends it regardless."""
    if not args.s3_bucket:
        return {"key": key, "uploaded": False}
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    b64 = base64.b64encode(digest.digest()).decode()
    size = path.stat().st_size
    full_key = f"{args.s3_prefix.rstrip('/')}/{key}"
    deadline = time.time() + max_seconds
    attempt, put_done = 0, False
    while True:
        attempt += 1
        try:
            if not put_done:                       # a failed read-back must not re-send 280 MB that is already there
                aws("s3api", "put-object", "--bucket", args.s3_bucket, "--key", full_key, "--body", str(path),
                    "--checksum-algorithm", "SHA256", "--checksum-sha256", b64, timeout=1800)
                put_done = True
            head = json.loads(aws("s3api", "head-object", "--bucket", args.s3_bucket, "--key", full_key,
                                  "--checksum-mode", "ENABLED", timeout=300).stdout)
            if int(head["ContentLength"]) != size or head.get("ChecksumSHA256") != b64:
                put_done = False
                raise RuntimeError(f"S3 says {head.get('ContentLength')} bytes and checksum {head.get('ChecksumSHA256')}; "
                                   f"local {size} bytes and {b64}")
            return {"key": full_key, "bytes": size, "sha256_hex": digest.hexdigest(), "sha256_b64": b64, "uploaded": True,
                    "attempts": attempt}
        except Exception as error:
            detail = str(getattr(error, "stderr", "") or error)
            log(f"S3 upload of {key} failed (attempt {attempt}): {detail.strip()[:300]}")
            if time.time() > deadline:
                raise RuntimeError(f"could not upload {key} to S3 within {max_seconds / 60:.0f} minutes") from None
            time.sleep(min(60, 5 * attempt))


def try_put(args, path: Path, key: str) -> None:
    """Best effort, for heartbeats and logs: a failure here never stops the run."""
    try:
        if args.s3_bucket and path.exists():
            aws("s3api", "put-object", "--bucket", args.s3_bucket, "--key", f"{args.s3_prefix.rstrip('/')}/{key}", "--body", str(path),
                timeout=900)
    except Exception as error:
        log(f"best-effort upload of {key} failed: {str(getattr(error, 'stderr', error))[:200]}")


# ----------------------------------------------------------------------------------------------------------------- machine
def run_cmd(env_name: str, default: str) -> int:
    cmd = os.environ.get(env_name, default)
    log(f"running: {cmd}")
    return subprocess.run(cmd, shell=True, check=False).returncode


def rearm_deadman(hours: float) -> None:
    """Arm the new timer first (systemd replaces a pending shutdown), and refuse to start production if no timer could be armed: the
    machine would then have no backstop but this script."""
    minutes = max(5, int(math.ceil(hours * 60)))
    code = run_cmd("RUNNER_DEADMAN_CMD", f"shutdown -h +{minutes}")
    if code != 0 and "RUNNER_DEADMAN_CMD" not in os.environ:
        code = run_cmd("RUNNER_DEADMAN_CMD", f"shutdown -c && shutdown -h +{minutes}")
    if code != 0:
        raise RuntimeError(f"could not arm the dead-man timer (exit {code}); production is not started")
    log(f"dead-man timer re-armed: this machine switches itself off in {minutes} minutes ({hours:.2f} h)")


def finish(args, code: int, reason: str, summary: dict) -> int:
    summary["exit_code"], summary["reason"] = code, reason
    summary["finished_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    write_json(Path(args.out) / "summary.json", summary)
    log(f"finishing with code {code}: {reason}")
    try:
        for name in ("summary.json", "run.log", "bench.json"):
            try_put(args, Path(args.out) / name, name)
    finally:
        if args.terminate_on_exit:
            run_cmd("RUNNER_SHUTDOWN_CMD", "shutdown -h now")
    return code


# ----------------------------------------------------------------------------------------------------------------- the gate
def extras_selftest(rep, args) -> dict:
    """Write three production-like frames with the **production** writers on the real system, read them back, and time the overhead.

    This is the only test of the dataset writers that ever runs on the real system: no OpenMM dynamics may be run on the project's own
    machine, so the local tests of this code are I/O only (synthetic arrays, a synthetic topology, `check_npz_file` and
    `read_dcd_header` over the files they produce). It runs after the first equilibration and **before** the speed gate, so a broken
    writer costs one equilibration -- about $0.15 to $0.30 -- instead of a production hour.

    What it checks: that `full_NNNN.dcd` comes back with three frames and every atom of the system, that `full_NNNN.npz` and
    `extra_NNNN.npz` come back with the keys, dtypes, shapes and finiteness their schemas promise, and that the protein DCD is
    unaffected. What it measures: the seconds a frame costs with the extras against without, which `bench` turns into a fraction of
    production wall time and adds to the cost projection. That fraction is an **upper bound**: here every frame writes a full-system
    frame, where production writes one every `--full-frame-ps`.
    """
    work = Path(args.out) / f"extras_selftest_{rep.state}"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)
    saved = (rep.dir, args.full_frame_ps, args.extras_npz)
    frames = 3
    out = {"frames": frames, "passes": False}
    try:
        rep.dir = work
        args.full_frame_ps, args.extras_npz = args.frame_ps, True      # every self-test frame is a full-system frame
        steps = max(1, int(round(args.frame_ps * 1000.0 / args.timestep_fs / 10)))   # a tenth of a frame: enough to move, cheap
        state = rep.extras_begin(1, frames, steps)
        if state is None:
            raise RuntimeError("the dataset writers are switched off, so the dataset this experiment promises would not be written")
        plain, with_extras = [], []
        with open(work / "seg_0001.dcd.part", "wb") as handle:
            dcd = app.DCDFile(handle, rep.protein_topology, args.timestep_fs / 1000.0 * unit.picoseconds,
                              firstStep=steps, interval=steps)
            for frame in range(1, frames + 1):
                rep.sim.integrator.step(steps)
                t0 = time.perf_counter()
                rep.measure(frame * args.frame_ps, "selftest", 0.0)
                plain.append(time.perf_counter() - t0)
                rep.sim.integrator.step(steps)
                t0 = time.perf_counter()
                row, st = rep.measure(frame * args.frame_ps, "selftest", 0.0, with_extras=True)
                xyz = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)[: rep.n_protein]
                dcd.writeModel(xyz * unit.nanometer, periodicBoxVectors=st.getPeriodicBoxVectors())
                rep.extras_frame(state, frame, frame * args.frame_ps, st)
                with_extras.append(time.perf_counter() - t0)
                if state["failed"]:
                    raise RuntimeError(state["failed"])
            handle.flush()
            os.fsync(handle.fileno())
        rep.extras_flush_and_close(state)
        status = {"segment_sha256": {}}
        rep.extras_finish(state, 1, status)
        if state["failed"]:
            raise RuntimeError(state["failed"])
        durable_replace(work / "seg_0001.dcd.part", work / "seg_0001.dcd")
        atoms = rep.sim.context.getSystem().getNumParticles()
        if rep.protein_topology.getNumAtoms() != rep.n_protein:
            raise RuntimeError(f"the protein topology has {rep.protein_topology.getNumAtoms()} atoms against n_protein {rep.n_protein}")
        full_dcd = read_dcd_header(work / "full_0001.dcd")
        protein_dcd = read_dcd_header(work / "seg_0001.dcd")
        if full_dcd != {"frames": frames, "atoms": atoms}:
            raise RuntimeError(f"full_0001.dcd came back as {full_dcd}, not {frames} frames of {atoms} atoms")
        if protein_dcd != {"frames": frames, "atoms": rep.n_protein}:
            raise RuntimeError(f"seg_0001.dcd came back as {protein_dcd}, not {frames} frames of {rep.n_protein} atoms")
        out["full_npz_shapes"] = check_npz_file(work / "full_0001.npz", FULL_KEYS, frames, atoms)
        out["extra_npz_shapes"] = check_npz_file(work / "extra_0001.npz", EXTRA_KEYS, frames, rep.n_protein)
        out["files_written_sha256"] = {k: v[:16] for k, v in sorted(status["segment_sha256"].items())}
        out["bytes"] = {p.name: p.stat().st_size for p in sorted(work.iterdir()) if p.is_file()}
        out["seconds_per_frame_plain"] = round(float(np.median(plain)), 5)
        out["seconds_per_frame_with_extras"] = round(float(np.median(with_extras)), 5)
        out["extra_seconds_per_frame_upper_bound"] = round(max(0.0, float(np.median(with_extras)) - float(np.median(plain))), 5)
        out["upper_bound_because"] = ("the self-test writes a full-system frame at every frame; production writes one every "
                                      f"{saved[1]:g} ps, i.e. one frame in {max(1, int(round(saved[1] / args.frame_ps)))}")
        out["passes"] = True
        log(f"extras self-test {rep.state}: ok; {out['seconds_per_frame_with_extras']:.4f} s a frame with the dataset writers against "
            f"{out['seconds_per_frame_plain']:.4f} s without; files {sorted(out['bytes'])}")
    except Exception as error:
        out["reason"] = f"{type(error).__name__}: {error}"
        log(f"extras self-test {rep.state}: FAILED: {out['reason']}")
    finally:
        rep.dir, args.full_frame_ps, args.extras_npz = saved
        shutil.rmtree(work, ignore_errors=True)
    return out


def bench(args, summary: dict) -> dict:
    result = {"states": {}, "budget_usd": args.budget_usd, "hourly_rate_usd": args.hourly_rate,
              "extras_usd_per_hour": args.extras_usd_per_hour, "overhead_usd": args.overhead_usd,
              "overhead_hours": args.overhead_hours, "gate_to_production": args.gate_to_production, "total_ns": args.total_ns}
    for state in args.bench_states.split(","):
        rep = Replica(args, state, 0)
        rep.dir = Path(args.out) / f"bench_{state}"
        rep.dir.mkdir(parents=True, exist_ok=True)
        rep.build()
        desc = rep.platform_description()
        log(f"bench {state}: {desc}")
        try:
            eq = rep.equilibrate()
        except BoxGate:
            # The box gate fired on the benchmark replica's own equilibration. bench.json is written and uploaded anyway: it is the only
            # place the measured equilibrated edge would otherwise be, and the run ends here (main's handler writes summary.json).
            gate = rep.box_gate_result or {"passes": False, "required_min_edge_nm": args.box_gate_min_edge_nm}
            result["states"][state] = {
                "atoms": desc["atoms"], "platform": desc, "box_gate": gate,
                "equilibration_wall_s": None, "ns_per_day_4fs_timed": None, "stable_by_rule": None,
                "stopped_at": "box_gate", "note": "the box gate stopped this replica's equilibration: no timed window, no 2 fs / 4 fs "
                                                  "stability check and no cost projection were made"}
            result["passes"] = False
            result["stopped_at"] = "box_gate"
            result["box_gate_failed_state"] = state
            write_json(Path(args.out) / "bench.json", result)
            try_put(args, Path(args.out) / "bench.json", "bench.json")
            log(f"bench {state}: box gate failed (edge {gate.get('equilibrated_box_edge_nm')} nm against the required "
                f"{gate.get('required_min_edge_nm')} nm); bench.json written and uploaded, the run stops here")
            raise
        # Is there room for what this run is going to write? Checked before the self-test writes anything and before the timed window,
        # so a run cannot spend twelve hours and then fail to write its last replica. The estimate it is held against:
        # about 2.7 GB a replica plus its tar, three of each at once, is about 16.2 GB; 25 GB is about 1.5 times that. The AMI's own
        # free share of the volume was NEVER measured before attempt 1 of 2026-12-28, which found 22.77 GB free of 75 GB (the AMI occupies
        # about 52 GB) and stopped the run here at exit 9 for about $0.07. The volume is 150 GB from attempt 2 on, so about 98 GB is free.
        # That is exactly why this gate exists and why it records the number it saw.
        free = free_gb(args.out)
        result["disk_free_gb"] = round(free, 2)
        result["disk_required_gb"] = args.min_free_gb
        log(f"disk: {free:.1f} GB free at {args.out} against the required {args.min_free_gb} GB")
        if free < args.min_free_gb:
            result["states"][state] = {
                "atoms": desc["atoms"], "platform": desc, "box_gate": eq["box_gate"],
                "equilibration_wall_s": eq["equilibration_wall_s"], "ns_per_day_4fs_timed": None, "stable_by_rule": None,
                "stopped_at": "disk_free",
                "note": "the volume has less free space than three replicas and their tars need: no timed window, no self-test of the "
                        "dataset writers and no cost projection were made"}
            result["passes"] = False
            result["stopped_at"] = "disk_free"
            write_json(Path(args.out) / "bench.json", result)
            try_put(args, Path(args.out) / "bench.json", "bench.json")
            log(f"bench {state}: disk gate failed ({free:.1f} GB free against the required {args.min_free_gb} GB); bench.json written "
                f"and uploaded, the run stops here")
            raise DiskFree(f"{state}: {free:.1f} GB free at {args.out}, under the {args.min_free_gb} GB three replicas and their tars "
                           f"need; production not started")
        # The dataset writers, on the real system, before a single production hour: the only real test they ever get.
        selftest = extras_selftest(rep, args)
        result["extras_selftest"] = selftest["passes"]
        result["extras_selftest_detail"] = selftest
        if not selftest["passes"]:
            result["states"][state] = {
                "atoms": desc["atoms"], "platform": desc, "box_gate": eq["box_gate"],
                "equilibration_wall_s": eq["equilibration_wall_s"], "ns_per_day_4fs_timed": None, "stable_by_rule": None,
                "stopped_at": "extras_selftest",
                "note": "the dataset writers failed their self-test on this system: no timed window and no cost projection were made"}
            result["passes"] = False
            result["stopped_at"] = "extras_selftest"
            write_json(Path(args.out) / "bench.json", result)
            try_put(args, Path(args.out) / "bench.json", "bench.json")
            raise ExtrasSelfTest(f"{state}: the dataset writers failed their self-test: {selftest.get('reason')}")
        ctx, integ = rep.sim.context, rep.sim.integrator
        seconds = args.bench_seconds
        steps_per_ps = int(round(1000.0 / args.timestep_fs))
        integ.step(500)
        ctx.getState(getEnergy=True)
        temps, pes, steps, t0 = [], [], 0, time.perf_counter()
        while True:
            integ.step(steps_per_ps * 5)
            steps += steps_per_ps * 5
            st = ctx.getState(getEnergy=True)
            temps.append(2.0 * st.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole) / (rep.dof * 0.0083144626))
            pes.append(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
            elapsed = time.perf_counter() - t0
            if elapsed >= seconds:
                break
        ns_day = steps * args.timestep_fs * 1e-6 / elapsed * 86400.0
        # 2 fs, 4 fs, 4 fs, 2 fs, 10 ps each: the order cancels any linear drift (equilibration still settling, the barostat) exactly,
        # so what is left in the difference of the two means is the time step.
        raw = {"2fs": {"T": [], "PE": []}, "4fs": {"T": [], "PE": []}}
        for label, dt in (("2fs", 2.0), ("4fs", args.timestep_fs), ("4fs", args.timestep_fs), ("2fs", 2.0)):
            integ.setStepSize(dt * unit.femtoseconds)
            for _ in range(10):
                integ.step(int(round(1000.0 / dt)))
                st = ctx.getState(getEnergy=True)
                raw[label]["T"].append(2.0 * st.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole) / (rep.dof * 0.0083144626))
                raw[label]["PE"].append(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
        windows = {k: {"mean_T_K": float(np.mean(v["T"])), "mean_potential_kJ_mol": float(np.mean(v["PE"])),
                       "sd_potential_kJ_mol": float(np.std(v["PE"])), "samples": len(v["T"])} for k, v in raw.items()}
        d_t = windows["4fs"]["mean_T_K"] - windows["2fs"]["mean_T_K"]
        d_pe = windows["4fs"]["mean_potential_kJ_mol"] - windows["2fs"]["mean_potential_kJ_mol"]
        finite = bool(np.isfinite(temps + pes).all())
        n4, n2 = windows["4fs"]["samples"], windows["2fs"]["samples"]
        sd_pool = math.sqrt((windows["4fs"]["sd_potential_kJ_mol"] ** 2 + windows["2fs"]["sd_potential_kJ_mol"] ** 2) / 2.0)
        tolerance_pe = max(0.001 * abs(windows["2fs"]["mean_potential_kJ_mol"]), 4.0 * sd_pool * math.sqrt(1.0 / n4 + 1.0 / n2))
        stable = (finite and abs(np.mean(temps) - TEMPERATURE_K) <= 5.0 and abs(d_t) <= 3.0 and abs(d_pe) <= tolerance_pe)
        result["states"][state] = {
            "atoms": desc["atoms"], "ns_per_day_4fs_timed": round(ns_day, 1), "timed_seconds": round(elapsed, 1),
            "timed_mean_T_K": round(float(np.mean(temps)), 2), "windows_20ps": windows,
            "delta_T_4fs_minus_2fs_K": round(d_t, 3), "delta_potential_4fs_minus_2fs_kJ_mol": round(d_pe, 1),
            "tolerance_potential_kJ_mol": round(tolerance_pe, 1),
            "stable_by_rule": bool(stable), "equilibration_wall_s": eq["equilibration_wall_s"], "platform": desc,
            "box_gate": eq["box_gate"], "clearance_seconds_per_call": round(rep.clearance_seconds / max(1, rep.clearance_calls), 4),
            "frame0_rmsd_4ake_A": eq["frame0_rmsd_4ake_A"], "frame0_rmsd_1ake_A": eq["frame0_rmsd_1ake_A"]}
        log(f"bench {state}: {ns_day:.0f} ns/day; 2 fs vs 4 fs dT {d_t:+.2f} K, dPE {d_pe:+.0f} kJ/mol; stable={stable}")
        ctx = integ = None
        del rep
    if set(result["states"]) != set(STATES):
        result["passes"] = False
        write_json(Path(args.out) / "bench.json", result)
        log("bench of a subset of the states (tests only): no cost gate computed")
        return result
    one = result["states"][STATES[0]]
    rate = args.hourly_rate + args.extras_usd_per_hour
    # One formula, the same one `cost_plan.py` uses, so that one break-even exists everywhere. The timed window reads faster than production
    # sustains (experiment 12: 534.7 against 508.34 ns/day for 4AKE, 859.6 against 829.54 for 1AKE), so the gate speed is divided by
    # --gate-to-production before anything is projected from it.
    gate_speed = one["ns_per_day_4fs_timed"]
    production_speed = gate_speed / args.gate_to_production
    # The dataset writers cost wall time: the self-test measured the seconds a frame costs with them against without, and the gate
    # turns that into a fraction of the production wall time of one frame. The fraction is an UPPER BOUND (the self-test writes a
    # full-system frame every frame, production one every --full-frame-ps) and `--extras-overhead-fraction` is the fallback when
    # there is no measurement. It is clamped to [0, 0.5]: a larger figure means something is wrong, not that the run costs double.
    seconds_per_frame = args.frame_ps / 1000.0 / production_speed * 86400.0
    measured_extra = (result.get("extras_selftest_detail") or {}).get("extra_seconds_per_frame_upper_bound")
    extras_fraction = args.extras_overhead_fraction
    extras_fraction_source = f"--extras-overhead-fraction {args.extras_overhead_fraction} (no measurement)"
    if measured_extra is not None and seconds_per_frame > 0:
        extras_fraction = min(0.5, max(0.0, measured_extra / seconds_per_frame))
        extras_fraction_source = (f"measured at the bench stage: {measured_extra} s a frame of extras against {seconds_per_frame:.4f} s "
                                  f"of production wall time a frame; an upper bound")
    production_hours = args.total_ns / production_speed * 24.0 * (1.0 + extras_fraction)
    equil_hours = len(args.order.split(",")) * one["equilibration_wall_s"] / 3600.0
    # --overhead-hours (0.15) is cost_plan.py's allowance for boot, pip install, the gate, the three equilibrations and the uploads; the
    # runner has measured one equilibration, so it raises the allowance if three of them plus three minutes would not fit inside it.
    overhead_hours = max(args.overhead_hours, equil_hours + 0.05)
    result["gate_to_production"] = args.gate_to_production
    result["ns_per_day_4fs_timed_gate"] = round(gate_speed, 1)
    result["ns_per_day_production_equivalent"] = round(production_speed, 1)
    result["extras_overhead_fraction"] = round(extras_fraction, 5)
    result["extras_overhead_fraction_source"] = extras_fraction_source
    result["equilibration_hours_measured"] = round(equil_hours, 4)
    result["overhead_hours_used"] = round(overhead_hours, 4)
    result["projected_hours_gate"] = round(production_hours + overhead_hours, 2)
    result["projected_hours_production_only"] = round(production_hours, 2)
    result["all_in_hourly_rate_usd"] = round(rate, 6)
    result["real_total_cost_usd_gate"] = round((production_hours + overhead_hours) * rate + args.overhead_usd, 2)
    spendable_hours = (args.budget_usd - args.overhead_usd) / rate - overhead_hours
    result["slowest_ns_per_day_that_passes"] = (round(args.total_ns * 24.0 * (1.0 + extras_fraction) / spendable_hours, 1)
                                                if spendable_hours > 0 else None)
    result["slowest_gate_reading_that_passes"] = (round(result["slowest_ns_per_day_that_passes"] * args.gate_to_production, 1)
                                                 if result["slowest_ns_per_day_that_passes"] else None)
    result["all_stable"] = bool(one["stable_by_rule"])
    ignore = bool(os.environ.get("RUNNER_TEST_IGNORE_STABILITY"))        # tests on a CPU, where 40 ps of equilibration is not an equilibrium
    result["passes"] = bool((result["all_stable"] or ignore) and result["real_total_cost_usd_gate"] <= args.budget_usd)
    write_json(Path(args.out) / "bench.json", result)
    try_put(args, Path(args.out) / "bench.json", "bench.json")
    break_even = (f"it would fail below {result['slowest_ns_per_day_that_passes']} ns/day of production, "
                  f"i.e. a timed window under {result['slowest_gate_reading_that_passes']} ns/day"
                  if result["slowest_ns_per_day_that_passes"] else "no speed passes: the budget is at or under the overhead")
    log(f"gate: real_total_cost = ({args.total_ns:g} / ({gate_speed} / {args.gate_to_production}) * 24 * "
        f"{1.0 + extras_fraction:.4f} + {overhead_hours:.2f}) * {rate:.6f} + {args.overhead_usd} = "
        f"${result['real_total_cost_usd_gate']} against ${args.budget_usd} ({break_even}); stable={result['all_stable']}; "
        f"extras_selftest={result.get('extras_selftest')}, extras_overhead={extras_fraction:.4f} "
        f"[{extras_fraction_source}]; passes={result['passes']}")
    return result


# ----------------------------------------------------------------------------------------------------------------- main
def main() -> int:
    global LOG
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("all", "bench", "produce"))
    parser.add_argument("--systems", required=True, help="directory with systems.json, <STATE>_solvated.pdb, <STATE>_box.json, references.npz")
    parser.add_argument("--out", required=True)
    parser.add_argument("--order", default=DEFAULT_ORDER)
    parser.add_argument("--platform", default="CUDA")
    parser.add_argument("--precision", default="mixed")
    parser.add_argument("--timestep-fs", type=float, default=4.0)
    parser.add_argument("--production-ps", type=float, default=70000.0)
    parser.add_argument("--segment-ps", type=float, default=1000.0)
    parser.add_argument("--frame-ps", type=float, default=10.0)
    parser.add_argument("--equil-scale", type=float, default=1.0, help="multiplies the length of every equilibration stage (tests only)")
    parser.add_argument("--seed-base", type=int, default=1300, help="seed = base + 100 + replica number: 1401, 1402, 1403")
    parser.add_argument("--hourly-rate", type=float, default=0.8048, help="g6.xlarge On-Demand, us-east-1")
    parser.add_argument("--extras-usd-per-hour", type=float, default=0.021438,
                        help="EBS 150 GB gp3 (150 x $0.08 per GB-month / 730 h = $0.016438/h) and one public IPv4 ($0.005/h): the all-in rate "
                             "is this plus --hourly-rate, i.e. $0.826238/h, the same rate cost_plan.py uses. The volume was 75 GB until "
                             "2026-12-28, when attempt 1 measured 22.77 GB free and the disk gate stopped the run. S3 is NOT in here: it is the "
                             "flat --overhead-usd")
    parser.add_argument("--budget-usd", type=float, default=15.0)
    parser.add_argument("--overhead-usd", type=float, default=0.15,
                        help="the flat charge that is not an instance hour: S3 storage and requests for three tars of about 2.7 GB "
                             "(about 8.1 GB for 14 days at $0.023 per GB-month is about $0.09, plus requests), as in cost_plan.py. It was "
                             "$0.05 while a replica was only its protein frames")
    parser.add_argument("--overhead-hours", type=float, default=0.15,
                        help="instance hours that are not production: boot, pip install, the gate, the three equilibrations and the uploads "
                             "(experiment 12 measured 0.07 h of non-replica time; 0.15 h is margin). The gate raises it if the equilibration "
                             "it measured says three of them would not fit")
    parser.add_argument("--gate-to-production", type=float, default=1.05,
                        help="how much faster the gate's timed window reads than production sustains; the gate divides its own speed by this "
                             "before projecting hours and cost (experiment 12 measured 534.7/508.34 = 1.052 for 4AKE and 859.6/829.54 = "
                             "1.036 for 1AKE)")
    parser.add_argument("--total-ns", type=float, default=210.0)
    parser.add_argument("--bench-seconds", type=float, default=60.0)
    parser.add_argument("--clearance-ps", type=float, default=100.0, help="how often the periodic-image clearance is measured")
    parser.add_argument("--pbc-warn-nm", type=float, default=1.2, help="log a warning below this image clearance")
    parser.add_argument("--pbc-abort-nm", type=float, default=1.0, help="flag the replica and stop below this (the nonbonded cutoff)")
    parser.add_argument("--box-gate-min-edge-nm", type=float, default=8.75,
                        help="the equilibrated box edge this experiment is designed around; below it a replica does not start production "
                             "(see Replica.box_gate for where 8.75 comes from)")
    parser.add_argument("--min-free-gb", type=float, default=25.0,
                        help="free space the bench stage insists on before production starts, in GB (10^9 bytes). Three replicas and "
                             "their tars are about 16.2 GB (estimated), so 25 GB is about 1.5 times what the run writes. The AMI's own "
                             "free share of the volume was unmeasured until attempt 1 of 2026-12-28 found 22.77 GB of 75 GB, which is why "
                             "this is a gate and not an assumption; the volume is 150 GB from attempt 2 on")
    parser.add_argument("--full-frame-ps", type=float, default=100.0,
                        help="how often a FULL-SYSTEM frame is saved in production: protein, water and ions, positions in "
                             "full_NNNN.dcd and velocities and forces in full_NNNN.npz. 0 switches both off. Output only: it changes "
                             "no force, no step and no seed")
    parser.add_argument("--no-extras-npz", action="store_false", dest="extras_npz",
                        help="do not write extra_NNNN.npz (the protein's velocities, forces and energies at every frame). Output only")
    parser.add_argument("--extras-overhead-fraction", type=float, default=0.01,
                        help="the fraction of production wall time the dataset writers are assumed to cost when the bench stage could "
                             "not measure it; the gate replaces it with its own measurement and prints which it used")
    parser.add_argument("--s3-bucket", default="")
    parser.add_argument("--s3-prefix", default=S3_PREFIX)
    parser.add_argument("--terminate-on-exit", action="store_true")
    parser.add_argument("--fail-after-segment", type=int, default=0, help="test hook")
    parser.add_argument("--bench-states", default="1AKE", help="tests only: which states the gate times")
    parser.add_argument("--attempts", type=int, default=2, help="how many times a replica is tried; a retry resumes from its last checkpoint")
    parser.add_argument("--max-hours", type=float, default=0.0, help="do not start another replica after this many hours (0: no limit)")
    args = parser.parse_args()
    if args.terminate_on_exit and not args.s3_bucket:
        parser.error("--terminate-on-exit without --s3-bucket would switch the machine off with the only copy of the frames on it")
    prefix = args.s3_prefix.strip("/")
    if prefix != S3_PREFIX and not prefix.startswith(S3_PREFIX + "/"):
        parser.error(f"--s3-prefix must be {S3_PREFIX} or below it: experiment 12's objects live under exp12/ and are not to be touched")
    args.s3_prefix = prefix
    Path(args.out).mkdir(parents=True, exist_ok=True)
    LOG = Path(args.out) / "run.log"
    started = time.time()
    summary = {"started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "argv": sys.argv[1:], "replicas": {}}
    current = None
    try:
        if args.s3_bucket:
            try:
                s3_probe(args)
                log("S3 write probe ok: this machine can write to the bucket and S3 verifies the checksum")
            except Exception as error:
                return finish(args, 6, f"S3 write probe failed, nothing was started: {error}", summary)
        if args.command in ("all", "bench"):
            try:
                result = bench(args, summary)
            except ExtrasSelfTest as failure:
                # bench() has already written and uploaded bench.json with extras_selftest false and the reason in it.
                summary["extras_selftest_failed"] = str(failure)
                return finish(args, 8, f"the dataset writers failed their self-test on the instance: {failure}", summary)
            except DiskFree as failure:
                # bench() has already written and uploaded bench.json with stopped_at disk_free and both numbers in it.
                summary["disk_free_failed"] = str(failure)
                return finish(args, 9, f"not enough free space for what this run writes: {failure}", summary)
            summary["bench"] = result
            if not result["passes"]:
                why = ("4 fs failed the stability rule" if not result["all_stable"]
                       else f"projected cost ${result['real_total_cost_usd_gate']} is over the ${args.budget_usd} budget")
                return finish(args, 3, "gate failed: " + why, summary)
            if args.command == "all":
                rearm_deadman(result["projected_hours_gate"] + 3.0)
        if args.command in ("all", "produce"):
            summary["replicas_done"] = []
            for item in args.order.split(","):
                state, number = item.split("_r")
                if args.max_hours and (time.time() - started) / 3600.0 > args.max_hours:
                    return finish(args, 5, f"stopped before {item}: past --max-hours {args.max_hours}", summary)
                rep = current = Replica(args, state, int(number))
                t0 = time.time()
                for attempt in range(1, args.attempts + 1):
                    try:
                        status = rep.produce(args.fail_after_segment if attempt == 1 else 0)
                        break
                    except (PBCFlag, BoxGate):
                        raise                                   # a flagged replica is never retried: the frames past the flag are not usable
                    except Exception:
                        log(f"{rep.name}: attempt {attempt} of {args.attempts} failed\n" + traceback.format_exc())
                        if attempt >= args.attempts:
                            raise
                        rep = current = Replica(args, state, int(number))        # a fresh context; produce() resumes from status.json
                tar = rep.package()
                up = s3_put_verified(args, tar, f"{rep.name}.tar")
                summary["replicas"][rep.name] = {"tar": tar.name, "tar_bytes": tar.stat().st_size, "tar_sha256": sha256_file(tar), "s3": up,
                                                 "meta": status.get("meta"), "segments": status.get("segments_done"),
                                                 "clearance_min_nm": status.get("clearance_min_nm"),
                                                 "clearance_warnings": status.get("clearance_warnings"),
                                                 "extras_failed": status.get("extras_failed"),
                                                 "extras_setup_failed": status.get("extras_setup_failed"),
                                                 "files_hashed": len(status.get("segment_sha256", {})),
                                                 "wall_s": round(time.time() - t0, 1)}
                summary["replicas"][rep.name]["disk_free_gb_after_upload"] = round(free_gb(args.out), 2)
                summary["replicas_done"].append(rep.name)
                write_json(Path(args.out) / "summary.json", summary)
                try_put(args, Path(args.out) / "summary.json", "summary.json")
                try_put(args, rep.dir / "clearance.tsv", f"clearance_{rep.name}.tsv")
                log(f"{rep.name}: complete and uploaded ({up.get('bytes')} bytes)")
                del rep
        return finish(args, 0, "all requested replicas complete and uploaded", summary)
    except (PBCFlag, BoxGate) as flag:
        stage = "FLAG_PBC" if isinstance(flag, PBCFlag) else "FLAG_BOX"
        log(f"{stage}: {flag}")
        summary[stage.lower()] = {"replica": getattr(current, "name", None), "detail": str(flag),
                                  "clearance_min_nm": None if current is None or current.clearance_min_nm == math.inf
                                  else round(current.clearance_min_nm, 4)}
        if current is not None:
            try:
                current.flag(stage, str(flag))
                try_put(args, current.dir / "clearance.tsv", f"clearance_{current.name}.tsv")
                if args.s3_bucket:                               # the disk is deleted with the instance: upload what there is
                    s3_put_verified(args, current.package(include_partial=True), f"flagged_{current.name}.tar")
            except Exception as error:
                log(f"could not package the flagged replica: {error}")
        return finish(args, 7, f"{stage}: {flag}", summary)
    except Exception:
        text = traceback.format_exc()
        log("FATAL\n" + text)
        if current is not None and args.s3_bucket:      # the replica in flight is on a disk that is deleted with the instance
            try:
                # include_partial: the segment in flight has up to 100 frames in its .part file, which closing the file flushed.
                # Experiment 12's package() dropped them; nothing downstream has to read them, and a tar is cheaper than losing 1 ns.
                try_put(args, current.package(include_partial=True), f"partial_{current.name}.tar")
            except Exception as error:
                log(f"could not package the partial replica: {error}")
        return finish(args, 4, "fatal error: " + text.strip().splitlines()[-1], summary)


if __name__ == "__main__":
    sys.exit(main())
