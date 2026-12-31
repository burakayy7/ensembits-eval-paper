#!/usr/bin/env python3
"""Experiment 12: explicit-solvent adenylate kinase, 4AKE (open) and 1AKE (closed), three replicas each, 70 ns per replica.

A standalone OpenMM script. It runs on a rented GPU and it is also what the CPU tests of this repository run (with tiny lengths), so
that the code that spends the money is the code that was tested. It imports only the standard library, numpy and openmm.

    run_explicit.py all     --systems DIR --out DIR [--s3-bucket B --s3-prefix P] [--terminate-on-exit]
    run_explicit.py bench   ...   the 5-minute throughput and 4 fs sanity gate, then stop
    run_explicit.py produce ...   the interleaved production, no gate

What it does, in order (README.md of this experiment is the specification; this file does not change it):

  bench   For 4AKE and for 1AKE: the full equilibration, then a timed 4 fs window (mixed precision on CUDA), then 10 ps at 2 fs, 10 at 4 fs, 10 at 4 fs and 10 at 2 fs
          from the same state to compare mean temperature and mean potential energy. real_total_cost is computed with the
          brief's formula, (420 / ns_per_day_4AKE) * 24 * hourly_rate + overhead, and **the run is abandoned, logs uploaded and the
          machine switched off when it exceeds the budget or when 4 fs is not stable**. Also reported: the same cost with each state at
          its own speed, which is the better estimate and is not what the gate uses.
  produce For each replica in the order given (default 4AKE_r1, 1AKE_r1, 4AKE_r2, 1AKE_r2, 4AKE_r3, 1AKE_r3): minimise, heat, a
          heavy-atom-restrained equilibration released in steps, then 70 ns of production at 4 fs in segments of 1 ns. Each segment is a
          protein-only DCD of 100 frames (every 10 ps), a metrics file (RMSD to both crystals, radius of gyration, temperature, energy,
          volume, one line per frame) and a checkpoint. A finished replica is tarred, uploaded with a SHA-256 the server verifies, read
          back with `head-object` and compared, and only then is the next replica started.

Resume: a replica's `status.json` names the last complete segment N; `ckpt_NNNN.chk` is the state at its end. A segment is complete only
when its DCD has been renamed from `.part`, its metrics written, its checkpoint renamed into place and `status.json` rewritten, in that
order. Anything past N is deleted on restart. Equilibration is not resumed: an interrupted one starts again from the solvated start.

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
DEFAULT_ORDER = "4AKE_r1,1AKE_r1,4AKE_r2,1AKE_r2,4AKE_r3,1AKE_r3"
STATES = ("4AKE", "1AKE")
# The equilibration, as (label, timestep fs, temperature K, restraint k kJ/mol/nm^2, picoseconds). k multiplies d^2, as in the platform's
# adapter. Heating at 2 fs from 50 K in a minimised box, then 4 fs, then the restraint released in steps and finally removed.
EQUIL_SCHEDULE = (
    ("heat50", 2.0, 50.0, 1000.0, 5.0), ("heat100", 2.0, 100.0, 1000.0, 5.0), ("heat150", 2.0, 150.0, 1000.0, 5.0),
    ("heat200", 2.0, 200.0, 1000.0, 5.0), ("heat250", 2.0, 250.0, 1000.0, 5.0), ("heat310", 2.0, 310.0, 1000.0, 5.0),
    ("hold1000", 4.0, 310.0, 1000.0, 50.0),
    ("release300", 4.0, 310.0, 300.0, 20.0), ("release100", 4.0, 310.0, 100.0, 20.0),
    ("release30", 4.0, 310.0, 30.0, 20.0), ("release10", 4.0, 310.0, 10.0, 20.0),
)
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
    def measure(self, t_ps: float, stage: str, k: float) -> tuple:
        st = self.sim.context.getState(getPositions=True, getEnergy=True)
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

    def set_temperature(self, kelvin: float) -> None:
        self.sim.integrator.setTemperature(kelvin * unit.kelvin)
        self.sim.context.setParameter(openmm.MonteCarloBarostat.Temperature(), kelvin)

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
        return meta

    # -- production
    def produce(self, fail_after_segment: int = 0) -> dict:
        a = self.args
        self.dir.mkdir(parents=True, exist_ok=True)
        status_path = self.dir / "status.json"
        status = json.loads(status_path.read_text()) if status_path.exists() else {}
        steps_per_frame = int(round(a.frame_ps * 1000.0 / a.timestep_fs))
        frames_per_segment = int(round(a.segment_ps / a.frame_ps))
        n_segments = int(round(a.production_ps / a.segment_ps))
        done = int(status.get("segments_done", 0))
        t_start = time.time()
        if status.get("stage") == "complete" and done == n_segments:
            log(f"{self.name}: already complete")
            return status
        self.build()
        meta = status.get("meta")
        if done == 0:
            for stale in list(self.dir.glob("seg_*")) + list(self.dir.glob("ckpt_*")):
                stale.unlink()
            meta = self.equilibrate()
            meta["platform"] = self.platform_description()
            meta["seed"] = self.seed
            meta["timestep_fs"] = a.timestep_fs
            meta["frame_ps"], meta["segment_ps"], meta["production_ps"] = a.frame_ps, a.segment_ps, a.production_ps
            ckpt = self.dir / "ckpt_0000.chk"
            self.sim.saveCheckpoint(str(ckpt) + ".tmp")
            durable_replace(Path(str(ckpt) + ".tmp"), ckpt)
            status = {"stage": "production", "segments_done": 0, "meta": meta, "segment_wall_s": [], "segment_sha256": {}}
            write_json(status_path, status)
        else:
            for stale in list(self.dir.glob("seg_*")) + list(self.dir.glob("ckpt_*")):
                index = int(stale.name.split("_")[1].split(".")[0])
                if index > done or stale.name.endswith(".part"):
                    stale.unlink()
            self.sim.loadCheckpoint(str(self.dir / f"ckpt_{done:04d}.chk"))
            self.sim.integrator.setStepSize(a.timestep_fs * unit.femtoseconds)
            self.set_temperature(TEMPERATURE_K)
            self.sim.context.setParameter("k_restraint", 0.0)
            log(f"{self.name}: resuming after segment {done} of {n_segments}")
        for seg in range(done + 1, n_segments + 1):
            t0 = time.time()
            part = self.dir / f"seg_{seg:04d}.dcd.part"
            rows = []
            with open(part, "wb") as handle:
                dcd = app.DCDFile(handle, self.protein_topology, a.timestep_fs / 1000.0 * unit.picoseconds,
                                  firstStep=((seg - 1) * frames_per_segment + 1) * steps_per_frame, interval=steps_per_frame)
                for frame in range(1, frames_per_segment + 1):
                    self.sim.integrator.step(steps_per_frame)
                    t_ps = (seg - 1) * a.segment_ps + frame * a.frame_ps
                    row, st = self.measure(t_ps, "production", 0.0)
                    if not all(np.isfinite(row[3:])):
                        raise RuntimeError(f"{self.name}: a non-finite value at {t_ps} ps")
                    xyz = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)[: self.n_protein]
                    dcd.writeModel(xyz * unit.nanometer, periodicBoxVectors=st.getPeriodicBoxVectors())
                    rows.append(row)
                handle.flush()
                os.fsync(handle.fileno())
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
            status["stage"] = "complete" if seg == n_segments else "production"
            write_json(status_path, status)
            old = self.dir / f"ckpt_{seg - 2:04d}.chk"
            if old.exists():
                old.unlink()
            ns_day = a.segment_ps / 1000.0 / wall * 86400.0
            last = rows[-1]
            log(f"{self.name}: segment {seg}/{n_segments} {wall:.1f} s ({ns_day:.0f} ns/day); t={last[1]} ps "
                f"rmsd4AKE {last[3]} A rmsd1AKE {last[4]} A Rg {last[5]} A T {last[6]} K")
            if fail_after_segment and seg == fail_after_segment:
                raise RuntimeError(f"--fail-after-segment {seg}: the test hook stops here")
        status["wall_s_this_invocation"] = round(time.time() - t_start, 1)
        write_json(status_path, status)
        return status

    def package(self) -> Path:
        """One uncompressed tar per replica: the frames, the logs, the start structure and the status. The last checkpoint rides along."""
        tar_path = Path(self.args.out) / f"{self.name}.tar"
        with tarfile.open(tar_path, "w") as tar:
            for item in sorted(self.dir.iterdir()):
                if item.suffix in (".part", ".tmp"):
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
    payload.write_text("experiment 12 write probe " + time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + "\n")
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
def bench(args, summary: dict) -> dict:
    result = {"states": {}, "budget_usd": args.budget_usd, "hourly_rate_usd": args.hourly_rate, "overhead_usd": args.overhead_usd,
              "total_ns": args.total_ns}
    for state in args.bench_states.split(","):
        rep = Replica(args, state, 0)
        rep.dir = Path(args.out) / f"bench_{state}"
        rep.dir.mkdir(parents=True, exist_ok=True)
        rep.build()
        desc = rep.platform_description()
        log(f"bench {state}: {desc}")
        eq = rep.equilibrate()
        ctx, integ = rep.sim.context, rep.sim.integrator
        seconds = args.bench_seconds if state == "4AKE" else args.bench_seconds / 2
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
            "frame0_rmsd_4ake_A": eq["frame0_rmsd_4ake_A"], "frame0_rmsd_1ake_A": eq["frame0_rmsd_1ake_A"]}
        log(f"bench {state}: {ns_day:.0f} ns/day; 2 fs vs 4 fs dT {d_t:+.2f} K, dPE {d_pe:+.0f} kJ/mol; stable={stable}")
        ctx = integ = None
        del rep
    if set(result["states"]) != set(STATES):
        result["passes"] = False
        write_json(Path(args.out) / "bench.json", result)
        log("bench of a subset of the states (tests only): no cost gate computed")
        return result
    s4, s1 = result["states"]["4AKE"], result["states"]["1AKE"]
    per_state_ns = args.total_ns / 2.0
    conservative_hours = args.total_ns / s4["ns_per_day_4fs_timed"] * 24.0
    weighted_hours = (per_state_ns / s4["ns_per_day_4fs_timed"] + per_state_ns / s1["ns_per_day_4fs_timed"]) * 24.0
    equil_hours = 3 * (s4["equilibration_wall_s"] + s1["equilibration_wall_s"]) / 3600.0
    result["real_total_cost_usd_gate"] = round(conservative_hours * args.hourly_rate + args.overhead_usd, 2)
    result["real_total_cost_usd_each_state_at_own_speed"] = round((weighted_hours + equil_hours) * args.hourly_rate + args.overhead_usd, 2)
    result["projected_hours_gate"] = round(conservative_hours, 2)
    result["projected_hours_each_state_at_own_speed"] = round(weighted_hours + equil_hours, 2)
    result["all_stable"] = bool(s4["stable_by_rule"] and s1["stable_by_rule"])
    ignore = bool(os.environ.get("RUNNER_TEST_IGNORE_STABILITY"))        # tests on a CPU, where 40 ps of equilibration is not an equilibrium
    result["passes"] = bool((result["all_stable"] or ignore) and result["real_total_cost_usd_gate"] <= args.budget_usd)
    write_json(Path(args.out) / "bench.json", result)
    try_put(args, Path(args.out) / "bench.json", "bench.json")
    log(f"gate: real_total_cost = ({args.total_ns:g} / {s4['ns_per_day_4fs_timed']}) * 24 * {args.hourly_rate} + {args.overhead_usd} = "
        f"${result['real_total_cost_usd_gate']} against ${args.budget_usd}; each state at its own speed ${result['real_total_cost_usd_each_state_at_own_speed']}; "
        f"stable={result['all_stable']}; passes={result['passes']}")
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
    parser.add_argument("--seed-base", type=int, default=1200)
    parser.add_argument("--hourly-rate", type=float, default=0.8048)
    parser.add_argument("--budget-usd", type=float, default=35.0)
    parser.add_argument("--overhead-usd", type=float, default=0.5)
    parser.add_argument("--total-ns", type=float, default=420.0)
    parser.add_argument("--bench-seconds", type=float, default=60.0)
    parser.add_argument("--s3-bucket", default="")
    parser.add_argument("--s3-prefix", default="exp12")
    parser.add_argument("--terminate-on-exit", action="store_true")
    parser.add_argument("--fail-after-segment", type=int, default=0, help="test hook")
    parser.add_argument("--bench-states", default="4AKE,1AKE", help="tests only: which states the gate times (the gate needs both)")
    parser.add_argument("--attempts", type=int, default=2, help="how many times a replica is tried; a retry resumes from its last checkpoint")
    parser.add_argument("--max-hours", type=float, default=0.0, help="do not start another replica after this many hours (0: no limit)")
    args = parser.parse_args()
    if args.terminate_on_exit and not args.s3_bucket:
        parser.error("--terminate-on-exit without --s3-bucket would switch the machine off with the only copy of the frames on it")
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
            result = bench(args, summary)
            summary["bench"] = result
            if not result["passes"]:
                why = ("4 fs failed the stability rule" if not result["all_stable"]
                       else f"projected cost ${result['real_total_cost_usd_gate']} is over the ${args.budget_usd} budget")
                return finish(args, 3, "gate failed: " + why, summary)
            if args.command == "all":
                rearm_deadman(result["projected_hours_each_state_at_own_speed"] + 3.0)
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
                    except Exception:
                        log(f"{rep.name}: attempt {attempt} of {args.attempts} failed\n" + traceback.format_exc())
                        if attempt >= args.attempts:
                            raise
                        rep = current = Replica(args, state, int(number))        # a fresh context; produce() resumes from status.json
                tar = rep.package()
                up = s3_put_verified(args, tar, f"{rep.name}.tar")
                summary["replicas"][rep.name] = {"tar": tar.name, "tar_bytes": tar.stat().st_size, "tar_sha256": sha256_file(tar), "s3": up,
                                                 "meta": status.get("meta"), "segments": status.get("segments_done"),
                                                 "wall_s": round(time.time() - t0, 1)}
                summary["replicas_done"].append(rep.name)
                write_json(Path(args.out) / "summary.json", summary)
                try_put(args, Path(args.out) / "summary.json", "summary.json")
                log(f"{rep.name}: complete and uploaded ({up.get('bytes')} bytes)")
                del rep
        return finish(args, 0, "all requested replicas complete and uploaded", summary)
    except Exception:
        text = traceback.format_exc()
        log("FATAL\n" + text)
        if current is not None and args.s3_bucket:      # the replica in flight is on a disk that is deleted with the instance
            try:
                try_put(args, current.package(), f"partial_{current.name}.tar")
            except Exception as error:
                log(f"could not package the partial replica: {error}")
        return finish(args, 4, "fatal error: " + text.strip().splitlines()[-1], summary)


if __name__ == "__main__":
    sys.exit(main())
