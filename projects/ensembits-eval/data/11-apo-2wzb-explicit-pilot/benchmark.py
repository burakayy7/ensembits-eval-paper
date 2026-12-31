"""Throughput benchmark for the apo 2WZB pilot. NOT a run: it makes no frames and judges nothing.

UNTRACKED ON PURPOSE: it lives in the project's git-ignored data/ because tools/check_layout.py rejects an import of openmm that PROJECT.toml
does not declare, and declaring it would put an MD engine in this project's environment, which is the person running this's decision.

It is deliberately outside the platform (it calls OpenMM directly, in `.venvs/openmm`) because the platform has no setting
for the two things being compared here, the box shape and the CHARMM36m file. Every production frame of experiment 11 has to
come from `python3 -m assay` (README, "Open decisions"); nothing in this file writes a trajectory or touches `data/runs/`.
It reads experiment 08's clean 2WZB chain A (`data/inputs/ensembits-eval-08/pgk_closed.pdb`) and writes nothing in the repository.

    ../../.venvs/openmm/bin/python -I benchmark.py counts            # particle counts: cube vs rhombic dodecahedron, two paddings
    ../../.venvs/openmm/bin/python -I benchmark.py time FF SHAPE PRECISION [PADDING] [WINDOWS] [STEPS]
        FF = amber14 | charmm36m ; SHAPE = cube | dodecahedron ; PRECISION = single | mixed
        (run from the repository root: .venvs/openmm/bin/python -I projects/ensembits-eval/data/11-apo-2wzb-explicit-pilot/benchmark.py ...)
    The results it printed are in results/11-apo-2wzb-explicit-pilot/benchmark.json.
"""
import json
import sys
import time
from pathlib import Path

import pdbfixer
import openmm as mm
from openmm import app, unit

ROOT = Path(__file__).resolve().parents[4]
PDB = ROOT / "data/inputs/ensembits-eval-08/pgk_closed.pdb"      # experiment 08's clean 2WZB chain A: no ligand, ion or water
NM = unit.nanometer


def forcefield(kind):
    if kind == "amber14":
        return app.ForceField("amber14-all.xml", "amber14/tip3p.xml")
    if kind == "charmm36m":                                      # charmm36_2024.xml is generated from par_all36m_prot.prm (its own Info block)
        return app.ForceField("charmm36_2024.xml", "charmm36_2024/water.xml")
    raise SystemExit(kind)


def build(kind, shape, padding):
    fx = pdbfixer.PDBFixer(str(PDB))
    fx.findMissingResidues()
    # the platform builds INTERNAL gaps only and leaves chain ends alone (experiment 08): drop the terminal entries
    chain = list(fx.topology.chains())[0]
    n = len(list(chain.residues()))
    fx.missingResidues = {k: v for k, v in fx.missingResidues.items() if 0 < k[1] < n}
    fx.findMissingAtoms()
    fx.addMissingAtoms()
    ff = forcefield(kind)
    m = app.Modeller(fx.topology, fx.positions)
    if kind == "amber14":
        m.addHydrogens(ff, pH=7.0)
    else:
        m.addHydrogens(ff, pH=7.0)
    n_protein = m.topology.getNumAtoms()
    m.addSolvent(ff, model="tip3p", padding=padding * NM, boxShape=shape, ionicStrength=0.15 * unit.molar, neutralize=True)
    return ff, m, n_protein


def system_of(ff, m, kind):
    if kind == "amber14":
        return ff.createSystem(m.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * NM, constraints=app.HBonds, rigidWater=True)
    return ff.createSystem(m.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.2 * NM, switchDistance=1.0 * NM, constraints=app.HBonds, rigidWater=True)


def volume(m):
    v = m.topology.getPeriodicBoxVectors()
    a, b, c = [x.value_in_unit(NM) for x in v]
    return abs(a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]))


def main():
    mode = sys.argv[1]
    if mode == "counts":
        out = {}
        for shape in ("cube", "dodecahedron"):
            for padding in (1.0, 1.2):
                ff, m, n_protein = build("amber14", shape, padding)
                waters = sum(1 for r in m.topology.residues() if r.name == "HOH")
                out[f"{shape} {padding}"] = {"atoms": m.topology.getNumAtoms(), "protein_atoms_with_H": n_protein, "waters": waters, "box_nm3": round(volume(m), 1)}
                print(shape, padding, out[f"{shape} {padding}"], flush=True)
        print(json.dumps(out))
        return
    kind, shape, precision = sys.argv[2:5]
    padding = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
    windows = int(sys.argv[6]) if len(sys.argv) > 6 else 3
    steps = int(sys.argv[7]) if len(sys.argv) > 7 else 4000
    t0 = time.time()
    ff, m, n_protein = build(kind, shape, padding)
    system = system_of(ff, m, kind)
    system.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, 310 * unit.kelvin, 25))
    integrator = mm.LangevinMiddleIntegrator(310 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    platform = mm.Platform.getPlatformByName("OpenCL")
    try:
        sim = app.Simulation(m.topology, system, integrator, platform, {"Precision": precision})
    except Exception as exc:                                     # the mixed context is refused on this GPU: say so, with the message
        print(json.dumps({"kind": kind, "shape": shape, "precision": precision, "atoms": m.topology.getNumAtoms(), "refused": str(exc)[:300]}))
        return
    sim.context.setPositions(m.positions)
    sim.minimizeEnergy(maxIterations=200)
    e = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    sim.context.setVelocitiesToTemperature(310 * unit.kelvin)
    sim.step(500)                                                # warm-up, not timed
    sim.context.getState(getEnergy=True)
    rates = []
    for w in range(windows):
        a = time.time()
        sim.step(steps)
        st = sim.context.getState(getEnergy=True)               # forces the GPU to finish
        dt = time.time() - a
        rates.append(steps * 0.002 * 1e-3 / dt * 86400)           # ns/day at 2 fs
        print(f"  window {w + 1}: {rates[-1]:.1f} ns/day ({dt:.0f} s for {steps * 0.002:.0f} ps)", flush=True)
    props = platform.getPropertyValue(sim.context, "Precision"), platform.getPropertyValue(sim.context, "DeviceName") if "DeviceName" in platform.getPropertyNames() else "?"
    out = {"kind": kind, "shape": shape, "precision_requested": precision, "precision_used": props[0], "device": props[1], "padding_nm": padding,
           "atoms": m.topology.getNumAtoms(), "protein_atoms_with_H": n_protein, "box_nm3": round(volume(m), 1), "cutoff_nm": 1.0 if kind == "amber14" else 1.2,
           "potential_after_minimise_kJ_mol": e, "finite": bool(e == e), "ns_per_day_by_window": [round(r, 1) for r in rates], "setup_seconds": round(time.time() - t0 - sum(steps * 0.002 * 1e-3 / r * 86400 for r in rates)),
           "openmm": mm.__version__}
    print(json.dumps(out))


main()
