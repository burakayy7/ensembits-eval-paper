"""Build the two solvated adenylate-kinase systems for experiment 12, once, on this machine's CPU.

    .venvs/openmm/bin/python -I experiments/12-adk-explicit-validation/build_systems.py [--seed N] [--out DIR]

Nothing here costs money and nothing is simulated beyond a handful of steps that prove the system can be built and stepped.
The two inputs are the files of experiments 02, 03 and 05 (`data/inputs/4ake.pdb`, `data/inputs/1ake.pdb`, SHA-256 checked against
`experiments/05-multiframe-hinge-benchmark/structures.json`), **chain A**, the ligand AP5 of 1AKE and every water and ion removed.

Why it builds once and ships the result: `Modeller.addSolvent` is not deterministic in the atom count (experiment 11 saw 41,799 to
45,150 atoms over eight builds of one input). A run on a rented GPU must start from the system that was hashed, so the solvated
coordinates and the box are written here and the instance never solvates anything.

The recipe mirrors `assay/engines/scripts/openmm_adapter.py` (PDBFixer for heavy atoms only, `Modeller.addHydrogens` at pH 7.0,
`addSolvent` with 1.0 nm padding and 0.15 M NaCl, neutralised) except for the two changes the brief asks for: the force field is
`amber14/protein.ff14SB.xml` + `amber14/tip3p.xml`, and the box is a rhombic dodecahedron.

Run from the project's tree with an interpreter that has openmm and pdbfixer (`.venvs/openmm`). Never from inside a data directory.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import random
import sys
import time
from pathlib import Path

import numpy as np
from openmm import Platform, VerletIntegrator, unit
from openmm import app
from pdbfixer import PDBFixer

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
REPO = PROJECT.parents[1]
STATES = {
    "4AKE": {"input": REPO / "data" / "inputs" / "4ake.pdb",
             "sha256": "ff798ee8791878eb58bac1c6bed32042f51b455512ac93b50bda8fa0ff0e7f78", "role": "open"},
    "1AKE": {"input": REPO / "data" / "inputs" / "1ake.pdb",
             "sha256": "651e952f55f1317f50f4e82b7f0e99053397032cd8da5b2896f79d0af9f619a9", "role": "closed"},
}
FORCEFIELD_FILES = ("amber14/protein.ff14SB.xml", "amber14/tip3p.xml")
PADDING_NM = 1.0
SALT_MOLAR = 0.15
PH = 7.0
CHAIN = "A"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ca_of(topology, positions, residue_numbers=None):
    """C-alpha coordinates (nm) of the protein residues, in file order, with their residue numbers."""
    numbers, xyz = [], []
    for residue in topology.residues():
        for atom in residue.atoms():
            if atom.name == "CA":
                numbers.append(int(residue.id))
                xyz.append(positions[atom.index].value_in_unit(unit.nanometer))
    return numbers, np.array(xyz)


def build(state: str, out: Path, seed: int) -> dict:
    spec = STATES[state]
    if sha256(spec["input"]) != spec["sha256"]:
        raise SystemExit(f"{spec['input']} is not the file experiment 05 recorded for {state}")
    random.seed(seed)
    np.random.seed(seed)

    fixer = PDBFixer(filename=str(spec["input"]))
    chains = list(fixer.topology.chains())
    drop = [i for i, c in enumerate(chains) if c.id != CHAIN]
    fixer.removeChains(chainIndices=drop)
    amino = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR",
             "TRP", "TYR", "VAL"}
    hetero = sorted({r.name for r in fixer.topology.residues() if r.name not in amino})
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingResidues()
    missing_residues = {str(k): list(v) for k, v in fixer.missingResidues.items()}
    fixer.findNonstandardResidues()
    nonstandard = [(r.name, r.id) for r, _ in fixer.nonstandardResidues]
    fixer.findMissingAtoms()
    missing_atoms = len(fixer.missingAtoms)
    fixer.addMissingAtoms()

    forcefield = app.ForceField(*FORCEFIELD_FILES)
    modeller = app.Modeller(fixer.topology, fixer.positions)
    modeller.addHydrogens(forcefield, pH=PH)
    n_protein = modeller.topology.getNumAtoms()
    residues = [(r.name, r.id) for r in modeller.topology.residues()]
    ca_numbers, ca_nm = ca_of(modeller.topology, modeller.positions)
    modeller.addSolvent(forcefield, model="tip3p", padding=PADDING_NM * unit.nanometer, boxShape="dodecahedron",
                        ionicStrength=SALT_MOLAR * unit.molar, neutralize=True)
    topology, positions = modeller.topology, modeller.positions

    names = [r.name for r in topology.residues()]
    n_water, n_na, n_cl = names.count("HOH"), names.count("NA"), names.count("CL")
    first_solvent = next(a.index for a in topology.atoms() if a.residue.name in ("HOH", "NA", "CL"))
    assert first_solvent == n_protein, "solvent atoms are not all after the protein"

    box = [[float(x) for x in v.value_in_unit(unit.nanometer)] for v in topology.getPeriodicBoxVectors()]
    pdb_path = out / f"{state}_solvated.pdb"
    with open(pdb_path, "w") as handle:
        app.PDBFile.writeFile(topology, positions, handle, keepIds=True)
    (out / f"{state}_box.json").write_text(json.dumps({"box_vectors_nm": box}, indent=1))

    # Can this system be made and stepped? PME, HBonds, 4 fs hydrogen mass, as the runner will.
    system = forcefield.createSystem(topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer,
                                     constraints=app.HBonds, rigidWater=True, hydrogenMass=4.0 * unit.amu,
                                     ewaldErrorTolerance=5e-4)
    charge = sum(system.getForce(i).getParticleParameters(j)[0].value_in_unit(unit.elementary_charge)
                 for i in range(system.getNumForces()) if type(system.getForce(i)).__name__ == "NonbondedForce"
                 for j in range(system.getNumParticles()))
    from openmm import Context, LangevinMiddleIntegrator
    platform = Platform.getPlatformByName("CPU")
    integ = LangevinMiddleIntegrator(310 * unit.kelvin, 1 / unit.picosecond, 0.004 * unit.picoseconds)
    ctx = Context(system, integ, platform)
    ctx.setPeriodicBoxVectors(*[unit.Quantity(np.array(v), unit.nanometer) for v in box])
    ctx.setPositions(positions)
    e0 = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    from openmm import LocalEnergyMinimizer
    LocalEnergyMinimizer.minimize(ctx, 10.0, 200)
    e1 = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    ctx.setVelocitiesToTemperature(310 * unit.kelvin, seed)
    integ.step(100)
    final = ctx.getState(getEnergy=True, getPositions=True)
    finite = bool(np.isfinite(final.getPositions(asNumpy=True).value_in_unit(unit.nanometer)).all())

    vol = abs(np.linalg.det(np.array(box)))
    return {
        "state": state, "role": spec["role"], "input": str(spec["input"].relative_to(REPO)), "input_sha256": spec["sha256"],
        "chain": CHAIN, "chains_removed": len(drop), "heterogens_removed_in_chain_a": hetero,
        "missing_residues_built": missing_residues,
        "nonstandard_residues": nonstandard, "heavy_atom_residues_rebuilt": missing_atoms,
        "residues": len(residues), "first_residue": residues[0], "last_residue": residues[-1],
        "protein_atoms_with_hydrogens": n_protein, "waters": n_water, "na": n_na, "cl": n_cl,
        "total_atoms": topology.getNumAtoms(), "particles_in_system": system.getNumParticles(),
        "constraints": system.getNumConstraints(), "net_charge_e": round(charge, 4),
        "box_vectors_nm": box, "box_volume_nm3": round(float(vol), 2),
        "box_edge_nm": round(box[0][0], 4),
        "ca_residue_numbers": ca_numbers, "ca_nm": ca_nm.tolist(),
        "check_cpu": {"potential_kJ_mol_before_min": round(e0, 1), "after_200_iter": round(e1, 1),
                      "stepped_100_steps_at_4fs": True, "positions_finite": finite},
        "solvated_pdb": pdb_path.name, "solvated_pdb_sha256": sha256(pdb_path),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, default=12, help="seeds python's and numpy's generators before each build")
    parser.add_argument("--out", type=Path, default=PROJECT / "data" / "12-adk-explicit-validation" / "systems")
    parser.add_argument("--repeat", type=int, default=1, help="build each state this many times into out/rebuild_N, to report the spread")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    report = {"force_field_files": list(FORCEFIELD_FILES), "water": "tip3p", "box_shape": "dodecahedron", "padding_nm": PADDING_NM,
              "salt_molar": SALT_MOLAR, "ph": PH, "seed": args.seed, "states": {}, "rebuild_counts": {}}
    for state in STATES:
        t0 = time.time()
        info = build(state, args.out, args.seed)
        info["build_seconds"] = round(time.time() - t0, 1)
        report["states"][state] = info
        print(state, {k: info[k] for k in ("residues", "protein_atoms_with_hydrogens", "waters", "na", "cl", "total_atoms",
                                          "box_edge_nm", "box_volume_nm3", "net_charge_e", "build_seconds")}, flush=True)
    for state in STATES:
        counts = []
        for i in range(max(0, args.repeat - 1)):
            sub = args.out / f"rebuild_{i + 1}"
            sub.mkdir(exist_ok=True)
            counts.append(build(state, sub, args.seed + 1 + i)["total_atoms"])
        report["rebuild_counts"][state] = {"first_build": report["states"][state]["total_atoms"], "other_builds_other_seeds": counts}
    # The two crystal references the runner measures against: C-alpha of the residues both entries share, in nm.
    n4, c4 = report["states"]["4AKE"]["ca_residue_numbers"], np.array(report["states"]["4AKE"]["ca_nm"])
    n1, c1 = report["states"]["1AKE"]["ca_residue_numbers"], np.array(report["states"]["1AKE"]["ca_nm"])
    assert n4 == n1, "the two entries do not have the same residues"
    np.savez(args.out / "references.npz", residue_numbers=np.array(n4), ca_4ake_nm=c4, ca_1ake_nm=c1)
    report["references_npz_sha256"] = sha256(args.out / "references.npz")
    for state in STATES:  # keep the report small: the C-alpha arrays live in references.npz
        report["states"][state].pop("ca_nm")
        report["states"][state].pop("ca_residue_numbers")
    (args.out / "systems.json").write_text(json.dumps(report, indent=1))
    print("wrote", args.out / "systems.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
