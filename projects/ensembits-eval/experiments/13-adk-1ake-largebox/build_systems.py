"""Build the large-box solvated 1AKE system for experiment 12b (this folder), once, on this machine's CPU.

    .venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/build_systems.py [--seed N] [--out DIR] [--edges 8.50,8.55,8.60,9.00]

Nothing here costs money and nothing is simulated beyond a handful of steps that prove the system can be built and stepped.

**Why this experiment exists.** Experiment 12 solvated 1AKE with 1.0 nm padding around the *closed* crystal, which gave a rhombic
dodecahedron of 6.775 nm as built and about 6.54 nm after NPT. The protein then opened, and all three 1AKE replicas came within
0.25-0.63 nm of their own periodic image (`experiments/12-adk-explicit-validation/image_check.py`), so every 1AKE claim past the
first nanosecond is confounded. This build fixes the box edge instead of the padding, large enough that the guaranteed bound keeps
even the largest heavy-atom diameter measured anywhere in experiment 12 (7.4392 nm) more than 1.2 nm from its image.

**What is identical to experiment 12** (`experiments/12-adk-explicit-validation/build_systems.py`, read as the specification):
the input file and its SHA-256, chain A, PDBFixer with `removeHeterogens(keepWater=False)` (so AP5 and the crystal waters go),
missing-atom rebuild, `Modeller.addHydrogens` at pH 7.0, `amber14/protein.ff14SB.xml` + `amber14/tip3p.xml`, `addSolvent` with the
tip3p model, 0.15 M NaCl and `neutralize=True`, the same build seed, the same CPU build-and-step check (PME, 1.0 nm cutoff,
`constraints=HBonds`, `rigidWater=True`, hydrogen mass 4 amu, `ewaldErrorTolerance=5e-4`), the same `systems.json` keys and the
same `references.npz` (copied from experiment 12 and checked against the SHA-256 in its `systems.json`, so the two experiments
measure RMSD against byte-identical crystal references).

**The one change.** `padding=1.0 nm` is replaced by explicit `boxVectors` for a rhombic dodecahedron of a fixed edge `d`:
`a = (d, 0, 0)`, `b = (0, d, 0)`, `c = (d/2, d/2, sqrt(2)/2 d)` -- the vectors OpenMM's own `Modeller._computeBoxVectors(d,
'dodecahedron')` returns, so `addSolvent` takes exactly the code path it takes for a padded dodecahedron (it fills the
`d x d x sqrt(2)/2 d` region centred on the solute's bounding-box centre and removes edge clashes with the triclinic minimum-image
distance). The protein's own coordinates are left where `addSolvent` leaves them, as in experiment 12.

Why a fixed edge and not more padding: padding is measured around the *starting* structure, and the starting structure here is the
closed state. The quantity that has to stay above 1.2 nm is set by the *open* state's heavy-atom diameter, which is a property of
the trajectory, not of the input file. `geometry_check.py` measures that diameter on experiment 12's own frames and turns it into a
guaranteed lower bound on the image clearance, `d_equilibrated - diameter`; this script picks `d` from that bound.

Four candidate edges are built so the atom count and volume of each are on the record; only the primary (9.00 nm, decided by the
person running this on 2026-12-27, chosen so that the worst-case guaranteed clearance clears the 1.2 nm warning line and not merely
the 1.0 nm flag) is written out in full, because `Modeller.addSolvent` is not deterministic in the atom count
(experiment 11 saw 41,799 to 45,150 atoms over eight builds of one input) and a run on a rented GPU must start from the system that
was hashed. The other three candidates are recorded in `candidates.json` as counts and volumes only, to save disk. The 8.60 nm
candidate was the primary of the first draft of this experiment and was built and hashed in full before it was superseded; that
system is kept at `data/13-adk-1ake-largebox/systems_8.60nm_superseded/` and was never run.

Run from the project's tree with an interpreter that has openmm and pdbfixer (`.venvs/openmm`). Never from inside a data directory.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
import shutil
import sys
import time
from pathlib import Path

import numpy as np
from openmm import Platform, Vec3, unit
from openmm import app
from pdbfixer import PDBFixer

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
REPO = PROJECT.parents[1]
EXP12 = PROJECT / "experiments" / "12-adk-explicit-validation"
EXP12_SYSTEMS = PROJECT / "data" / "12-adk-explicit-validation" / "systems"
STATES = {
    "1AKE": {"input": REPO / "data" / "inputs" / "1ake.pdb",
             "sha256": "651e952f55f1317f50f4e82b7f0e99053397032cd8da5b2896f79d0af9f619a9", "role": "closed"},
}
FORCEFIELD_FILES = ("amber14/protein.ff14SB.xml", "amber14/tip3p.xml")
SALT_MOLAR = 0.15
PH = 7.0
CHAIN = "A"
PRIMARY_EDGE_NM = 9.00
CANDIDATE_EDGES_NM = (8.50, 8.55, 8.60, 9.00)
# experiment 12's references.npz, from its own systems.json; the two experiments must measure against the same crystal C-alpha.
REFERENCES_SHA256 = "89de91f319aa25c3235a3d9b42ee4ce2e481bd5069fce023f43b04381fed0c68"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dodecahedron_vectors(edge_nm: float):
    """OpenMM's own rhombic-dodecahedron vectors for this edge (Modeller._computeBoxVectors(width, 'dodecahedron'))."""
    return (Vec3(edge_nm, 0.0, 0.0), Vec3(0.0, edge_nm, 0.0), Vec3(0.5, 0.5, 0.5 * math.sqrt(2.0)) * edge_nm)


def ca_of(topology, positions):
    """C-alpha coordinates (nm) of the protein residues, in file order, with their residue numbers."""
    numbers, xyz = [], []
    for residue in topology.residues():
        for atom in residue.atoms():
            if atom.name == "CA":
                numbers.append(int(residue.id))
                xyz.append(positions[atom.index].value_in_unit(unit.nanometer))
    return numbers, np.array(xyz)


def prepare(state: str, seed: int):
    """Everything up to (not including) solvation: the step that is identical to experiment 12 and is done once per build."""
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
    facts = {"chains_removed": len(drop), "heterogens_removed_in_chain_a": hetero, "missing_residues_built": missing_residues,
             "nonstandard_residues": nonstandard, "heavy_atom_residues_rebuilt": missing_atoms}
    return forcefield, modeller, facts


def heavy_atom_diameter_nm(topology, positions, n_protein: int) -> float:
    """Largest distance between two protein heavy atoms of the start structure, in nm: the quantity the box has to clear."""
    xyz = np.array([positions[a.index].value_in_unit(unit.nanometer) for a in list(topology.atoms())[:n_protein]
                    if a.element is not None and a.element.symbol != "H"], dtype=np.float64)
    d2 = ((xyz[:, None, :] - xyz[None, :, :]) ** 2).sum(-1)
    return float(math.sqrt(d2.max()))


def build(state: str, edge_nm: float, seed: int, out: Path | None) -> dict:
    """Solvate at a fixed dodecahedron edge. With out=None only the counts are computed and nothing is written."""
    spec = STATES[state]
    forcefield, modeller, facts = prepare(state, seed)
    n_protein = modeller.topology.getNumAtoms()
    residues = [(r.name, r.id) for r in modeller.topology.residues()]
    ca_numbers, ca_nm = ca_of(modeller.topology, modeller.positions)
    start_diameter = heavy_atom_diameter_nm(modeller.topology, modeller.positions, n_protein)
    modeller.addSolvent(forcefield, model="tip3p", boxVectors=dodecahedron_vectors(edge_nm),
                        ionicStrength=SALT_MOLAR * unit.molar, neutralize=True)
    topology, positions = modeller.topology, modeller.positions

    names = [r.name for r in topology.residues()]
    n_water, n_na, n_cl = names.count("HOH"), names.count("NA"), names.count("CL")
    first_solvent = next(a.index for a in topology.atoms() if a.residue.name in ("HOH", "NA", "CL"))
    assert first_solvent == n_protein, "solvent atoms are not all after the protein"

    box = [[float(x) for x in v.value_in_unit(unit.nanometer)] for v in topology.getPeriodicBoxVectors()]
    vol = abs(np.linalg.det(np.array(box)))
    info = {
        "state": state, "role": spec["role"], "input": str(spec["input"].relative_to(REPO)), "input_sha256": spec["sha256"],
        "chain": CHAIN, **facts,
        "residues": len(residues), "first_residue": residues[0], "last_residue": residues[-1],
        "protein_atoms_with_hydrogens": n_protein, "waters": n_water, "na": n_na, "cl": n_cl,
        "total_atoms": topology.getNumAtoms(),
        "box_vectors_nm": box, "box_volume_nm3": round(float(vol), 2), "box_edge_nm": round(box[0][0], 4),
        "requested_box_edge_nm": edge_nm,
        "start_structure_heavy_atom_diameter_nm": round(start_diameter, 4),
    }
    if out is None:
        return info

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
    from openmm import Context, LangevinMiddleIntegrator, LocalEnergyMinimizer
    platform = Platform.getPlatformByName("CPU")
    integ = LangevinMiddleIntegrator(310 * unit.kelvin, 1 / unit.picosecond, 0.004 * unit.picoseconds)
    ctx = Context(system, integ, platform)
    ctx.setPeriodicBoxVectors(*[unit.Quantity(np.array(v), unit.nanometer) for v in box])
    ctx.setPositions(positions)
    e0 = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    LocalEnergyMinimizer.minimize(ctx, 10.0, 200)
    e1 = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    ctx.setVelocitiesToTemperature(310 * unit.kelvin, seed)
    integ.step(100)
    final = ctx.getState(getEnergy=True, getPositions=True)
    finite = bool(np.isfinite(final.getPositions(asNumpy=True).value_in_unit(unit.nanometer)).all())
    info.update({
        "particles_in_system": system.getNumParticles(), "constraints": system.getNumConstraints(),
        "net_charge_e": round(charge, 4),
        "check_cpu": {"potential_kJ_mol_before_min": round(e0, 1), "after_200_iter": round(e1, 1),
                      "stepped_100_steps_at_4fs": True, "positions_finite": finite},
        "solvated_pdb": pdb_path.name, "solvated_pdb_sha256": sha256(pdb_path),
        "ca_residue_numbers": ca_numbers, "ca_nm": ca_nm.tolist(),
    })
    return info


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, default=12, help="seeds python's and numpy's generators before each build; 12, as in experiment 12")
    parser.add_argument("--out", type=Path, default=PROJECT / "data" / "13-adk-1ake-largebox" / "systems")
    parser.add_argument("--edges", default=",".join(f"{e:.2f}" for e in CANDIDATE_EDGES_NM),
                        help="candidate dodecahedron edges in nm; counts and volume are reported for each")
    parser.add_argument("--primary", type=float, default=PRIMARY_EDGE_NM, help="the edge whose system is written out and hashed")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    edges = [float(e) for e in args.edges.split(",") if e.strip()]
    if args.primary not in edges:
        edges.append(args.primary)

    report = {"experiment": "13-adk-1ake-largebox", "called_12b_in_text": True,
              "force_field_files": list(FORCEFIELD_FILES), "water": "tip3p", "box_shape": "dodecahedron",
              "box_sizing": "fixed edge (explicit boxVectors), not padding", "padding_nm": None,
              "primary_box_edge_nm": args.primary, "salt_molar": SALT_MOLAR, "ph": PH, "seed": args.seed,
              "identical_to_experiment_12_except_box": True, "states": {}, "candidates": {}}

    for state in STATES:
        for edge in sorted(edges):
            t0 = time.time()
            primary = abs(edge - args.primary) < 1e-9
            info = build(state, edge, args.seed, args.out if primary else None)
            info["build_seconds"] = round(time.time() - t0, 1)
            key = f"{state}_d{edge:.2f}"
            report["candidates"][key] = {k: info[k] for k in ("total_atoms", "waters", "na", "cl", "box_edge_nm",
                                                              "box_volume_nm3", "build_seconds")}
            report["candidates"][key]["primary"] = primary
            if primary:
                report["states"][state] = info
                report["candidates"][key]["net_charge_e"] = info["net_charge_e"]
            print(key, {k: info[k] for k in ("residues", "protein_atoms_with_hydrogens", "waters", "na", "cl", "total_atoms",
                                            "box_edge_nm", "box_volume_nm3", "build_seconds")}, flush=True)

    # The crystal references the runner measures against are experiment 12's, byte for byte.
    src = EXP12_SYSTEMS / "references.npz"
    if sha256(src) != REFERENCES_SHA256:
        raise SystemExit(f"{src.relative_to(PROJECT)} is not the references.npz experiment 12 recorded")
    shutil.copy2(src, args.out / "references.npz")
    report["references_npz_sha256"] = sha256(args.out / "references.npz")
    report["references_npz_from"] = str((EXP12_SYSTEMS / "references.npz").relative_to(PROJECT))

    # The C-alpha of the start structure, for anyone who wants them without opening the PDB; kept out of systems.json to keep it small.
    primary = report["states"]["1AKE"]
    np.savez(args.out / "start_ca.npz", residue_numbers=np.array(primary["ca_residue_numbers"]),
             ca_1ake_start_nm=np.array(primary["ca_nm"]))
    report["start_ca_npz_sha256"] = sha256(args.out / "start_ca.npz")
    for state in STATES:
        report["states"][state].pop("ca_nm")
        report["states"][state].pop("ca_residue_numbers")

    (args.out / "candidates.json").write_text(json.dumps(report["candidates"], indent=1) + "\n")
    (args.out / "systems.json").write_text(json.dumps(report, indent=1) + "\n")
    print("wrote", (args.out / "systems.json").name, "and", (args.out / "candidates.json").name, "in", args.out.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
