"""Experiment 12b: proof that nothing physical differs between this experiment's runner and experiment 12's.

    .venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/physics_parity.py [--systems DIR]

12b also writes much more per frame than experiment 12 did (full-system positions, velocities and forces, every checkpoint, the serialised
system) because its frames are meant to be a dataset as well. **Those writers are output only**, and this file is the proof: it builds both
runners' objects from the same system and compares the serialised bytes, so a writer that changed a force, a mass, a constraint or a seed
could not come out EQUAL.

12b exists to redo experiment 12's apo 1AKE in a bigger box and then to be **merged with experiment 12's 4AKE frames**. That merge is only
legitimate if the two runs asked the same physical question, which here means: the same force field files, water model, cutoff and Ewald
tolerance, constraints, hydrogen mass, thermostat and friction, barostat and its interval, temperature, pressure, time step, equilibration
schedule, frame spacing and segment length. (The root CLAUDE.md rule "do not compare across a settings change" is the reason this file
exists. The +0.3% kinetic-temperature offset experiment 12 disclosed is therefore **kept**, not fixed: fixing it would be a settings change
and would make the two halves incomparable.)

Two independent comparisons, both printed:

1. **The source.** Every physical constant and every physical argparse default of the two files, side by side.
2. **The objects.** Both `Replica.build()` methods are run on the same solvated system on the CPU platform and the resulting `System` and
   `Integrator` are serialised with OpenMM's own serialiser and compared byte for byte (so every force, every parameter, every constraint
   and every per-particle restraint reference position is compared, not just the constants this file knows to look for). The seed enters
   the serialised objects, so 12b is asked for experiment 12's seed base here; the real run's seeds (1401-1403) are listed as a
   **documented, non-physical** difference.

Exit status 0 only if every physical row is equal. It writes `results/13-adk-1ake-largebox/physics_parity.txt`.
"""
from __future__ import annotations

import argparse
import difflib
import hashlib
import importlib.util
import sys
import types
from pathlib import Path

import openmm

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
EXP12 = PROJECT / "experiments" / "12-adk-explicit-validation" / "md" / "run_explicit.py"
EXP12B = HERE / "md" / "run_explicit.py"
OUT = PROJECT / "results" / "13-adk-1ake-largebox"

# Everything below is physical: if one of these differs, the two runs are not the same question and may not be merged.
CONSTANTS = ("FF_FILES", "TEMPERATURE_K", "PRESSURE_BAR", "FRICTION_PER_PS", "CUTOFF_NM", "EWALD_TOLERANCE",
             "HYDROGEN_MASS_AMU", "BAROSTAT_EVERY", "SOLVENT_RESIDUES", "EQUIL_SCHEDULE")
PHYSICAL_FLAGS = ("timestep_fs", "production_ps", "segment_ps", "frame_ps", "platform", "precision", "equil_scale")
# Different on purpose, and none of them touches the physics of a frame.
EXPECTED_DIFFERENCES = ("seed_base", "order", "bench_states", "s3_prefix", "budget_usd", "total_ns", "hourly_rate",
                        "overhead_usd", "overhead_hours", "gate_to_production", "bench_seconds", "attempts", "max_hours",
                        "extras_usd_per_hour", "clearance_ps", "pbc_warn_nm", "pbc_abort_nm", "box_gate_min_edge_nm",
                        # the dataset writers: output only, which is exactly what this file proves by comparing the objects
                        "full_frame_ps", "extras_npz", "extras_overhead_fraction", "min_free_gb")


def load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def defaults(module) -> dict:
    """The argparse defaults, read from the parser the file itself builds (not from the source text)."""
    return {action.dest: action.default for action in _parser_of(module)._actions}


def _parser_of(module) -> argparse.ArgumentParser:
    """The parser is built inside main(); catch the object main() hands to parse_args, and stop there."""
    captured = {}
    original = argparse.ArgumentParser.parse_args

    def spy(self, *a, **k):
        captured["parser"] = self
        raise SystemExit(0)

    argparse.ArgumentParser.parse_args = spy
    saved = sys.argv
    sys.argv = ["run_explicit.py", "bench", "--systems", "x", "--out", "y"]
    try:
        try:
            module.main()
        except SystemExit:
            pass
    finally:
        argparse.ArgumentParser.parse_args = original
        sys.argv = saved
    return captured["parser"]


def built(module, systems: Path, seed_base: int):
    """Serialise the System and the Integrator this module's builder makes for 1AKE on the CPU platform."""
    args = types.SimpleNamespace(systems=str(systems), out=str(OUT / "_parity_tmp"), platform="CPU", precision="mixed",
                                 timestep_fs=4.0, seed_base=seed_base, equil_scale=1.0)
    rep = module.Replica(args, "1AKE", 1)
    rep.build()
    system_xml = openmm.XmlSerializer.serialize(rep.sim.context.getSystem())
    integrator_xml = openmm.XmlSerializer.serialize(rep.sim.integrator)
    facts = {"seed": rep.seed, "atoms": rep.sim.context.getSystem().getNumParticles(), "constraints": rep.n_constraints,
             "degrees_of_freedom": rep.dof,
             "forces": [f.__class__.__name__ for f in rep.sim.context.getSystem().getForces()]}
    del rep
    return system_xml, integrator_xml, facts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--systems", default=str(PROJECT / "data" / "12-adk-explicit-validation" / "systems"),
                        help="any directory with a 1AKE system; the comparison is of the builders, not of the box")
    parser.add_argument("--seed-base", type=int, default=1200, help="given to both builders so the serialised seeds line up")
    arguments = parser.parse_args()

    a, b = load(EXP12, "exp12_runner"), load(EXP12B, "exp12b_runner")
    rows, ok = [], True
    for name in CONSTANTS:
        va, vb = getattr(a, name), getattr(b, name)
        same = va == vb
        ok &= same
        rows.append((f"constant {name}", repr(va), repr(vb), "yes" if same else "NO"))
    da, db = defaults(a), defaults(b)
    for name in PHYSICAL_FLAGS:
        va, vb = da.get(name), db.get(name)
        same = va == vb
        ok &= same
        rows.append((f"default --{name.replace('_', '-')}", repr(va), repr(vb), "yes" if same else "NO"))

    sysa, inta, facta = built(a, Path(arguments.systems), arguments.seed_base)
    sysb, intb, factb = built(b, Path(arguments.systems), arguments.seed_base)
    rows.append(("System XML sha256 (1AKE, CPU, same seed base)", hashlib.sha256(sysa.encode()).hexdigest()[:16],
                 hashlib.sha256(sysb.encode()).hexdigest()[:16], "yes" if sysa == sysb else "NO"))
    rows.append(("Integrator XML sha256", hashlib.sha256(inta.encode()).hexdigest()[:16],
                 hashlib.sha256(intb.encode()).hexdigest()[:16], "yes" if inta == intb else "NO"))
    ok &= sysa == sysb and inta == intb
    for key in ("atoms", "constraints", "degrees_of_freedom", "forces"):
        same = facta[key] == factb[key]
        ok &= same
        rows.append((f"built {key}", repr(facta[key]), repr(factb[key]), "yes" if same else "NO"))

    width = max(len(r[0]) for r in rows)
    lines = [f"{'setting'.ljust(width)}  {'experiment 12':>34}  {'12b':>34}  equal",
             "-" * (width + 80)]
    for name, va, vb, same in rows:
        lines.append(f"{name.ljust(width)}  {va[:34]:>34}  {vb[:34]:>34}  {same}")
    lines.append("")
    lines.append("Deliberate, non-physical differences (defaults; every one of them is named in README.md):")
    for name in EXPECTED_DIFFERENCES:
        if da.get(name, "<new in 12b>") != db.get(name):
            lines.append(f"  --{name.replace('_', '-'):<24} experiment 12: {da.get(name, '(new in 12b)')!r:<28} 12b: {db.get(name)!r}")
    lines.append("")
    lines.append(f"The real run's seeds are 1401, 1402, 1403 (--seed-base 1300); experiment 12's 1AKE replicas used 1301-1303. "
                 f"This comparison asked 12b for --seed-base {arguments.seed_base} so that the serialised objects line up.")
    if not sysa == sysb:
        lines.append("")
        lines.append("First differences in the serialised System:")
        lines += list(difflib.unified_diff(sysa.splitlines(), sysb.splitlines(), "exp12", "exp12b", n=1, lineterm=""))[:60]
    lines.append("")
    lines.append("PHYSICS PARITY: EQUAL" if ok else "PHYSICS PARITY: A PHYSICAL SETTING DIFFERS -- FIX THE 12b RUNNER")
    text = "\n".join(lines) + "\n"
    print(text)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "physics_parity.txt").write_text(text)
    print("wrote", (OUT / "physics_parity.txt").relative_to(PROJECT))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
