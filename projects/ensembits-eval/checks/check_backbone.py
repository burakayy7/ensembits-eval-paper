"""The conversion from frames to backbone arrays, and the comparison measures.

Exit 0 pass, 1 fail, 77 skip. Needs mdtraj and numpy (the project's own
environment); builds its trajectory by hand, so it needs no run in the store.
"""

from __future__ import annotations

import sys
import tempfile
import traceback
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))
sys.path.insert(0, str(PROJECT.parents[1]))

try:
    import mdtraj
    import numpy as np
except ImportError as error:
    print(f"skip: {error}. Build .venvs/ensembits-eval")
    sys.exit(77)

from ensembits_eval import backbone, compare            # noqa: E402

failures = []


def case(name):
    def decorate(function):
        try:
            function()
        except Exception:
            failures.append((name, traceback.format_exc()))
            print(f"  FAIL  {name}")
        else:
            print(f"  ok    {name}")
        return function
    return decorate


class Fake:
    """Just enough of an Ensemble and a Member for `backbone.load`."""
    def __init__(self, topology, path, residues, run_id="run_x"):
        self.topology, self.path = topology, path
        self.residues, self.run_id = residues, run_id


def trajectory(directory, residues=20, frames=5, chains=1, extra=None):
    """A chain of `residues` alanines, N/CA/C/O each, with known coordinates:
    atom k of frame f sits at x = k + 100 f angstroms, so a wrong atom order or
    a wrong unit shows up as a wrong number."""
    top = mdtraj.Topology()
    per_chain = residues // chains
    atoms = 0
    for _ in range(chains):
        chain = top.add_chain()
        for number in range(per_chain):
            residue = top.add_residue("ALA", chain, number + 1)
            for name, element in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")):
                top.add_atom(name, mdtraj.element.get_by_symbol(element), residue)
                atoms += 1
    xyz = np.zeros((frames, atoms, 3), dtype=np.float32)
    for frame in range(frames):
        xyz[frame, :, 0] = (np.arange(atoms) + 100.0 * frame) / 10.0      # nm
        xyz[frame, :, 1] = np.arange(atoms) % 7 / 10.0
    directory = Path(directory)
    made = mdtraj.Trajectory(xyz, top)
    made[0].save_pdb(str(directory / "topology.pdb"))
    made.save_dcd(str(directory / "frames.dcd"))
    return Fake(directory / "topology.pdb", directory / "frames.dcd", residues), xyz


@case("a backbone is N, CA, C per residue, in angstroms, in the system's order")
def _():
    with tempfile.TemporaryDirectory() as directory:
        fake, xyz = trajectory(directory)
        ensemble = type("E", (), {"topology": fake.topology, "residues": 20,
                                  "run_id": "run_x"})()
        coords = backbone.load(ensemble, fake)
        assert coords.shape == (5, 20, 3, 3), coords.shape
        assert coords.dtype == np.float32
        # Residue 2, atom CA is atom index 2*4+1 = 9; frame 3: (9 + 300) / 10 nm.
        assert abs(coords[3, 2, 1, 0] - (9 + 300.0)) < 1e-2, coords[3, 2, 1, 0]
        assert abs(coords[0, 0, 0, 0] - 0.0) < 1e-2          # N of residue 0
        assert abs(coords[0, 0, 2, 0] - 2.0) < 1e-2          # C of residue 0
        assert abs(coords[1, 19, 0, 0] - (76 + 100.0)) < 1e-2


@case("two chains are refused, and so is a residue count the topology does not have")
def _():
    with tempfile.TemporaryDirectory() as directory:
        fake, _ = trajectory(directory, residues=20, chains=2)
        ensemble = type("E", (), {"topology": fake.topology, "residues": 20,
                                  "run_id": "run_x"})()
        try:
            backbone.load(ensemble, fake)
        except backbone.BackboneError as error:
            assert "2 protein chains" in str(error), error
        else:
            raise AssertionError("two chains became one sequence")
    with tempfile.TemporaryDirectory() as directory:
        fake, _ = trajectory(directory)
        ensemble = type("E", (), {"topology": fake.topology, "residues": 22,
                                  "run_id": "run_x"})()
        try:
            backbone.load(ensemble, fake)
        except backbone.BackboneError as error:
            assert "22 residues" in str(error) and "20" in str(error), error
        else:
            raise AssertionError("a missing residue went unnoticed")


@case("a kept ligand is not part of the backbone, and only the ligand that was named is allowed")
def _():
    with tempfile.TemporaryDirectory() as directory:
        fake, xyz = trajectory(directory, extra=None)
        top = mdtraj.load_pdb(str(fake.topology)).topology
        frames = mdtraj.load_dcd(str(fake.path), top=str(fake.topology)).xyz
    # twenty alanines and a three-residue sugar, in a second chain, as `keep_hetero` leaves them
    top = mdtraj.Topology()
    chain = top.add_chain()
    for number in range(20):
        residue = top.add_residue("ALA", chain, number + 1)
        for name, element in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")):
            top.add_atom(name, mdtraj.element.get_by_symbol(element), residue)
    sugar = top.add_chain()
    for number, name in enumerate(("ROH", "4GA", "0GA")):
        residue = top.add_residue(name, sugar, 101 + number)
        for atom in ("C1", "O4", "O6"):
            top.add_atom(atom, mdtraj.element.get_by_symbol(atom[0]), residue)
    atoms = top.n_atoms
    xyz = (np.arange(atoms * 3, dtype=np.float32).reshape(1, atoms, 3) / 10.0)
    made = mdtraj.Trajectory(np.repeat(xyz, 4, axis=0), top)
    with tempfile.TemporaryDirectory() as directory:
        directory = Path(directory)
        made[0].save_pdb(str(directory / "topology.pdb"))
        made.save_dcd(str(directory / "frames.dcd"))
        fake = Fake(directory / "topology.pdb", directory / "frames.dcd", 23)
        ensemble = type("E", (), {"topology": fake.topology, "residues": 23, "run_id": "run_x"})()
        coords = backbone.load(ensemble, fake, ligands=("0GA", "4GA", "ROH"))
        assert coords.shape == (4, 20, 3, 3), coords.shape
        assert abs(coords[0, 0, 0, 0] - 0.0) < 1e-3 and abs(coords[0, 0, 1, 0] - 3.0 / 10.0 * 10.0) < 1e-3
        # without naming it, a ligand is what it always was: a residue that is not protein
        try:
            backbone.load(ensemble, fake)
        except backbone.BackboneError as error:
            assert "23 residues" in str(error), error
        else:
            raise AssertionError("an unnamed ligand went through")
        # a different ligand than the one the run was to keep
        for wrong in (("ROH", "4GA"), ("ROH", "4GA", "0GB"), ("ROH", "4GA", "0GA", "NAG")):
            try:
                backbone.load(ensemble, fake, ligands=wrong)
            except backbone.BackboneError as error:
                assert "ligand residues" in str(error), error
            else:
                raise AssertionError(f"{wrong} was accepted for a topology holding ROH, 4GA, 0GA")


@case("a loop the platform built is left out by residue number, and only exactly the residues named are kept")
def _():
    # twenty alanines numbered 1-10 and 21-30, as a structure with residues 11-20 unresolved comes out of the platform
    # once PDBFixer has built the gap (the topology then has 30 residues, numbers 1-30)
    top = mdtraj.Topology()
    chain = top.add_chain()
    for number in range(1, 31):
        residue = top.add_residue("ALA", chain, number)
        for name, element in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")):
            top.add_atom(name, mdtraj.element.get_by_symbol(element), residue)
    atoms = top.n_atoms
    xyz = np.zeros((3, atoms, 3), dtype=np.float32)
    xyz[:, :, 0] = (np.arange(atoms) / 10.0)[None, :]                     # x in nm, 0.1 per atom
    made = mdtraj.Trajectory(xyz, top)
    with tempfile.TemporaryDirectory() as directory:
        directory = Path(directory)
        made[0].save_pdb(str(directory / "topology.pdb"))
        made.save_dcd(str(directory / "frames.dcd"))
        fake = Fake(directory / "topology.pdb", directory / "frames.dcd", 30)
        ensemble = type("E", (), {"topology": fake.topology, "residues": 30, "run_id": "run_x"})()
        numbers = list(range(1, 11)) + list(range(21, 31))
        coords = backbone.load(ensemble, fake, numbers=numbers)
        assert coords.shape == (3, 20, 3, 3), coords.shape
        # residue 21 is the eleventh row, and its N is atom 80 of the file (x = 8.0 nm = 80 A)
        assert abs(coords[0, 10, 0, 0] - 80.0) < 1e-3, coords[0, 10, 0, 0]
        assert abs(coords[0, 9, 2, 0] - 38.0) < 1e-3, coords[0, 9, 2, 0]      # C of residue 10: atom 38
        # without `numbers`, the built loop is part of the chain, as it always was
        assert backbone.load(ensemble, fake).shape == (3, 30, 3, 3)
        # a number that is not in the topology, a repeated number, more than the topology has
        for bad, word in ((numbers[:-1] + [99], "not in the topology"), (numbers[:-1] + [1], "not all different"),
                          (list(range(1, 32)), "not in the topology")):
            try:
                backbone.load(ensemble, fake, numbers=bad)
            except backbone.BackboneError as error:
                assert word in str(error), (bad[-3:], error)
            else:
                raise AssertionError(f"numbers ending {bad[-3:]} were accepted")
        # the residue count the ensemble says must still be the topology's
        wrong = type("E", (), {"topology": fake.topology, "residues": 31, "run_id": "run_x"})()
        try:
            backbone.load(wrong, fake, numbers=numbers)
        except backbone.BackboneError as error:
            assert "built-loop residues left out" in str(error), error
        else:
            raise AssertionError("a wrong residue count was accepted with numbers")


@case("one chain of a crystal file is taken by its id, and the other chains are not mixed in")
def _():
    barnase_barstar = PROJECT.parents[1] / "data" / "samples" / "1brs.pdb"
    expected = {}                      # protein CA atoms per chain id, counted from the text
    for line in barnase_barstar.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            expected[line[21]] = expected.get(line[21], 0) + 1
    assert len(expected) >= 2 and len(set(expected.values())) >= 2, expected
    for chain in ("A", "D"):
        coords = backbone.load_structure(barnase_barstar, chain=chain)
        assert coords.shape == (1, expected[chain], 3, 3), (chain, coords.shape, expected)
    first = backbone.load_structure(barnase_barstar, chain="A")
    ca_first = [list(map(float, (line[30:38], line[38:46], line[46:54])))
                for line in barnase_barstar.read_text().splitlines()
                if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[21] == "A"]
    assert abs(first[0, :, 1, :] - np.array(ca_first)).max() < 1e-2, "wrong atoms for chain A"
    for call, words in ((lambda: backbone.load_structure(barnase_barstar), "protein chains"),
                        (lambda: backbone.load_structure(barnase_barstar, chain="Z"), "chains called 'Z'")):
        try:
            call()
        except backbone.BackboneError as error:
            assert words in str(error), error
        else:
            raise AssertionError(words)


@case("frames are chosen evenly, consecutively or at random, and never more than exist")
def _():
    assert backbone.choose_frames(100, 10, "even") == \
        [0, 11, 22, 33, 44, 55, 66, 77, 88, 99]
    assert backbone.choose_frames(100, 1, "even") == [50]
    assert backbone.choose_frames(100, 4, "first") == [0, 1, 2, 3]
    assert backbone.choose_frames(7, 10, "even") == list(range(7))
    one = backbone.choose_frames(100, 10, "random", seed=1)
    assert one == backbone.choose_frames(100, 10, "random", seed=1)
    assert one != backbone.choose_frames(100, 10, "random", seed=2)
    assert one == sorted(one) and len(set(one)) == 10
    for bad in ((0, 1), (5, 0)):
        try:
            backbone.choose_frames(*bad)
        except backbone.BackboneError:
            pass
        else:
            raise AssertionError(bad)
    try:
        backbone.choose_frames(10, 2, "whatever")
    except backbone.BackboneError as error:
        assert "even, first or random" in str(error)
    else:
        raise AssertionError("an unknown scheme was accepted")


@case("agreement counts identical tokens, and chance is what matching at random would give")
def _():
    assert compare.agreement([1, 2, 3, 4], [1, 2, 9, 9]) == 0.5
    try:
        compare.agreement([1, 2], [1, 2, 3])
    except ValueError:
        pass
    else:
        raise AssertionError("different lengths were compared")
    # Two sequences that each use one token the same way: chance is 1.
    assert compare.chance([5, 5, 5], [5, 5, 5]) == 1.0
    # Half and half against half and half: 0.5*0.5 + 0.5*0.5.
    assert abs(compare.chance([1, 1, 2, 2], [1, 2, 1, 2]) - 0.5) < 1e-12
    assert compare.chance([1, 2], [3, 4]) == 0.0
    result = compare.compare([1, 1, 2, 3], [1, 2, 2, 3])
    assert result["agreement"] == 0.75 and result["identical"] == 3
    assert result["distinct_tokens"] == [3, 3]


if failures:
    for name, detail in failures:
        print(f"\n--- {name}\n{detail}")
    sys.exit(1)
print("backbone and comparison: every case passed")
