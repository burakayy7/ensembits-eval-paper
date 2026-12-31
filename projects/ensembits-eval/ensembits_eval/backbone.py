"""From an ensemble's frames to what Ensembits reads: N, CA, C of every residue.

The platform hands over a topology and one trajectory per replica
(`assay.ensembles`). The tokenizer wants an array of shape (P, L, 3, 3): P
frames, L residues, the N, CA and C atoms, in angstroms. Everything in between
-- which atoms, which frames, how many -- is a choice that changes the tokens,
so it is made here, in the open, and recorded by whoever calls it.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

ATOMS = ("N", "CA", "C")
ONE_LETTER = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
              "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
              "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
              "TYR": "Y", "VAL": "V"}
# Ensembits was trained on ensembles of at most this many frames
# (`num_prototypes` in its config.json). Asking for more is allowed and is
# outside what it saw.
TRAINED_P_MAX = 10


class BackboneError(Exception):
    """The frames cannot be turned into a backbone array, and why."""


def load(ensemble, member, ligands=(), numbers=None) -> np.ndarray:
    """Every frame of one replica as (T, L, 3, 3) float32 in angstroms.

    Refuses more than one protein chain, because the tokenizer takes one chain
    and would otherwise join two into one sequence without saying so; and
    refuses a residue count that is not the topology's, because a residue the
    selection quietly dropped is a shifted token sequence.

    `ligands` names the non-protein residues the run was asked to keep
    (`keep_hetero`), for example `("ROH", "4GA", "0GA")` for a maltose. They are
    not part of the backbone, and the topology has to hold exactly those and no
    others: a ligand that is in the topology and not named here is refused,
    like any other residue that is not protein, and so is a named one that is
    not there.

    `numbers` is for a structure with an unresolved gap, which the platform
    fills (PDBFixer builds the missing residues from the SEQRES records, and
    says so). It gives the residue numbers the experiment has coordinates for;
    each must be in the topology exactly once, and every other protein residue
    is a built loop and is left out, so that residue i of the array is residue
    i of the start structure. A loop is a guess, and a chain given to the
    tokenizer with its gap left open is how a crystal structure with a break is
    given to it too.
    """
    import mdtraj

    trajectory = mdtraj.load_dcd(str(member.path), top=str(ensemble.topology))
    return _backbone(trajectory, ensemble.run_id, ensemble.residues, ligands, numbers)


def load_structure(path, chain=None) -> np.ndarray:
    """One PDB file as (1, L, 3, 3): a static structure, the way a tokenizer
    for single structures would be given it.

    A crystal file often holds several copies of the chain. `chain` is the PDB
    chain id of the one to take ("A"); without it a file with more than one
    protein chain is refused, as everywhere here. Ligands, ions and waters are
    never part of the backbone, whichever chain they are filed under.
    """
    import mdtraj

    trajectory = mdtraj.load_pdb(str(path))
    if chain is not None:
        topology = trajectory.topology
        proteins = [item for item in topology.chains
                    if any(residue.is_protein for residue in item.residues)]
        wanted = [item for item in proteins if item.chain_id == chain]
        if len(wanted) != 1:
            raise BackboneError(
                f"{path} has {len(wanted)} protein chains called {chain!r}; "
                f"its protein chains are "
                f"{sorted({item.chain_id for item in proteins})}.")
        trajectory = trajectory.atom_slice([atom.index for atom in wanted[0].atoms])
    return _backbone(trajectory, str(path), None)


# -- crystal and NMR files, read strictly -------------------------------------

@dataclass(frozen=True)
class Structure:
    """The N/CA/C backbone of one chain of a PDB file, with the residue numbers
    and names it had there.

    coords   (M, L, 3, 3) angstrom: M models (1 for a crystal, 25 for an NMR
             entry), L residues
    numbers  (L,) residue number as written in the file
    names    (L,) three-letter residue names
    notes    what the reader left out and why: nothing is dropped silently
    """
    coords: np.ndarray
    numbers: np.ndarray
    names: tuple
    chain: str
    path: str
    notes: dict = field(default_factory=dict)

    @property
    def sequence(self) -> str:
        return "".join(ONE_LETTER.get(name, "X") for name in self.names)


def read_pdb(path, chain=None) -> Structure:
    """One protein chain of a PDB file as a `Structure`, from the ATOM records only.

    Different from `load_structure` on purpose. mdtraj decides what is protein
    by the residue *name*, so a ligand that is itself an amino acid (1LST has
    its bound lysine as a HETATM residue called LYS) becomes one more residue of
    the chain. Here a HETATM record is never part of the backbone, and every
    residue left out is listed in `notes`.

    Rules, all of them visible: only ATOM records; the first alternate location
    of an atom; every model of an NMR entry (all must hold the same residues);
    a residue without all of N, CA and C is left out and listed; insertion codes
    are refused, since a residue number would no longer say which residue it is.
    `chain` is needed when more than one chain has protein atoms.
    """
    models, current, holders = [], None, {}
    hetero_aminos = []
    for line in open(path, errors="replace"):
        record = line[:6]
        if record.startswith("MODEL"):
            current = {}
            models.append(current)
        elif record.startswith("ENDMDL"):
            current = None
        elif record == "ATOM  " or record == "HETATM":
            name, residue = line[12:16].strip(), line[17:20].strip()
            if record == "HETATM":
                if name == "CA" and residue in ONE_LETTER | {"MSE": "M"}:
                    hetero_aminos.append((line[21], int(line[22:26]), residue))
                continue
            if name not in ATOMS:
                continue
            if line[26] != " ":
                raise BackboneError(f"{path}: residue {line[22:26].strip()}{line[26]} has an "
                                    f"insertion code; residue numbers would stop identifying "
                                    f"residues, so the file is refused")
            if current is None:
                current = {}
                models.append(current)
            key = (line[21], int(line[22:26]))
            slot = current.setdefault(key, {"name": residue, "atoms": {}})
            slot["atoms"].setdefault(name, (float(line[30:38]), float(line[38:46]),
                                            float(line[46:54])))
    if not models or not models[0]:
        raise BackboneError(f"{path} has no ATOM records with N, CA or C")
    chains = sorted({key[0] for key in models[0]})
    if chain is None:
        if len(chains) != 1:
            raise BackboneError(f"{path} has protein atoms in chains {chains}: say which "
                                f"one with chain=")
        chain = chains[0]
    elif chain not in chains:
        raise BackboneError(f"{path} has no chain {chain!r} with protein atoms; "
                            f"it has {chains}")
    keys = [key for key in models[0] if key[0] == chain]
    complete = [key for key in keys
                if all(atom in models[0][key]["atoms"] for atom in ATOMS)]
    incomplete = [(key[1], models[0][key]["name"]) for key in keys if key not in complete]
    for index, model in enumerate(models[1:], start=2):
        if [key for key in model if key[0] == chain and key in complete] != complete:
            raise BackboneError(f"{path}: model {index} does not hold the same residues "
                                f"of chain {chain} as model 1")
    if not complete:
        raise BackboneError(f"{path} chain {chain}: no residue has all of N, CA and C")
    coords = np.array([[[model[key]["atoms"][atom] for atom in ATOMS] for key in complete]
                       for model in models], dtype=np.float32)
    names = tuple(models[0][key]["name"] for key in complete)
    notes = {"models": len(models), "incomplete_backbone_left_out": incomplete,
             "hetatm_amino_acids_left_out": [item for item in hetero_aminos if item[0] == chain],
             "other_chains_with_protein_atoms": [c for c in chains if c != chain]}
    return Structure(coords, np.array([key[1] for key in complete]), names, chain,
                     str(path), notes)


@dataclass(frozen=True)
class Mapping:
    """Which residues two structures share, by residue number.

    first, second   indices into each structure's residues, in the same order
    numbers         the residue numbers they share
    mismatches      (number, name in the first, name in the second) where the
                    residue types differ: a mutation, or the wrong protein
    only_first, only_second   residue numbers that exist in one structure only
    gaps            where the shared numbers jump (a loop missing from one)
    """
    first: np.ndarray
    second: np.ndarray
    numbers: np.ndarray
    mismatches: tuple
    only_first: tuple
    only_second: tuple
    gaps: tuple

    @property
    def identity(self) -> float:
        return 1.0 - len(self.mismatches) / max(len(self.numbers), 1)


def map_residues(first: Structure, second: Structure) -> Mapping:
    """Pair two structures' residues by number: the residues both have."""
    index_a = {int(n): i for i, n in enumerate(first.numbers)}
    index_b = {int(n): i for i, n in enumerate(second.numbers)}
    shared = sorted(set(index_a) & set(index_b))
    a = np.array([index_a[n] for n in shared], dtype=int)
    b = np.array([index_b[n] for n in shared], dtype=int)
    return Mapping(
        a, b, np.array(shared),
        tuple((n, first.names[index_a[n]], second.names[index_b[n]]) for n in shared
              if first.names[index_a[n]] != second.names[index_b[n]]),
        tuple(sorted(set(index_a) - set(index_b))), tuple(sorted(set(index_b) - set(index_a))),
        tuple((x, y) for x, y in zip(shared, shared[1:]) if y != x + 1))


def _backbone(trajectory, name: str, residues, ligands=(), numbers=None) -> np.ndarray:
    topology = trajectory.topology
    chains = {residue.chain.index for residue in topology.residues
              if residue.is_protein}
    if len(chains) != 1:
        raise BackboneError(
            f"{name} has {len(chains)} protein chains. Ensembits tokenizes "
            f"one chain; pass `chains` to the sampling run to keep one.")
    chosen = [topology.select(f"protein and name {atom}") for atom in ATOMS]
    if {len(item) for item in chosen} != {len(chosen[0])} or not len(chosen[0]):
        raise BackboneError(
            f"the backbone is incomplete: {dict(zip(ATOMS, map(len, chosen)))}"
            f" protein atoms. Every residue needs N, CA and C.")
    built = 0
    if numbers is not None:
        wanted = [int(n) for n in numbers]
        if len(set(wanted)) != len(wanted):
            raise BackboneError(f"{name}: the residue numbers asked for are not all different")
        by_number = {}
        for residue in topology.residues:
            if residue.is_protein:
                if residue.resSeq in by_number:
                    raise BackboneError(f"{name}: residue number {residue.resSeq} is in the topology twice, "
                                        f"so a number does not say which residue it is")
                by_number[residue.resSeq] = residue
        absent = [n for n in wanted if n not in by_number]
        if absent:
            raise BackboneError(f"{name}: residues {absent[:5]} were to be kept and are not in the topology")
        built = len(by_number) - len(wanted)
        if built < 0:
            raise BackboneError(f"{name}: more residues asked for than the topology has")
        indices = {atom: [] for atom in ATOMS}
        for n in wanted:
            for atom in by_number[n].atoms:
                if atom.name in indices:
                    indices[atom.name].append(atom.index)
        chosen = [np.array(indices[atom], dtype=int) for atom in ATOMS]
        if {len(item) for item in chosen} != {len(wanted)}:
            raise BackboneError(f"{name}: a residue that was to be kept has no full N, CA, C backbone")
    length = len(chosen[0])
    kept = tuple(sorted(ligands))
    if kept:
        found = tuple(sorted(residue.name for residue in topology.residues
                             if not residue.is_protein and not residue.is_water))
        if found != kept:
            raise BackboneError(
                f"{name} was to keep the ligand residues {list(kept)} and its "
                f"topology has {list(found)} that are not protein.")
    if residues is not None and length + built + len(kept) != residues:
        raise BackboneError(
            f"{name} has {residues} residues and {length} have a full "
            f"backbone{f', with {len(kept)} ligand residues named' if kept else ''}"
            f"{f' and {built} built-loop residues left out' if built else ''}. "
            f"The rest are not protein to mdtraj (a ligand, a cap, "
            f"a residue name it does not know) and would shift every token "
            f"after them.")
    angstrom = trajectory.xyz.astype(np.float32) * 10.0               # nm -> A
    return np.stack([angstrom[:, atoms] for atoms in chosen], axis=2)


def choose_frames(available: int, count: int, scheme: str = "even",
                  seed: int = 0) -> list:
    """Which `count` of `available` frames to give the tokenizer.

    even    evenly spaced from the first to the last: the whole trajectory
    first   the first `count`, consecutive: the shortest stretch of time
    random  a seeded sample without replacement, sorted

    Asking for more frames than exist gives all of them; the caller can see
    the shortfall in the length of what comes back.
    """
    if available < 1 or count < 1:
        raise BackboneError(f"cannot choose {count} of {available} frames")
    count = min(count, available)
    if scheme == "even":
        return sorted({int(round(value)) for value in
                       np.linspace(0, available - 1, count)}) \
            if count > 1 else [available // 2]
    if scheme == "first":
        return list(range(count))
    if scheme == "random":
        rng = np.random.default_rng(seed)
        return sorted(int(item) for item in
                      rng.choice(available, size=count, replace=False))
    raise BackboneError(f"no frame scheme called {scheme!r}: even, first or "
                        f"random (farthest-point needs the coordinates: "
                        f"fps_frames)")


def fps_frames(trajectory: np.ndarray, count: int, first: int = 0) -> list:
    """The frames the authors trained on: farthest-point sampling on CA RMSD.

    Their training ensembles were picked so that the frames differ from each
    other as much as possible, by RMSD of the CA atoms after superposition
    (`ensembits/kabsch_fps.py`, which this calls; the paper's appendix on the
    dataset). It starts from frame `first` and adds, `count` times in all, the
    frame farthest from every frame chosen so far; the result is in time order.

    It needs the trajectory, shape (N, L, 3, 3), where `choose_frames` needs
    only a count. It favours the extremes of a pool, so over a pool made of two
    states it picks both, and over one state's fluctuations it picks the
    outliers: say which pool it was run on.
    """
    trajectory = np.asarray(trajectory)
    if trajectory.ndim != 4 or trajectory.shape[2:] != (3, 3):
        raise BackboneError(f"expected (N, L, 3, 3) coordinates, got "
                            f"{trajectory.shape}")
    if count < 1 or not 0 <= first < len(trajectory):
        raise BackboneError(f"cannot choose {count} frames starting from "
                            f"frame {first} of {len(trajectory)}")
    from . import vendor
    vendor.on_path()
    from ensembits.kabsch_fps import kabsch_fps_select       # noqa: E402
    return [int(i) for i in kabsch_fps_select(
        trajectory[:, :, 1, :].astype("float64"), count, first)]
