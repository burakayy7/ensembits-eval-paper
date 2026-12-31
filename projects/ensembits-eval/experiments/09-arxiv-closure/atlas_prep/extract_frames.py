"""ATLAS replica trajectories -> frames.npz: N/CA/C arrays and per-residue CA RMSF.

Reads only files already on disk; makes no network request and computes no tokenizer
output and no score. The downloaded files are untrusted data: this script lives outside
their directory, takes their paths as arguments, and is meant to be run with -I.

For every chain directory <pdbid_chain>/ holding raw/ (one topology PDB and three
replica trajectories) it writes <pdbid_chain>/frames.npz with

  r1, r2, r3          float32 (10, L, 3, 3)  N, CA, C in angstrom, the ten frames
                      choose_frames(n, 10, "even") of that replica's n frames
  r1_p5 ... r3_p5     float32 (5, L, 3, 3)   choose_frames(n, 5, "even")
  r1_p1 ... r3_p1     float32 (1, L, 3, 3)   choose_frames(n, 1, "even")
  frame_indices       JSON string: per replica, the indices used for P1, P5, P10
  rmsf_r1, r2, r3     float32 (L,)  per-residue CA RMSF in angstrom over ALL frames
  numbers             int32 (L,)    residue numbers from the topology
  sequence            str (L chars) one-letter sequence
  n_frames            int64 (3,)    frames per replica, in order r1, r2, r3

P1 and P5 are NOT subsets of the P10 set: choose_frames(n, 1, "even") is the single
middle frame (n // 2), and for n = 10000 that is frame 5000, which is not one of the
ten. The sets are taken from the trajectory independently, which is what the experiment
asks for, so each is stored in full.

RMSF: every frame's CA atoms are least-squares superposed on the first frame's CA atoms
(one Kabsch fit per frame, all CA atoms, no mass weighting), then for each residue
rmsf = sqrt(mean over frames of |x_t - mean_t x|^2). Over every frame of the replica,
not only the ten.

Checks, and a chain that fails any of them is dropped and recorded in
atlas_extract_report.json rather than written: three replicas present; the same residue
count and the same sequence in all three; exactly one chain with protein atoms; every
residue has N, CA and C; residue numbers consecutive (ATLAS modelled its gaps before
simulating, so a jump here means the chain is not what the metadata said); every stored
coordinate finite.

Run:
  .venvs/ensembits-eval/bin/python -I .../atlas_prep/extract_frames.py --all
  .venvs/ensembits-eval/bin/python -I .../atlas_prep/extract_frames.py DIR [DIR ...]
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np

PROJECT = Path(__file__).resolve().parents[3]
ATLAS = PROJECT / "data" / "09-arxiv-closure" / "atlas"
ATOMS = ("N", "CA", "C")
TRAJECTORY_SUFFIXES = (".xtc", ".trr", ".dcd", ".nc", ".netcdf")
ONE_LETTER = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
              "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
              "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
              "TYR": "Y", "VAL": "V", "HSD": "H", "HSE": "H", "HSP": "H", "MSE": "M"}


class ChainFailed(Exception):
    """This chain cannot be turned into frames.npz, and why."""


def choose_frames(available: int, count: int, scheme: str = "even") -> list:
    """Identical to ensembits_eval.backbone.choose_frames, copied so this script runs
    with -I and no project on sys.path. check_matches_backbone() holds the two equal."""
    if available < 1 or count < 1:
        raise ChainFailed(f"cannot choose {count} of {available} frames")
    count = min(count, available)
    if scheme == "even":
        return sorted({int(round(value)) for value in
                       np.linspace(0, available - 1, count)}) if count > 1 else [available // 2]
    raise ChainFailed(f"this script only uses the 'even' scheme, not {scheme!r}")


def check_matches_backbone() -> None:
    """Hold the copy above against the project's own function, when it can be imported."""
    try:
        sys.path.insert(0, str(PROJECT))
        from ensembits_eval.backbone import choose_frames as theirs
    except Exception as error:                                   # noqa: BLE001
        print(f"  (could not import the project's choose_frames to compare: {error})")
        return
    finally:
        if sys.path and sys.path[0] == str(PROJECT):
            sys.path.pop(0)
    for available in (1, 2, 9, 10, 11, 999, 1000, 9999, 10000, 10001):
        for count in (1, 5, 10):
            if choose_frames(available, count) != theirs(available, count, "even"):
                raise SystemExit(f"choose_frames disagrees with backbone.py at "
                                 f"available={available} count={count}")


def find_inputs(raw: Path):
    """The topology PDB and the three replica trajectories in a raw/ directory."""
    if not raw.is_dir():
        raise ChainFailed(f"no raw directory at {raw}")
    pdbs = sorted(p for p in raw.rglob("*") if p.suffix.lower() == ".pdb" and p.is_file())
    trajectories = sorted(p for p in raw.rglob("*")
                          if p.suffix.lower() in TRAJECTORY_SUFFIXES and p.is_file())
    if not pdbs:
        raise ChainFailed(f"{raw} holds no .pdb topology")
    if len(trajectories) != 3:
        raise ChainFailed(f"{raw} holds {len(trajectories)} trajectory files "
                          f"({[p.name for p in trajectories]}); three replicas are wanted")
    # Replica order from an R1/R2/R3 marker in the name, else sorted order (recorded).
    ordered, how = {}, "R1/R2/R3 marker in the file name"
    for path in trajectories:
        found = re.search(r"(?:^|[^0-9a-z])(?:r|rep|replica)[_-]?([123])(?:[^0-9]|$)",
                          path.name.lower())
        if found:
            ordered[int(found.group(1))] = path
    if sorted(ordered) != [1, 2, 3]:
        ordered, how = dict(enumerate(trajectories, start=1)), "sorted file name order"
    return pdbs, [ordered[i] for i in (1, 2, 3)], how


def backbone_indices(topology):
    """Per-residue N, CA, C atom indices of the one protein chain, in residue order."""
    import mdtraj

    residues = [r for r in topology.residues
                if r.name.upper() in ONE_LETTER or getattr(r, "is_protein", False)]
    if not residues:
        raise ChainFailed("the topology has no protein residues")
    chains = {r.chain.index for r in residues}
    if len(chains) != 1:
        raise ChainFailed(f"the topology has {len(chains)} chains with protein residues; "
                          f"the tokenizer takes one chain")
    rows, missing = [], []
    for residue in residues:
        by_name = {}
        for atom in residue.atoms:
            if atom.name in ATOMS and atom.name not in by_name:
                by_name[atom.name] = atom.index
        if len(by_name) != 3:
            missing.append(f"{residue.name}{residue.resSeq}:"
                           f"{sorted(set(ATOMS) - set(by_name))}")
            continue
        rows.append(([by_name[name] for name in ATOMS], residue))
    if missing:
        raise ChainFailed(f"{len(missing)} residues have no full N, CA, C backbone "
                          f"({missing[:5]}); every residue needs all three")
    _ = mdtraj  # imported for the caller's benefit; kept explicit
    return ([row[0] for row in rows], [row[1] for row in rows])


def superpose_ca(ca: np.ndarray) -> np.ndarray:
    """Least-squares superpose every frame's CA on frame 0's, one Kabsch fit per frame."""
    reference = ca[0] - ca[0].mean(axis=0)
    out = np.empty_like(ca)
    for index, frame in enumerate(ca):
        moved = frame - frame.mean(axis=0)
        u, _, vt = np.linalg.svd(moved.T @ reference)
        rotation = u @ vt
        if np.linalg.det(rotation) < 0:                 # keep it a rotation, not a reflection
            u[:, -1] *= -1.0
            rotation = u @ vt
        out[index] = moved @ rotation
    return out


def rmsf_per_residue(ca: np.ndarray) -> np.ndarray:
    """Per-residue CA RMSF in angstrom over all frames, after superposition."""
    fitted = superpose_ca(ca.astype(np.float64))
    deviation = fitted - fitted.mean(axis=0, keepdims=True)
    return np.sqrt((deviation ** 2).sum(axis=2).mean(axis=0)).astype(np.float32)


def do_chain(chain_dir: Path) -> dict:
    import mdtraj

    topology_paths, trajectory_paths, order_how = find_inputs(chain_dir / "raw")
    topology_path = topology_paths[0]
    topology = mdtraj.load_topology(str(topology_path))
    per_residue, residues = backbone_indices(topology)

    # If ATLAS ships a topology per replica, the three must describe the same chain:
    # the same residue count and the same sequence. With one shared topology this holds
    # by construction and the per-replica atom-count check below is what catches a
    # replica that does not match it.
    if len(topology_paths) > 1:
        first = [(r.resSeq, r.name.upper()) for r in residues]
        for other in topology_paths[1:]:
            _, theirs = backbone_indices(mdtraj.load_topology(str(other)))
            mine = [(r.resSeq, r.name.upper()) for r in theirs]
            if len(mine) != len(first):
                raise ChainFailed(f"{other.name} has {len(mine)} residues and "
                                  f"{topology_path.name} has {len(first)}: the replicas "
                                  f"do not agree on the chain")
            if mine != first:
                differ = [i for i, (a, b) in enumerate(zip(first, mine)) if a != b]
                raise ChainFailed(f"{other.name} and {topology_path.name} disagree at "
                                  f"{len(differ)} residues (first at index {differ[0]}: "
                                  f"{first[differ[0]]} vs {mine[differ[0]]})")
    flat = sorted({index for row in per_residue for index in row})
    position = {index: slot for slot, index in enumerate(flat)}
    picks = np.array([[position[index] for index in row] for row in per_residue], dtype=int)
    ca_slot = picks[:, 1]

    numbers = np.array([r.resSeq for r in residues], dtype=np.int32)
    sequence = "".join(ONE_LETTER.get(r.name.upper(), "X") for r in residues)
    jumps = np.nonzero(np.diff(numbers) != 1)[0]
    if len(jumps):
        raise ChainFailed(
            f"residue numbers are not consecutive: {len(jumps)} jump(s), first at "
            f"{numbers[jumps[0]]} -> {numbers[jumps[0] + 1]}. ATLAS modelled gaps of up to "
            f"ten residues before simulating, so a jump means an unresolved gap is still open")

    out, indices, counts, rmsf = {}, {}, [], {}
    for replica, path in enumerate(trajectory_paths, start=1):
        trajectory = mdtraj.load(str(path), top=str(topology_path), atom_indices=flat)
        n = trajectory.n_frames
        if n < 10:
            raise ChainFailed(f"replica {replica} ({path.name}) has {n} frames; ten are wanted")
        angstrom = trajectory.xyz.astype(np.float32) * 10.0            # nm -> angstrom
        if len(angstrom[0]) != len(flat):
            raise ChainFailed(f"replica {replica} has {len(angstrom[0])} of the "
                              f"{len(flat)} backbone atoms asked for")
        # Over every frame, not only the ten stored: the RMSF below reads them all.
        # Note this can never fire on an .xtc, whose lossy compression turns a NaN into
        # a finite wrong number (checked); it is a real guard only for .trr and .dcd.
        if not np.isfinite(angstrom).all():
            bad = np.argwhere(~np.isfinite(angstrom).all(axis=2))
            raise ChainFailed(f"replica {replica} ({path.name}) holds "
                              f"{len(bad)} non-finite N/CA/C positions, first at frame "
                              f"{bad[0][0]} atom slot {bad[0][1]}")
        chosen = {p: choose_frames(n, p) for p in (1, 5, 10)}
        for p, frames in chosen.items():
            block = angstrom[np.array(frames)][:, picks]              # (P, L, 3, 3)
            if not np.isfinite(block).all():
                raise ChainFailed(f"replica {replica} P={p} holds a non-finite coordinate")
            out[f"r{replica}" if p == 10 else f"r{replica}_p{p}"] = block.astype(np.float32)
        indices[f"r{replica}"] = {f"P{p}": [int(i) for i in frames]
                                  for p, frames in chosen.items()}
        fluctuation = rmsf_per_residue(angstrom[:, ca_slot])
        if not np.isfinite(fluctuation).all():
            raise ChainFailed(f"replica {replica} gives a non-finite CA RMSF")
        rmsf[f"rmsf_r{replica}"] = fluctuation
        counts.append(n)
        del trajectory, angstrom

    lengths = {key: value.shape[1] for key, value in out.items()}
    if len(set(lengths.values())) != 1:
        raise ChainFailed(f"the replicas do not agree on the residue count: {lengths}")

    payload = dict(out, **rmsf)
    payload["frame_indices"] = json.dumps({"order_from": order_how, "replicas": indices,
                                           "files": [p.name for p in trajectory_paths]})
    payload["numbers"] = numbers
    payload["sequence"] = sequence
    payload["n_frames"] = np.array(counts, dtype=np.int64)
    target = chain_dir / "frames.npz"
    np.savez_compressed(target, **payload)
    return {"chain": chain_dir.name, "ok": True, "residues": int(len(numbers)),
            "n_frames": counts, "frame_indices": indices, "replica_order": order_how,
            "topology": topology_path.name,
            "trajectories": [p.name for p in trajectory_paths],
            "rmsf_angstrom": {key: [round(float(value.min()), 3), round(float(value.mean()), 3),
                                    round(float(value.max()), 3)]
                              for key, value in rmsf.items()},
            "frames_npz_bytes": target.stat().st_size}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("dirs", nargs="*", type=Path)
    parser.add_argument("--all", action="store_true",
                        help=f"every chain directory under {ATLAS}")
    parser.add_argument("--report", type=Path, default=None)
    args = parser.parse_args()

    check_matches_backbone()
    chain_dirs = list(args.dirs)
    if args.all:
        chain_dirs += sorted(p for p in ATLAS.glob("*") if (p / "raw").is_dir())
    if not chain_dirs:
        print("no chain directories: pass some, or --all once data is downloaded",
              file=sys.stderr)
        return 1

    report = []
    for chain_dir in chain_dirs:
        try:
            row = do_chain(chain_dir)
            print(f"  {row['chain']}: L={row['residues']} frames={row['n_frames']} "
                  f"-> frames.npz ({row['frames_npz_bytes'] / 1e6:.1f} MB)")
        except ChainFailed as error:
            row = {"chain": chain_dir.name, "ok": False, "reason": str(error)}
            print(f"  {chain_dir.name}: DROPPED -- {error}")
        except Exception as error:                                   # noqa: BLE001
            row = {"chain": chain_dir.name, "ok": False,
                   "reason": f"{type(error).__name__}: {error}"}
            print(f"  {chain_dir.name}: DROPPED -- {type(error).__name__}: {error}")
        report.append(row)

    target = args.report or (ATLAS / "atlas_extract_report.json")
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(report, indent=1))
    good = sum(1 for row in report if row["ok"])
    print(f"{good} of {len(report)} chains written; report in {target}")
    print("Any dropped chain is replaced by re-running select_chains.py --exclude "
          "<chain> (the next unused candidate in the same bucket).")
    return 0 if good else 1


if __name__ == "__main__":
    raise SystemExit(main())
