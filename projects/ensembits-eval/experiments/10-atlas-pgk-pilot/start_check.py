"""Where does an ATLAS chain start, measured against the crystal entries? A gate that comes before any floor of an ATLAS chain is read.

    python -I start_check.py CHAIN --entry LABEL=PATH[:CHAINLETTER] [--entry ...] [--named LABEL]

CHAIN is a directory of data/09-arxiv-closure/atlas/ holding raw/ (the topology PDB and three .xtc). Each --entry is a crystal entry
(a PDB file) of the same protein; give every entry that is known for the protein (both states of a hinge pair, where there is one),
and --named for the entry the chain's ATLAS id names (2wzb_A names 2WZB). The residues compared are the C-alpha atoms present in the
topology and in every entry with the same one-letter code, less the first and last five of the chain and the residues the package's
corresp.tsv marks as modelled (`gap`). Nothing is tokenized and nothing is scored here.

Why it exists (experiment 10, README note 8): ATLAS launches its replicas from a structure "after energy minimisation and
equilibrations", not from the crystal. For 2wzb_A that structure is 4.30 A from 2WZB and 0.97 A from 2XE6, the OPEN entry of the same
protein, and no frame of any replica is nearer 2WZB than 2XE6. The chain had been called "the closed state" on the strength of its id.

THE RULE (required for every future ATLAS chain, Part 3 of experiment 09 included, before any floor is read):
  * the report below is printed and stored with the chain's results;
  * a chain is labelled by the entry its frame 0 is nearest, not by its id; if that is not the entry its id names, the label and the
    reference state in every table follow the frame, and the id's entry is mentioned as where the system was prepared from;
  * for a protein with only one entry no threshold is set here: the frame-0 RMSD and radius of gyration are reported, and a frame 0
    that is further from its own entry than the replicas' own spread (ATLAS's RMSD table) is said so in the chain's text.

The two crystal entries and the three trajectories are untrusted data: this script is meant to be run with -I and reads only the paths
it is given.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ATLAS = PROJECT / "data" / "09-arxiv-closure" / "atlas"
OUT = PROJECT / "results" / "10-atlas-pgk-pilot"
ONE = dict(ALA="A", ARG="R", ASN="N", ASP="D", CYS="C", GLN="Q", GLU="E", GLY="G", HIS="H", ILE="I", LEU="L", LYS="K", MET="M",
           PHE="F", PRO="P", SER="S", THR="T", TRP="W", TYR="Y", VAL="V")
ATOMS = ("N", "CA", "C")


def read_ca(path: Path, chain_letter: str) -> dict:
    out = {}
    for line in open(path):
        if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[16] in " A" and line[21] == chain_letter:
            out[int(line[22:26])] = (ONE.get(line[17:20]), np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]))
    return out


def kabsch(a: np.ndarray, b: np.ndarray):
    """Fit a onto b (least squares, no weights). Returns the fitted a, centred b and the RMSD."""
    a0, b0 = a - a.mean(0), b - b.mean(0)
    u, _, vt = np.linalg.svd(a0.T @ b0)
    rot = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
    fit = a0 @ rot
    return fit, b0, float(np.sqrt(((fit - b0) ** 2).sum(1).mean()))


def rg(x: np.ndarray) -> float:
    return float(np.sqrt(((x - x.mean(0)) ** 2).sum(1).mean()))


def read_chain(chain: str) -> dict:
    """N, CA, C of every residue of every frame of the three replicas (angstrom), in topology order."""
    import mdtraj as md
    raw = ATLAS / chain / "raw"
    topology = next(raw.glob(f"{chain}.pdb"))
    out = {}
    for k in (1, 2, 3):
        t = md.load_xtc(str(raw / f"{chain}_R{k}.xtc"), top=str(topology))
        sel = np.array([[{a.name: a.index for a in r.atoms}[n] for n in ATOMS] for r in t.topology.residues])
        out[k] = (t.xyz[:, sel, :] * 10.0).astype(np.float32)
    return out


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("chain")
    p.add_argument("--entry", action="append", required=True, help="LABEL=PATH or LABEL=PATH:CHAINLETTER (default chain A)")
    p.add_argument("--named", help="the LABEL of the entry the chain's ATLAS id names")
    p.add_argument("--out", type=Path)
    args = p.parse_args(argv)

    entries = {}
    for item in args.entry:
        label, _, rest = item.partition("=")
        path, _, letter = rest.partition(":")
        entries[label] = read_ca(Path(path), letter or "A")
        if not entries[label]:
            raise SystemExit(f"{label}: no C-alpha atoms for chain {letter or 'A'} in {path}")
    if args.named and args.named not in entries:
        raise SystemExit(f"--named {args.named} is not one of the entries {list(entries)}")

    traj = read_chain(args.chain)
    z = np.load(ATLAS / args.chain / "frames.npz", allow_pickle=False)
    numbers, sequence = [int(n) for n in z["numbers"]], str(z["sequence"])
    # the registered frames in frames.npz must be these frames (the read here is the read the experiment used)
    ids = json.loads(str(z["frame_indices"]))["replicas"]
    worst = max(float(np.abs(traj[k][ids[f"r{k}"]["P10"]] - z[f"r{k}"]).max()) for k in (1, 2, 3))
    if worst > 1e-3:
        raise SystemExit(f"frames.npz and the trajectories disagree by {worst:.2e} A")
    # modelled residues from the package's own table
    modelled = set()
    tsv = next((ATLAS / f"{args.chain}_analysis").glob("*_corresp.tsv"), None)
    if tsv is not None:
        rows = [line.rstrip("\n").split("\t") for line in open(tsv)]
        header = rows[0]
        gap = header.index("gap")
        modelled = {i + 1 for i, row in enumerate(rows[1:]) if row[gap] == "1"}
    use = [(i, n) for i, n in enumerate(numbers)
           if all(n in e and e[n][0] == sequence[i] for e in entries.values())
           and 6 <= i + 1 <= len(numbers) - 5 and (i + 1) not in modelled]
    index = np.array([i for i, _ in use])
    ref = {label: np.array([e[n][1] for _, n in use]) for label, e in entries.items()}
    labels = list(ref)

    result = {"experiment": "10-atlas-pgk-pilot", "stage": "start_check", "chain": args.chain, "named_entry": args.named,
              "residues_compared": len(use), "modelled_residues_left_out": sorted(modelled),
              "registered_frames_equal_my_read_worst_A": worst,
              "entries": {label: {"radius_of_gyration_A": rg(ref[label])} for label in labels}, "entry_to_entry_rmsd_A": {},
              "no_frames_because": "the ATLAS trajectories are not sealed ensembles of this platform; nothing here is tokenized or scored",
              "frame0": {}, "replicas": {}}
    for a in labels:
        for b in labels:
            if a < b:
                result["entry_to_entry_rmsd_A"][f"{a} vs {b}"] = kabsch(ref[a], ref[b])[2]

    frame0 = traj[1][0][:, 1, :][index].astype(float)
    same0 = all(np.array_equal(traj[k][0], traj[1][0]) for k in (2, 3))
    result["frame0"] = {"identical_in_the_three_replicas": bool(same0), "radius_of_gyration_A": rg(frame0),
                        "rmsd_to_entry_A": {label: kabsch(frame0, ref[label])[2] for label in labels}}
    result["frame0"]["nearest_entry"] = min(result["frame0"]["rmsd_to_entry_A"], key=result["frame0"]["rmsd_to_entry_A"].get)
    if args.named:
        result["frame0"]["id_names_the_nearest_entry"] = result["frame0"]["nearest_entry"] == args.named
    if args.named and len(labels) > 1:
        # does frame 0 move away from the named entry in the direction of another entry? (both fitted onto the named entry)
        fit0, base, _ = kabsch(frame0, ref[args.named])
        d0 = (fit0 - base).ravel()
        result["frame0"]["displacement_from_named_entry"] = {}
        for other in labels:
            if other != args.named:
                fit_o, _, _ = kabsch(ref[other], ref[args.named])
                do = (fit_o - base).ravel()
                result["frame0"]["displacement_from_named_entry"][other] = {
                    "cosine": float(d0 @ do / (np.linalg.norm(d0) * np.linalg.norm(do))), "length_ratio_frame0_over_entry": float(d0 @ do / (do @ do))}

    nearest_count = {label: 0 for label in labels}
    total = 0
    for k in (1, 2, 3):
        ca = traj[k][:, :, 1, :][:, index].astype(float)
        by = {label: np.array([kabsch(f, ref[label])[2] for f in ca]) for label in labels}
        g = np.array([rg(f) for f in ca])
        winners = np.argmin(np.stack([by[label] for label in labels]), axis=0)
        for j, label in enumerate(labels):
            nearest_count[label] += int((winners == j).sum())
        total += len(ca)
        result["replicas"][f"r{k}"] = {"frames": int(len(ca)), "radius_of_gyration_A": {"start": float(g[0]), "median": float(np.median(g)), "min": float(g.min()), "max": float(g.max())},
                                       "rmsd_to_entry_A": {label: {"min": float(by[label].min()), "frame_of_min": int(by[label].argmin()), "median": float(np.median(by[label]))} for label in labels},
                                       "frames_nearest_entry": {label: int((winners == j).sum()) for j, label in enumerate(labels)},
                                       "median_by_hundred_frames": {label: [float(np.median(by[label][a:a + 100])) for a in range(1, 1001, 100)] for label in labels}}
    result["frames_nearest_entry_all_replicas"] = {**nearest_count, "of": total}

    target = args.out or OUT / f"start_check_{args.chain}.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(result, indent=1) + "\n")
    print(f"{args.chain}: {len(use)} residues compared; entries {labels}")
    print("  frame 0 -> " + ", ".join(f"{k} {v:.2f} A" for k, v in result["frame0"]["rmsd_to_entry_A"].items()) + f"; Rg {result['frame0']['radius_of_gyration_A']:.2f} A (entries: " + ", ".join(f"{k} {v['radius_of_gyration_A']:.2f}" for k, v in result['entries'].items()) + ")")
    if args.named:
        print(f"  the id names {args.named}; frame 0 is nearest {result['frame0']['nearest_entry']}"
              + ("" if result["frame0"]["id_names_the_nearest_entry"] else "  <-- THE CHAIN IS NOT THE STATE ITS ID NAMES: label it by the frame"))
    print("  frames nearest each entry, all replicas:", result["frames_nearest_entry_all_replicas"])
    print(f"wrote {target.relative_to(PROJECT.parents[1])}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
