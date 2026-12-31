"""A quick check, on a few pairs, that the benchmark reads and measures what it says it does.

    python -I verify_pairs.py                 # two movers and one control from the manifest
    python -I verify_pairs.py PAIR_ID ...     # named pairs

Three things, each against an answer that does not come from the code under test:

1. **ATOM-only loading.** The chain is parsed again here, by a few lines of its own, from
   the ATOM records alone, and must equal what `backbone.read_pdb` gave, coordinate for
   coordinate; no HETATM residue (a ligand, an ion, an amino acid that is a ligand such as
   1LST's LYS) may be among the residues loaded.
2. **Integer neighbour ties.** The 16 nearest neighbours are found again by brute force from
   the C-alpha coordinates and compared with `baselines.neighbour_sets`; where a set differs
   the 16th and 17th distances must be a tie. The Jaccard distance is then made again as an
   exact fraction from Python sets and must equal `jaccard_distance` to one rounding, and
   the residues it calls tied must be exactly the ones the fractions call tied.
3. **Alignment sanity.** Aligned residue numbers rise; names agree except where listed;
   bonded neighbours are 3.8 A apart in both structures; after one global fit no aligned
   residue is displaced by more than the largest displacement a residue could have from
   a hinge (a misaligned residue is not near its partner); and the five measures do not
   change when one structure is moved rigidly (the model needs no superposition).
"""

from __future__ import annotations

import csv
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
sys.path.insert(0, str(PROJECT))

from ensembits_eval import backbone, baselines, calibrate, hingebench as hb, model   # noqa: E402

OUT = PROJECT / "results" / "04-single-chain-hinge-benchmark"
MANIFEST = OUT / "pairs_manifest.csv"
FALLBACK = [("MBP 1OMP/1ANF", "data/03-hinge-panel/pdb/1OMP.pdb", "A", "data/03-hinge-panel/pdb/1ANF.pdb", "A"),
            ("LAO 2LAO/1LST", "data/03-hinge-panel/pdb/2LAO.pdb", "A", "data/03-hinge-panel/pdb/1LST.pdb", "A")]


def parse_atoms(path, chain):
    """Residues of one chain from the ATOM records alone: {number: (name, {atom: xyz})}, first
    alternate location. A fresh and deliberately plain parser."""
    residues, altloc = {}, {}
    for line in open(path, errors="replace"):
        if line[:6] != "ATOM  " or line[21] != chain:
            continue
        atom = line[12:16].strip()
        if atom not in ("N", "CA", "C"):
            continue
        number = int(line[22:26])
        a = line[16]
        key = (number, atom)
        if key in altloc and altloc[key] != a:
            continue
        altloc[key] = a
        slot = residues.setdefault(number, (line[17:20].strip(), {}))
        slot[1].setdefault(atom, [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return {n: v for n, v in residues.items() if len(v[1]) == 3}


def hetero_residues(path, chain):
    return {(int(l[22:26]), l[17:20].strip()) for l in open(path, errors="replace")
            if l[:6] == "HETATM" and l[21] == chain and l[17:20].strip() != "HOH"}


def brute_force_neighbours(ca):
    d = np.linalg.norm(ca[:, None] - ca[None], axis=-1)
    order = np.argsort(d, axis=1, kind="stable")
    return d, order[:, :16]


def check_pair(label, path_a, chain_a, path_b, chain_b, measurer) -> dict:
    report = {"pair": label, "checks": {}, "numbers": {}}
    ok = report["checks"]
    pair = hb.build_pair(path_a, chain_a, path_b, chain_b)
    # 1. ATOM-only loading, both structures
    for tag, path, chain, numbers, coords in (("a", path_a, chain_a, pair.numbers_a, pair.coords_a),
                                              ("b", path_b, chain_b, pair.numbers_b, pair.coords_b)):
        mine = parse_atoms(path, chain)
        equal = all(n in mine and np.allclose(coords[i], [mine[n][1][a] for a in ("N", "CA", "C")], atol=1e-3)
                    for i, n in enumerate(numbers))
        ok[f"{tag}: every loaded coordinate equals the independent ATOM parse"] = bool(equal)
        hetero = hetero_residues(path, chain)
        loaded_hetero = [(int(n), mine[n][0]) for n in numbers if (int(n), mine[n][0]) in hetero]
        ok[f"{tag}: no HETATM residue is among the loaded residues"] = not loaded_hetero
        report["numbers"][f"{tag}_hetatm_residues_in_chain"] = sorted(hetero)[:10]
    # 2. integer neighbour ties
    for tag, coords in (("a", pair.coords_a), ("b", pair.coords_b)):
        sets = baselines.neighbour_sets(coords[None])[0]
        d, mine = brute_force_neighbours(coords[:, 1].astype(np.float64))
        wrong = []
        for i in range(len(coords)):
            if set(sets[i].tolist()) != set(mine[i].tolist()):
                ordered = np.sort(d[i])
                if abs(ordered[15] - ordered[16]) > 1e-3:
                    wrong.append(i)
        ok[f"{tag}: the 16 nearest neighbours match a brute-force search (differences are exact ties only)"] = not wrong
    sets_a, sets_b = baselines.neighbour_sets(pair.coords_a[None]), baselines.neighbour_sets(pair.coords_b[None])
    ca, cb = baselines.counts(sets_a), baselines.counts(sets_b)
    ok["neighbour counts are integers"] = ca.dtype.kind == "i" and cb.dtype.kind == "i"
    fast = baselines.jaccard_distance(ca, cb)
    exact = []
    for i in range(len(fast)):
        x, y = set(sets_a[0][i].tolist()), set(sets_b[0][i].tolist())
        exact.append(1 - Fraction(len(x & y), len(x | y)))
    ok["Jaccard equals the exact fraction to one rounding (1e-15) for every residue"] = all(
        abs(float(e) - f) < 1e-15 for e, f in zip(exact, fast))

    def partition(values):                       # the residues grouped by exactly equal value
        groups = {}
        for i, v in enumerate(values):
            groups.setdefault(v, []).append(i)
        return sorted(tuple(g) for g in groups.values())
    ok["the residues tied under the exact fractions are exactly those tied under the floats"] = (
        partition(exact) == partition([float(v) for v in fast]))
    report["numbers"]["jaccard_distinct_values"] = int(len(set(fast.tolist())))
    # 3. alignment sanity
    ok["aligned residue numbers rise in both structures"] = bool((np.diff(pair.numbers_a) > 0).all() and (np.diff(pair.numbers_b) > 0).all())
    mism = {(m[1], m[3]) for m in pair.aligned.mismatches}
    sa = backbone.read_pdb(path_a, chain_a)
    sb = backbone.read_pdb(path_b, chain_b)
    names_a = [sa.names[i] for i in pair.aligned.first]
    names_b = [sb.names[i] for i in pair.aligned.second]
    differing = {(int(na), int(nb)) for na, nb, x, y in zip(pair.numbers_a, pair.numbers_b, names_a, names_b) if x != y}
    ok["residue names agree except where the substitutions are listed"] = differing == mism
    for tag, coords, joined in (("a", pair.coords_a, pair.join), ("b", pair.coords_b, pair.join)):
        step = np.linalg.norm(coords[1:, 1] - coords[:-1, 1], axis=-1)[joined]
        ok[f"{tag}: bonded neighbours are 3.8 A apart (3.5 to 4.0, cis prolines to 3.0 excepted)"] = bool(
            ((step > 3.5) & (step < 4.0)).mean() > 0.99 and (step > 2.8).all() and (step < 4.2).all())
    rotation, translation = calibrate.fit(pair.coords_a[:, 1].astype(float), pair.coords_b[:, 1].astype(float))
    moved = pair.coords_a[:, 1] @ rotation.T + translation
    shift = np.linalg.norm(moved - pair.coords_b[:, 1], axis=-1)
    report["numbers"].update({"residues": int(pair.residues), "masked": int((~pair.mask).sum()),
                              "displacement_after_one_fit_median_A": float(np.median(shift)),
                              "displacement_after_one_fit_max_A": float(shift.max()),
                              "numbering_offsets": pair.aligned.offsets, "substitutions": len(pair.aligned.mismatches),
                              "global_ca_rmsd_A": float(np.sqrt((shift ** 2).mean()))})
    ok["no aligned residue is displaced by more than 35 A after one global fit (a misaligned residue would be)"] = bool(shift.max() < 35.0)
    # the five measures do not change when one structure is moved rigidly
    values = hb.measure(measurer, pair)
    angle = np.radians(37.0)
    turn = np.array([[np.cos(angle), -np.sin(angle), 0], [np.sin(angle), np.cos(angle), 0], [0, 0, 1]])
    other = hb.Pair(pair.coords_a, (pair.coords_b @ turn.T + np.array([40.0, -12.0, 7.0])).astype(np.float32),
                    pair.numbers_a, pair.numbers_b, pair.join, pair.mask, pair.aligned, pair.chain_a, pair.chain_b,
                    pair.length_a, pair.length_b, pair.notes)
    moved_values = hb.measure(measurer, other)
    worst = max(float(np.max(np.abs(values[m] - moved_values[m]))) for m in baselines.MEASURES)
    report["numbers"]["largest_change_of_any_measure_after_moving_b_rigidly"] = worst
    ok["the five measures do not change when one structure is moved rigidly (to 1e-3)"] = worst < 1e-3
    return report


def chosen_pairs(names):
    if MANIFEST.is_file():
        with open(MANIFEST, newline="") as handle:
            rows = [r for r in csv.DictReader(handle) if r["included"] == "yes"]
        by_id = {r["pair_id"]: r for r in rows}
        if names:
            selected = [by_id[n] for n in names]
        else:
            movers = [r for r in rows if r["role"] == "mover"]
            controls = [r for r in rows if r["role"] == "control"]
            selected = movers[:1] + movers[len(movers) // 2:len(movers) // 2 + 1] + controls[:1]
        return [(r["pair_id"], PROJECT / r["file_a"], r["chain_a"], PROJECT / r["file_b"], r["chain_b"]) for r in selected]
    return [(label, PROJECT / a, ca, PROJECT / b, cb) for label, a, ca, b, cb in FALLBACK]


def main(argv=None) -> int:
    names = list(sys.argv[1:] if argv is None else argv)
    tok = model.Tokenizer("cpu")
    measurer = baselines.Measurer(tok)
    reports, failed = [], 0
    for label, a, ca, b, cb in chosen_pairs(names):
        print(f"\n== {label}")
        report = check_pair(label, a, ca, b, cb, measurer)
        for name, passed in report["checks"].items():
            print(f"  {'ok  ' if passed else 'FAIL'} {name}")
            failed += not passed
        print("  " + "; ".join(f"{k} {v:.3g}" if isinstance(v, float) else f"{k} {v}" for k, v in report["numbers"].items()))
        reports.append(report)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "verification.result.json").write_text(json.dumps(
        {"experiment": "04-single-chain-hinge-benchmark", "stage": "verify_pairs", "ensembles": [],
         "no_frames_because": "static structures from the PDB, one frame each", "pairs": reports, "failed": failed},
        indent=1, default=str))
    print(f"\n{failed} check(s) failed" if failed else "\nall checks passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
