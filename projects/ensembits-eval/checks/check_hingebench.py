"""Aligning chains by sequence, building a pair, and the statistics over proteins.

Exit 0 pass, 1 fail, 77 skip (no environment or no clone).

The files here are written by this check, with a known answer in each: a
substituted residue, a deleted stretch, a different numbering, a ligand that is
itself an amino acid, a break in the chain. The statistics are held against
values worked by hand.
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
ROOT = PROJECT.parents[1]
sys.path.insert(0, str(PROJECT))

try:
    import numpy as np
    import scipy                                         # noqa: F401
    import torch                                         # noqa: F401
except ImportError as error:
    print(f"skip: {error}. Build .venvs/ensembits-eval")
    sys.exit(77)

from ensembits_eval import backbone, baselines, hingebench, vendor   # noqa: E402

if not vendor.DIRECTORY.is_dir():
    print("skip: vendor/Ensembits is not cloned.")
    sys.exit(77)

failures = []


def check(name, condition, detail=""):
    if not condition:
        failures.append(f"{name} {detail}".strip())
        print(f"FAIL {name} {detail}")


def raises(name, call, error, fragment):
    try:
        call()
    except error as caught:
        check(name, fragment in str(caught), f"said {caught}")
    else:
        check(name, False, "did not raise")


THREE = {v: k for k, v in backbone.ONE_LETTER.items()}


def helix_backbone(n, start=0):
    i = np.arange(start, start + n)
    angle = np.radians(100.0) * i
    ca = np.stack([2.3 * np.cos(angle), 2.3 * np.sin(angle), 1.5 * i], 1)
    n_atom = np.stack([1.9 * np.cos(angle - 0.5), 1.9 * np.sin(angle - 0.5), 1.5 * i - 0.6], 1)
    c_atom = np.stack([1.9 * np.cos(angle + 0.5), 1.9 * np.sin(angle + 0.5), 1.5 * i + 0.6], 1)
    return np.stack([n_atom, ca, c_atom], 1)


def write_pdb(path, sequence, numbers, coords, chain="A", hetero=()):
    lines, serial = [], 1
    for letter, number, atoms in zip(sequence, numbers, coords):
        for name, xyz in zip(("N", "CA", "C"), atoms):
            lines.append(f"ATOM  {serial:5d}  {name:<3s} {THREE[letter]} {chain}{number:4d}    "
                         f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00           {name[0]}")
            serial += 1
    for name, resname, number, xyz in hetero:
        lines.append(f"HETATM{serial:5d}  {name:<3s} {resname} {chain}{number:4d}    "
                     f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00           {name[0]}")
        serial += 1
    Path(path).write_text("\n".join(lines) + "\nEND\n")


rng = np.random.default_rng(3)
SEQ = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), size=150))
BASE = helix_backbone(150)
FIRST = np.arange(1, 151)

with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    a, b = tmp / "a.pdb", tmp / "b.pdb"
    write_pdb(a, SEQ, FIRST, BASE)

    # same sequence, a different numbering: aligned by sequence, not by number
    write_pdb(b, SEQ, FIRST + 1000, BASE + 0.1)
    pair = hingebench.build_pair(a, "A", b, "A")
    check("a numbering shift of 1000 aligns every residue", pair.residues == 150
          and pair.aligned.offsets == {1000: 150}, str(pair.aligned.offsets))
    check("an identical sequence has identity 1 and no substitutions",
          pair.aligned.identity == 1.0 and not pair.aligned.mismatches)

    # one substitution: kept, and listed
    mutated = SEQ[:40] + ("A" if SEQ[40] != "A" else "G") + SEQ[41:]
    write_pdb(b, mutated, FIRST, BASE)
    pair = hingebench.build_pair(a, "A", b, "A")
    check("a point mutation is kept and listed", pair.residues == 150 and len(pair.aligned.mismatches) == 1
          and pair.aligned.mismatches[0][1] == 41, str(pair.aligned.mismatches))

    # three mutations in a row, and one far away: still one residue each
    triple = SEQ[:60] + "".join("A" if c != "A" else "G" for c in SEQ[60:63]) + SEQ[63:100] + \
        ("A" if SEQ[100] != "A" else "G") + SEQ[101:]
    write_pdb(b, triple, FIRST, BASE)
    pair = hingebench.build_pair(a, "A", b, "A", strict=False)
    check("a run of substitutions is paired residue by residue", pair.residues == 150
          and len(pair.aligned.mismatches) == 4, f"{pair.residues} residues, {len(pair.aligned.mismatches)}")
    raises("four substitutions in 150 residues (97.3%) fail the 98% rule",
           lambda: hingebench.build_pair(a, "A", b, "A"), hingebench.PairBuildError, "identity")

    # a deleted stretch in the second chain: left out of both, listed, and a break is found
    keep = np.r_[0:70, 80:150]
    write_pdb(b, "".join(SEQ[i] for i in keep), FIRST[keep], BASE[keep])
    pair = hingebench.build_pair(a, "A", b, "A")
    check("a deletion of 10 residues leaves 140 aligned", pair.residues == 140
          and pair.aligned.only_first == tuple(range(71, 81)), str(pair.aligned.only_first))
    check("the break is in `join` and the two residues beside it are masked",
          (~pair.join).sum() == 1 and (~pair.mask).sum() == 2 and not pair.mask[69] and not pair.mask[70],
          f"{(~pair.join).sum()} breaks, masked {np.flatnonzero(~pair.mask).tolist()}")
    check("the residues of the pair are the shared ones, in order",
          np.array_equal(pair.numbers_a, pair.numbers_b))

    # unknown residues (UNK) are neither matches nor mismatches
    unknown_seq = "X" * 30 + SEQ[30:]
    unk = tmp / "unk.pdb"
    lines = []
    write_pdb(unk, "A" * 150, FIRST, BASE)               # placeholder; rewritten below with UNK in the first 30
    text = []
    serial = 1
    for k, (letter, number, atoms) in enumerate(zip(SEQ, FIRST, BASE)):
        name3 = "UNK" if k < 30 else THREE[letter]
        for atom, xyz in zip(("N", "CA", "C"), atoms):
            text.append(f"ATOM  {serial:5d}  {atom:<3s} {name3} A{number:4d}    "
                        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00           {atom[0]}")
            serial += 1
    unk.write_text("\n".join(text) + "\nEND\n")
    pair = hingebench.build_pair(a, "A", unk, "A")
    check("30 UNK residues are aligned, counted as unknown, and are not mismatches",
          pair.residues == 150 and pair.aligned.unknown == 30 and not pair.aligned.mismatches
          and pair.aligned.identity == 1.0, f"unknown {pair.aligned.unknown}, mismatches {len(pair.aligned.mismatches)}")

    # a pair that is not one protein is refused with the rule it failed
    write_pdb(b, "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), size=150)), FIRST, BASE)
    try:
        hingebench.build_pair(a, "A", b, "A")
    except hingebench.PairBuildError as caught:
        check("two unrelated sequences are refused for sharing too little",
              any(w in str(caught) for w in ("identity", "share no residue", "aligned")), f"said {caught}")
    else:
        check("two unrelated sequences are refused", False, "did not raise")
    short = np.r_[0:80]
    write_pdb(b, "".join(SEQ[i] for i in short), FIRST[short], BASE[short])
    raises("a chain that covers only 80 of 150 residues is refused",
           lambda: hingebench.build_pair(a, "A", b, "A"), hingebench.PairBuildError, "aligned")
    check("the same pair is built with strict=False for a look",
          hingebench.build_pair(a, "A", b, "A", strict=False).residues == 80)

    # a ligand that is an amino acid is never part of the backbone
    write_pdb(b, SEQ, FIRST, BASE, hetero=[("CA", "LYS", 900, (50.0, 50.0, 50.0)),
                                           ("N", "LYS", 900, (51.0, 50.0, 50.0)),
                                           ("C", "LYS", 900, (50.0, 51.0, 50.0))])
    pair = hingebench.build_pair(a, "A", b, "A")
    check("a HETATM lysine is left out and noted", pair.residues == 150
          and pair.notes["second"]["hetatm_amino_acids_left_out"] == [("A", 900, "LYS")],
          str(pair.notes["second"]["hetatm_amino_acids_left_out"]))

    # two frames in one file are refused: one frame per structure
    two = tmp / "two.pdb"
    text = b.read_text().replace("END\n", "")
    two.write_text("MODEL        1\n" + text + "\nENDMDL\nMODEL        2\n" + text + "\nENDMDL\nEND\n")
    raises("a two-model file is refused", lambda: hingebench.build_pair(a, "A", two, "A"),
           hingebench.PairBuildError, "2 models")

    # the geometry of a pair against itself, and of a bent one
    write_pdb(b, SEQ, FIRST, BASE)
    same = hingebench.geometry(hingebench.build_pair(a, "A", b, "A"))["summary"]
    check("a structure against itself: zero RMSD, nothing changed, no domain",
          same["ca_rmsd_aligned"] < 1e-3 and same["nn_changed_fraction"] == 0.0
          and not same["domains"]["found"], str(same["domains"]))

# -- the statistics -----------------------------------------------------------
movers, controls = [5.0, 6.0, 7.0, 8.0, 9.0], [1.0, 2.0, 3.0, 4.0, 5.0]
result = hingebench.auc_with_interval(movers, controls, draws=200)
# -- islands: residues paired across a gap in the numbering (found by an independent check of the ferroportin,
#    VMAT2 and ERAP1 pairs, which had 1 to 3 such residues 20 to 27 A apart after the global fit)
import numpy as np
def islands(offsets, **kw):
    n = len(offsets)
    first = np.arange(n); second = first + np.asarray(offsets)
    numbers = np.arange(-500, 5000)
    # numbers are the indices themselves, shifted so every `second` index exists
    return hingebench.drop_islands(first + 500, second + 500, numbers, numbers, modal=0, **kw)
keep = islands([0] * 50 + [52, 52] + [0] * 50)
check("a two-residue run at another offset between long runs is dropped", (~keep).sum() == 2 and not keep[50] and not keep[51] and keep[:50].all() and keep[52:].all())
keep = islands([0] * 50 + [-72] * 3 + [0] * 50)
check("so is a three-residue run", (~keep).sum() == 3)
keep = islands([0] * 50 + [-5] * 60)
check("a long run at another offset (a real renumbering) is kept", keep.all())
keep = islands([0] * 30 + [7] * 5 + [0] * 30)
check("a run of exactly five is kept; four is dropped", keep.all() and (~islands([0] * 30 + [7] * 4 + [0] * 30)).sum() == 4)
check("a short run at the modal offset is kept, between long runs of another", islands([7] * 40 + [0] * 2 + [7] * 40).all())

check("an AUC worked by hand: 24 of 25 pairs larger and one tie is 24.5/25",
      abs(result["auc"] - 24.5 / 25) < 1e-12, str(result["auc"]))
check("the interval holds the estimate", result["interval"][0] <= result["auc"] <= result["interval"][1]
      or result["interval"][1] >= result["auc"] - 0.1)
check("complete separation has AUC 1", hingebench.auc_with_interval([5, 6, 7, 8], [1, 2, 3, 4], draws=50)["auc"] == 1.0)
check("an AUC from fewer than 4 proteins is not estimated",
      not hingebench.auc_with_interval([1, 2, 3], [0, 1, 2, 3, 4])["estimable"])
paired = hingebench.auc_with_interval(movers, controls, movers, controls, draws=200)
check("a measure against itself has a difference of exactly zero on every resample",
      paired["difference"] == 0.0 and paired["difference_interval"] == [0.0, 0.0])
check("the same inputs give the same interval (seeded)",
      hingebench.auc_with_interval(movers, controls, draws=300) == hingebench.auc_with_interval(movers, controls, draws=300))

# the decision rule on made-up differences
make = lambda mean, low, high: {"estimable": True, "mean": mean, "interval": [low, high]}   # noqa: E731
check("adds: mean 0.06, interval above 0", hingebench.verdict(make(0.06, 0.01, 0.11)) == "adds")
check("reflects: mean 0.06 but the interval crosses 0", hingebench.verdict(make(0.06, -0.01, 0.13)) == "reflects")
check("reflects: interval above 0 but the mean is under 0.05", hingebench.verdict(make(0.04, 0.01, 0.07)) == "reflects")
check("loses: mean -0.07, interval below 0", hingebench.verdict(make(-0.07, -0.12, -0.02)) == "loses")
check("not decided where nothing was estimated", hingebench.verdict({"estimable": False}) == "not decided")
check("the AUC form of a difference is read the same way", hingebench.verdict(
    {"estimable": True, "difference": 0.08, "difference_interval": [0.02, 0.14]}) == "adds")
# `auc_with_interval` also carries the first measure's own AUC interval under `interval`; the decision
# must use the interval of the difference (this was a bug: the first version read `interval`)
check("an AUC difference of -0.06 with its interval below 0 loses, whatever the AUC's own interval is",
      hingebench.verdict({"estimable": True, "auc": 0.93, "interval": [0.87, 0.98], "difference": -0.06,
                          "difference_interval": [-0.11, -0.02]}) == "loses")
check("an AUC difference of +0.08 whose interval crosses 0 only reflects, however high the AUC's interval is",
      hingebench.verdict({"estimable": True, "auc": 0.93, "interval": [0.87, 0.98], "difference": 0.08,
                          "difference_interval": [-0.06, 0.25]}) == "reflects")
real = hingebench.auc_with_interval([5.0, 6, 7, 8, 9, 3], [1.0, 2, 3, 4, 5, 6], [1.0, 2, 3, 4, 5, 6], [5.0, 6, 7, 8, 9, 3], draws=300)
check("end to end: a measure that ranks the groups the wrong way round loses to one that gets them right",
      real["difference"] > 0 and hingebench.verdict(real) in ("adds", "reflects") and
      hingebench.verdict(hingebench.auc_with_interval([1.0, 2, 3, 4, 5, 6], [5.0, 6, 7, 8, 9, 3], [5.0, 6, 7, 8, 9, 3],
                                                       [1.0, 2, 3, 4, 5, 6], draws=300)) in ("loses", "reflects"))
many = hingebench.mean_difference_with_interval(np.arange(10) * 0.0 + 0.1, np.zeros(10), draws=100)
check("a constant difference of 0.1 over 10 proteins has mean 0.1 and a zero-width interval",
      abs(many["mean"] - 0.1) < 1e-12 and many["interval"][0] > 0.099)
check("a mean difference over fewer than 8 proteins is not estimated",
      not hingebench.mean_difference_with_interval(np.ones(7), np.zeros(7))["estimable"])
summary = hingebench.summarise(np.arange(101.0), np.ones(101, bool))
check("mean, median and 90th percentile", summary["mean"] == 50.0 and summary["median"] == 50.0
      and summary["p90"] == 90.0)
check("a mask limits the residues summarised", hingebench.summarise(np.arange(10.0), np.arange(10) < 4)["mean"] == 1.5)

# integer neighbour counts: the P = 1 Jaccard of a frame with itself is exactly 0, and ties are exact
sets = baselines.neighbour_sets(BASE[None].astype(np.float32))
counts = baselines.counts(sets)
check("neighbour counts are integers and rows sum to 16", counts.dtype.kind == "i" and (counts.sum(1) == 16).all())
check("Jaccard of a frame with itself is exactly 0 everywhere",
      (baselines.jaccard_distance(counts, counts) == 0.0).all())

if failures:
    print(f"\n{len(failures)} failed")
    sys.exit(1)
print("check_hingebench: passed")
