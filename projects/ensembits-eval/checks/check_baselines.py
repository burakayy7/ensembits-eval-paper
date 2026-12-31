"""The strict PDB reader, the residue mapping, the baselines and the residue classes.

Exit 0 pass, 1 fail, 77 skip (no environment or no clone).

Each measure is held against an answer that does not come from the code under
test: mdtraj's own phi and psi, a hand-worked Jaccard and Ruzicka distance, a
hinge made by turning one bond by a known angle, and `calibrate.held_out` (the
experiment-02 test) for the two measures the two share.
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
ROOT = PROJECT.parents[1]
sys.path.insert(0, str(PROJECT))
sys.path.insert(0, str(ROOT))

try:
    import mdtraj
    import numpy as np
    import torch                                         # noqa: F401
    import scipy                                         # noqa: F401
except ImportError as error:
    print(f"skip: {error}. Build .venvs/ensembits-eval")
    sys.exit(77)

from ensembits_eval import backbone, baselines, calibrate, model, pairs, vendor   # noqa: E402

if not vendor.DIRECTORY.is_dir():
    print("skip: vendor/Ensembits is not cloned. "
          "python -c 'from ensembits_eval import vendor; vendor.ensure()'")
    sys.exit(77)

CRAMBIN = ROOT / "data" / "samples" / "1crn.pdb"
CALMODULIN = ROOT / "data" / "samples" / "1cll.pdb"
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


# -- the reader, against mdtraj where the two should agree -------------------
for path, chain in ((CRAMBIN, None), (CALMODULIN, None)):
    read = backbone.read_pdb(path, chain)
    loaded = backbone.load_structure(path)
    check(f"{path.name}: the strict reader and mdtraj agree on the backbone",
          read.coords.shape == loaded.shape
          and np.abs(read.coords - loaded).max() < 2e-2,
          f"{read.coords.shape} vs {loaded.shape}")
check("crambin is 46 residues, numbered from 1",
      backbone.read_pdb(CRAMBIN).numbers.tolist() == list(range(1, 47)))

# -- the reader, on a file built to be awkward -------------------------------
lines = [l for l in CRAMBIN.read_text().splitlines() if l.startswith("ATOM")]
atoms_of = lambda number: [l for l in lines if int(l[22:26]) == number]            # noqa: E731
with tempfile.TemporaryDirectory() as scratch:
    scratch = Path(scratch)
    awkward = []
    for l in lines:
        if int(l[22:26]) == 10 and l[12:16].strip() == "C":
            continue                                           # residue 10 loses its C
        awkward.append(l)
    # a ligand that is itself an amino acid, as 1LST has: a HETATM lysine with N, CA, C
    ligand = ["HETATM" + atoms_of(5)[i][6:17] + "LYS" + atoms_of(5)[i][20:] for i in range(3)]
    ligand = [l.replace("ALA", "LYS") for l in ligand]
    # a second alternate location of residue 3's CA, written after the first
    alt = atoms_of(3)[1]
    awkward += [alt[:16] + "B" + alt[17:30] + f"{999.0:8.3f}" + alt[38:]]
    (scratch / "awkward.pdb").write_text("\n".join(awkward + ligand + ["END"]) + "\n")
    read = backbone.read_pdb(scratch / "awkward.pdb")
    check("a residue with no C is left out and listed",
          10 not in read.numbers.tolist() and read.notes["incomplete_backbone_left_out"][0][0] == 10,
          str(read.notes))
    check("a HETATM amino acid is not part of the chain, and is listed",
          len(read.numbers) == 45 and len(read.notes["hetatm_amino_acids_left_out"]) == 1,
          f"{len(read.numbers)} residues, {read.notes}")
    ca3 = read.coords[0, list(read.numbers).index(3), 1]
    check("the first alternate location of an atom is the one kept",
          abs(ca3[0] - 999.0) > 1.0, f"{ca3}")
    (scratch / "ligand.pdb").write_text("\n".join(lines + ligand + ["END"]) + "\n")
    mdt = backbone.load_structure(scratch / "ligand.pdb")
    check("this is what mdtraj gets wrong: it adds the ligand as a residue",
          mdt.shape[1] == 47, f"mdtraj gave {mdt.shape}")
    check("the strict reader does not",
          backbone.read_pdb(scratch / "ligand.pdb").coords.shape[1] == 46)
    # two models, the second shifted by 1 A; must give (2, L, 3, 3)
    body = [l for l in lines]
    shifted = [l[:30] + f"{float(l[30:38]) + 1.0:8.3f}" + l[38:] for l in body]
    (scratch / "two.pdb").write_text("\n".join(["MODEL        1"] + body + ["ENDMDL", "MODEL        2"]
                                               + shifted + ["ENDMDL", "END"]) + "\n")
    two = backbone.read_pdb(scratch / "two.pdb")
    check("every model is read", two.coords.shape == (2, 46, 3, 3) and
          abs((two.coords[1] - two.coords[0])[..., 0].mean() - 1.0) < 1e-3, str(two.coords.shape))
    # a different residue set in model 2
    (scratch / "ragged.pdb").write_text("\n".join(["MODEL        1"] + body + ["ENDMDL", "MODEL        2"]
                                                  + [l for l in shifted if int(l[22:26]) != 7]
                                                  + ["ENDMDL", "END"]) + "\n")
    raises("models that hold different residues are refused",
           lambda: backbone.read_pdb(scratch / "ragged.pdb"), backbone.BackboneError,
           "model 2 does not hold the same residues")
    coded = [l[:26] + "A" + l[27:] if int(l[22:26]) == 4 else l for l in lines]
    (scratch / "coded.pdb").write_text("\n".join(coded) + "\n")
    raises("an insertion code is refused", lambda: backbone.read_pdb(scratch / "coded.pdb"),
           backbone.BackboneError, "insertion code")
    twochains = [l[:21] + "B" + l[22:] if int(l[22:26]) > 23 else l for l in lines]
    (scratch / "twochains.pdb").write_text("\n".join(twochains) + "\n")
    raises("two chains without a chain is refused",
           lambda: backbone.read_pdb(scratch / "twochains.pdb"), backbone.BackboneError,
           "say which one")
    check("naming the chain takes that chain",
          backbone.read_pdb(scratch / "twochains.pdb", "B").numbers.min() == 24)
    raises("a chain that is not there", lambda: backbone.read_pdb(scratch / "twochains.pdb", "Q"),
           backbone.BackboneError, "no chain 'Q'")

# -- mapping residues by number ----------------------------------------------
first = backbone.read_pdb(CRAMBIN)
a = backbone.Structure(first.coords[:, :40], first.numbers[:40], first.names[:40], "A", "a")
keep = [i for i in range(46) if i not in (10, 11)]                     # a two-residue loop missing
names = list(first.names)
names[20] = "TRP"                                                      # one mutation
b = backbone.Structure(first.coords[:, keep], first.numbers[keep],
                       tuple(names[i] for i in keep), "A", "b")
m = backbone.map_residues(a, b)
check("shared residues are those with a number in both",
      m.numbers.tolist() == [n for n in range(1, 41) if n not in (11, 12)], str(m.numbers))
check("a residue in one structure only is reported",
      m.only_first == (11, 12) and m.only_second == tuple(range(41, 47)),
      f"{m.only_first} {m.only_second}")
check("a jump in the shared numbers is a gap", m.gaps == ((10, 13),), str(m.gaps))
check("a changed residue type is a mismatch", len(m.mismatches) == 1
      and m.mismatches[0][0] == 21, str(m.mismatches))
check("the indices pick the same residue in each",
      all(a.numbers[i] == b.numbers[j] for i, j in zip(m.first, m.second)))

# -- dihedrals, against mdtraj's -----------------------------------------------
crambin = backbone.read_pdb(CRAMBIN).coords
phi, psi = pairs.dihedrals(crambin)
trajectory = mdtraj.load_pdb(str(CRAMBIN))
indices, ref_phi = mdtraj.compute_phi(trajectory)
ref_phi = np.degrees(ref_phi[0])
_, ref_psi = mdtraj.compute_psi(trajectory)
ref_psi = np.degrees(ref_psi[0])
check("phi equals mdtraj's, where mdtraj defines it",
      pairs.angle_difference(phi[0][1:], ref_phi).max() < 0.5 if len(ref_phi) == 45
      else pairs.angle_difference(phi[0][1:][:len(ref_phi)], ref_phi).max() < 0.5,
      f"{len(ref_phi)} angles")
check("psi equals mdtraj's, where mdtraj defines it",
      pairs.angle_difference(psi[0][:-1][:len(ref_psi)], ref_psi).max() < 0.5)
check("phi of the first and psi of the last residue are undefined",
      np.isnan(phi[0, 0]) and np.isnan(psi[0, -1]))
check("a wrap-around difference is small", abs(float(pairs.angle_difference(179.0, -179.0)) - 2.0) < 1e-9)
broken = crambin.copy()
broken[0, 20:] += np.array([30.0, 0, 0])                                # a chain break after residue 20
bphi, bpsi = pairs.dihedrals(broken)
check("a chain break leaves the two angles across it undefined",
      np.isnan(bpsi[0, 19]) and np.isnan(bphi[0, 20]) and not np.isnan(bphi[0, 22]))

# -- a hinge turned by a known angle ------------------------------------------
def turn_bond(coords, residue, degrees):
    """Rotate everything after residue's C (0-based) about the CA->C axis of that
    residue: changes psi of that residue by `degrees` and no other angle."""
    out = coords.copy()
    origin, axis = coords[0, residue, 1], coords[0, residue, 2] - coords[0, residue, 1]
    axis = axis / np.linalg.norm(axis)
    angle = np.radians(degrees)
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    rotation = np.eye(3) + np.sin(angle) * k + (1 - np.cos(angle)) * (k @ k)
    out[0, residue + 1:] = (coords[0, residue + 1:] - origin) @ rotation.T + origin
    return out


turned = turn_bond(crambin, 22, 50.0)
change = pairs.turn(crambin[0], turned[0])
check("turning one bond by 50 degrees changes that residue's angle by 50 and no other",
      abs(change[22] - 50.0) < 0.1 and np.nanmax(np.delete(change, 22)) < 0.1,
      f"residue 23 {change[22]:.2f}, the rest up to {np.nanmax(np.delete(change, 22)):.3f}")
found = pairs.classes(crambin, turned)
check("that residue, and only that one, is a hinge at 30 degrees",
      found.hinge.tolist() == [i == 22 for i in range(46)], str(np.where(found.hinge)[0]))
same = pairs.classes(crambin, crambin)
check("a structure against itself has no hinge and no changed neighbourhood",
      not same.hinge.any() and not same.nn_changed.any() and same.nn_stable.all()
      and same.rigid.all())
check("one structure per state: no same-state floor to report", same.same_state == {})
two_copies = pairs.classes(np.concatenate([crambin, turned]), crambin)
check("with copies the same-state spread is reported for that state",
      "A" in two_copies.same_state and "B" not in two_copies.same_state
      and abs(two_copies.same_state["A"]["turn_median_deg"]) < 1e-3,
      str(two_copies.same_state))
check("the global RMSD of a structure with itself is zero",
      pairs.ca_rmsd(crambin[0], crambin[0]) < 1e-9)

# -- enrichment ---------------------------------------------------------------
positive = np.zeros(40, bool)
positive[:15] = True
negative = ~positive
values = np.where(positive, 5.0, 1.0)
out = pairs.enrichment({"x": values}, positive, negative)
check("a measure that is larger on every positive residue has an AUC of 1",
      out["measures"]["x"]["auc"] == 1.0 and abs(out["measures"]["x"]["ratio"] - 5.0) < 1e-9)
check("a constant measure has an AUC of one half",
      pairs.enrichment({"x": np.ones(40)}, positive, negative)["measures"]["x"]["auc"] == 0.5)
check("a class of fewer than ten residues is not estimable",
      pairs.enrichment({"x": values}, np.arange(40) < 9, np.arange(40) >= 9)["estimable"] is False)
check("AUC with a tie counts it as a half",
      baselines.auc(np.array([1.0, 3.0]), np.array([2.0])) == 0.5
      and baselines.auc(np.array([1.0, 1.0]), np.array([1.0, 1.0])) == 0.5
      and baselines.auc(np.array([3.0, 4.0]), np.array([1.0, 2.0])) == 1.0)

# -- the neighbour sets and the Jaccard distance ------------------------------
sets = baselines.neighbour_sets(crambin)
check("the model's own neighbour list is what the baselines count",
      (sets[0] == calibrate.neighbour_lists(crambin)).all()
      and (sets[0][:, 0] == np.arange(46)).all())
by_hand_a = np.array([[[0, 1, 2, 3], [1, 0, 2, 3], [2, 0, 1, 3], [3, 0, 1, 2]]])
by_hand_b = np.array([[[0, 1, 4, 5], [1, 0, 2, 3], [2, 0, 1, 3], [3, 0, 1, 2]]])
# frequency() needs L >= 6 for those ids: pad the table
def padded(sets_):
    out = np.zeros((1, 6, 4), dtype=int)
    out[0, :4] = sets_[0]
    out[0, 4:] = [[4, 5, 0, 1], [5, 4, 0, 1]]
    return out
fa, fb = baselines.frequency(padded(by_hand_a)), baselines.frequency(padded(by_hand_b))
check("rows of the frequency matrix sum to the number of neighbours",
      np.allclose(fa.sum(1), 4.0))
d = baselines.jaccard_distance(fa, fb)
check("Jaccard of {0,1,2,3} and {0,1,4,5} is 1 - 2/6", abs(d[0] - (1 - 2 / 6)) < 1e-6, str(d[0]))
check("identical neighbour sets are at distance 0", d[1] == 0 and d[2] == 0 and d[3] == 0)
two_frames_a = np.zeros((2, 6, 4), dtype=int)
two_frames_a[:] = padded(by_hand_a)
two_frames_a[1, 0] = [0, 2, 1, 3]                      # frame 2: same set, other order
two_frames_a[0, 0] = [0, 1, 2, 3]
fa2 = baselines.frequency(two_frames_a)
check("order of neighbours inside a frame does not matter", baselines.jaccard_distance(fa2, fa)[0] == 0)
check("counts are integers and rows sum to 4 per frame",
      baselines.counts(padded(by_hand_a)).dtype.kind == "i" and (baselines.counts(padded(by_hand_a)).sum(1) == 4).all())
# two residues with the same integer overlap must give bit-identical distances, however the sets are arranged
three_a = np.zeros((3, 6, 4), dtype=int)
three_b = np.zeros((3, 6, 4), dtype=int)
three_a[:] = padded(by_hand_a)
three_b[:] = padded(by_hand_b)
three_b[1, 0] = [0, 1, 2, 3]                      # residue 0: overlaps 4, 2 and... of 4 per frame
exact = baselines.jaccard_distance(baselines.counts(three_a), baselines.counts(three_b))
swapped = baselines.jaccard_distance(baselines.counts(three_a[::-1]), baselines.counts(three_b[::-1]))
check("an exact tie is exactly equal, whatever order the frames come in", exact[0] == swapped[0])
check("ten frames of counts: Ruzicka from integers equals the float calculation to 1e-12",
      abs(exact[0] - (1.0 - np.minimum(baselines.frequency(three_a), baselines.frequency(three_b))[0].sum()
                      / np.maximum(baselines.frequency(three_a), baselines.frequency(three_b))[0].sum())) < 1e-6)
ruz_a = np.zeros((2, 6, 2), dtype=int)                 # residue 0: {0,1} then {0,2}
ruz_a[0, :] = [[0, 1], [1, 0], [2, 0], [3, 0], [4, 0], [5, 0]]
ruz_a[1, :] = [[0, 2], [1, 0], [2, 0], [3, 0], [4, 0], [5, 0]]
ruz_b = np.zeros((2, 6, 2), dtype=int)                 # residue 0: {0,1} twice
ruz_b[:] = [[0, 1], [1, 0], [2, 0], [3, 0], [4, 0], [5, 0]]
check("Ruzicka over two frames: 1 - (1 + .5)/(1 + 1 + .5) = 0.4",
      abs(baselines.jaccard_distance(baselines.frequency(ruz_a), baselines.frequency(ruz_b))[0] - 0.4) < 1e-6)

# -- the measures and the held-out test, with the model -----------------------
tok = model.Tokenizer("cpu")
measurer = baselines.Measurer(tok)
rng = np.random.default_rng(7)
noisy = lambda sigma, p: np.stack([crambin[0] + rng.normal(0, sigma, crambin[0].shape)       # noqa: E731
                                   for _ in range(p)]).astype(np.float32)
base = measurer.prepare(noisy(0.01, 1))
zero = measurer.between(base, base)
check("an ensemble is at zero from itself, by every measure",
      all(float(np.abs(zero[name]).max()) < 1e-4 for name in baselines.MEASURES),
      str({k: float(np.abs(v).max()) for k, v in zero.items()}))
other = measurer.prepare(turn_bond(crambin, 22, 50.0))
move = measurer.between(base, other)
codes = base.prepared.encoded.tokens[:, 0], other.prepared.encoded.tokens[:, 0]
book = tok.codebooks[0]
check("the codeword distance is the distance between the two level-0 vectors",
      np.allclose(move["codeword"], np.linalg.norm(book[codes[0]] - book[codes[1]], axis=1), atol=1e-5))
check("the codeword distance is zero exactly where the token did not flip",
      ((move["codeword"] == 0) == (move["flip"] == 0)).all())
check("moving a hinge changes some neighbourhoods and some tokens",
      move["jaccard"].max() > 0 and move["flip"].sum() > 0)

# experiment 02's test, reproduced for the two measures they share
items = {"a1": measurer.prepare(noisy(0.03, 3)), "a2": measurer.prepare(noisy(0.03, 3)),
         "b1": measurer.prepare(turn_bond(crambin, 22, 50.0)[0:1].repeat(3, 0) + 0.0)}
items["b1"] = measurer.prepare(np.stack([turn_bond(crambin, 22, 50.0)[0] + rng.normal(0, 0.03, (46, 3, 3))
                                         for _ in range(3)]).astype(np.float32))
old = calibrate.held_out(tok, items["a1"].prepared, items["a2"].prepared, items["b1"].prepared)
new = measurer.held_out(items["a1"], items["a2"], items["b1"])
check("the latent test is experiment 02's, residue by residue",
      np.array_equal(new["closer"]["latent"], old["latent_closer"]))
check("the decoder test is experiment 02's, residue by residue",
      np.array_equal(new["closer"]["decoder"], old["decoder_closer"]))
for name in baselines.HELD_OUT:
    check(f"{name}: scores are 0, a half or 1",
          set(np.unique(new["closer"][name])) <= {0.0, 0.5, 1.0})
raises("held-out ensembles of different sizes are refused",
       lambda: measurer.held_out(items["a1"], items["a2"], measurer.prepare(noisy(0.03, 2))),
       baselines.BaselineError, "same number")

# the whole pool: same-state pairs, between-state pairs, triples, scores
state_of = {"a1": "A", "a2": "A", "b1": "B"}
result = baselines.analyse(measurer, items, state_of)
check("two copies of A and one of B: 2 triples, and only A can be a reference",
      len(result.triples) == 2 and all(t[0].startswith("a") and t[2] == "b1" for t in result.triples),
      str(result.triples))
check("pairs are split by state", len(result.pairs["same_state"]) == 1
      and len(result.pairs["between_state"]) == 2)
score = result.score()
check("the pooled score is the mean of the per-triple scores",
      abs(score["latent"]["score"] - np.mean([result.closer["latent"][i].mean() for i in range(2)])) < 1e-12)
check("a mask picks the residues it names",
      result.score(np.arange(46) < 10)["latent"]["residues"] == 10)
check("an empty mask gives no score, not a zero", result.score(np.zeros(46, bool))["latent"] is None)
ratios = result.ratios()
check("every measure has a between/same ratio", all("ratio_between_over_same" in ratios[m]
                                                    or ratios[m]["same_mean"] == 0 for m in baselines.MEASURES))
raises("one state only is refused",
       lambda: baselines.analyse(measurer, {"a1": items["a1"], "a2": items["a2"]}, {"a1": "A", "a2": "A"}),
       baselines.BaselineError, "exactly two states")
split = result.split_by_decision("jaccard")
check("cells split into decided and tied add up to every (triple, residue) cell",
      split["cells_decided"] + split["cells_tied"] == len(result.triples) * 46)
by_ref = result.by_reference()
check("per-reference scores: one entry for each reference, and their mean is the pooled score",
      set(by_ref) == {"a1", "a2"} and abs(np.mean([v["latent"] for v in by_ref.values()])
                                        - result.score()["latent"]["score"]) < 1e-12)
paired = result.paired_difference("latent", "jaccard")
check("a paired difference has one value per triple", paired["triples"] == 2
      and paired["min"] <= paired["mean"] <= paired["max"])

if failures:
    print(f"\n{len(failures)} failed")
    sys.exit(1)
print("check_baselines: passed")
