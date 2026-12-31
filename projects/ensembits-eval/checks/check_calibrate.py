"""The calibration measures: regions, displacement, and the held-out tests.

Exit 0 pass, 1 fail, 77 skip (no environment or no clone).

What it holds fixed: each measure against a case whose answer is known without
running the model (a rigid motion has displacement zero; a decoded slot is at
loss zero from itself; a structure is its own noise-free copy), and the way the
model-dependent ones fail (sizes that do not match, noise that is negative).
"""

from __future__ import annotations

import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))
sys.path.insert(0, str(PROJECT.parents[1]))

try:
    import numpy as np
    import torch                                         # noqa: F401
    import scipy                                         # noqa: F401
except ImportError as error:
    print(f"skip: {error}. Build .venvs/ensembits-eval")
    sys.exit(77)

from ensembits_eval import calibrate, model, vendor      # noqa: E402

if not vendor.DIRECTORY.is_dir():
    print("skip: vendor/Ensembits is not cloned. "
          "python -c 'from ensembits_eval import vendor; vendor.ensure()'")
    sys.exit(77)

failures = []


def check(name, condition, detail=""):
    if not condition:
        failures.append(f"{name} {detail}".strip())
        print(f"FAIL {name} {detail}")


def raises(name, call, fragment):
    try:
        call()
    except calibrate.CalibrationError as error:
        check(name, fragment in str(error), f"said {error}")
    else:
        check(name, False, "did not raise")


# -- regions -----------------------------------------------------------------
labels = calibrate.regions(10, {"a": [(1, 3)], "b": [(5, 5), (9, 10)]}, default="x")
check("regions are 1-based and inclusive", labels.tolist() ==
      ["a", "a", "a", "x", "b", "x", "x", "x", "b", "b"], str(labels.tolist()))
raises("overlapping regions", lambda: calibrate.regions(10, {"a": [(1, 5)], "b": [(5, 8)]}),
       "already belong")
raises("a region off the end", lambda: calibrate.regions(10, {"a": [(8, 11)]}),
       "not inside a chain of 10")

# -- superposition and displacement -----------------------------------------
rng = np.random.default_rng(3)
points = rng.normal(0, 10, (60, 3))
angle = 0.7
rotation = np.array([[np.cos(angle), -np.sin(angle), 0], [np.sin(angle), np.cos(angle), 0], [0, 0, 1]])
moved = points @ rotation.T + np.array([5.0, -3.0, 20.0])
check("a rigid motion has displacement zero everywhere",
      calibrate.displacement(points, moved, np.arange(60)).max() < 1e-9)
# Move residues 40-59 as a block, relative to the rest: fitted on 0-39 they show it, and
# the anchor reads zero.
hinged = moved.copy()
hinged[40:] += np.array([0.0, 6.0, 0.0])
shift = calibrate.displacement(points, hinged, np.arange(40))
check("the anchor does not move and the hinged block moves by what it was moved",
      shift[:40].max() < 1e-9 and np.allclose(shift[40:], 6.0, atol=1e-9),
      f"{shift[:40].max():.2e} {shift[40:].min():.3f} {shift[40:].max():.3f}")
check("displacement takes N/CA/C or CA and says the same",
      np.allclose(calibrate.displacement(np.stack([points] * 3, 1), np.stack([hinged] * 3, 1),
                                         np.arange(40)), shift))
raises("two atoms is not a superposition",
       lambda: calibrate.displacement(points, moved, [0, 1]), "at least three")
raises("different lengths", lambda: calibrate.displacement(points, moved[:-1], np.arange(10)),
       "one length")
check("tiers cut at the edges, the edge belonging to the higher one",
      calibrate.tiers(np.array([0.0, 0.99, 1.0, 2.9, 3.0, 9.0])).tolist() ==
      ["still", "still", "mid", "mid", "moved", "moved"])
summary = calibrate.summarise(np.array([1.0, 2.0, 3.0, 10.0]),
                              np.array(["a", "a", "b", "b"], dtype=object))
check("summaries are per label and carry their counts",
      summary == {"all": 2.5, "n_all": 4, "a": 1.5, "n_a": 2, "b": 6.5, "n_b": 2}, str(summary))
check("own-closer is 1, 0, or a half on a tie",
      calibrate.own_closer([1, 3, 2], [2, 1, 2]).tolist() == [1.0, 0.0, 0.5])

# -- the model-dependent ones, on crambin ------------------------------------
atoms = {}
for line in (PROJECT.parents[1] / "data" / "samples" / "1crn.pdb").read_text().splitlines():
    if line.startswith("ATOM") and line[12:16].strip() in ("N", "CA", "C"):
        atoms.setdefault(int(line[22:26]), {})[line[12:16].strip()] = [
            float(line[30:38]), float(line[38:46]), float(line[46:54])]
crambin = np.array([[atoms[r]["N"], atoms[r]["CA"], atoms[r]["C"]]
                    for r in sorted(atoms)], dtype=np.float32)[None]
L = crambin.shape[1]
tok = model.Tokenizer("cpu")
one = calibrate.prepare(tok, crambin)
check("prepare keeps the descriptors as (L, P, 256)", one.descriptors.shape == (L, 1, 256)
      and one.frames == 1, str(one.descriptors.shape))

# A structure against itself, or against a rigid copy of itself, is no change at all.
turned = (crambin.reshape(-1, 3) @ rotation.T + np.array([5.0, -3.0, 20.0])).reshape(crambin.shape)
copy = calibrate.prepare(tok, turned.astype(np.float32))
check("a rigid copy has the same tokens", not calibrate.flips(one, copy).any(),
      f"{int(calibrate.flips(one, copy).sum())} flips")
check("a rigid copy is at latent distance ~0", calibrate.latent_distance(one, copy).max() < 0.05,
      f"{calibrate.latent_distance(one, copy).max():.4f}")
check("a rigid copy has descriptor change ~0",
      calibrate.descriptor_change(tok, one, copy).max() < 1e-2,
      f"{calibrate.descriptor_change(tok, one, copy).max():.4f}")

# Bend the chain: the second half is turned about its own CA centroid. The bigger the turn,
# the more the real descriptors change (crambin is compact, so nearly every residue has
# neighbours from both halves and nearly every residue shows it).
def bend(angle):
    bent = crambin.copy()
    half = bent[0, L // 2:]
    centre = half[:, 1].mean(0)
    turn = np.array([[np.cos(angle), 0, np.sin(angle)], [0, 1, 0], [-np.sin(angle), 0, np.cos(angle)]])
    bent[0, L // 2:] = ((half - centre) @ turn.T + centre).astype(np.float32)
    return calibrate.prepare(tok, bent)


small, bent = bend(0.05), bend(0.6)
change_small = calibrate.descriptor_change(tok, one, small)
change = calibrate.descriptor_change(tok, one, bent)
check("a bigger bend changes the descriptors more", change.mean() > change_small.mean() > 0.0,
      f"{change_small.mean():.2f} then {change.mean():.2f}")

# Neighbour lists: the model's own, against a plain argsort of CA distances.
lists = calibrate.neighbour_lists(crambin)
distance = np.linalg.norm(crambin[0, :, None, 1] - crambin[0, None, :, 1], axis=-1)
plain = np.argsort(distance, axis=1, kind="stable")[:, :16]
check("neighbour slot 0 is the residue itself", (lists[:, 0] == np.arange(L)).all())
check("the model's neighbours are the 16 nearest CA, closest first (self included)",
      all(set(a.tolist()) == set(b.tolist()) for a, b in zip(lists, plain)), "sets differ")
check("a rigid copy changes no residue's neighbours",
      calibrate.neighbour_change(crambin, turned.astype(np.float32)).max() == 0)
check("the same structure against itself: no change", calibrate.neighbour_change(crambin, crambin).max() == 0)
# Two blobs of 30 residues, each far wider than 16 neighbours. Move one rigidly while they stay
# apart: no residue's neighbours change. Bring it into contact: only residues at the touching
# faces change, and the far sides do not.
blob_rng = np.random.default_rng(7)
def blob(centre):
    ca = blob_rng.normal(0, 4.0, (30, 3)) + centre
    return np.stack([ca + blob_rng.normal(0, 1.0, ca.shape), ca, ca + blob_rng.normal(0, 1.0, ca.shape)], axis=1)
first_blob, second_blob = blob([0, 0, 0]), blob([60, 0, 0])
two = lambda a, b: np.concatenate([a, b])[None].astype(np.float32)
before = two(first_blob, second_blob)
away = calibrate.neighbour_change(before, two(first_blob, second_blob + np.array([0.0, 25.0, 0.0])))
check("a blob moving rigidly while apart changes no neighbours", away.max() == 0, f"max {away.max()}")
touching = calibrate.neighbour_change(before, two(first_blob, second_blob - np.array([53.0, 0.0, 0.0])))
check("a blob brought into contact changes the neighbours of some residues and not others",
      touching.max() > 0 and (touching == 0).sum() >= 10, f"max {touching.max()}, unchanged {(touching == 0).sum()}")

# held_out: arithmetic on decoded slots, with no hope of an accident.
decoded = tok.decode(one.encoded.tokens)                          # (L, 10, 256)
same = calibrate.Prepared(decoded[:, :1].copy(), one.encoded)      # a descriptor the decoder produced
other = calibrate.Prepared(decoded[::-1, :1].copy(), one.encoded)  # another residue's
result = calibrate.held_out(tok, one, same, other)
check("a decoded slot is at loss zero from the decoded set", result["decoded_same"].max() < 1e-3,
      f"{result['decoded_same'].max():.5f}")
check("another residue's slot is further than a residue's own",
      (result["decoded_other"] > result["decoded_same"]).mean() > 0.95,
      f"{(result['decoded_other'] > result['decoded_same']).mean():.2f}")
check("the decoder test is 1 where own is closer", result["decoder_closer"].mean() > 0.95)
swapped = calibrate.held_out(tok, one, other, same)
check("swapping own and other swaps the verdict",
      np.allclose(swapped["decoder_closer"], 1.0 - result["decoder_closer"]))
check("a copy of the reference is nearer by latent than a bent one",
      calibrate.held_out(tok, one, copy, bent)["latent_same"].sum()
      < calibrate.held_out(tok, one, copy, bent)["latent_other"].sum())
ten = calibrate.prepare(tok, np.repeat(crambin, 10, axis=0))
raises("held-out ensembles of different sizes",
       lambda: calibrate.held_out(tok, one, one, ten), "same number")

# -- jitter ------------------------------------------------------------------
none = calibrate.jitter_flips(tok, crambin, 0.0, 3)
check("no noise, no flips", none.shape == (3, L) and not none.any())
a = calibrate.jitter_flips(tok, crambin, 0.2, 4, seed=5)
b = calibrate.jitter_flips(tok, crambin, 0.2, 4, seed=5)
c = calibrate.jitter_flips(tok, crambin, 0.2, 4, seed=6)
check("jitter is reproducible from its seed and differs between seeds",
      (a == b).all() and not (a == c).all())
check("a great deal of noise flips a great many tokens",
      calibrate.jitter_flips(tok, crambin, 1.0, 3).mean() > 0.3)
raises("negative noise", lambda: calibrate.jitter_flips(tok, crambin, -0.1, 3), "negative")
raises("jitter wants one structure", lambda: calibrate.jitter_flips(tok, crambin.repeat(2, 0), 0.1, 3),
       "one structure")

if failures:
    print(f"{len(failures)} failed")
    sys.exit(1)
print("calibrate: regions, displacement, the held-out and jitter measures behave on "
      "cases with known answers")
