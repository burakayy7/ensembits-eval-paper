"""The whole tokenizer as this project reaches it: encoder, codebooks, decoder.

Exit 0 pass, 1 fail, 77 skip. Skipped when the environment or the clone is not
there; it does not fetch the 37 MB clone unasked.

What it holds fixed:
  * the tokens made here are the tokens the authors' own script makes;
  * what the module reports (the sum of codes, the decoded set, the geometry in
    a descriptor) is what the model's own methods and an independent numpy
    computation give;
  * the decoder's output is related to its input, by the loss it was trained on;
  * a wrong input or a wrong checkpoint is a sentence.
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))
sys.path.insert(0, str(PROJECT.parents[1]))

try:
    import numpy as np
    import torch
    import scipy                                         # noqa: F401
except ImportError as error:
    print(f"skip: {error}. Build .venvs/ensembits-eval")
    sys.exit(77)

from ensembits_eval import backbone, model, tokenizer, vendor   # noqa: E402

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
    except (model.ModelError, vendor.VendorError) as error:
        check(name, fragment in str(error), f"said {error}")
    else:
        check(name, False, "did not raise")


# Crambin's real backbone, ten frames with thermal-sized noise: a plausible
# protein, which random numbers are not.
atoms = {}
for line in (PROJECT.parents[1] / "data" / "samples" / "1crn.pdb").read_text().splitlines():
    if line.startswith("ATOM") and line[12:16].strip() in ("N", "CA", "C"):
        atoms.setdefault(int(line[22:26]), {})[line[12:16].strip()] = [
            float(line[30:38]), float(line[38:46]), float(line[46:54])]
reference = np.array([[atoms[r]["N"], atoms[r]["CA"], atoms[r]["C"]]
                      for r in sorted(atoms)], dtype=np.float32)
L = reference.shape[0]
coords = (reference[None] + np.random.default_rng(0).normal(0, 0.3, (10,) + reference.shape)
          ).astype(np.float32)

tok = model.Tokenizer("cpu")

# -- the parts are there ---------------------------------------------------
books = tok.codebooks
check("three codebooks", [b.shape for b in books] == [(2048, 128), (128, 128), (128, 128)],
      str([b.shape for b in books]))
check("codebooks are finite and not all alike",
      all(np.isfinite(b).all() for b in books) and len(np.unique(books[0], axis=0)) == 2048)
books[0][:] = 0                                          # a copy: this must change nothing
check("codebooks are copies", tok.codebooks[0].any())
info = tok.describe()
check("describe", info["parameters"] == 3885440 and info["decoded_slots"] == 10
      and info["codebook_sizes"] == [2048, 128, 128], str(info))

# -- encoder + quantizer ---------------------------------------------------
enc = tok.encode(coords)
check("shapes", enc.z.shape == (L, 128) and enc.tokens.shape == (L, 3)
      and enc.q.shape == (L, 128) and enc.q_levels.shape == (L, 3, 128)
      and enc.d_z.shape == (L,) and enc.error.shape == (L, 3))
check("token ranges", enc.tokens.dtype == np.int64
      and all(0 <= enc.tokens[:, i].min() and enc.tokens[:, i].max() < n
              for i, n in enumerate((2048, 128, 128))))

with tempfile.TemporaryDirectory() as directory:
    script = tokenizer.tokens(coords, directory, "authors")
check("same tokens as the authors' script",
      (enc.tokens == script["rvq"]).all() and (enc.tokens[:, 0] == script["L0"]).all())

books = tok.codebooks
rebuilt = np.stack([books[i][enc.tokens[:, i]] for i in range(3)], axis=1)
check("q_levels are the codebook rows", np.allclose(rebuilt, enc.q_levels))
check("q is their sum", np.allclose(enc.q, rebuilt.sum(1), atol=1e-5))
check("d_z is the distance to the primary code",
      np.allclose(enc.d_z, np.linalg.norm(enc.z - rebuilt[:, 0], axis=1), atol=1e-4))
check("the primary code is the nearest", all(
    np.argmin(np.linalg.norm(books[0] - enc.z[i], axis=1)) == enc.tokens[i, 0]
    for i in range(L)))
check("the finer levels leave less error on the whole",
      enc.error[:, 2].mean() < enc.error[:, 1].mean() < enc.error[:, 0].mean(),
      str(enc.error.mean(0)))
direct = np.linalg.norm(enc.z - enc.q, axis=1)
check("error after level 3 is |z - q|", np.allclose(enc.error[:, 2], direct, atol=1e-4))

tokens_again, q_again = tok.quantize(enc.z)
check("quantize(z) repeats the encoder's quantization",
      (tokens_again == enc.tokens).all() and np.allclose(q_again, enc.q, atol=1e-5))

check("deterministic", (tok.encode(coords).tokens == enc.tokens).all())
reversed_ = tok.encode(coords[::-1].copy())
check("frame order does not matter",
      (reversed_.tokens == enc.tokens).all() and np.allclose(reversed_.z, enc.z, atol=1e-4))
single = tok.encode(coords[:1])
check("one frame is an ensemble", single.tokens.shape == (L, 3))

before = [b.copy() for b in tok.codebooks]
tok.encode(coords)
check("encoding leaves the codebooks alone",
      all((a == b).all() for a, b in zip(before, tok.codebooks)))

# -- the descriptor is what the module says it is --------------------------
desc = tok.descriptors(coords)
check("descriptor shape", desc.shape == (10, L, 256))
geometry = model.unpack(desc[:1])
ca = coords[0, :, 1, :]
nearest = np.sort(np.linalg.norm(ca[:, None] - ca[None], axis=-1), axis=1)[:, :16]
check("entry 0 is the residue itself", np.abs(geometry["distance"][0, :, 0]).max() < 1e-4)
check("the translations are the nearest CA-CA distances, closest first",
      np.allclose(geometry["distance"][0], nearest, atol=1e-3),
      f"{np.abs(geometry['distance'][0] - nearest).max()}")
check("descriptors are the same whatever the frame's position",
      np.allclose(tok.descriptors((coords[:1] @ np.array(
          [[0, -1, 0], [1, 0, 0], [0, 0, 1]], dtype=np.float32).T) + 40.0),
          desc[:1], atol=2e-3), "the descriptor is not SE(3)-invariant")

# -- decoder ---------------------------------------------------------------
dec3, dec1 = tok.decode(enc.tokens, 3), tok.decode(enc.tokens[:, 0], 1)
check("decoded shape", dec3.shape == (L, 10, 256) and dec1.shape == (L, 10, 256))
check("decoded values are finite", np.isfinite(dec3).all() and np.isfinite(dec1).all())
with torch.no_grad():
    t = torch.from_numpy(enc.tokens)
    theirs3 = tok.model.decode_all([t[:, 0], t[:, 1], t[:, 2]]).numpy()
    theirs1 = tok.model.decode(t[:, 0]).numpy()
check("decode(3) is the authors' decode_all", np.abs(theirs3 - dec3).max() < 1e-5)
check("decode(1) is the authors' decode", np.abs(theirs1 - dec1).max() < 1e-5)
check("decode_latent(q) is decode(tokens)",
      np.abs(tok.decode_latent(enc.q) - dec3).max() < 1e-4)
check("decoding needs no encoder: any tokens decode",
      np.isfinite(tok.decode(np.stack([np.arange(20) * 100, np.arange(20), np.arange(20)], 1)))
      .all())

# The decoder was trained to put the encoded descriptors in its set, scored by
# FAPE and dihedrals after matching. On the frames it was given, its set must
# score better for the residue it was given than for another residue.
target = desc.transpose(1, 0, 2)
own = tok.reconstruction_loss(dec3, target)
other = tok.reconstruction_loss(dec3, np.roll(target, 11, axis=0))
check("a residue's decoded set is closer to its own frames than to another's",
      (own < other).mean() > 0.9 and own.mean() < other.mean(),
      f"own {own.mean():.2f} other {other.mean():.2f} lower for {(own < other).mean():.0%}")
exact = tok.reconstruction_loss(target, target)          # ten frames, ten slots
check("a decoded set equal to the targets costs nothing", exact.max() < 1e-4,
      f"{exact.max()}")
check("the loss is in the range the checkpoint recorded",
      0 < own.mean() < 15, f"{own.mean():.2f}")

# -- frame choice the authors used ------------------------------------------
chosen = backbone.fps_frames(coords, 4)
check("fps picks four distinct frames in time order",
      len(chosen) == 4 and chosen == sorted(set(chosen)) and chosen[0] == 0, str(chosen))
check("fps over fewer frames than asked gives them all",
      backbone.fps_frames(coords[:3], 10) == [0, 1, 2])

# -- refusals are sentences -------------------------------------------------
raises("fewer than 16 residues", lambda: tok.encode(coords[:, :10]), "16")
raises("wrong shape", lambda: tok.encode(coords[0]), "(P, L, 3, 3)")
raises("not finite", lambda: tok.encode(np.where(np.arange(L)[None, :, None, None] == 3,
                                                 np.nan, coords).astype(np.float32)), "NaN")
raises("a token past the codebook", lambda: tok.decode(np.array([[2048, 0, 0]])), "0..2047")
raises("negative token", lambda: tok.decode(np.array([[0, -1, 0]])), "level 1")
raises("float tokens", lambda: tok.decode(np.zeros((4, 3))), "integers")
raises("levels beyond what was given", lambda: tok.decode(np.zeros((4, 1), dtype=int), 3),
       "cannot decode")
raises("latent of the wrong width", lambda: tok.decode_latent(np.zeros((4, 64))), "128")

real = vendor.BEST_PT_SHA256
vendor.BEST_PT_SHA256 = "0" * 64
try:
    raises("a different checkpoint", model.Tokenizer, "pins")
finally:
    vendor.BEST_PT_SHA256 = real

if failures:
    print(f"{len(failures)} failed")
    sys.exit(1)
print("model: the encoder, three codebooks and decoder agree with the authors' "
      "own methods; the decoder's set is closer to a residue's own frames than to "
      "another's; refusals are sentences")
