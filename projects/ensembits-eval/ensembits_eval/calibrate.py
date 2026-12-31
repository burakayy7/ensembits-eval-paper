"""Measuring what the tokenizer does when nothing should change, and when something should.

A token that differs between two structures is only news if it would not have
differed anyway. Ensembits is sensitive enough that two copies of one state, or
a structure with a hair of noise on its coordinates, change a good share of the
tokens (experiments/02-adenylate-kinase-calibration measures how many), so every
comparison between states needs the same comparison between things that are the
same state, beside it. This module is the apparatus for that: it holds the
measurements and nothing about any one protein.

The measures, all per residue, all from `model.Tokenizer`:

* **flip**: the level-0 token differs. Chance is `compare.chance`.
* **latent distance**: |z_a - z_b|, the encoder's 128-D vector before it is
  rounded to a code. The median distance between neighbouring level-0 codes
  (about 3.6) is the scale to read it against.
* **descriptor change**: the paper's reconstruction loss between the *real*
  descriptors of two ensembles. It is the size of a difference on the scale the
  decoder is scored on, and it needs no encoder.
* **own-closer** (`held_out`): the test that needs no threshold. Encode a
  *reference* ensemble. Then ask, per residue, whether it sits closer to a
  held-out ensemble of the *same* state than to one of the *other* state:
  by latent distance, and by the loss of its decoded set against each. Chance is
  0.5. A representation that cannot tell the states apart scores 0.5; one that
  can, scores above it, and *the same-state copies are the noise it had to see
  through*, so no separate noise floor is needed to read it.

Ensembles are (P, L, 3, 3) N/CA/C arrays, as everywhere in this project.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


class CalibrationError(Exception):
    """A measurement cannot be made as asked, and why."""


# -- regions and how far things moved ---------------------------------------

def regions(length: int, spans: dict, default: str = "rest") -> np.ndarray:
    """A label for each of `length` residues, from `spans`: name -> a list of
    (first, last), residue numbers counted from 1 and both ends included.
    Residues in no span get `default`. Overlaps and spans outside the chain are
    refused, because a residue with two labels is counted twice."""
    labels = np.full(length, default, dtype=object)
    taken = np.zeros(length, dtype=bool)
    for name, pieces in spans.items():
        for first, last in pieces:
            if not 1 <= first <= last <= length:
                raise CalibrationError(f"{name}: residues {first}-{last} are not "
                                       f"inside a chain of {length}")
            if taken[first - 1:last].any():
                raise CalibrationError(f"{name}: residues {first}-{last} already "
                                       f"belong to another region")
            labels[first - 1:last] = name
            taken[first - 1:last] = True
    return labels


def fit(moving: np.ndarray, fixed: np.ndarray):
    """The rotation and translation that best carry `moving` onto `fixed`
    (both (n, 3), least squares): apply as `points @ rotation.T + translation`."""
    mc, fc = moving.mean(0), fixed.mean(0)
    u, _, vt = np.linalg.svd((moving - mc).T @ (fixed - fc))
    sign = np.sign(np.linalg.det(vt.T @ u.T))
    rotation = vt.T @ np.diag([1.0, 1.0, sign]) @ u.T
    return rotation, fc - rotation @ mc


def displacement(first: np.ndarray, second: np.ndarray, anchor) -> np.ndarray:
    """How far each residue's CA is between two backbones, in angstroms, after
    superposing `first` on `second` over the `anchor` residues (0-based indices)
    only. What moved relative to the anchor, which is the point: a residue that
    only travelled with the whole body reads 0.

    Takes (L, 3, 3) N/CA/C arrays, or (L, 3) CA positions."""
    first, second = np.asarray(first, float), np.asarray(second, float)
    if first.ndim == 3:
        first, second = first[:, 1], second[:, 1]
    if first.shape != second.shape or first.ndim != 2:
        raise CalibrationError(f"need two backbones of one length, got "
                               f"{first.shape} and {second.shape}")
    anchor = np.asarray(anchor, dtype=int)
    if len(anchor) < 3:
        raise CalibrationError("a superposition needs at least three anchor residues")
    rotation, translation = fit(first[anchor], second[anchor])
    return np.linalg.norm(first @ rotation.T + translation - second, axis=1)


def tiers(moved: np.ndarray, edges=(1.0, 3.0), names=("still", "mid", "moved")) -> np.ndarray:
    """Label each residue by how far it moved: below the first edge, between the
    edges, at or above the last."""
    if len(names) != len(edges) + 1:
        raise CalibrationError("one more name than edges")
    return np.array([names[int(np.searchsorted(edges, value, side="right"))]
                     for value in moved], dtype=object)


def summarise(values: np.ndarray, labels: np.ndarray, statistic=np.median) -> dict:
    """`statistic` of `values` within each label, and over everything as `all`.
    Counts alongside, because a median of four residues is not a median of
    sixty."""
    values, labels = np.asarray(values, float), np.asarray(labels)
    out = {"all": float(statistic(values)), "n_all": int(values.size)}
    for name in dict.fromkeys(labels.tolist()):
        chosen = values[labels == name]
        out[name] = float(statistic(chosen))
        out[f"n_{name}"] = int(chosen.size)
    return out


# -- what a residue's descriptor is made of ----------------------------------

def neighbour_lists(coords: np.ndarray) -> np.ndarray:
    """(L, 16) the residues each descriptor is built from, closest first: slot 0
    is the residue itself. The authors' own `knn_edges`, called on the first
    frame of `coords` (P, L, 3, 3), so what is counted here is what the model
    was given."""
    import torch
    from . import vendor
    vendor.on_path()
    from ensembits import geometry as G                       # noqa: E402
    coords = np.asarray(coords, dtype=np.float32)
    if coords.ndim != 4 or coords.shape[2:] != (3, 3):
        raise CalibrationError(f"expected (P, L, 3, 3) coordinates, got {coords.shape}")
    frame = torch.from_numpy(coords[:1])
    _, _, mask = G.backbone_frames(frame)
    return G.knn_edges(frame, mask, 16)[0].numpy()


def neighbour_change(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    """(L,) how many of a residue's 15 neighbours (not itself) are different
    residues in the second structure than in the first, ignoring order. A rigid
    motion of a whole domain leaves this at zero for its interior and changes it
    where the domain meets something that did not move with it."""
    a, b = neighbour_lists(first), neighbour_lists(second)
    if a.shape != b.shape:
        raise CalibrationError(f"the structures have {a.shape[0]} and {b.shape[0]} residues")
    return np.array([15 - len(set(x[1:].tolist()) & set(y[1:].tolist())) for x, y in zip(a, b)])


# -- what the tokenizer makes of two ensembles -------------------------------

@dataclass(frozen=True)
class Prepared:
    """An ensemble, encoded once: its real descriptors (L, P, 256) and what the
    encoder made of them."""
    descriptors: np.ndarray
    encoded: object

    @property
    def frames(self) -> int:
        return self.descriptors.shape[1]


def prepare(tokenizer, coords: np.ndarray) -> Prepared:
    """Encode an ensemble once so it can be compared with several others."""
    descriptors = tokenizer.descriptors(coords)                  # (P, L, 256)
    encoded = tokenizer.encode_descriptors(descriptors)
    return Prepared(np.ascontiguousarray(descriptors.transpose(1, 0, 2)), encoded)


def latent_distance(first: Prepared, second: Prepared) -> np.ndarray:
    """(L,) |z_a - z_b| per residue."""
    return np.linalg.norm(first.encoded.z - second.encoded.z, axis=1)


def flips(first: Prepared, second: Prepared) -> np.ndarray:
    """(L,) True where the level-0 token differs."""
    return first.encoded.tokens[:, 0] != second.encoded.tokens[:, 0]


def descriptor_change(tokenizer, first: Prepared, second: Prepared) -> np.ndarray:
    """(L,) the paper's loss between the real descriptors of two ensembles: how
    different they are on the decoder's own scale. Zero if every frame of one
    is in the other."""
    return tokenizer.reconstruction_loss(first.descriptors, second.descriptors)


def own_closer(distance_same: np.ndarray, distance_other: np.ndarray) -> np.ndarray:
    """1 where the same-state distance is the smaller, 0 where the other-state
    one is, a half on a tie."""
    same, other = np.asarray(distance_same, float), np.asarray(distance_other, float)
    return np.where(same < other, 1.0, np.where(same > other, 0.0, 0.5))


def held_out(tokenizer, reference: Prepared, same: Prepared, other: Prepared) -> dict:
    """Is the reference closer to a held-out ensemble of its own state than to
    one of the other? Per residue, by latent distance and by decoded loss.

    `same` and `other` must hold the same number of frames: a loss between sets
    of different sizes is not the same quantity. Returns arrays of length L:
    the two latent distances, the two losses of the reference's decoded set
    against each, and `latent_closer` and `decoder_closer` as `own_closer`.
    Neither `same` nor `other` may be the reference itself; that is the
    caller's to keep, because a copy of the reference is not held out.
    """
    if same.frames != other.frames:
        raise CalibrationError(f"the held-out ensembles have {same.frames} and "
                               f"{other.frames} frames; they need the same number")
    d_same, d_other = latent_distance(reference, same), latent_distance(reference, other)
    decoded = tokenizer.decode(reference.encoded.tokens)
    l_same = tokenizer.reconstruction_loss(decoded, same.descriptors)
    l_other = tokenizer.reconstruction_loss(decoded, other.descriptors)
    return {"latent_same": d_same, "latent_other": d_other,
            "decoded_same": l_same, "decoded_other": l_other,
            "latent_closer": own_closer(d_same, d_other),
            "decoder_closer": own_closer(l_same, l_other)}


def jitter_flips(tokenizer, coords: np.ndarray, sigma: float, draws: int,
                 seed: int = 0) -> np.ndarray:
    """(draws, L) level-0 flips of one structure (1, L, 3, 3) against itself
    when independent Gaussian noise of `sigma` angstroms is added to every
    coordinate of every N, CA and C.

    This is not molecular dynamics. The noise is independent from atom to atom,
    so it stretches bonds and bends angles in a way no thermal motion does, and
    it says how fragile a token is to a perturbation of known size, not how
    much a protein moves. RMS displacement per atom is `sigma * sqrt(3)`.
    """
    coords = np.asarray(coords, dtype=np.float32)
    if coords.ndim != 4 or coords.shape[0] != 1:
        raise CalibrationError(f"expected one structure (1, L, 3, 3), got {coords.shape}")
    if sigma < 0 or draws < 1:
        raise CalibrationError("sigma cannot be negative and there must be a draw")
    rng = np.random.default_rng(seed)
    base = tokenizer.encode(coords).tokens[:, 0]
    out = np.empty((draws, coords.shape[1]), dtype=bool)
    for draw in range(draws):
        noisy = coords + rng.normal(0.0, sigma, coords.shape).astype(np.float32)
        out[draw] = tokenizer.encode(noisy).tokens[:, 0] != base
    return out
