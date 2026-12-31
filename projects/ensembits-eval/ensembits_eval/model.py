"""The whole Ensembits tokenizer: encoder, the three codebooks and the decoder.

The authors' inference script writes the tokens and nothing else. The model it
loads has more in it: the latent the encoder makes for each residue, the three
codebooks the latent is quantized against, and the decoder that turns a
quantized latent back into a set of descriptors. This module reaches all of it
without changing any of it. The classes and the checkpoint are the vendored,
pinned ones (`vendor.py`), loaded with the authors' own `load_model`, and
`check_model.py` holds the tokens made here equal to the tokens their script
makes.

What goes in and out, for a protein of L residues and an ensemble of P frames:

    coords      (P, L, 3, 3)   N, CA, C in Angstrom; L >= 16
    descriptors (P, L, 256)    per frame and residue: 16 neighbours x 16 numbers
    z           (L, 128)       the encoder's latent, before quantization
    tokens      (L, 3)         one code per level: 2048, 128, 128 of them
    q           (L, 128)       the sum of the three codes, what the decoder reads
    decoded     (L, 10, 256)   ten descriptors per residue: always ten, however
                               many frames went in

The descriptor is SE(3)-invariant, so frames need not be aligned. The encoder
treats the P frames as a set: their order does not matter, and the model was
trained with between one and ten of them.

Size: 3.89 million parameters (3.59 million in the network and 0.29 million
in the three codebooks), a 16 MB checkpoint. Timings are in README.md.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import torch

from . import vendor

L_MIN = 16                 # the descriptor takes the 16 nearest residues of each
P_TRAINED = 10             # most frames per ensemble the model was trained on
DESCRIPTOR = 256
LATENT = 128
CHUNK = 4096               # residues per encoder call, to bound memory


class ModelError(Exception):
    """The input is not something the tokenizer can take, in a sentence."""


@dataclass(frozen=True)
class Encoded:
    """What the encoder and quantizer make of one ensemble.

    z          (L, 128)      latent before quantization
    tokens     (L, 3)        int64, one code per level (level 0 is the primary)
    q_levels   (L, 3, 128)   the code each level chose
    q          (L, 128)      q_levels summed: the decoder's input
    d_z        (L,)          |z - code_0|: how far the latent is from the
                             primary token's centroid
    error      (L, 3)        |z - the sum of the first l+1 codes|: the
                             quantization error left after each level
    """
    z: np.ndarray
    tokens: np.ndarray
    q_levels: np.ndarray
    q: np.ndarray
    d_z: np.ndarray
    error: np.ndarray


class Tokenizer:
    """The pinned checkpoint, loaded.

    `device` is "cpu" by default, which is what the results of this project were
    made on. "mps" runs the same arithmetic in another order, and a latent that
    sits between two codes can fall to the other one: compare tokens across
    devices before trusting a mixture (README.md says what was seen).
    """

    def __init__(self, device: str = "cpu", checkpoint: tuple | None = None):
        """`checkpoint` is `(directory, sha256_of_best.pt)` of a different checkpoint
        of the same architecture (experiment 06 loads the authors' other lambda
        runs this way). The pinned one stays the default and stays pinned: a
        different one needs its directory and the hash it is expected to have,
        and is refused if the file is not that, so it can never be loaded by
        accident. Whatever a result made with it says about its model
        (`describe()`) is the alternate's, not the pinned one's."""
        if checkpoint is None:
            vendor.verify_checkpoint()
            directory, self.alternate = vendor.checkpoint(), None
        else:
            directory, expected = Path(checkpoint[0]), str(checkpoint[1])
            vendor.ensure()
            found = hashlib.sha256((directory / "best.pt").read_bytes()).hexdigest()
            if found != expected:
                raise ModelError(f"{directory / 'best.pt'} hashes to {found[:16]} and was expected "
                                 f"to hash to {expected[:16]}: not loading it")
            self.alternate = {"checkpoint": directory.name, "best_pt_sha256": found[:16]}
        vendor.on_path()
        from ensembits.descriptor import _descriptor          # noqa: E402
        from ensembits.featurize import load_model            # noqa: E402

        self.device = device
        self._descriptor_of = _descriptor
        self._ens = load_model(directory, device=device)
        self.model = self._ens.model
        self.config = self._ens.config
        if type(self.model).__name__ != "RVQVAETokenizer" \
                or self.model.n_levels != 3 \
                or self.config.get("input_dim") != DESCRIPTOR \
                or self.config.get("latent_dim") != LATENT:
            raise ModelError(
                "the pinned checkpoint is not the 3-level residual tokenizer "
                "with 256-D descriptors and a 128-D latent that this module "
                "was written for")
        for parameter in self.model.parameters():
            parameter.requires_grad_(False)
        self.sizes = tuple(int(n) for n in self.model.codebook_sizes)
        self.slots = int(self.model.num_prototypes)       # descriptors decoded
        self._books = [vq._effective_codebook().detach().to(device).float()
                       for vq in self.model.vq_levels]
        self._mean = torch.as_tensor(self._ens.mean, dtype=torch.float32,
                                     device=device)
        self._std = torch.as_tensor(self._ens.std, dtype=torch.float32,
                                    device=device)

    # -- what it is --------------------------------------------------------

    @property
    def codebooks(self) -> tuple:
        """The three codebooks as arrays: (2048, 128), (128, 128), (128, 128).

        Level 0's rows are the primary tokens' centroids; levels 1 and 2 are
        the corrections added to them. Copies: changing one changes nothing.
        """
        return tuple(book.cpu().numpy().copy() for book in self._books)

    def describe(self) -> dict:
        """What a result says about the model it ran."""
        return {**vendor.model(), **(self.alternate or {}),
                "pinned_checkpoint": self.alternate is None,
                "parameters": int(sum(p.numel() for p in self.model.parameters())),
                "codebook_sizes": list(self.sizes),
                "latent_dim": LATENT,
                "descriptor_dim": DESCRIPTOR,
                "decoded_slots": self.slots,
                "dihedral_convention": self._ens.dihedral_convention,
                "chain_break_cutoff": self._ens.chain_break_cutoff,
                "device": self.device}

    # -- in ----------------------------------------------------------------

    def descriptors(self, coords: np.ndarray) -> np.ndarray:
        """(P, L, 256) descriptors of (P, L, 3, 3) N/CA/C coordinates."""
        coords = self._coords(coords)
        with torch.no_grad():
            found = self._descriptor_of(
                torch.from_numpy(coords), self.device,
                convention=self._ens.dihedral_convention,
                chain_break_cutoff=self._ens.chain_break_cutoff)
        return found.numpy()

    def encode(self, coords: np.ndarray) -> Encoded:
        """Latent, tokens and quantized vectors for (P, L, 3, 3) coordinates."""
        return self.encode_descriptors(self.descriptors(coords))

    def encode_descriptors(self, descriptors: np.ndarray) -> Encoded:
        """The same from (P, L, 256) descriptors, for when they are wanted too."""
        descriptors = np.asarray(descriptors, dtype=np.float32)
        if descriptors.ndim != 3 or descriptors.shape[2] != DESCRIPTOR \
                or descriptors.shape[0] < 1:
            raise ModelError(f"expected (P, L, {DESCRIPTOR}) descriptors with "
                             f"at least one frame, got {descriptors.shape}")
        with torch.no_grad():
            x = torch.from_numpy(descriptors).to(self.device)
            x = ((x - self._mean) / self._std).transpose(0, 1).contiguous()
            latents, tokens = [], []
            for start in range(0, x.shape[0], CHUNK):
                z = self.model.encoder(x[start:start + CHUNK])
                _, levels, _ = self.model._quantize(z)
                latents.append(z)
                tokens.append(torch.stack(levels, dim=-1))
            z, tokens = torch.cat(latents), torch.cat(tokens)
            parts = torch.stack([book[tokens[:, i]]
                                 for i, book in enumerate(self._books)], dim=1)
            running = parts.cumsum(dim=1)
            error = (z.unsqueeze(1) - running).norm(dim=-1)
            return Encoded(
                z=z.cpu().numpy(), tokens=tokens.cpu().numpy().astype(np.int64),
                q_levels=parts.cpu().numpy(), q=running[:, -1].cpu().numpy(),
                d_z=(z - parts[:, 0]).norm(dim=-1).cpu().numpy(),
                error=error.cpu().numpy())

    def quantize(self, z: np.ndarray) -> tuple:
        """(tokens (L, 3), q (L, 128)) for any latents, not only the encoder's."""
        z = np.asarray(z, dtype=np.float32)
        if z.ndim != 2 or z.shape[1] != LATENT:
            raise ModelError(f"expected (L, {LATENT}) latents, got {z.shape}")
        with torch.no_grad():
            q, levels, _ = self.model._quantize(torch.from_numpy(z).to(self.device))
        return (torch.stack(levels, dim=-1).cpu().numpy().astype(np.int64),
                q.cpu().numpy())

    # -- out ---------------------------------------------------------------

    def decode(self, tokens: np.ndarray, levels: int = 3) -> np.ndarray:
        """(L, 10, 256) descriptors from tokens alone: no encoder involved.

        `tokens` is (L, 3), or (L,) for primary tokens only. `levels` is how
        many of the codes to add up before decoding: 1 is what the paper's
        downstream tasks read, 3 is the full reconstruction.
        """
        tokens = np.asarray(tokens)
        if tokens.ndim == 1:
            tokens = tokens[:, None]
        if tokens.ndim != 2 or not 1 <= levels <= tokens.shape[1] <= len(self.sizes):
            raise ModelError(f"cannot decode {levels} levels of tokens shaped "
                             f"{tokens.shape}: give (L,) or (L, up to 3)")
        if not np.issubdtype(tokens.dtype, np.integer):
            raise ModelError(f"tokens must be integers, got {tokens.dtype}")
        for level in range(levels):
            if tokens[:, level].min() < 0 or tokens[:, level].max() >= self.sizes[level]:
                raise ModelError(f"level {level} has codes outside 0.."
                                 f"{self.sizes[level] - 1}")
        with torch.no_grad():
            index = torch.from_numpy(tokens.astype(np.int64)).to(self.device)
            q = sum(self._books[i][index[:, i]] for i in range(levels))
        return self.decode_latent(q.cpu().numpy())

    def decode_latent(self, q: np.ndarray) -> np.ndarray:
        """(L, 10, 256) descriptors from any (L, 128) vectors."""
        q = np.asarray(q, dtype=np.float32)
        if q.ndim != 2 or q.shape[1] != LATENT:
            raise ModelError(f"expected (L, {LATENT}) vectors, got {q.shape}")
        with torch.no_grad():
            out = self.model.decoder(torch.from_numpy(q).to(self.device))
        return out.cpu().numpy()

    # -- compare -----------------------------------------------------------

    def match(self, decoded: np.ndarray, target: np.ndarray, cost: str = "loss"):
        """Pair the decoded descriptors with the real ones, residue by residue.

        The decoder returns a set, so which of its ten outputs belongs to which
        frame is a matching problem (rectangular Hungarian, the paper's
        assignment). `decoded` is (L, 10, 256) and `target` (L, P, 256); the
        result is two (L, min(10, P), 256) arrays in matched order. `cost` is
        "loss" (the paper's) or "l2" (squared distance between descriptors).
        """
        from ensembits.losses import matched_pairs            # noqa: E402
        decoded, target = np.asarray(decoded), np.asarray(target)
        if decoded.ndim != 3 or target.ndim != 3 or decoded.shape[0] != target.shape[0]:
            raise ModelError(f"expected (L, 10, 256) and (L, P, 256) with the "
                             f"same L, got {decoded.shape} and {target.shape}")
        with torch.no_grad():
            pred, real = matched_pairs(
                torch.from_numpy(decoded).float().to(self.device),
                torch.from_numpy(target).float().to(self.device), cost=cost)
        return pred.cpu().numpy(), real.cpu().numpy()

    def reconstruction_loss(self, decoded: np.ndarray, target: np.ndarray) -> np.ndarray:
        """(L,) the paper's reconstruction loss for each residue.

        FAPE over the 16 neighbour frames of each descriptor (clamped at 10 A)
        plus 3 x the squared error of the dihedral sines and cosines, averaged
        over the matched pairs: the loss the model was trained to minimise, so
        it is the number to read a decoded set by. `decoded` is (L, 10, 256)
        and `target` the real descriptors (L, P, 256). Zero means the decoded
        set contains every target exactly; the scale is Angstrom-like, capped
        at 10 for the frame term.
        """
        from ensembits.losses import pairwise_recon_cost      # noqa: E402
        from scipy.optimize import linear_sum_assignment      # noqa: E402
        decoded, target = np.asarray(decoded), np.asarray(target)
        if decoded.ndim != 3 or target.ndim != 3 or decoded.shape[0] != target.shape[0]:
            raise ModelError(f"expected (L, 10, 256) and (L, P, 256) with the "
                             f"same L, got {decoded.shape} and {target.shape}")
        with torch.no_grad():
            cost = pairwise_recon_cost(
                torch.from_numpy(decoded).float().to(self.device),
                torch.from_numpy(target).float().to(self.device)).cpu().numpy()
        out = np.empty(cost.shape[0])
        for residue, matrix in enumerate(cost):
            rows, columns = linear_sum_assignment(matrix)
            out[residue] = matrix[rows, columns].mean()
        return out

    # -- internals ---------------------------------------------------------

    @staticmethod
    def _coords(coords: np.ndarray) -> np.ndarray:
        coords = np.asarray(coords)
        if coords.ndim != 4 or coords.shape[2:] != (3, 3) or coords.shape[0] < 1:
            raise ModelError(f"expected (P, L, 3, 3) N/CA/C coordinates with at "
                             f"least one frame, got {coords.shape}")
        if coords.shape[1] < L_MIN:
            raise ModelError(f"{coords.shape[1]} residues: the descriptor needs "
                             f"at least {L_MIN} (it uses the 16 nearest residues "
                             f"of each residue)")
        if not np.isfinite(coords).all():
            raise ModelError("the coordinates have NaN or infinite values")
        return np.ascontiguousarray(coords, dtype=np.float32)


def unpack(descriptors: np.ndarray) -> dict:
    """A descriptor, or decoded descriptors, as geometry: (..., 256) in.

    A descriptor is 16 entries of 16 numbers. Entry 0 is the residue itself and
    the others its nearest residues, closest first, each described in the
    residue's own frame:

        rotation   (..., 16, 3, 3)  the neighbour's frame, row-major
        distance   (..., 16)        |translation|: the CA-CA distance, Angstrom
        translation(..., 16, 3)     where its CA is, in this residue's frame
        dihedral   (..., 16, 4)     sin phi, cos phi, sin psi, cos psi

    On decoded output the numbers are whatever the decoder wrote: nothing
    forces a rotation to be orthonormal or the distances to be sorted, and the
    loss that trained it orthonormalizes the rotations (Gram-Schmidt) before
    it looks at them.
    """
    d = np.asarray(descriptors)
    if d.shape[-1] != DESCRIPTOR:
        raise ModelError(f"expected a last axis of {DESCRIPTOR}, got {d.shape}")
    entries = d.reshape(d.shape[:-1] + (16, 16))
    translation = entries[..., 9:12]
    return {"rotation": entries[..., :9].reshape(entries.shape[:-1] + (3, 3)),
            "translation": translation,
            "distance": np.linalg.norm(translation, axis=-1),
            "dihedral": entries[..., 12:16]}
