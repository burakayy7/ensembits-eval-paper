#!/usr/bin/env python3
"""Adapter: ESM3 structure tokenizer (esm3-sm-open-v1, StructureTokenEncoder).

    <venv>/bin/python -I adapter_esm3.py --in coords.npz --out tokens.npz
    <venv>/bin/python -I adapter_esm3.py --selftest

Reads one array per structure from `--in`, each `(L, 3, 3) float32` holding the
N, CA, C coordinates of L residues in Angstrom, in chain order. Writes, per
input key `K`:

    K__tokens     int64   (L,)     structure token, 0 <= t < 4096
    K__latent     float32 (L, 128) continuous pre-quantization vector
    K__quantized  float32 (L, 128) the codebook vector the token stands for
    K__error      str              a sentence, if that structure failed

plus a JSON string under `__meta__`.

What runs
---------
The model is EvolutionaryScale's `esm.models.vqvae.StructureTokenEncoder`, used
unchanged from a pinned checkout (see ESM3_SRC below). The adapter builds it with
exactly the hyperparameters their `esm/pretrained.py` uses for
`ESM3_structure_encoder_v0`:

    StructureTokenEncoder(d_model=1024, n_heads=1, v_heads=128,
                          n_layers=2, d_out=128, n_codes=4096)

and then loads `esm3_structure_encoder_v0.pth` into it with
`strict=True`. It does NOT call `esm.pretrained.ESM3_structure_encoder_v0`
itself for two reasons, both recorded in esm3.md: that helper resolves the
weight path through `huggingface_hub.snapshot_download` (a network call we do
not want at scoring time), and it calls `torch.load` without
`weights_only=True`, which on torch 2.5 means an unrestricted unpickle of a
downloaded file. The architecture is theirs; `strict=True` with zero missing and
zero unexpected keys is the check that it is the same architecture.

Latent
------
`K__latent` is the output of `model.pre_vq_proj` (an `nn.Linear(1024, 128)`),
captured with a forward hook. In their `StructureTokenEncoder.encode` this is
the tensor named `z` on the line

    z = self.pre_vq_proj(z)
    z_q, min_encoding_indices, _ = self.codebook(z)

i.e. the encoder output that is fed to the quantizer, before any codebook
lookup. `K__quantized` is `z_q`, the selected codebook vector.

Input
-----
Their `encode` takes `coords` as `(B, L, 3, 3)` = N, CA, C and asserts exactly
that ("need N, CA, C"). The adapter therefore passes the `(L, 3, 3)` array
through unchanged with a batch axis added. No virtual CB or O is built, no
atom37 padding, no cropping, no re-centring, no length limit. `residue_index`
is left at None, which makes the relative positional embedding use chain-order
positions 0..L-1; chain breaks are thus adjacent rows, as the input format says.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------- paths ----

_HERE = Path(__file__).resolve().parent
_PROJECT = _HERE.parents[2]  # projects/ensembits-eval

ESM3_SRC = Path(os.environ.get("ENSEMBITS_ESM3_SRC", _PROJECT / "vendor" / "esm3"))
ESM3_WEIGHTS = Path(
    os.environ.get(
        "ENSEMBITS_ESM3_WEIGHTS",
        _PROJECT / "data" / "09-arxiv-closure" / "weights" / "esm3",
    )
)
ENCODER_PTH = ESM3_WEIGHTS / "esm3_structure_encoder_v0.pth"
CRAMBIN_PDB = _PROJECT.parents[1] / "data" / "samples" / "1crn.pdb"

REPO_URL = "https://github.com/evolutionaryscale/esm"
REPO_COMMIT = "1b3e08025b8fcae39e9c9fe70e1dcde97707ffcd"  # tag v3.1.3
WEIGHTS_REPO = "https://huggingface.co/EvolutionaryScale/esm3-sm-open-v1"
WEIGHTS_REPO_EFFECTIVE = "https://huggingface.co/biohub/esm3-sm-open-v1"
WEIGHTS_REVISION = "8a058b3477b2e03f5871cad06a8ead1c66077441"

# Hyperparameters, copied verbatim from esm/pretrained.py ESM3_structure_encoder_v0.
ENCODER_KWARGS = dict(
    d_model=1024, n_heads=1, v_heads=128, n_layers=2, d_out=128, n_codes=4096
)

N_CODES = 4096
CODE_DIM = 128


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _pkg_versions() -> dict:
    from importlib.metadata import PackageNotFoundError, version

    out = {}
    for name in ("torch", "numpy", "einops", "attrs", "huggingface-hub",
                 "cloudpathlib", "zstd"):
        try:
            out[name] = version(name)
        except PackageNotFoundError:
            out[name] = None
    out["python"] = sys.version.split()[0]
    return out


# ---------------------------------------------------------------- model ----


class Esm3StructureTokenizer:
    """Loads the encoder once; tokenizes one structure at a time."""

    def __init__(self) -> None:
        if not ESM3_SRC.is_dir():
            raise SystemExit(
                f"ESM3 source not found at {ESM3_SRC}. Clone "
                f"{REPO_URL} at commit {REPO_COMMIT} there, or set "
                "ENSEMBITS_ESM3_SRC."
            )
        if not ENCODER_PTH.is_file():
            raise SystemExit(
                f"ESM3 encoder weights not found at {ENCODER_PTH}. Download "
                f"{WEIGHTS_REPO}/resolve/main/data/weights/"
                "esm3_structure_encoder_v0.pth there, or set "
                "ENSEMBITS_ESM3_WEIGHTS."
            )
        sys.path.insert(0, str(ESM3_SRC))

        import torch

        self.torch = torch
        torch.set_grad_enabled(False)
        torch.set_num_threads(1)  # determinism over speed
        torch.manual_seed(0)

        from esm.models.vqvae import StructureTokenEncoder

        model = StructureTokenEncoder(**ENCODER_KWARGS)
        state = torch.load(ENCODER_PTH, map_location="cpu", weights_only=True)
        missing, unexpected = model.load_state_dict(state, strict=True)
        self.load_report = {
            "missing_keys": list(missing),
            "unexpected_keys": list(unexpected),
            "n_state_dict_tensors": len(state),
        }
        model.eval().float()
        for p in model.parameters():
            p.requires_grad_(False)
        self.model = model

        cb = model.codebook.embeddings
        if tuple(cb.shape) != (N_CODES, CODE_DIM):
            raise SystemExit(
                f"codebook shape {tuple(cb.shape)} is not the documented "
                f"({N_CODES}, {CODE_DIM})"
            )
        self.codebook = cb.detach().cpu().numpy().astype(np.float32)

        # Capture the pre-quantization latent without touching their code.
        self._pre_vq: list = []
        model.pre_vq_proj.register_forward_hook(
            lambda _m, _i, out: self._pre_vq.append(out.detach())
        )

    def tokenize(self, coords: np.ndarray):
        """`(L, 3, 3)` N/CA/C in Angstrom -> (tokens, latent, quantized)."""
        torch = self.torch
        arr = np.ascontiguousarray(coords, dtype=np.float32)
        if arr.ndim != 3 or arr.shape[1:] != (3, 3):
            raise ValueError(
                f"expected (L, 3, 3) N/CA/C coordinates, got {coords.shape}"
            )
        if arr.shape[0] < 2:
            raise ValueError(f"need at least 2 residues, got {arr.shape[0]}")
        if not np.isfinite(arr).all():
            raise ValueError("coordinates contain NaN or inf")

        self._pre_vq.clear()
        x = torch.from_numpy(arr).unsqueeze(0)  # (1, L, 3, 3)
        z_q, idx = self.model.encode(x)
        if len(self._pre_vq) != 1:
            raise RuntimeError(
                f"expected one pre_vq_proj call, saw {len(self._pre_vq)}"
            )
        latent = self._pre_vq[0][0].cpu().numpy().astype(np.float32)
        self._pre_vq.clear()

        tokens = idx.reshape(-1).cpu().numpy().astype(np.int64)
        quant = z_q.reshape(-1, CODE_DIM).cpu().numpy().astype(np.float32)

        L = arr.shape[0]
        if tokens.shape != (L,) or latent.shape != (L, CODE_DIM):
            raise RuntimeError(
                f"shape mismatch: tokens {tokens.shape}, latent {latent.shape}, L={L}"
            )
        if tokens.min() < 0 or tokens.max() >= N_CODES:
            raise RuntimeError(
                f"tokens out of range [0, {N_CODES}): "
                f"min {tokens.min()}, max {tokens.max()}"
            )
        return tokens, latent, quant

    def meta(self) -> dict:
        return {
            "adapter": "adapter_esm3.py",
            "tokenizer": (
                "ESM3 structure tokenizer: StructureTokenEncoder of "
                "esm3-sm-open-v1 (geometric encoder + EMA VQ-VAE codebook)"
            ),
            "repository_url": REPO_URL,
            "repository_commit": REPO_COMMIT,
            "repository_tag": "v3.1.3",
            "repository_note": (
                "github.com/evolutionaryscale/esm now serves HTTP 301 to "
                "github.com/Biohub/esm; the commit is the same object"
            ),
            "weights": {
                "requested_from": WEIGHTS_REPO
                + "/resolve/main/data/weights/esm3_structure_encoder_v0.pth",
                "served_from": WEIGHTS_REPO_EFFECTIVE,
                "revision": WEIGHTS_REVISION,
                "files": [
                    {
                        "name": ENCODER_PTH.name,
                        "sha256": _sha256(ENCODER_PTH),
                        "bytes": ENCODER_PTH.stat().st_size,
                    }
                ],
                "loaded_with": "torch.load(..., map_location='cpu', weights_only=True)",
                "load_state_dict": self.load_report,
                "decoder_not_downloaded": (
                    "esm3_structure_decoder_v0.pth is 1,237,213,098 bytes and "
                    "was left out of this build; no decode / round-trip RMSD "
                    "is available from this adapter"
                ),
            },
            "model_constructor": (
                "StructureTokenEncoder(d_model=1024, n_heads=1, v_heads=128, "
                "n_layers=2, d_out=128, n_codes=4096)"
            ),
            "packages": _pkg_versions(),
            "device": "cpu",
            "dtype": "float32",
            "torch_num_threads": 1,
            "model_input": (
                "coords (B, L, 3, 3) float32 = N, CA, C in Angstrom; their "
                "StructureTokenEncoder.encode asserts 'need N, CA, C'"
            ),
            "adapter_did": (
                "added a batch axis to the (L, 3, 3) array and cast to float32; "
                "nothing else. No virtual CB or O atom is built, no atom37 "
                "padding, no cropping, no padding, no re-centring, no max "
                "length. attention_mask, sequence_id and residue_index are all "
                "left at None, so every residue is attended, one chain is "
                "assumed, and the relative positional embedding uses "
                "chain-order positions 0..L-1 (chain breaks are adjacent rows)."
            ),
            "latent_tensor": (
                "output of model.pre_vq_proj (nn.Linear(1024, 128)), captured "
                "with a forward hook; it is the tensor 'z' passed to "
                "self.codebook(z) in StructureTokenEncoder.encode, i.e. the "
                "encoder output before quantization"
            ),
            "quantized_tensor": (
                "z_q, the first return value of StructureTokenEncoder.encode: "
                "the codebook vector the token stands for"
            ),
            "tokens": (
                "one codebook, one token per residue, 0 <= t < 4096; not "
                "hierarchical, so there are no levels. The 5 special tokens "
                "(MASK 4096, EOS 4097, BOS 4098, PAD 4099, CHAINBREAK 4100) "
                "belong to the full ESM3 model and are never emitted by the "
                "encoder; no BOS/EOS is prepended here."
            ),
            "codebook": {
                "shape": [N_CODES, CODE_DIM],
                "sha256_of_float32_bytes": hashlib.sha256(
                    self.codebook.tobytes()
                ).hexdigest(),
            },
            "licence": (
                "code: Cambrian Open License Agreement; weights (ESM3 Open "
                "Model, esm3-sm-open-v1): Cambrian Non-Commercial License "
                "Agreement. Both as written in LICENSE.md of the pinned "
                "commit."
            ),
        }


# ------------------------------------------------------------------ run ----


def run_file(in_path: Path, out_path: Path) -> int:
    src = np.load(in_path)
    keys = [k for k in src.files if not k.startswith("__")]
    tok = Esm3StructureTokenizer()

    out: dict = {}
    per_key = {}
    n_err = 0
    for k in keys:
        t0 = time.perf_counter()
        try:
            arr = src[k]
            tokens, latent, quant = tok.tokenize(arr)
        except Exception as exc:  # one bad structure must not stop the rest
            out[f"{k}__error"] = np.array(
                f"{type(exc).__name__}: {exc}", dtype=object
            )
            per_key[k] = {"error": f"{type(exc).__name__}: {exc}"}
            n_err += 1
            print(f"  {k}: ERROR {type(exc).__name__}: {exc}", flush=True)
            continue
        dt = time.perf_counter() - t0
        out[f"{k}__tokens"] = tokens
        out[f"{k}__latent"] = latent
        out[f"{k}__quantized"] = quant
        per_key[k] = {"n_residues": int(tokens.shape[0]), "seconds": round(dt, 3)}
        print(f"  {k}: L={tokens.shape[0]} in {dt:.2f}s", flush=True)

    meta = tok.meta()
    meta["input_file"] = in_path.name
    meta["per_key"] = per_key
    out["__meta__"] = np.array(json.dumps(meta, indent=1), dtype=object)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(out_path, **out)
    print(f"wrote {out_path}  ({len(keys) - n_err} ok, {n_err} failed)")
    return 0


# ------------------------------------------------------------- selftest ----


def read_crambin() -> np.ndarray:
    """N, CA, C of 1CRN from the checked-in PDB -> (L, 3, 3) float32."""
    want = ("N", "CA", "C")
    per_res: dict = {}
    order: list = []
    with open(CRAMBIN_PDB) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            name = line[12:16].strip()
            if name not in want:
                continue
            key = (line[21], line[22:26].strip(), line[26])
            if key not in per_res:
                per_res[key] = {}
                order.append(key)
            per_res[key][name] = (
                float(line[30:38]),
                float(line[38:46]),
                float(line[46:54]),
            )
    rows = []
    for key in order:
        d = per_res[key]
        if not all(a in d for a in want):
            raise SystemExit(f"residue {key} of 1CRN is missing a backbone atom")
        rows.append([d["N"], d["CA"], d["C"]])
    return np.asarray(rows, dtype=np.float32)


def _random_rigid(rng):
    a = rng.normal(size=(3, 3))
    q, r = np.linalg.qr(a)
    q = q * np.sign(np.diag(r))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1.0
    t = rng.normal(scale=25.0, size=(3,))
    return q.astype(np.float64), t.astype(np.float64)


def selftest() -> int:
    print(f"crambin: {CRAMBIN_PDB}")
    ca = read_crambin()
    L = ca.shape[0]
    print(f"parsed {L} residues, coords {ca.shape} {ca.dtype}")

    tok = Esm3StructureTokenizer()
    print(f"state_dict load: {tok.load_report}")

    t0 = time.perf_counter()
    tokens0, latent0, quant0 = tok.tokenize(ca)
    t_first = time.perf_counter() - t0
    print(f"tokens: {tokens0.shape} {tokens0.dtype} "
          f"min={tokens0.min()} max={tokens0.max()} "
          f"distinct={len(set(tokens0.tolist()))}  ({t_first:.2f}s)")
    print(f"latent: {latent0.shape} {latent0.dtype}  "
          f"norm mean={np.linalg.norm(latent0, axis=1).mean():.3f}")
    print(f"first 16 tokens: {tokens0[:16].tolist()}")

    # (a) invariance to a random rotation + translation
    print("\n(a) rigid-motion invariance (10 random SO(3) + translation):")
    rng = np.random.default_rng(0)
    fracs = []
    for i in range(10):
        R, t = _random_rigid(rng)
        moved = (ca.astype(np.float64).reshape(-1, 3) @ R.T + t)
        moved = moved.reshape(L, 3, 3).astype(np.float32)
        tk, lat, _ = tok.tokenize(moved)
        frac = float((tk != tokens0).mean())
        fracs.append(frac)
        dlat = float(np.abs(lat - latent0).max())
        print(f"   {i}: differing residues {int((tk != tokens0).sum())}/{L} "
              f"= {frac:.4f}   max |dlatent| = {dlat:.3e}")
    print(f"   mean fraction differing = {float(np.mean(fracs)):.4f}   "
          f"max = {float(np.max(fracs)):.4f}")

    # (b) determinism
    print("\n(b) determinism (two runs on the same input):")
    tokens1, latent1, quant1 = tok.tokenize(ca)
    same_t = bool(np.array_equal(tokens0, tokens1))
    same_l = bool(np.array_equal(latent0, latent1))
    same_q = bool(np.array_equal(quant0, quant1))
    print(f"   tokens identical: {same_t}")
    print(f"   latent bitwise identical: {same_l}")
    print(f"   quantized bitwise identical: {same_q}")

    # (c) decoder
    print("\n(c) decoded-structure CA RMSD:")
    print("   not available: the structure decoder "
          "(esm3_structure_decoder_v0.pth, 1,237,213,098 bytes) was not "
          "downloaded, so this adapter has no decoder.")

    # (d) published expected outputs
    print("\n(d) against what the authors publish:")
    print("   Their README and cookbook/local/raw_forwards.py show no numeric "
          "token output to compare against. What is checkable:")
    print(f"   - codebook size 4096 x 128 (VQVAE_CODEBOOK_SIZE=4096): "
          f"{tok.codebook.shape}")
    print(f"   - load_state_dict(strict=True) missing={tok.load_report['missing_keys']} "
          f"unexpected={tok.load_report['unexpected_keys']}")
    print(f"   - tokens inside [0, 4096) and no special token emitted: "
          f"{bool(tokens0.max() < 4096)}")
    print(f"   - quantized equals codebook[token] (their z_q): "
          f"max |z_q - codebook[t]| = "
          f"{float(np.abs(quant0 - tok.codebook[tokens0]).max()):.3e}")
    print(f"   - weight SHA-256 matches the hash Ensembits' EXTERNAL.md "
          f"records for esm3_structure_encoder_v0.pth "
          f"(467acbae...704f40): "
          f"{_sha256(ENCODER_PTH) == '467acbaee703ba3ccde6e75241a912a316952e5ff071355f85c1d33c68704f40'}")

    # timing
    print("\ntiming on this CPU:")
    for n in (300, 600):
        rep = int(np.ceil(n / L))
        big = np.concatenate([ca + np.array([[[40.0 * i, 0, 0]]], np.float32)
                              for i in range(rep)], axis=0)[:n]
        t0 = time.perf_counter()
        tok.tokenize(big)
        print(f"   L={n}: {time.perf_counter() - t0:.2f}s")

    ok = same_t and same_l and float(np.max(fracs)) == 0.0
    print(f"\nselftest {'PASS' if ok else 'see numbers above'}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--in", dest="inp", type=Path)
    ap.add_argument("--out", dest="out", type=Path)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    if not args.inp or not args.out:
        ap.error("need --in and --out (or --selftest)")
    return run_file(args.inp, args.out)


if __name__ == "__main__":
    raise SystemExit(main())
