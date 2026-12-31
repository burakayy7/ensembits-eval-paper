#!/usr/bin/env python3
"""Standalone adapter for the DPLM-2 structure tokenizer (ByteDance).

    <venv>/bin/python -I adapter_dplm2.py --in coords.npz --out tokens.npz
    <venv>/bin/python -I adapter_dplm2.py --selftest

`coords.npz` holds one (L, 3, 3) float32 array per structure, named by a key:
the N, CA, C coordinates of L residues in Angstrom, in chain order. That is
exactly the input the model's encoder wants, so the adapter passes the array
through unchanged -- no virtual atoms, no cropping, no padding, one structure
per forward pass.

`tokens.npz` gets, per key:
    <key>__tokens      int64   (L,)     the structure token of each residue
    <key>__latent      float32 (L, 13)  the pre-quantization encoder output
    <key>__quantized   float32 (L, 13)  the quantizer's output, in {-1, +1}
    <key>__error       str              a sentence, if that structure failed
and a JSON string under `__meta__`.

The model's own code is run unchanged, out of vendor/dplm2/repo at a pinned
commit; this file only prepares inputs, calls their methods and reads their
outputs. See dplm2.md beside this file.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
import platform
import sys
import time
import types
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]
REPO = PROJECT / "vendor" / "dplm2" / "repo"
WEIGHTS = PROJECT / "data" / "09-arxiv-closure" / "weights" / "dplm2"
CRAMBIN = PROJECT.parents[1] / "data" / "samples" / "1crn.pdb"

REPO_URL = "https://github.com/bytedance/dplm"
REPO_COMMIT = "8a2e15e53416b4536f03f79ad1f6f6a9cbd5e19d"
HF_REPO = "https://huggingface.co/airkingbd/struct_tokenizer"
HF_REVISION = "dd9b86fff06889d74ad00d45377a58a17df2d2c2"

# What the quantizer is: 13 dimensions, each quantized to the sign of the
# pre-quantization vector, read as a 13-bit big-endian integer (latent
# dimension 0 is the most significant bit, LFQ's `mask` buffer being
# 2 ** arange(12, -1, -1)) -> 8192 codes. One level, not residual.
# (modules/lfq.py, LFQ.forward.)
CODEBOOK_SIZE = 8192
LATENT_DIM = 13


# --------------------------------------------------------------------------
# Making their code importable, without changing a line of it.
# --------------------------------------------------------------------------

class _CudaKernelStub(types.ModuleType):
    """Stands in for openfold's CUDA kernel, which needs nvcc to build.

    openfold imports `attn_core_inplace_cuda` at module level in
    utils/kernel/attention_core.py and model/structure_module.py, so the
    decoder cannot even be constructed without it. The kernel itself is only
    *called* when `inplace_safe=True` (structure_module) or
    `use_memory_efficient_kernel=True` (primitives), both off by default. Every
    attribute of this stub raises, so a CPU run that never touches the kernel
    imports fine and a run that does touch it fails loudly rather than quietly
    returning something else.
    """

    def __getattr__(self, name):
        # Let dunder and private lookups fail normally: torch and inspect walk
        # module attributes (__file__, __path__, ...) and must get AttributeError
        # rather than a function.
        if name.startswith("_"):
            raise AttributeError(name)

        def _raise(*args, **kwargs):
            raise RuntimeError(
                f"openfold's CUDA kernel attn_core_inplace_cuda.{name} was called, "
                "but it is not built on this machine (no CUDA). The CPU path must "
                "not reach it; this result is not trustworthy."
            )

        return _raise


def prepare_environment() -> None:
    """sys.path, the CUDA stub, torch.load's allow-list, and TORCH_HOME."""
    for path in (REPO / "src", REPO / "vendor" / "openfold"):
        if not path.is_dir():
            raise SystemExit(f"missing: {path}. See dplm2.md for the clone step.")
        sys.path.insert(0, str(path))

    sys.modules.setdefault("attn_core_inplace_cuda", _CudaKernelStub("attn_core_inplace_cuda"))

    # fair-esm's esm.pretrained loads the ESM-IF1 checkpoint through
    # torch.hub; keep it inside this project's weights directory.
    os.environ.setdefault("TORCH_HOME", str(WEIGHTS / "torch_home"))

    import torch

    # The ESM-IF1 checkpoint carries its architecture arguments as an
    # argparse.Namespace. torch >= 2.6 loads with weights_only=True by default,
    # which rejects it; allow that one class rather than dropping to
    # weights_only=False, which would unpickle arbitrary objects.
    import argparse as _argparse

    torch.serialization.add_safe_globals([_argparse.Namespace])
    torch.set_grad_enabled(False)


def load_model():
    """Build the tokenizer with the authors' own loader."""
    import torch

    from byprot.models.utils import get_struct_tokenizer

    hydra_dir = WEIGHTS / ".hydra"
    if not (hydra_dir / "config.yaml").is_file():
        raise SystemExit(
            f"missing {hydra_dir}/config.yaml. get_struct_tokenizer(<dir>) reads "
            "<dir>/.hydra/. See dplm2.md for the download step."
        )
    model = get_struct_tokenizer(str(WEIGHTS))
    model = model.to(torch.float32).eval()
    return model


# --------------------------------------------------------------------------
# One structure at a time.
# --------------------------------------------------------------------------

def tokenize_one(model, coords):
    """coords: (L, 3, 3) float32 of N, CA, C. Returns tokens, latent, quantized.

    Calls the model's own `encode` and `quantize`; together those are exactly
    what the model's `tokenize` does, and `--selftest` checks that the tokens
    agree with `tokenize` residue for residue.
    """
    import numpy as np
    import torch

    coords = np.ascontiguousarray(coords, dtype=np.float32)
    if coords.ndim != 3 or coords.shape[1:] != (3, 3):
        raise ValueError(f"expected (L, 3, 3), got {coords.shape}")
    length = int(coords.shape[0])
    if length < 1:
        raise ValueError("no residues")
    if not np.isfinite(coords).all():
        raise ValueError("coordinates contain NaN or inf")

    atom_positions = torch.from_numpy(coords)[None]          # (1, L, 3, 3)
    res_mask = torch.ones(1, length, dtype=torch.float32)    # every residue real
    seq_length = torch.tensor([length], dtype=torch.long)

    pre_quant, _ = model.encode(
        atom_positions=atom_positions, mask=res_mask, seq_length=seq_length
    )
    quantized, _, (_, _, tokens) = model.quantize(pre_quant, mask=res_mask.bool())

    return (
        tokens[0].to(torch.int64).numpy(),
        pre_quant[0].to(torch.float32).numpy(),
        quantized[0].reshape(length, -1).to(torch.float32).numpy(),
    )


def sha256(path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def versions() -> dict:
    out = {}
    for name in (
        "torch", "fair-esm", "numpy", "einops", "omegaconf", "biotite",
        "biopython", "torch-scatter", "torch-geometric", "pytorch-lightning",
        "transformers", "ml-collections", "dm-tree", "modelcif", "scipy",
    ):
        try:
            out[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            out[name] = None
    return out


def meta(model) -> dict:
    import torch

    weight_files = {}
    for path in sorted((WEIGHTS / ".hydra").glob("*")) + sorted(
        (WEIGHTS / "torch_home" / "hub" / "checkpoints").glob("*")
    ):
        if path.is_file():
            weight_files[path.name] = {"bytes": path.stat().st_size, "sha256": sha256(path)}

    return {
        "tokenizer": "DPLM-2 structure tokenizer (struct_tokenizer)",
        "model_class": "byprot.models.structok.structok_lfq.VQModel",
        "code": {
            "repository": REPO_URL,
            "commit": REPO_COMMIT,
            "note": "run unchanged; the adapter only adds sys.path entries and a stub "
                    "for openfold's CUDA kernel (never called on CPU; raises if it is)",
        },
        "weights": {
            "huggingface": HF_REPO,
            "revision": HF_REVISION,
            "files": weight_files,
            "loaded_with": "torch.load(..., weights_only=True) via the authors' "
                           "get_struct_tokenizer; argparse.Namespace added to torch's "
                           "safe-globals allow-list for the ESM-IF1 checkpoint",
        },
        "architecture": {
            "encoder": "frozen ESM-IF1 GVP-Transformer encoder (esm.pretrained."
                       "esm_if1_gvp4_t16_142M_UR50), output 512-D per residue",
            "quantizer": "lookup-free quantization (LFQ), one level, 13 dimensions, "
                         f"{CODEBOOK_SIZE} codes",
            "levels": 1,
            "codebook_size": CODEBOOK_SIZE,
            "latent_dim": LATENT_DIM,
            "parameters_in_checkpoint": sum(p.numel() for p in model.parameters()),
            "token_definition": "token = sum_d 2^(12-d) * [latent_d > 0], d = 0..12 "
                                "(big-endian sign bits of the latent; latent "
                                "dimension 0 is the most significant bit). Checked "
                                "against the model's own output by --selftest.",
        },
        "latent": {
            "tensor": "pre_quant = VQModel.encode(...)[0]",
            "what_it_is": "the continuous per-residue vector that goes into the "
                          "quantizer: the 512-D GVP encoder output passed through "
                          "VQModel.pre_quant (LayerNorm, Linear 512->13, ReLU, "
                          "Linear 13->13). This is the encoder output BEFORE "
                          "quantization, not a codebook vector.",
            "dim": LATENT_DIM,
            "quantized_is": "torch.where(latent > 0, +1, -1), the LFQ codeword",
        },
        "input": {
            "atoms": "N, CA, C only (array index 0, 1, 2)",
            "shape_given_to_model": "(1, L, 3, 3) float32, Angstrom, chain order",
            "virtual_atoms_built_by_adapter": "none",
            "virtual_atoms_inside_the_model": "ESM-IF1's own featurizer derives a "
                                              "pseudo-sidechain direction (the N/CA/C "
                                              "bisector) and backbone dihedrals from "
                                              "N, CA, C; nothing is added by this adapter",
            "res_mask": "all ones; every residue is treated as observed",
            "chain_breaks": "passed through as adjacent rows, as asked",
            "sequence": "not used at all: the encoder sees coordinates only, so the "
                        "tokens do not depend on the amino-acid sequence",
            "cropping_or_padding": "none; one structure per forward pass, batch size 1",
            "max_length": "no hard limit in the model (sinusoidal positions); limited "
                          "by memory. Measured in dplm2.md.",
        },
        "runtime": {
            "device": "cpu",
            "dtype": "float32",
            "torch_threads": torch.get_num_threads(),
            "platform": platform.platform(),
            "machine": platform.machine(),
            "python": platform.python_version(),
        },
        "packages": versions(),
    }


# --------------------------------------------------------------------------
# --selftest
# --------------------------------------------------------------------------

def read_crambin():
    """N, CA, C of 1CRN's 46 residues, read straight from the PDB file."""
    import numpy as np

    wanted = ("N", "CA", "C")
    found: dict = {}
    order = []
    with open(CRAMBIN) as handle:
        for line in handle:
            if not line.startswith("ATOM"):
                continue
            name = line[12:16].strip()
            if name not in wanted:
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            chain = line[21]
            resid = (chain, line[22:27])
            if resid not in found:
                found[resid] = {}
                order.append(resid)
            if name in found[resid]:
                continue
            found[resid][name] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))

    coords = []
    for resid in order:
        atoms = found[resid]
        if not all(name in atoms for name in wanted):
            raise SystemExit(f"residue {resid} of 1CRN is missing a backbone atom")
        coords.append([atoms[name] for name in wanted])
    return np.asarray(coords, dtype=np.float32)


def kabsch_rmsd(a, b):
    """RMSD of a against b after optimal rigid superposition."""
    import numpy as np

    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    a_centred = a - a.mean(axis=0)
    b_centred = b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(a_centred.T @ b_centred)
    d = np.sign(np.linalg.det(u @ vt))
    rotation = u @ np.diag([1.0, 1.0, d]) @ vt
    aligned = a_centred @ rotation
    return float(np.sqrt(((aligned - b_centred) ** 2).sum(axis=1).mean()))


def random_rigid_motion(coords, seed):
    import numpy as np

    rng = np.random.default_rng(seed)
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    w, x, y, z = q
    rotation = np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ])
    translation = rng.uniform(-50.0, 50.0, size=3)
    moved = coords.reshape(-1, 3) @ rotation.T + translation
    return moved.reshape(coords.shape).astype(np.float32), rotation, translation


def selftest(model) -> int:
    import numpy as np
    import torch

    coords = read_crambin()
    print(f"1CRN read from {CRAMBIN}: {coords.shape[0]} residues, N/CA/C")
    if coords.shape[0] != 46:
        print(f"  NOTE: expected 46 residues, got {coords.shape[0]}")

    tokens, latent, quantized = tokenize_one(model, coords)
    print(f"  tokens: min {tokens.min()}, max {tokens.max()}, "
          f"{len(set(tokens.tolist()))} distinct of {len(tokens)}")
    print(f"  first 10 tokens: {tokens[:10].tolist()}")

    failures = 0

    # (a) SE(3) invariance.
    print("\n(a) SE(3) invariance: tokens of a randomly rotated and translated copy")
    worst = 0.0
    for seed in (0, 1, 2):
        moved, _, _ = random_rigid_motion(coords, seed)
        moved_tokens, moved_latent, _ = tokenize_one(model, moved)
        differ = int((moved_tokens != tokens).sum())
        fraction = differ / len(tokens)
        worst = max(worst, fraction)
        drift = float(np.abs(moved_latent - latent).max())
        print(f"    seed {seed}: {differ}/{len(tokens)} residues differ "
              f"(fraction {fraction:.4f}); max |latent| drift {drift:.3e}")
    if worst == 0.0:
        print("    -> tokens are invariant under the rigid motions tested")
    else:
        print(f"    -> NOT invariant: up to {worst:.4f} of residues change token under a "
              "rigid motion. Rotating a structure changes its tokens.")

    # (b) Determinism.
    print("\n(b) determinism: two runs on the same input")
    again_tokens, again_latent, again_quantized = tokenize_one(model, coords)
    same_tokens = bool((again_tokens == tokens).all())
    same_latent = bool((again_latent == latent).all())
    same_quantized = bool((again_quantized == quantized).all())
    print(f"    tokens identical: {same_tokens}")
    print(f"    latents bitwise identical: {same_latent} "
          f"(max |difference| {float(np.abs(again_latent - latent).max()):.3e})")
    print(f"    quantized identical: {same_quantized}")
    if not (same_tokens and same_latent and same_quantized):
        failures += 1
        print("    -> NOT deterministic")

    # (c) Decoder.
    print("\n(c) decoder: CA RMSD between input and decoded structure")
    try:
        token_batch = torch.from_numpy(tokens)[None]
        res_mask = torch.ones(1, len(tokens), dtype=torch.float32)
        decoded = model.detokenize(token_batch, res_mask=res_mask)
        decoded_ca = decoded["atom37_positions"][0, :, 1].to(torch.float32).numpy()
        rmsd = kabsch_rmsd(decoded_ca, coords[:, 1])
        plddt = decoded.get("plddt")
        print(f"    CA RMSD after optimal superposition: {rmsd:.3f} A over {len(tokens)} residues")
        if plddt is not None:
            print(f"    mean pLDDT reported by the decoder: {float(plddt.mean()):.2f}")
    except Exception as exc:                                    # noqa: BLE001
        failures += 1
        print(f"    decoder FAILED: {type(exc).__name__}: {exc}")

    # (d) Cross-checks against the authors' own entry point and documentation.
    print("\n(d) cross-checks")
    print("    The model card and the repository README publish no expected numeric")
    print("    output for the tokenizer (no reference token string, no reconstruction")
    print("    RMSD), so there is nothing of theirs to compare a number against.")
    print("    What can be checked is that this adapter's path agrees with theirs:")
    their_tokens = model.tokenize(
        atom_positions=torch.from_numpy(coords)[None],
        res_mask=torch.ones(1, len(tokens), dtype=torch.float32),
        seq_length=torch.tensor([len(tokens)], dtype=torch.long),
    )[0].numpy()
    agree = bool((their_tokens == tokens).all())
    print(f"    tokens from VQModel.tokenize() == adapter's encode+quantize: {agree}")
    if not agree:
        failures += 1

    bits = (latent > 0).astype(np.int64)
    weights = 2 ** np.arange(latent.shape[1] - 1, -1, -1)        # big-endian, as LFQ's mask
    rebuilt = (bits * weights).sum(axis=1)
    consistent = bool((rebuilt == tokens).all())
    print(f"    token == sum_d 2^(12-d) * [latent_d > 0]: {consistent} "
          "(confirms the token is the sign pattern of the latent, 13 bits, "
          "latent dimension 0 the most significant)")
    if not consistent:
        failures += 1

    in_range = bool((tokens >= 0).all() and (tokens < CODEBOOK_SIZE).all())
    print(f"    every token in [0, {CODEBOOK_SIZE}): {in_range}")
    if not in_range:
        failures += 1

    print(f"\n(e) sequence independence (not asked, but it bears on comparability):")
    print("    the encoder is given coordinates only; no amino-acid sequence is read.")

    print(f"\nself-test failures: {failures}")
    return failures


# --------------------------------------------------------------------------

def run_file(model, in_path, out_path) -> None:
    import numpy as np

    with np.load(in_path) as handle:
        keys = list(handle.files)
        arrays = {key: handle[key] for key in keys}

    out: dict = {}
    timings = {}
    for key in keys:
        try:
            started = time.perf_counter()
            tokens, latent, quantized = tokenize_one(model, arrays[key])
            timings[key] = {"residues": int(tokens.shape[0]),
                            "seconds": round(time.perf_counter() - started, 3)}
            out[f"{key}__tokens"] = tokens
            out[f"{key}__latent"] = latent
            out[f"{key}__quantized"] = quantized
        except Exception as exc:                                # noqa: BLE001
            out[f"{key}__error"] = np.array(
                f"{type(exc).__name__}: {exc}", dtype=object
            )
            print(f"  {key}: FAILED -- {type(exc).__name__}: {exc}", file=sys.stderr)

    info = meta(model)
    info["structures"] = timings
    info["keys"] = keys
    out["__meta__"] = np.array(json.dumps(info, indent=1), dtype=object)
    np.savez_compressed(out_path, **out)
    done = sum(1 for key in keys if f"{key}__tokens" in out)
    print(f"{done}/{len(keys)} structures tokenized -> {out_path}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--in", dest="in_path", help="coords .npz")
    parser.add_argument("--out", dest="out_path", help="tokens .npz")
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--meta-only", action="store_true",
                        help="print the metadata JSON and stop")
    args = parser.parse_args()

    if not args.selftest and not args.meta_only and not (args.in_path and args.out_path):
        parser.error("give --in and --out, or --selftest")

    prepare_environment()
    started = time.perf_counter()
    model = load_model()
    print(f"model loaded in {time.perf_counter() - started:.1f} s", file=sys.stderr)

    if args.meta_only:
        print(json.dumps(meta(model), indent=1))
        return 0

    failures = 0
    if args.selftest:
        failures = selftest(model)
    if args.in_path:
        run_file(model, args.in_path, args.out_path)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
