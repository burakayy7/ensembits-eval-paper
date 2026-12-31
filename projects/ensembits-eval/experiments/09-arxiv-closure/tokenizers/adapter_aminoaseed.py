#!/usr/bin/env python3
"""AminoAseed (StructTokenBench) structure tokenizer -- standalone adapter.

Usage
-----
    <venv>/bin/python -I adapter_aminoaseed.py --in coords.npz --out tokens.npz
    <venv>/bin/python -I adapter_aminoaseed.py --selftest

`<venv>` is `.venvs/ensembits-eval-aminoaseed` (see `aminoaseed.md` for how to
rebuild it).

What this adapter does and does not do
--------------------------------------
The authors' code is run unchanged, from `vendor/aminoaseed/src` at the pinned
commit.  This file only (1) reads `coords.npz`, (2) builds the tensors the
authors' `VQVAEModel.forward(..., use_as_tokenizer=True)` expects, (3) reads
back what it returns.  No step of the model is re-implemented here; the only
numerics this adapter owns are the Kabsch superposition used by `--selftest`
to score the decoder, and the random rotation used by the same self-test.

Input
-----
`coords.npz`: one array per structure, key -> (L, 3, 3) float32, the N, CA, C
coordinates of L residues in Angstrom, in chain order.  The array is handed to
the model as it comes: no chain splitting, no re-ordering, no virtual atoms.

Output
------
`tokens.npz`:
    <key>__tokens     int64   (L,)        one codebook, one level: VQ index in [0, 512)
    <key>__latent     float32 (L, 1024)   the pre-quantization encoder output
    <key>__quantized  float32 (L, 1024)   the codeword the index selects
    <key>__error      str                 a sentence, if that structure failed
    __meta__          str                 JSON, see `_meta()`
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
import types
from pathlib import Path

# ---------------------------------------------------------------- constants

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]                      # projects/ensembits-eval
DEFAULT_REPO = PROJECT / "vendor" / "aminoaseed" / "src"
DEFAULT_WEIGHTS = (PROJECT / "data" / "09-arxiv-closure" / "weights"
                   / "aminoaseed" / "mp_rank_00_model_states.pt")
CRAMBIN_PDB = PROJECT.parents[1] / "data" / "samples" / "1crn.pdb"

REPO_URL = "https://github.com/KatarinaYuan/StructTokenBench"
PINNED_COMMIT = "2681b240f6a1060291be654c743649d8bfa3985e"
# Independently recorded in projects/ensembits-eval/vendor/Ensembits/
# EXTERNAL_SHA256.txt line 31, for the same file from the same Drive folder.
EXPECTED_WEIGHT_SHA256 = (
    "d64b93eeca0899f3c9a901b394e3e00ea262b5d0f9442627ade5aebbe5063e34")

NUM_CODES = 512
CODE_DIM = 1024

LATENT_IS = (
    "VanillaStructureTokenEncoder.encode() output, i.e. "
    "pre_vq_proj(geometric-transformer query-node embedding), shape (L, 1024). "
    "This is the tensor VQVAEModel.forward(use_as_tokenizer=True) returns as "
    "its third value (`reprs` in the authors' "
    "WrappedOurPretrainedTokenizer.encode_structure, where it is what "
    "`use_continuous=True` returns) and the tensor the quantizer is called on.")

MIN_LEN = 2          # build_affine3d_from_coordinates needs >= 2 residues
MAX_LEN_DEFAULT = 4000


# ------------------------------------------------------------------ helpers

def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _git_head(repo: Path) -> str:
    try:
        out = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"],
                             capture_output=True, text=True, timeout=20)
        if out.returncode == 0:
            return out.stdout.strip()
        return f"unavailable: {out.stderr.strip()[:200]}"
    except Exception as exc:                                  # pragma: no cover
        return f"unavailable: {type(exc).__name__}"


def _versions() -> dict:
    import importlib.metadata as md
    names = ["torch", "numpy", "esm", "transformers", "pytorch-lightning",
             "omegaconf", "hydra-core", "einops", "safetensors", "tmtools",
             "torchvision", "torchmetrics"]
    out = {}
    for n in names:
        try:
            out[n] = md.version(n)
        except Exception:
            out[n] = "not installed"
    out["python"] = sys.version.split()[0]
    return out


def read_crambin_backbone(pdb_path: Path):
    """N, CA, C of 1CRN's 46 residues -> (L, 3, 3) float32, chain order.

    Altloc blank or 'A' only; a residue is kept only when all three atoms are
    present.  Written here on purpose (the task asks for the atoms to be read
    directly), not taken from any project module.
    """
    import numpy as np
    want = ("N", "CA", "C")
    per_res: dict[str, dict[str, list]] = {}
    order: list[str] = []
    with open(pdb_path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            name = line[12:16].strip()
            if name not in want:
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            key = line[21] + line[22:27]            # chain + resseq + icode
            if key not in per_res:
                per_res[key] = {}
                order.append(key)
            per_res[key].setdefault(name, [float(line[30:38]),
                                           float(line[38:46]),
                                           float(line[46:54])])
    rows = [k for k in order if all(a in per_res[k] for a in want)]
    coords = np.array([[per_res[k]["N"], per_res[k]["CA"], per_res[k]["C"]]
                       for k in rows], dtype=np.float32)
    return coords


def kabsch_rmsd(a, b):
    """RMSD of (L, 3) `a` onto (L, 3) `b` after optimal superposition.

    This adapter's own arithmetic, used only by --selftest.
    """
    import numpy as np
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    ac = a - a.mean(0)
    bc = b - b.mean(0)
    u, s, vt = np.linalg.svd(ac.T @ bc)
    d = np.sign(np.linalg.det(u @ vt))
    rot = u @ np.diag([1.0, 1.0, d]) @ vt
    aligned = ac @ rot
    return float(np.sqrt(((aligned - bc) ** 2).sum(1).mean()))


def random_rigid(coords, seed: int):
    """A random rotation + translation applied to (L, 3, 3) coords."""
    import numpy as np
    rng = np.random.default_rng(seed)
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    w, x, y, z = q
    rot = np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ])
    shift = rng.uniform(-50.0, 50.0, size=3)
    flat = coords.reshape(-1, 3).astype(np.float64)
    return ((flat @ rot.T) + shift).reshape(coords.shape).astype(np.float32), rot, shift


# -------------------------------------------------------------------- model

def load_model(repo: Path, weights: Path, device: str = "cpu"):
    """The authors' VQVAEModel with the AminoAseed checkpoint, eval mode, CPU."""
    # `deepspeed` is a training-only import of vqvae_model.py; stub it so the
    # authors' file imports unchanged.  (The same stub the Ensembits authors
    # use for this checkpoint.)
    ds = types.ModuleType("deepspeed")
    ds.utils = types.ModuleType("deepspeed.utils")
    ds.utils.safe_get_full_grad = lambda p: None
    sys.modules.setdefault("deepspeed", ds)
    sys.modules.setdefault("deepspeed.utils", ds.utils)

    src = repo / "src"
    if not (src / "vqvae_model.py").exists():
        raise SystemExit(f"StructTokenBench source not found at {src}")
    sys.path.insert(0, str(src))

    import torch
    from omegaconf import OmegaConf

    # The architecture the README's AminoAseed command line asks for
    # (quantizer_codebook_size=512, d_model=1024, use_linear_project=true);
    # every other field is the repo's own default for this checkpoint.
    cfg = OmegaConf.create({
        "class_name": "VQVAEModel",
        "pretrained_ckpt_path": "", "ckpt_path": None,
        "quantizer": {
            "quantizer_type": "StraightThroughQuantizer",
            "loss_weight": {"commitment_loss_weight": 0.25,
                            "quantization_loss_weight": 1.0,
                            "reconstruction_loss_weight": 1.0},
            "codebook_size": NUM_CODES, "codebook_embed_size": CODE_DIM,
            "_need_init": False, "freeze_codebook": False,
            "use_linear_project": True,
        },
        "encoder": {"d_model": 1024, "n_heads": 1, "v_heads": 128,
                    "n_layers": 2, "d_out": 1024},
        "decoder": {"d_model": 1024, "n_heads": 16, "n_layers": 8},
    })
    from vqvae_model import VQVAEModel           # the authors' file, unchanged

    model = VQVAEModel(model_cfg=cfg)

    # The release checkpoint is a DeepSpeed `mp_rank_00_model_states.pt`.
    # It is loaded with weights_only=True; `builtins.set` is allowlisted
    # because DeepSpeed stores `buffer_names` / `sparse_tensor_module_names`
    # as sets.  `set` constructs a container and executes nothing.
    torch.serialization.add_safe_globals([set])
    blob = torch.load(str(weights), map_location="cpu", weights_only=True)
    state = {k[len("model."):]: v for k, v in blob["module"].items()
             if k.startswith("model.")}
    model.load_state_dict(state, strict=True)
    model.eval()
    for p in model.parameters():
        p.requires_grad_(False)
    model.to(device)
    model.to(torch.float32)
    return model, torch


def _inputs(torch, coords, device: str):
    """(L, 3, 3) numpy -> the authors' `input_list`.

    `attention_mask` follows the authors' data-loader convention (True =
    padded); `VQVAEModel.forward` flips it before the encoder sees it, which
    is why all-False is the right "nothing is padded" value here.  Compare
    `WrappedOurPretrainedTokenizer.encode_structure`, which builds it as
    `coords[:, :, 0, 0] == inf`.
    """
    import numpy as np
    L = coords.shape[0]
    x = torch.from_numpy(np.ascontiguousarray(coords, dtype=np.float32))
    x = x.unsqueeze(0).to(device)                          # (1, L, 3, 3)
    attention_mask = torch.zeros((1, L), dtype=torch.bool, device=device)
    residue_index = torch.arange(L, dtype=torch.long, device=device).unsqueeze(0)
    return [x, attention_mask, residue_index, None, None]


def tokenize(model, torch, coords, device: str = "cpu"):
    """(L, 3, 3) -> (tokens (L,), latent (L, 1024), quantized (L, 1024))."""
    with torch.no_grad():
        quantized, indices, latent = model(_inputs(torch, coords, device),
                                           use_as_tokenizer=True)
    return (indices.squeeze(0).cpu().numpy().astype("int64"),
            latent.squeeze(0).cpu().numpy().astype("float32"),
            quantized.squeeze(0).cpu().numpy().astype("float32"))


def decode_backbone(model, torch, tokens, quantized, device: str = "cpu"):
    """The model's own decoder: tokens + codewords -> (L, 3, 3) N, CA, C."""
    L = tokens.shape[0]
    qz = torch.from_numpy(quantized).unsqueeze(0).to(device)
    st = torch.from_numpy(tokens).unsqueeze(0).to(device)
    am = torch.ones((1, L), dtype=torch.bool, device=device)   # post-flip: valid
    with torch.no_grad():
        out = model.decoder.decode(qz, st, am, None)
    return out["bb_pred"].squeeze(0).cpu().numpy().astype("float32")


# --------------------------------------------------------------------- meta

def _meta(repo: Path, weights: Path, device: str, extra: dict) -> dict:
    weight_files = {}
    wdir = weights.parent
    for p in sorted(wdir.rglob("*")):
        if p.is_file():
            weight_files[str(p.relative_to(wdir))] = {
                "sha256": _sha256(p), "bytes": p.stat().st_size}
    head = _git_head(repo)
    return {
        "tokenizer": "AminoAseed",
        "paper": "Protein Structure Tokenization: Benchmarking and New Recipe "
                 "(StructTokenBench), arXiv:2503.00089, ICML 2025",
        "repository": REPO_URL,
        "pinned_commit": PINNED_COMMIT,
        "repository_head_observed": head,
        "repository_head_matches_pin": head == PINNED_COMMIT,
        "repository_licence": "MIT License, Copyright (c) 2025 Xinyu Yuan",
        "checkpoint": "codebook_512x1024-1e+19-linear-fixed-last.ckpt/"
                      "checkpoint/mp_rank_00_model_states.pt "
                      "(Google Drive folder 1s6mz6MQ7x1XLjt4veET7QT5fZ43_xO7n, "
                      "linked from the repository README; anonymous download)",
        "weight_files": weight_files,
        "weight_sha256_matches_independent_record": (
            weight_files.get("mp_rank_00_model_states.pt", {}).get("sha256")
            == EXPECTED_WEIGHT_SHA256),
        "weight_load": "torch.load(weights_only=True) with builtins.set "
                       "allowlisted (DeepSpeed stores buffer_names as a set); "
                       "no pickle.load, no weights_only=False",
        "packages": _versions(),
        "device": device,
        "dtype": "float32",
        "codebook": {"levels": 1, "codes": NUM_CODES, "dim": CODE_DIM,
                     "tokens_array_shape": "(L,) -- a single codebook, so no "
                                           "level axis"},
        "latent_is": LATENT_IS,
        "quantized_is": "linear_proj(codebook.weight)[token], the vector the "
                        "quantizer substitutes for the latent; the straight-"
                        "through term makes it numerically the codeword.",
        "model_input": {
            "atoms_used": "N, CA, C only. VanillaStructureTokenEncoder.encode "
                          "slices coords[..., :3, :], so only the three atoms "
                          "given are read.",
            "virtual_atoms": "none. No CB, no O, no ideal-geometry "
                             "reconstruction: the (L, 3, 3) array is passed "
                             "through unchanged as (1, L, 3, 3).",
            "sequence": "not used (use_as_tokenizer=True returns before any "
                        "sequence-dependent head; seq_residue_tokens=None).",
            "residue_index": "arange(L). The authors' own wrapper passes the "
                             "PDB residue numbering from esm's ProteinChain; "
                             "an .npz of coordinates carries no numbering, so "
                             "0..L-1 is used (the same choice the Ensembits "
                             "baseline builder makes). It reaches a relative-"
                             "position embedding with 32 bins.",
            "chains": "no chain splitting. A chain break is left as two "
                      "adjacent rows, as asked; the encoder's KNN graph is "
                      "built on CA distance so a break costs only the "
                      "relative-position term.",
            "padding": "none. One structure per forward pass, batch size 1.",
            "cropping": "none.",
            "max_length": "no architectural limit; refused above --max-len "
                          "(default %d) to bound memory. Cost is O(L) in the "
                          "encoder." % MAX_LEN_DEFAULT,
            "min_length": "%d residues (build_affine3d_from_coordinates needs "
                          "at least two)." % MIN_LEN,
        },
        "determinism": "torch.use_deterministic_algorithms(True), no grad, "
                       "eval mode, CPU float32, single thread not enforced.",
        "adapter": str(Path(__file__).name),
        **extra,
    }


# ----------------------------------------------------------------- selftest

def selftest(model, torch, device: str) -> dict:
    import numpy as np
    res: dict = {}
    if not CRAMBIN_PDB.exists():
        raise SystemExit(f"crambin not found at {CRAMBIN_PDB}")
    coords = read_crambin_backbone(CRAMBIN_PDB)
    res["structure"] = {"file": str(CRAMBIN_PDB), "residues": int(coords.shape[0]),
                        "shape": list(coords.shape)}
    print(f"[selftest] 1CRN: L={coords.shape[0]} coords{coords.shape}")

    t0 = time.perf_counter()
    tok, lat, qz = tokenize(model, torch, coords, device)
    res["seconds_first_pass_L46"] = round(time.perf_counter() - t0, 3)
    res["tokens_head"] = tok[:12].tolist()
    res["distinct_tokens"] = int(np.unique(tok).size)
    print(f"[selftest] tokens[:12] = {tok[:12].tolist()}  "
          f"({np.unique(tok).size} distinct of {tok.size})")

    # (a) SE(3) invariance
    a = {}
    for seed in (1, 2, 3):
        rc, _, _ = random_rigid(coords, seed)
        tok_r, lat_r, _ = tokenize(model, torch, rc, device)
        n_diff = int((tok_r != tok).sum())
        a[f"seed_{seed}"] = {
            "n_residues_differing": n_diff,
            "fraction_differing": round(n_diff / tok.size, 6),
            "max_abs_latent_diff": float(np.abs(lat_r - lat).max()),
        }
        print(f"[selftest] (a) rigid-motion seed {seed}: "
              f"{n_diff}/{tok.size} tokens differ "
              f"(fraction {n_diff / tok.size:.4f}), "
              f"max |dlatent| = {np.abs(lat_r - lat).max():.3e}")
    a["note"] = ("The encoder is built on SE(3)-invariant geometric attention, "
                 "so any difference here is float32 round-off in the rotated "
                 "coordinates propagating through argmin over 512 codes, not a "
                 "frame dependence.")
    res["a_se3_invariance"] = a

    # (b) repeatability
    tok2, lat2, qz2 = tokenize(model, torch, coords, device)
    res["b_repeatability"] = {
        "tokens_identical": bool(np.array_equal(tok, tok2)),
        "latents_bitwise_identical": bool(np.array_equal(lat, lat2)),
        "quantized_bitwise_identical": bool(np.array_equal(qz, qz2)),
    }
    print(f"[selftest] (b) second run: tokens identical="
          f"{np.array_equal(tok, tok2)}, latents bitwise identical="
          f"{np.array_equal(lat, lat2)}")

    # (c) decoder
    try:
        bb = decode_backbone(model, torch, tok, qz, device)
        ca_rmsd = kabsch_rmsd(bb[:, 1, :], coords[:, 1, :])
        all_rmsd = kabsch_rmsd(bb.reshape(-1, 3), coords.reshape(-1, 3))
        res["c_decoder"] = {"ca_rmsd_angstrom": round(ca_rmsd, 3),
                            "n_ca_rmsd_angstrom": round(all_rmsd, 3),
                            "decoder": "model.decoder.decode (the method "
                                       "VQVAEModel.forward itself calls); "
                                       "bb_pred[:, 1, :] is CA. Superposition "
                                       "is this adapter's Kabsch."}
        print(f"[selftest] (c) decoded CA RMSD after superposition: "
              f"{ca_rmsd:.3f} A  (all N/CA/C: {all_rmsd:.3f} A)")
    except Exception as exc:
        res["c_decoder"] = {"error": f"{type(exc).__name__}: {exc}"}
        print(f"[selftest] (c) decoder FAILED: {type(exc).__name__}: {exc}")

    # (d) what the authors publish, against what we got
    cb = model.quantizer.codebook.weight
    with torch.no_grad():
        cb_proj = model.quantizer.linear_proj(cb)
    wsha = _sha256(DEFAULT_WEIGHTS) if DEFAULT_WEIGHTS.exists() else ""
    d = {
        "readme_says": "quantizer_codebook_size=512, d_model=1024, "
                       "quantizer_use_linear_project=true "
                       "(README AminoAseed command line); the paper title "
                       "codebook is 512 x 1024.",
        "observed_codebook_shape": list(cb.shape),
        "observed_projected_codebook_shape": list(cb_proj.shape),
        "codebook_shape_matches_readme": list(cb.shape) == [NUM_CODES, CODE_DIM],
        "state_dict_loaded_strict": True,
        "parameters_millions": round(
            sum(p.numel() for p in model.parameters()) / 1e6, 3),
        "tokens_within_codebook": bool(tok.min() >= 0 and tok.max() < NUM_CODES),
        "weight_sha256": wsha,
        "weight_sha256_expected_independent_record": EXPECTED_WEIGHT_SHA256,
        "weight_sha256_matches": wsha == EXPECTED_WEIGHT_SHA256,
        "note": "The README publishes no numeric expected output for a single "
                "structure, so there is no reference token sequence to match. "
                "What is checkable is the architecture the README's own "
                "command line declares, that the released state dict loads "
                "strict=True into it, and the checkpoint's SHA-256 against an "
                "independent record of the same Drive file.",
    }
    res["d_authors_expected_output"] = d
    print(f"[selftest] (d) codebook {list(cb.shape)} (README: [512, 1024]) -> "
          f"{list(cb.shape) == [NUM_CODES, CODE_DIM]}; "
          f"state_dict strict load OK; "
          f"{d['parameters_millions']} M parameters; "
          f"weight SHA-256 matches independent record: {d['weight_sha256_matches']}")

    # timing and length, on concatenated rigid copies of crambin only
    timing = {}
    for n_copies, label in ((7, "322"), (22, "1012"), (26, "1196")):
        tiled = np.concatenate(
            [random_rigid(coords, 100 + i)[0] + np.array([0, 0, 12.0 * i],
                                                         dtype=np.float32)
             for i in range(n_copies)], axis=0)
        try:
            t0 = time.perf_counter()
            tk, _, _ = tokenize(model, torch, tiled, device)
            dt = time.perf_counter() - t0
            timing[f"L{tiled.shape[0]}"] = {"seconds": round(dt, 2),
                                            "tokens": int(tk.size)}
            print(f"[selftest] timing: L={tiled.shape[0]} -> {dt:.2f} s")
        except Exception as exc:
            timing[f"L{tiled.shape[0]}"] = {"error": f"{type(exc).__name__}: {exc}"}
            print(f"[selftest] timing: L={tiled.shape[0]} FAILED: {exc}")
    timing["note"] = ("Inputs are rigid copies of crambin stacked end to end. "
                      "They are a timing and length probe only -- not a "
                      "protein, and no benchmark structure was read.")
    res["timing"] = timing
    return res


# --------------------------------------------------------------------- main

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inp", help="coords .npz")
    ap.add_argument("--out", dest="out", help="tokens .npz")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--repo", default=str(DEFAULT_REPO))
    ap.add_argument("--weights", default=str(DEFAULT_WEIGHTS))
    ap.add_argument("--device", default="cpu")
    ap.add_argument("--max-len", type=int, default=MAX_LEN_DEFAULT)
    ap.add_argument("--keys", default=None,
                    help="comma-separated keys to tokenize; default is every "
                         "key that does not start with '__'. The pair files of "
                         "this experiment also hold 'mask' and 'numbers_*', "
                         "which are not structures and would be recorded as "
                         "errors, so pass e.g. --keys coords_a,coords_b.")
    args = ap.parse_args()

    if not args.selftest and not (args.inp and args.out):
        ap.error("give --in and --out, or --selftest")

    repo = Path(args.repo).resolve()
    weights = Path(args.weights).resolve()
    if not weights.exists():
        raise SystemExit(f"AminoAseed checkpoint not found: {weights}")

    model, torch = load_model(repo, weights, args.device)
    try:
        torch.use_deterministic_algorithms(True)
    except Exception:
        pass
    import numpy as np

    if args.selftest:
        report = selftest(model, torch, args.device)
        meta = _meta(repo, weights, args.device, {"selftest": report})
        print(json.dumps(meta, indent=2, sort_keys=True))
        return 0

    with np.load(args.inp) as z:
        if args.keys:
            keys = [k.strip() for k in args.keys.split(",") if k.strip()]
            missing = [k for k in keys if k not in z.files]
            if missing:
                raise SystemExit(f"--keys names {missing}, not in {args.inp} "
                                 f"(which holds {z.files})")
        else:
            keys = [k for k in z.files if not k.startswith("__")]
        arrays = {k: np.asarray(z[k]) for k in keys}

    out: dict = {}
    per_key: dict = {}
    for k in keys:
        a = arrays[k]
        try:
            if a.ndim != 3 or a.shape[1:] != (3, 3):
                raise ValueError(f"expected (L, 3, 3), got {tuple(a.shape)}")
            L = int(a.shape[0])
            if L < MIN_LEN:
                raise ValueError(f"{L} residues is below the model's minimum "
                                 f"of {MIN_LEN}")
            if L > args.max_len:
                raise ValueError(f"{L} residues is above --max-len "
                                 f"{args.max_len}")
            if not np.isfinite(a).all():
                raise ValueError("coordinates contain NaN or inf")
            t0 = time.perf_counter()
            tok, lat, qz = tokenize(model, torch, a.astype(np.float32),
                                    args.device)
            dt = time.perf_counter() - t0
            out[f"{k}__tokens"] = tok
            out[f"{k}__latent"] = lat
            out[f"{k}__quantized"] = qz
            per_key[k] = {"residues": L, "seconds": round(dt, 3), "ok": True}
            print(f"{k}: L={L} -> {tok.size} tokens in {dt:.2f} s", flush=True)
        except Exception as exc:
            msg = (f"AminoAseed could not tokenize '{k}': "
                   f"{type(exc).__name__}: {exc}")
            out[f"{k}__error"] = np.array(msg)
            per_key[k] = {"residues": int(a.shape[0]) if a.ndim >= 1 else None,
                          "ok": False, "error": msg}
            print(msg, file=sys.stderr, flush=True)

    meta = _meta(repo, weights, args.device,
                 {"input_npz": os.path.basename(args.inp),
                  "structures": per_key})
    out["__meta__"] = np.array(json.dumps(meta, sort_keys=True))
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    np.savez(args.out, **out)
    n_ok = sum(1 for v in per_key.values() if v["ok"])
    print(f"wrote {args.out}: {n_ok}/{len(keys)} structures tokenized")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
