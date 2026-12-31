"""Run the benchmark authors' own tokenizer wrappers on the 164 kept pairs.

    .venvs/ensembits-eval-aminoaseed/bin/python -I reference/run_reference.py aminoaseed
    .venvs/ensembits-eval-aminoaseed/bin/python -I reference/run_reference.py esm3
    .venvs/ensembits-eval-aminoaseed/bin/python -I reference/run_reference.py device-check [--tokenizer esm3]

Writes `data/14-structtokenbench-sensitivity/reference/<tokenizer>.npz` with, for
every chain key `<split>__<csv_index:03d>__<1|2>`:

    <key>__tokens   int64   (L,)      use_continuous=False
    <key>__latent   float32 (L, D)    use_continuous=True
    __codebook      float32 (K, D)    exactly `wrapper.get_codebook_embedding()`
    __meta__        JSON              commit, checkpoint hashes, versions, device, wall time

Both protocols come from the authors' own
`dataset/conformational_switch.py:175-214` `_get_item_structural_tokens`, called
once per pair per protocol on a stand-in object that carries the attributes it
reads; `use_sequence` is True, as `dataset/base.py:76-79` forces it to be. The
wrappers are `tokenizer.py:323-374` (`WrappedOurPretrainedTokenizer`, AminoAseed)
and `tokenizer.py:377-451` (`WrappedESM3Tokenizer`), unedited.

Two deviations, both recorded in REFERENCE.md:

* AminoAseed's wrapper calls `torch.load(ckpt)` with torch 2.5's default
  `weights_only=False`, i.e. an unrestricted unpickle of a 561 MB downloaded
  file. `torch.load` is wrapped here to force `weights_only=True` with
  `builtins.set` allowlisted (DeepSpeed stores `buffer_names` as a set). If the
  load succeeds the tensors are the same ones; nothing else is changed.
* `WrappedESM3Tokenizer.__init__` resolves the encoder weights through
  `huggingface_hub`, builds the 1.2 GB structure *decoder* it never uses on the
  encode path, and instantiates the whole gated `ESM3` model only to read three
  special token ids. Only `__init__` is replaced (as a subclass, so
  `encode_structure`, `hijack_continuous_reprs` and `get_codebook_embedding`
  stay the authors'): the encoder is built with the same constructor
  `esm/pretrained.py:30-40` uses and loaded from the local
  `esm3_structure_encoder_v0.pth`, and the ids come from
  `esm.tokenization.structure_tokenizer.StructureTokenizer()`, which is the very
  object `get_esm3_model_tokenizers(ESM3_OPEN_SMALL)` puts in
  `ESM3.tokenizers.structure` (`esm/tokenization/__init__.py:41`), so the ids
  are identical rather than approximated. No download is made.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

# vendored.py sits beside this file; load it by path, as run.py loads this
# experiment's modules, so no directory has to go on sys.path.
_spec = importlib.util.spec_from_file_location(
    "vendored", Path(__file__).resolve().parent / "vendored.py")
V = importlib.util.module_from_spec(_spec)
sys.modules["vendored"] = V
_spec.loader.exec_module(V)

ESM3_ENCODER_KWARGS = dict(d_model=1024, n_heads=1, v_heads=128, n_layers=2,
                           d_out=128, n_codes=4096)
ESM3_ENCODER_SHA256 = (
    "467acbaee703ba3ccde6e75241a912a316952e5ff071355f85c1d33c68704f40")


# ------------------------------------------------------------------ wrappers

def aminoaseed_model_cfg():
    """The `model_cfg` `run_supervised_task.py:72-83` builds for AminoAseed.

    Read from the authors' own `script/config/pretrain.yaml` and then given the
    overrides that script applies for `tokenizer=WrappedOurPretrainedTokenizer`,
    with the values the README's AminoAseed command line passes
    (`quantizer_codebook_size=512`, `quantizer_codebook_embed_size=1024`,
    `model_encoder_dout=1024`, `quantizer_use_linear_project=true`, and the
    defaults `model_encoder_dmodel=1024`, `_nlayers=2`, `_vheads=128`).
    """
    from omegaconf import OmegaConf
    cfg = OmegaConf.load(V.VENDOR_SRC / "script" / "config" / "pretrain.yaml")["model"]
    cfg.quantizer.freeze_codebook = True
    cfg.quantizer._need_init = False
    cfg.quantizer.use_linear_project = True
    cfg.encoder.d_model = 1024
    cfg.encoder.n_layers = 2
    cfg.encoder.v_heads = 128
    cfg.quantizer.codebook_size = 512
    cfg.quantizer.codebook_embed_size = 1024
    cfg.encoder.d_out = 1024
    return cfg


def build_aminoaseed(tokenizer_module, device: str):
    import torch

    if not V.AMINOASEED_CKPT.is_file():
        raise SystemExit(f"the AminoAseed checkpoint is not at {V.AMINOASEED_CKPT}; "
                         f"experiment 09's aminoaseed.md says how it was fetched")
    digest = V.sha256(V.AMINOASEED_CKPT)
    if digest != V.AMINOASEED_CKPT_SHA256:
        raise SystemExit(f"the AminoAseed checkpoint at {V.AMINOASEED_CKPT} hashes to "
                         f"{digest}, not the pinned {V.AMINOASEED_CKPT_SHA256}")

    torch.serialization.add_safe_globals([set])
    plain_load = torch.load

    def restricted_load(*args, **kwargs):
        kwargs["weights_only"] = True
        return plain_load(*args, **kwargs)

    torch.load = restricted_load
    try:
        wrapper = tokenizer_module.WrappedOurPretrainedTokenizer(
            device=device,
            model_cfg=aminoaseed_model_cfg(),
            pretrained_ckpt_path=str(V.AMINOASEED_CKPT),
            ckpt_name="AminoAseed",
        )
    finally:
        torch.load = plain_load
    wrapper.model.eval()
    return wrapper, {"checkpoint": str(V.AMINOASEED_CKPT.relative_to(V.ROOT)),
                     "checkpoint_sha256": digest,
                     "checkpoint_sha256_matches_pin": True}


def build_esm3(tokenizer_module, device: str):
    import torch
    from esm.models.vqvae import StructureTokenEncoder
    from esm.tokenization.structure_tokenizer import StructureTokenizer

    if not V.ESM3_ENCODER_PTH.is_file():
        raise SystemExit(f"the ESM3 structure-encoder weights are not at "
                         f"{V.ESM3_ENCODER_PTH}; experiment 09's esm3.md says how they "
                         f"were fetched")

    class LocalWeightsESM3Tokenizer(tokenizer_module.WrappedESM3Tokenizer):
        """`WrappedESM3Tokenizer` with no download; only `__init__` is replaced."""

        def __init__(self, device="cpu"):
            self.device = device
            with torch.device(device):
                encoder = StructureTokenEncoder(**ESM3_ENCODER_KWARGS).eval()
            state = torch.load(V.ESM3_ENCODER_PTH, map_location=device,
                               weights_only=True)
            encoder.load_state_dict(state)
            self.tokenizer_encoder = encoder
            self.tokenizer_decoder = None       # built but unused by encode_structure
            ids = StructureTokenizer()
            self.pad_token_id = ids.pad_token_id
            self.bos_token_id = ids.bos_token_id
            self.eos_token_id = ids.eos_token_id

    digest = V.sha256(V.ESM3_ENCODER_PTH)
    wrapper = LocalWeightsESM3Tokenizer(device=device)
    for parameter in wrapper.tokenizer_encoder.parameters():
        parameter.requires_grad_(False)
    return wrapper, {"checkpoint": str(V.ESM3_ENCODER_PTH.relative_to(V.ROOT)),
                     "checkpoint_sha256": digest,
                     "checkpoint_sha256_matches_experiment_09_record":
                         digest == ESM3_ENCODER_SHA256,
                     "special_token_ids": {"pad": wrapper.pad_token_id,
                                           "bos": wrapper.bos_token_id,
                                           "eos": wrapper.eos_token_id},
                     "decoder": "not built: ESM3_structure_decoder_v0 is 1.2 GB and "
                                "encode_structure never touches it"}


BUILDERS = {"aminoaseed": build_aminoaseed, "esm3": build_esm3}


# -------------------------------------------------------------- the authors'
# `_get_item_structural_tokens`, on a stand-in for the dataset object.

def dataset_stub(conformational_switch, chains, targets, pairs, tokenizer,
                 use_continuous: bool, pdb_data_dir: str):
    stub = object.__new__(conformational_switch.ConformationalSwitchDataset)
    stub.tokenizer = tokenizer
    stub.use_continuous = use_continuous
    stub.use_sequence = True              # dataset/base.py:76-79 forces this
    stub.filter_length = 600              # config/data/conformational_switch.yaml:6
    stub.target_field = "tm_score"        # config/data/conformational_switch.yaml:5
    stub.PDB_DATA_DIR = pdb_data_dir
    stub.split = None
    stub.data = []
    for split, pair in pairs:
        key1, key2 = V.key(split, pair["index"], 1), V.key(split, pair["index"], 2)
        stub.data.append({
            "prot1_pdb_id": pair["chain1"]["pdb_id"],
            "prot1_chain_id": pair["chain1"]["chain_id"],
            "prot1_residue_range": [""],
            "prot1_pdb_chain": chains[key1],
            "prot2_pdb_id": pair["chain2"]["pdb_id"],
            "prot2_chain_id": pair["chain2"]["chain_id"],
            "prot2_residue_range": [""],
            "prot2_pdb_chain": chains[key2],
            "tm_score": targets[key1],
        })
    return stub


def load_chains(protein_chain, base, pairs, pdb_data_dir):
    """The authors' loader again -- `build_chains.py` writes coordinates, not objects."""
    get_pdb_chain = base.BaseDataset.get_pdb_chain

    class _Loader:
        PDB_DATA_DIR = str(pdb_data_dir)

        class py_logger:
            @staticmethod
            def info(message):
                print(f"[authors' logger] {message}", flush=True)

    chains = {}
    for split, pair in pairs:
        for which in (1, 2):
            spec = pair[f"chain{which}"]
            name = V.key(split, pair["index"], which)
            chain = get_pdb_chain(_Loader, spec["pdb_id"], spec["chain_id"])
            if chain is None:
                raise SystemExit(f"the authors' loader could not read {name} "
                                 f"({spec['pdb_id']} chain {spec['chain_id']}); "
                                 f"run build_chains.py, which reports why")
            chains[name] = chain
    return chains


def tokenize_all(conformational_switch, chains, targets, pairs, wrapper,
                 use_continuous: bool, pdb_data_dir: str, limit=None):
    """-> {key: tensor}, seconds. One `_get_item_structural_tokens` call per pair."""
    stub = dataset_stub(conformational_switch, chains, targets, pairs, wrapper,
                        use_continuous, pdb_data_dir)
    out, t0 = {}, time.perf_counter()
    todo = pairs if limit is None else pairs[:limit]
    for index, (split, pair) in enumerate(todo):
        got = stub._get_item_structural_tokens(index)
        if got is None:
            raise SystemExit(
                f"the authors' _get_item_structural_tokens dropped pair "
                f"{split} {pair['index']}: a chain tokenized to more than "
                f"filter_length={stub.filter_length} tokens")
        for which, value in ((1, got[0]), (2, got[1])):
            out[V.key(split, pair["index"], which)] = value.detach().to("cpu")
        if (index + 1) % 20 == 0:
            print(f"  {index + 1}/{len(todo)} pairs "
                  f"({time.perf_counter() - t0:.0f} s)", flush=True)
    return out, time.perf_counter() - t0


# ------------------------------------------------------------------ commands

def run(name: str, device: str, limit=None) -> int:
    import numpy as np

    protein_chain, base, tokenizer_module, conformational_switch = V.authors(
        "protein_chain", "dataset.base", "tokenizer", "dataset.conformational_switch")

    pdb_data_dir = str(V.OUT / "pdb_data")
    pairs = V.kept_pairs()
    targets_file = json.loads((V.OUT / "targets.json").read_text())
    targets = {entry["key1"]: entry["tm_score"]
               for block in targets_file["splits"].values()
               for entry in block["pairs"]}

    chains = load_chains(protein_chain, base, pairs, pdb_data_dir)
    print(f"{len(chains)} chains, {len(pairs)} pairs")

    t0 = time.perf_counter()
    wrapper, checkpoint_meta = BUILDERS[name](tokenizer_module, device)
    build_seconds = time.perf_counter() - t0
    print(f"built {name} on {device} in {build_seconds:.1f} s")

    import torch
    with torch.no_grad():
        tokens, token_seconds = tokenize_all(
            conformational_switch, chains, targets, pairs, wrapper, False,
            pdb_data_dir, limit)
        print(f"tokens: {len(tokens)} chains in {token_seconds:.1f} s")
        latents, latent_seconds = tokenize_all(
            conformational_switch, chains, targets, pairs, wrapper, True,
            pdb_data_dir, limit)
        print(f"latents: {len(latents)} chains in {latent_seconds:.1f} s")
        codebook = wrapper.get_codebook_embedding().detach().cpu().float().numpy()

    arrays = {}
    for keyname, value in tokens.items():
        array = value.numpy()
        if array.ndim != 1:
            raise SystemExit(f"{keyname}: use_continuous=False gave shape "
                             f"{array.shape}, not (L,)")
        arrays[f"{keyname}__tokens"] = array.astype(np.int64)
    for keyname, value in latents.items():
        array = value.float().numpy()
        if array.ndim != 2 or array.shape[0] != arrays[f"{keyname}__tokens"].shape[0]:
            raise SystemExit(f"{keyname}: use_continuous=True gave shape {array.shape}, "
                             f"which does not match the token count")
        arrays[f"{keyname}__latent"] = array.astype(np.float32)
    arrays["__codebook"] = codebook.astype(np.float32)

    meta = {
        "tokenizer": name,
        "wrapper": {"aminoaseed": "tokenizer.py:323-374 WrappedOurPretrainedTokenizer",
                    "esm3": "tokenizer.py:377-451 WrappedESM3Tokenizer, __init__ replaced "
                            "(see this file's docstring)"}[name],
        "code_commit": V.PINNED_COMMIT,
        "repository_head_observed": V.git_head(V.VENDOR),
        "fed_through": "dataset/conformational_switch.py:175-214 "
                       "_get_item_structural_tokens, use_sequence=True, one call per pair "
                       "per protocol",
        "device": device,
        "versions": V.versions(),
        "codebook_shape": list(codebook.shape),
        "n_chains": len(tokens),
        "n_pairs": len(pairs) if limit is None else limit,
        "seconds": {"build_model": round(build_seconds, 2),
                    "use_continuous_false": round(token_seconds, 2),
                    "use_continuous_true": round(latent_seconds, 2)},
        **checkpoint_meta,
    }
    arrays["__meta__"] = np.array(json.dumps(meta, indent=1))
    V.OUT.mkdir(parents=True, exist_ok=True)
    path = V.OUT / f"{name}.npz"
    np.savez(path, **arrays)
    print(f"wrote {path}  (codebook {codebook.shape}, "
          f"{len(tokens)} chains, {token_seconds + latent_seconds:.0f} s of tokenizing)")
    return 0


def device_check(name: str, n_pairs: int = 3) -> int:
    """Do the tokens depend on the device? Tokens must not."""
    import numpy as np
    import torch

    if not torch.backends.mps.is_available():
        print("MPS is not available in this interpreter; CPU is the only option.")
        return 0

    protein_chain, base, tokenizer_module, conformational_switch = V.authors(
        "protein_chain", "dataset.base", "tokenizer", "dataset.conformational_switch")
    pdb_data_dir = str(V.OUT / "pdb_data")
    pairs = V.kept_pairs()[:n_pairs]
    chains = load_chains(protein_chain, base, pairs, pdb_data_dir)
    targets = {V.key(split, pair["index"], 1): 0.0 for split, pair in pairs}

    got = {}
    for device in ("cpu", "mps"):
        try:
            wrapper, _ = BUILDERS[name](tokenizer_module, device)
            with torch.no_grad():
                got[device], seconds = tokenize_all(
                    conformational_switch, chains, targets, pairs, wrapper, False,
                    pdb_data_dir)
            print(f"{device}: {len(got[device])} chains in {seconds:.1f} s")
        except Exception as exc:
            print(f"{device}: {name} could not run there -- {type(exc).__name__}: {exc}")
            return 0

    total = differing = 0
    for keyname in sorted(got["cpu"]):
        a = got["cpu"][keyname].numpy()
        b = got["mps"][keyname].numpy()
        total += a.size
        differing += int((a != b).sum())
        print(f"  {keyname}: L={a.size}, {int((a != b).sum())} tokens differ")
    print(f"{differing}/{total} tokens differ between CPU and MPS "
          f"({differing / max(total, 1):.4%})")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("command", choices=("aminoaseed", "esm3", "device-check"))
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--tokenizer", default="aminoaseed",
                        help="which tokenizer device-check compares")
    parser.add_argument("--limit", type=int, default=None,
                        help="first N pairs only; for timing a run before committing to it")
    arguments = parser.parse_args(argv)
    if arguments.command == "device-check":
        return device_check(arguments.tokenizer)
    return run(arguments.command, arguments.device, arguments.limit)


if __name__ == "__main__":
    raise SystemExit(main())
