# AminoAseed (StructTokenBench)

Pre-flight note for the experiment-09 multi-tokenizer benchmark. Everything
below was measured or copied verbatim on 25 Dec 2026; nothing here is a score.

## What the model is

| | |
|---|---|
| Paper | *Protein Structure Tokenization: Benchmarking and New Recipe*, arXiv:2503.00089, ICML 2025 |
| Repository | <https://github.com/KatarinaYuan/StructTokenBench> |
| Pinned commit | `2681b240f6a1060291be654c743649d8bfa3985e` (2025-08-01) |
| Checkpoint | `codebook_512x1024-1e+19-linear-fixed-last.ckpt/checkpoint/mp_rank_00_model_states.pt` |
| Architecture | VQ-VAE. Encoder: 2-layer geometric-attention stack, `d_model` 1024, 1 head, 128 v-heads, KNN-16 neighbourhood graph on Cα, `pre_vq_proj` to 1024. Decoder: 8-layer transformer, `d_model` 1024, 16 heads, `Dim6RotStructureHead`. |
| Levels / codebooks | **one** codebook, one level. No residual or hierarchical levels. |
| Codebook | 512 codes x 1024 dims, plus a 1024x1024 `linear_proj` the quantizer applies to the codebook before the nearest-neighbour search (this is the "Aseed" part: a projected, frozen codebook). |
| Latent size | 1024 |
| Parameters | 139.909 M (measured, whole `VQVAEModel` incl. decoder and heads; the encoder+quantizer path is a minority of it) |
| Tokens | VQ index in `[0, 512)`, one per residue |

The architecture numbers are the ones the repository README's own AminoAseed
command line declares (`quantizer_codebook_size=512`, `d_model=1024`,
`model_encoder_dout=1024`, `quantizer_use_linear_project=true`); the released
state dict loads into that configuration with `strict=True`, 140/140 keys.

## Licence, as written

Repository `LICENSE`, verbatim header:

> MIT License
>
> Copyright (c) 2025 Xinyu Yuan

The checkpoint is distributed from a Google Drive folder linked in the README
and carries no separate terms of its own. No login, token, licence click or
gating form was needed: the clone and both checkpoint files downloaded
anonymously.

## Training data (overlap with PDB)

The README's own pre-training recipe reads
`data.data_version=mmcif_files_filtered_subsample10` from
`pdb_data/mmcif_files/`, which the README builds from
`s3://openfold/pdb_mmcif.zip` plus `obsolete.dat` and a "pretraining subsampled
pdb indices list". So: **AminoAseed was pre-trained on a filtered 10% subsample
of PDB mmCIF entries.** The index list that says which entries is itself a
Drive download and was not fetched here, so the exact PDB-ID set is unverified.
Treat overlap between the 92 benchmark pairs and AminoAseed's training set as
likely, and not excluded for any particular pair. The card states no cut-off
date; the commit is 2025-08-01 and the OpenFold mmCIF snapshot's date is not
stated in the README.

## Versions and hashes

Pinned commit: `2681b240f6a1060291be654c743649d8bfa3985e` (verified at run time;
`repository_head_matches_pin: true` in every `__meta__`).

Weights, SHA-256 computed locally:

| file | bytes | sha256 |
|---|---|---|
| `mp_rank_00_model_states.pt` | 561,781,840 | `d64b93eeca0899f3c9a901b394e3e00ea262b5d0f9442627ade5aebbe5063e34` |
| `latest` | 10 | `47320987f9a49d5b00119b960f247a956773f57543982b8bfcb6da5bb3afd9ef` |

Both match, byte for byte, the independent record in
`projects/ensembits-eval/vendor/Ensembits/EXTERNAL_SHA256.txt` (lines 31-32) for
the same two files from the same Drive folder. The folder's third file,
`zero_to_fp32.py`, was deliberately **not** downloaded: it is a script, and this
adapter never needs it.

Python 3.11.14. Installed packages, pinned:

```
torch==2.5.1            torchvision==0.20.1     numpy==1.26.4
esm==3.1.1              transformers==4.44.2    pytorch-lightning==2.4.0
torchmetrics==1.9.0     omegaconf==2.3.0        hydra-core==1.3.2
einops==0.8.0           safetensors==0.4.5      tmtools==0.2.0
```

`torchvision` and `torchmetrics` are only there because `pytorch_lightning`
imports them; `tmtools` only because the authors' `util.py` imports it at module
scope. `deepspeed` is **not** installed: it is a training-only import of
`vqvae_model.py` and the adapter stubs it with a two-attribute module, which is
what the Ensembits authors do for the same checkpoint.

## Rebuilding the environment

```sh
cd <repository root>
/opt/homebrew/bin/uv venv --python 3.11 .venvs/ensembits-eval-aminoaseed
/opt/homebrew/bin/uv pip install --python .venvs/ensembits-eval-aminoaseed/bin/python \
    torch==2.5.1 torchvision==0.20.1 numpy==1.26.4 einops==0.8.0 \
    safetensors==0.4.5 omegaconf==2.3.0 hydra-core==1.3.2 \
    pytorch-lightning==2.4.0 transformers==4.44.2 esm==3.1.1 tmtools==0.2.0

# source, at the pinned commit
mkdir -p projects/ensembits-eval/vendor/aminoaseed
git clone https://github.com/KatarinaYuan/StructTokenBench.git \
    projects/ensembits-eval/vendor/aminoaseed/src
git -C projects/ensembits-eval/vendor/aminoaseed/src checkout 2681b240

# weights (anonymous; gdown installed in a throwaway venv, not this one)
#   folder 1s6mz6MQ7x1XLjt4veET7QT5fZ43_xO7n, files:
#     mp_rank_00_model_states.pt  -> id 1NFgo4PH4mwstXU5XpApswqQ5AxYiNXCj
#     latest                      -> id 1NskdThrJFsW4MJBYXYnkij6Of16ZKK4x
# into projects/ensembits-eval/data/09-arxiv-closure/weights/aminoaseed/
```

Disk: venv 869 MB, source 47 MB (incl. `.git`), weights 545 MB; **1.46 GB total**.

## How the adapter calls it

`adapter_aminoaseed.py` calls the authors'
`VQVAEModel.forward(input_list, use_as_tokenizer=True)` — the same method, with
the same flag, that their own `WrappedOurPretrainedTokenizer.encode_structure`
calls. It returns `(quantized_z, quantized_indices, z)`. No step of the model is
re-implemented. The only arithmetic the adapter owns is the Kabsch
superposition and the random rotation used by `--selftest`.

* **Atoms read:** N, CA, C, and nothing else.
  `VanillaStructureTokenEncoder.encode` begins `coords = coords[..., :3, :]`, so
  the `(1, L, 3, 3)` tensor is passed straight through. **No virtual atoms**: no
  CB, no O, no ideal-geometry reconstruction. (The Ensembits baseline builder
  zero-pads to `(L, 37, 3)` first; that is numerically the same thing, because
  the encoder slices the first three atoms either way. `infer_cbeta_from_atom37`
  is imported by the authors' file but is not on the encode path.)
* **Sequence:** not used. `use_as_tokenizer=True` returns before any
  sequence-dependent head, so `seq_residue_tokens=None` is safe.
* **`residue_index`:** `arange(L)`. The authors' own wrapper passes the PDB
  numbering from esm's `ProteinChain`; an `.npz` of coordinates carries no
  numbering, so 0..L-1 is used, the same choice the Ensembits baseline builder
  makes. It feeds a relative-position embedding with 32 bins, so it matters only
  within a 32-residue window.
* **`attention_mask`:** all-`False`, i.e. nothing padded.
  `VQVAEModel.forward` flips the mask (`attention_mask = ~attention_mask`)
  before the encoder, so all-`False` here is the authors' data-loader
  convention, matching their `coords[:, :, 0, 0] == inf`.
* **Chains:** no splitting. A chain break is left as two adjacent rows, as the
  task asks. The KNN-16 graph is built on Cα distance, so a break costs only the
  relative-position term, not a 40 Å fictitious bond in the geometry; the
  Ensembits builder nonetheless splits at chain boundaries, so **a number from
  this adapter is not comparable with an Ensembits AminoAseed baseline number.**
* **Batching / padding:** one structure per forward pass, batch size 1, never
  padded against another structure.
* **Cropping:** none.
* **dtype / device:** float32, CPU, `eval()`, `torch.no_grad()`,
  `torch.use_deterministic_algorithms(True)`.
* **Weight loading:** `torch.load(..., weights_only=True)` with
  `builtins.set` added to the safe globals — the DeepSpeed checkpoint stores
  `buffer_names` and `sparse_tensor_module_names` as sets, and `set` only
  constructs a container. No `weights_only=False`, no `pickle.load`, and
  `zero_to_fp32.py` was never downloaded or run.
* **Config:** matches the README's AminoAseed inference command line exactly.
  `_need_init=False` and `freeze_codebook=False` are inert in `eval()` with no
  grad (they are only read by `_init_embeddings`, which `self.training` gates
  off).

### `latent`, exactly

`<key>__latent` is `z = pre_vq_proj(encoder transformer query-node embedding)`,
shape `(L, 1024)`: the return value of `VanillaStructureTokenEncoder.encode()`
and the third element of `forward(use_as_tokenizer=True)`. It is the tensor the
quantizer is called on, and it is what the authors' own
`encode_structure(use_continuous=True)` returns. `<key>__quantized` is
`linear_proj(codebook.weight)[token]` — verified: the token is exactly
`argmin` of the squared distance from `latent` to the **projected** codebook
(46/46 residues on crambin), and `quantized` equals that projected codeword to
within 9.5e-7 (the straight-through term's round-off). Anything downstream that
compares codewords must use the projected codebook, not `codebook.weight`.

## Self-test, measured

`<venv>/bin/python -I adapter_aminoaseed.py --selftest`, on 1CRN read from
`data/samples/1crn.pdb` (46 residues, N/CA/C parsed by the adapter itself,
altloc blank or A).

| check | result |
|---|---|
| (a) random rotation + translation, 3 seeds | **0 / 46 tokens differ** every time (fraction 0.0000); max abs latent difference 1.1e-4 to 2.4e-4. SE(3)-invariant to within float32 round-off, as the geometric-attention encoder should be. |
| (b) two runs in one process | tokens identical, latents **bitwise** identical, quantized bitwise identical. |
| (c) decoder, Cα RMSD after optimal superposition | **1.155 Å** (all N/CA/C atoms: 1.140 Å), via `model.decoder.decode`, the method `forward` itself calls. |
| (d) against what the authors publish | README declares codebook 512 x 1024 and `use_linear_project=true`; observed codebook `[512, 1024]`, projected codebook `[512, 1024]`, state dict loads `strict=True`, all 46 tokens inside `[0, 512)`. Checkpoint SHA-256 matches the independent record. **The README publishes no numeric expected output for a single structure, so there is no reference token sequence to compare against.** |

Crambin's 46 tokens are 41 distinct values; the first twelve are
`[40, 21, 325, 119, 366, 270, 338, 388, 60, 63, 49, 457]`.

Side note: the same checkpoint and input gave byte-identical tokens under
torch 2.16.0 and torch 2.5.1 during the build, so the torch pin is for the
authors' deprecated-API surface, not for the numbers.

## Speed and length, on this CPU (Apple silicon, CPU only)

Length probes are rotated crambin copies stacked end to end — a timing and
length probe, not a protein. No benchmark structure was read.

| L | seconds |
|---|---|
| 46 | 0.10 - 0.13 |
| 322 | **0.68** (3 runs: 0.69, 0.68, 0.67) |
| 1288 | 3.15 |
| 2576 | 5.88 |

Longest input accepted: **2576 residues**, the longest tried; no failure, so the
ceiling was not found. The encoder is O(L) (fixed KNN-16 neighbourhoods), so the
benchmark's 16-1200 residue range is unproblematic. `--max-len` (default 4000)
refuses longer inputs so a bad array cannot exhaust memory. The decoder, which
the benchmark does not need, has an O(L²) pairwise head.

## Limitations, and what would make a number incomparable

1. **Single level.** There is no L1/L2 to add; `__tokens` is `(L,)`, not
   `(L, K)`. An "L0+L1+L2" column has no AminoAseed entry.
2. **Trained on PDB.** A filtered 10% subsample of PDB mmCIF entries; the
   exact ID list was not fetched, so per-pair overlap is unknown, not excluded.
3. **`residue_index = arange(L)`**, not PDB numbering (the npz has none). A gap
   in the crystallographic numbering is therefore invisible to the
   relative-position embedding.
4. **No chain splitting**, by instruction. The Ensembits baseline builder does
   split, and also passes a gap-aware residue index, so its AminoAseed numbers
   answer a different question from these.
5. **Masked residues.** The experiment's pair files carry a `mask` array
   alongside `coords_a` / `coords_b`. The adapter tokenizes every row it is
   given and does nothing with the mask; whoever scores must decide. Pass
   `--keys coords_a,coords_b` so `mask` and `numbers_*` are not recorded as
   per-key errors.
6. **Minimum length 2 residues** (`build_affine3d_from_coordinates` needs two);
   NaN or inf anywhere in a structure is refused with a sentence, not
   silently masked.
7. **Determinism is within one build.** `torch.use_deterministic_algorithms(True)`
   plus CPU float32 gave bitwise-identical repeats here; thread count is not
   pinned, and a different BLAS or torch build could move the last bits of a
   latent and so, rarely, a token whose two nearest codewords are nearly tied.
8. **Two authors' deprecation warnings are printed** by their code on torch
   2.5.1 (`torch.cuda.amp.autocast`, and a non-tuple multidimensional index in
   `batched_gather`). Neither is patched, because the authors' code is run
   unchanged. The second one announces a behaviour change; on torch 2.16.0 it
   still produced the same tokens, but a future torch could change it silently,
   which is the reason for the pin.
