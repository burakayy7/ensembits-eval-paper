# DPLM-2 structure tokenizer

Plumbing notes for `adapter_dplm2.py`. Facts and measurements only; nothing here
judges the model. Everything was measured on this Mac (Apple silicon, CPU) on
25 December 2026.

## What the model is

The structure tokenizer of DPLM-2 (ByteDance), published as a component of the
DPLM-2 protein language model. It turns a backbone into one discrete token per
residue.

| | |
|---|---|
| Model class | `byprot.models.structok.structok_lfq.VQModel`, registered as `structok_lfq` |
| Encoder | the **frozen ESM-IF1 GVP-Transformer encoder** (`esm.pretrained.esm_if1_gvp4_t16_142M_UR50`), 512-D per residue |
| Projection to the latent | `pre_quant`: LayerNorm(512), Linear 512 -> 13, ReLU, Linear 13 -> 13 |
| Quantizer | **lookup-free quantization (LFQ)**, `modules/lfq.py`. One level. Not residual, not multi-codebook. |
| Codebook | 8192 codes = 2^13. There is no learned codebook: the "codeword" is the sign pattern of the 13-D latent, so the quantizer holds **zero parameters**. |
| Latent size | **13** |
| Decoder | ESMFold-style: an MLP + 4-layer transformer (`post_quant`) into a 128-D folding trunk with an invariant-point-attention structure module. Outputs atom37 coordinates and pLDDT. |
| Parameters in the checkpoint | 118,109,185 in the constructed model; 118,119,848 tensor elements in the checkpoint file. The encoder is 107,993,031 of them. |

Levels, spelled out because it matters for the comparison: **one** level. There
is no `c0 + c1 + c2` here. The analogue of a "codeword distance" is the Hamming
distance between two tokens' 13 sign bits, which the adapter makes directly
available as `__quantized` (values in {-1, +1}).

The paper (arXiv:2410.13782) calls the decoder IPA-based; the model card and the
code call it ESMFold-style. Both describe the same `folding_utils/decoder.py`.

## Licence, as written

- Code, `vendor/dplm2/repo/LICENSE`: "Apache License, Version 2.0, January 2004".
  Source files carry `SPDX-License-Identifier: Apache-2.0`.
- Weights, the HuggingFace model card: `license: apache-2.0`.
- The vendored openfold (`repo/vendor/openfold/LICENSE`): "Apache License,
  Version 2.0, January 2004".
- `modules/lfq.py` header: "Original file was released under MIT ... This
  modified file is released under the same license."
- The **paper** on arXiv is CC BY-NC-ND 4.0. The code and weights are not.

No licence acceptance, no gating form, no login. The HuggingFace API reports
`"gated": false`. Everything below was fetched anonymously.

## Training data, and the overlap question

The model card states no training corpus in prose. It links one dataset under
"Dataset used to train": **`airkingbd/pdb_swissprot`**. The name says PDB; the
card does not list entries, so **a PDB-derived training set must be assumed to
overlap the 92 pairs**. Nothing was verified entry by entry.

Separately, the encoder is ESM-IF1, whose own docstring in `fair-esm` says it was
"trained on CATH structures and 12 million alphafold2 predicted structures from
UniRef50 sequences". Those encoder weights are, however, **replaced** by the
DPLM-2 checkpoint (see below), so what matters for overlap is DPLM-2's own
training set, not ESM-IF1's.

## Versions and hashes

Code, cloned at a pinned commit into `projects/ensembits-eval/vendor/dplm2/repo`
(git-ignored):

- `https://github.com/bytedance/dplm`, commit **`8a2e15e53416b4536f03f79ad1f6f6a9cbd5e19d`**
  (2025-07-25, the last commit; the repository was archived by its owner on
  29 October 2026 and is read-only).

Weights, in `projects/ensembits-eval/data/09-arxiv-closure/weights/dplm2`
(git-ignored), from `https://huggingface.co/airkingbd/struct_tokenizer`
at revision **`dd9b86fff06889d74ad00d45377a58a17df2d2c2`**:

| file | bytes | SHA-256 |
|---|---|---|
| `.hydra/dplm2_struct_tokenizer.ckpt` | 472,732,546 | `5fb76e02abdbee4188638ff79a0fa6d38df819dd0f2e0353105564a069d75192` |
| `.hydra/config.yaml` | 413 | `48e98663e61d034c966a52071bdc8cd5e34ac876c66bd691129ce8d5c9aa4ca3` |

The checkpoint SHA-256 equals the LFS object id HuggingFace advertises for it.

The model pulls two further checkpoints at construction time, cached under
`weights/dplm2/torch_home/hub/checkpoints/`:

| file | bytes | SHA-256 | why |
|---|---|---|---|
| `esm_if1_gvp4_t16_142M_UR50.pt` | 566,825,393 | `3f8fb2a5a8b6fd12bd1fa6026f2176ba94f6028dc0516fdcede6dfc88c489c31` | **trimmed, see below** |
| `esm2_t6_8M_UR50D.pt` | 30,099,493 | `46f002a9870c9bdecd0ea887acb1f9a38a6b561e8f8bf8a6990b679b9d31b928` | the decoder's ESMFold wrapper builds an ESM-2 8M alphabet/trunk |
| `esm2_t6_8M_UR50D-contact-regression.pt` | 1,511 | `8f7a4557d57713b97ba0e484303007efb7230d25299c0ac47a0a1b12a87bbb9d` | downloaded alongside it by `fair-esm` |

### The trimmed ESM-IF1 file — read this before reproducing

`GVPTransformerEncoderWrapper2.__init__` calls
`esm.pretrained.esm_if1_gvp4_t16_142M_UR50()`, which downloads
**1,700,450,121 bytes** (SHA-256
`be4ba36edec22a9bfaa4946ff6b2815f1f19d8a3d7e0eada8b796d5a0eae9fd4`) from
`https://dl.fbaipublicfiles.com/fair-esm/models/`. That file's top-level keys are
`args`, `model`, `optimizer_history`, `extra_state`, `last_optimizer_state`;
`fair-esm`'s loader reads only `args` and `model`, and the 1.13 GB remainder is
Adam optimizer state.

Keeping all 1.7 GB would have put this tokenizer's total footprint at about
3.2 GB, over the 2.5 GB allowance for this job. So the cached file is a copy
holding **only `args` and `model`**, re-saved with `torch.save`. Both SHA-256s
are recorded above so the substitution is traceable.

Two things make the substitution safe, and both were checked rather than assumed:

1. The authors' loader prints **"Restored ... with 0 missing and 0 unexpected
   keys"**, so every parameter of the constructed model — the whole ESM-IF1
   encoder included — is overwritten by the DPLM-2 checkpoint. The pretrained
   ESM-IF1 *values* never reach the output; only the architecture arguments in
   `args` matter.
2. The nine structures of the length sweep were tokenized with the genuine
   1.7 GB file and again with the trimmed one. **All tokens and all latents were
   bitwise identical.**

To reproduce with the untouched upstream file instead, delete
`weights/dplm2/torch_home/` and let the first run download it; budget 1.7 GB.

## Rebuilding the environment

```sh
# code, at the pinned commit
mkdir -p projects/ensembits-eval/vendor/dplm2
git clone https://github.com/bytedance/dplm.git projects/ensembits-eval/vendor/dplm2/repo
git -C projects/ensembits-eval/vendor/dplm2/repo checkout 8a2e15e53416b4536f03f79ad1f6f6a9cbd5e19d

# weights (anonymous). get_struct_tokenizer(<dir>) reads <dir>/.hydra/
W=projects/ensembits-eval/data/09-arxiv-closure/weights/dplm2
mkdir -p $W/.hydra
curl -L -o $W/.hydra/config.yaml \
  https://huggingface.co/airkingbd/struct_tokenizer/resolve/main/config.yaml
curl -L -o $W/.hydra/dplm2_struct_tokenizer.ckpt \
  https://huggingface.co/airkingbd/struct_tokenizer/resolve/main/dplm2_struct_tokenizer.ckpt

# environment
uv venv --python 3.10 .venvs/ensembits-eval-dplm2
VIRTUAL_ENV=.venvs/ensembits-eval-dplm2 uv pip install \
  torch==2.9.1 numpy==1.26.4 fair-esm==2.0.0 einops==0.8.1 omegaconf==2.3.0 \
  ml-collections==1.1.0 biopython==1.85 biotite==0.41.2 scipy==1.15.3 \
  torch-geometric==2.6.1 pytorch-lightning==2.2.0 lightning==2.2.0 \
  torchmetrics==1.8.2 hydra-core==1.3.2 transformers==4.39.2 pandas==2.3.3 \
  scikit-learn==1.7.2 mdtraj==1.10.3 datasets==2.20.0 pyarrow==16.1.0 \
  rich==15.0.0 dm-tree==0.1.9 modelcif==1.8 fairscale==0.4.13 setuptools==75.8.0
VIRTUAL_ENV=.venvs/ensembits-eval-dplm2 uv pip install --no-build-isolation \
  torch-scatter==2.1.2        # compiles for about 45 s; needs setuptools present
```

Nothing is `pip install -e`'d: the adapter puts `repo/src` and
`repo/vendor/openfold` on `sys.path` itself, so the vendored tree is never
written to.

Version choices that are **not** the authors' pins, and why:

- **Python 3.10, not 3.9 (their pin) and not 3.11.** On 3.11,
  `esm/esmfold/v1/trunk.py` fails at import with "mutable default
  `StructureModuleConfig` for field structure_module is not allowed", because
  3.11 rejects unhashable dataclass defaults. `fair-esm` has no release that
  fixes this. 3.10 imports it.
- **torch 2.9.1, not their 2.2.0 (cu121).** Their pin is a CUDA build. More to
  the point, `torch.load` defaults to `weights_only=False` before torch 2.6, and
  the authors' `get_struct_tokenizer` calls `torch.load` without the flag — on
  2.9 that same call defaults to `weights_only=True`, which is the only way this
  job was allowed to load the checkpoint at all.
- **transformers 4.39.2 — their pin.** 4.57 breaks `byprot`'s ESM subclassing
  with `NameError: name 'EsmSelfAttention' is not defined`.
- **lightning / pytorch-lightning 2.2.0 — their pin.** 2.5 removed
  `_has_meta_device_parameters`, which `byprot/utils/strategies.py` imports.
- **biotite 0.41.2.** 1.x renamed `filter_backbone`, which `fair-esm` imports.
  0.41.2 pins `numpy < 2`, which is why numpy is 1.26.4 and pyarrow 16.1.0.
- `fairscale`, `modelcif`, `dm-tree`, `rich`, `setuptools < 81` (for
  `pkg_resources`), `torch-scatter`/`torch-geometric` (for ESM-IF1's GVP layers)
  are undeclared or indirectly needed imports found by running the thing.

### How the checkpoints are loaded

Everything goes through `torch.load(..., weights_only=True)`; nothing is
unpickled with `weights_only=False` and no downloaded shell script was run. The
DPLM-2 checkpoint is a plain `collections.OrderedDict` of tensors and needs no
allowances. The ESM checkpoints carry their architecture arguments as an
`argparse.Namespace`, which `weights_only=True` rejects by default, so the
adapter calls `torch.serialization.add_safe_globals([argparse.Namespace])` —
still a restricted unpickler, with one benign class added.

### The openfold CUDA kernel

`openfold` imports `attn_core_inplace_cuda` at module level in
`utils/kernel/attention_core.py` and `model/structure_module.py`. It is a CUDA
extension and cannot be built on this machine, so the decoder cannot even be
constructed without it. The adapter registers a stub module in `sys.modules`
whose every public attribute **raises**. The kernel is only called when
`inplace_safe=True` (structure module) or `use_memory_efficient_kernel=True`
(primitives), both off by default, so the CPU path never reaches it — and if it
ever did, the run fails loudly instead of returning a different number. The
authors' own code is otherwise untouched.

## What the adapter feeds the model

- **Atoms: N, CA, C only.** The input `(L, 3, 3)` array is passed through as
  `(1, L, 3, 3)` float32 and the encoder slices `[:, :, :3, :]`, so the array
  arrives unmodified. **The adapter builds no virtual atoms, does no cropping,
  no padding and no recentring.**
- Inside the model, ESM-IF1's own featurizer derives backbone dihedrals and a
  pseudo-sidechain direction (the N/CA/C bisector) from those three atoms. That
  is the authors' code, not the adapter's.
- `res_mask` is all ones: every residue is treated as observed. **Chain breaks
  are handed over as adjacent rows**, as asked. The model is given no signal that
  a break is there.
- **No amino-acid sequence is used.** The encoder sees coordinates only, so the
  tokens do not depend on sequence at all. (The decoder is fed an all-zero
  `aatype`.)
- One structure per forward pass, batch size 1, so **no padding between
  structures** and no batch effects.

## Measurements on this machine

Apple silicon, CPU, float32, `torch.get_num_threads() == 4`.

| | |
|---|---|
| Model load | 4.6 s |
| 46 residues (crambin) | 0.30–0.36 s |
| 150 residues | 0.89 s |
| **300 residues** | **1.84 s** |
| 600 residues | 3.55 s |
| 1200 residues | 7.87 s |
| 2000 residues | 13.70 s |

The longest structure taken was **2000 residues** — the largest tried, not a
limit the model imposed. There is no hard maximum in the model: positions are
sinusoidal, so length is bounded by memory. Scaling is close to linear up to
2000. The length sweep used synthetic chains made by concatenating displaced
copies of crambin; no benchmark structure was tokenized.

Disk, all in: 1.0 GB environment + 52 MB code (20 MB of it `.git`) + 1.0 GB
weights = **about 2.06 GB**.

## Self-test results

`--selftest`, on 1CRN read from `data/samples/1crn.pdb` (46 residues, N/CA/C
read by the adapter itself). Exit 0, zero failures.

- **(a) SE(3) invariance.** 0/46 residues change token under each of three
  random rotations + translations (fraction 0.0000). Latent drift under those
  motions: max |difference| 3.8e-4, 4.0e-4, 6.1e-4. So the encoder is invariant
  *by construction* but only to float precision — see the limitation below.
- **(b) Determinism.** Two runs: tokens identical, latents **bitwise** identical
  (max difference exactly 0.0), quantized identical.
- **(c) Decoder.** Cα RMSD between input and decoded structure, after optimal
  superposition: **0.753 Å** over 46 residues. The decoder reports a mean pLDDT
  of 49.81 for the same structure.
- **(d) Against the authors' expected output.** The model card and the README
  publish **no** numeric expected output for the tokenizer — no reference token
  string, no reconstruction RMSD or TM-score — so there is nothing of theirs to
  check a number against. (The README and the card even disagree on what the
  tokenize script writes: `struct.fasta`/`aatype.fasta` versus
  `struct_seq.fasta`/`aa_seq.fasta`.) What is checked instead is that this
  adapter agrees with their own entry point and their own quantizer:
  - tokens from `VQModel.tokenize()` == the adapter's `encode` + `quantize`: **True**
  - `token == sum_d 2^(12-d) * [latent_d > 0]`: **True** — the token is exactly
    the big-endian sign pattern of the 13-D latent, latent dimension 0 being the
    most significant bit
  - every token in [0, 8192): **True**
  - the authors' loader reports **0 missing and 0 unexpected keys**

## Limitations, and what could make a number here not comparable

1. **Invariance is numerical, not exact.** Tokens were invariant for crambin, but
   a rigid motion moves the latent by up to ~6e-4, and a token flips whenever a
   latent dimension crosses zero. Over the 4,434 residues tokenized here,
   **0.29% have their nearest latent dimension within 4e-4 of the sign
   boundary** (1% within 1.7e-3, 5% within 8.0e-3). So on a large set, a few
   tenths of a percent of residues can flip token under nothing but a rotation.
   That is a floor under any same-state comparison and it is specific to a
   sign-bit quantizer.
2. **One level, 13 bits, no learned codebook.** Any comparison against a
   multi-level residual tokenizer is not like for like. There is no `c1`/`c2`
   to add, and "codeword distance" here can only mean Hamming distance over 13
   sign bits.
3. **The encoder is sequence-blind and backbone-only.** A tokenizer that reads
   side chains or sequence is answering a different question.
4. **Training-set overlap is unresolved.** The linked dataset is PDB-derived;
   assume overlap with the 92 pairs until someone checks entry by entry.
5. **The ESM-IF1 cache file is trimmed**, as documented above. Verified to give
   bitwise identical tokens, but it is not the upstream file's bytes.
6. **The openfold CUDA kernel is stubbed.** Encoding never touches it; a decoder
   run that did would raise rather than mislead.
7. **Chain breaks are invisible to the model.** Residues either side of a break
   are adjacent rows with no gap signal, so tokens near a break are computed as
   if the chain were continuous.
8. **Python 3.10 and torch 2.9, not the authors' 3.9 and 2.2.0 (cu121)**, for
   the reasons above. The authors' exact environment was not reproducible here.
9. **Not benchmarked.** This tokenizer has been run on crambin and on synthetic
   concatenations of crambin, and on nothing else. No pair in
   `data/09-arxiv-closure/pairs/` or `data/04-single-chain-hinge/` was touched.
