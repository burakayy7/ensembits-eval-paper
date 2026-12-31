# ESM3 structure tokenizer — adapter note

Built 25 Dec 2026. Adapter: `adapter_esm3.py` beside this file. Pre-flight and
build only; nothing in this note scores the 92 pairs.

## What the model is

The structure track of **ESM3** (`esm3-sm-open-v1`), by EvolutionaryScale.
The tokenizer is a VQ-VAE over backbone geometry: a geometric-attention encoder
over each residue's 16 nearest neighbours in space, a linear projection to 128
dimensions, and a 4096-entry EMA codebook. One token per residue.

Class: `esm.models.vqvae.StructureTokenEncoder`, built with the hyperparameters
their `esm/pretrained.py` uses for `ESM3_structure_encoder_v0`:

    StructureTokenEncoder(d_model=1024, n_heads=1, v_heads=128,
                          n_layers=2, d_out=128, n_codes=4096)

Their code is used unchanged, from a pinned checkout. The adapter adds a batch
axis and reads the outputs; it does not reimplement a step and does not edit
anything under `vendor/`.

## Was it gated? No.

Checked anonymously, no token, no login, no licence form, on 25 Dec 2026:

* `GET https://huggingface.co/api/models/EvolutionaryScale/esm3-sm-open-v1`
  returns **HTTP 307**, `Temporary Redirect. Redirecting to
  /api/models/biohub/esm3-sm-open-v1`. Following it gives HTTP 200 with
  `"gated": false`, `"private": false`, `"disabled": false`,
  `"sha": "8a058b3477b2e03f5871cad06a8ead1c66077441"`.
* `GET .../resolve/main/data/weights/esm3_structure_encoder_v0.pth` returns
  307 → 302 → **HTTP 200**, 62,349,276 bytes, with the header
  `x-hf-warning: unauthenticated; Warning: You are sending unauthenticated
  requests to the HF Hub. Please set a HF_TOKEN to enable higher rate limits
  and faster downloads.` — a rate-limit notice, not a gate.

So the weights downloaded anonymously. This **contradicts what this project
recorded earlier**: `vendor/Ensembits/EXTERNAL.md` says "Hugging Face,
EvolutionaryScale (gated; requires `HF_TOKEN`)" and `requirements.txt` says
"The ESM3 weights are gated: accept the licence on Hugging Face
(EvolutionaryScale/esm3-sm-open-v1)". Whatever the gate was, it is not there
now; the repository has moved to the `biohub` namespace. Because ESM3 was
reachable, **GeoBPE and mini3di/3Di were never attempted** — they were the
fallbacks and were not needed. There is no `blocked.md`.

## Licence — two different answers, both recorded

This needs a decision before the paper quotes one.

* **At the pinned commit (v3.1.3), `LICENSE.md`** gives a table:
  Cambrian Open License Agreement for "Code on GitHub (excluding model
  weights)", and **Cambrian Non-Commercial License Agreement** for
  "ESM-3 Open Model (incl weights)".
  This matches what `vendor/Ensembits/EXTERNAL.md` recorded:
  "EvolutionaryScale Cambrian Non-Commercial License Agreement (weights and
  outputs, at the revision used; the `esm` code is MIT)".
* **At `main` today**, `https://raw.githubusercontent.com/evolutionaryscale/esm/main/LICENSE.md`
  is instead, in full: "**License (MIT)** / Copyright 2026 Chan Zuckerberg
  Biohub, Inc." — the ordinary MIT text. The PyPI metadata for `esm` 3.5.1
  carries the same MIT text and copyright holder.
* **The Hugging Face model card** served today says: "This repository is under
  a MIT [license](https://github.com/evolutionaryscale/esm/blob/main/LICENSE.md)."

So the project appears to have been relicensed to MIT under Chan Zuckerberg
Biohub at HEAD, while the commit this adapter pins still carries the Cambrian
non-commercial terms for the weights. **This adapter runs the pinned v3.1.3
code, so the conservative reading is: weights non-commercial, code Cambrian
Open.** One line for the paper, until somebody resolves it:

> ESM3 `esm3-sm-open-v1` structure encoder; code at commit `1b3e0802` under the
> Cambrian Open License Agreement, weights under the Cambrian Non-Commercial
> License Agreement as stated at that commit (the project's `main` and the
> current Hugging Face card instead state MIT, Chan Zuckerberg Biohub 2026).

I did not accept any licence or click through any agreement.

## Training data, as stated

From the Hugging Face model card, verbatim:

> `esm3-sm-open-v1` is trained on 2.78 billion natural proteins. With synthetic
> data augmentation, this led to 3.15 billion protein sequences, 236 million
> protein structures, and 539 million proteins with function annotations,
> totaling 771 billion tokens.

> Safety is an important part of our model - data related to viruses has been
> removed from the training dataset, as well as some proteins belonging to
> organisms on the USDA Select Agents and Toxins list.

The card does not break out what the **structure encoder alone** saw. The
pinned repository's README and `LICENSE.md` state no training corpus.
**There is no statement that the PDB entries behind the 92 pairs were held out**
— assume they were in training.

## Versions and hashes

| thing | value |
|---|---|
| source repo | `https://github.com/evolutionaryscale/esm` (now HTTP 301 → `https://github.com/Biohub/esm`) |
| pinned commit | `1b3e08025b8fcae39e9c9fe70e1dcde97707ffcd` (tag `v3.1.3`) |
| weights requested from | `https://huggingface.co/EvolutionaryScale/esm3-sm-open-v1` |
| weights served from | `https://huggingface.co/biohub/esm3-sm-open-v1`, revision `8a058b3477b2e03f5871cad06a8ead1c66077441` |
| `esm3_structure_encoder_v0.pth` | SHA-256 `467acbaee703ba3ccde6e75241a912a316952e5ff071355f85c1d33c68704f40`, 62,349,276 bytes |
| codebook (4096 x 128 float32) | SHA-256 of raw bytes `45f7578ca6bb8323...` (full value in `__meta__`) |
| state dict | 34 tensors, `load_state_dict(strict=True)` with 0 missing and 0 unexpected keys |

The weight SHA-256 **matches byte for byte** the hash
`vendor/Ensembits/EXTERNAL.md` records for the revision the Ensembits paper
used. Same weights, different access path.

Packages (Python 3.11.14): `torch==2.5.1`, `numpy==1.26.4`, `einops==0.8.0`,
`attrs==24.2.0`, `huggingface-hub==2.8.0`, `cloudpathlib==0.26.0`,
`zstd==1.5.7.2`. Only `torch`, `numpy` and `einops` are used in the forward
pass; the last three are imported by `esm.utils.constants.esm3` at import time
and are otherwise unused here.

## How to rebuild

```sh
cd <repository root>
uv venv --python 3.11 .venvs/ensembits-eval-esm3
uv pip install --python .venvs/ensembits-eval-esm3/bin/python \
    torch==2.5.1 numpy==1.26.4 einops==0.8.0 attrs==24.2.0 \
    huggingface_hub==2.8.0 cloudpathlib==0.26.0 zstd==1.5.7.2

V=projects/ensembits-eval/vendor/esm3
mkdir -p $V && cd $V && git init -q .
git remote add origin https://github.com/evolutionaryscale/esm.git
git fetch -q --depth 1 origin 1b3e08025b8fcae39e9c9fe70e1dcde97707ffcd
git checkout -q FETCH_HEAD
cd -

W=projects/ensembits-eval/data/09-arxiv-closure/weights/esm3
mkdir -p $W && curl -L -o $W/esm3_structure_encoder_v0.pth \
  https://huggingface.co/EvolutionaryScale/esm3-sm-open-v1/resolve/main/data/weights/esm3_structure_encoder_v0.pth
shasum -a 256 $W/esm3_structure_encoder_v0.pth   # expect 467acbae...704f40
```

The `esm` package is **not** pip-installed; the adapter puts `vendor/esm3` on
`sys.path`. That avoids running the downloaded project's build backend, and it
guarantees the code that runs is the code at the pinned commit. Override the two
locations with `ENSEMBITS_ESM3_SRC` and `ENSEMBITS_ESM3_WEIGHTS`.

Disk: venv 444 MB, source 17 MB, weights 60 MB — **0.51 GB** in all.

## How it is run

    .venvs/ensembits-eval-esm3/bin/python -I adapter_esm3.py \
        --in coords.npz --out tokens.npz
    .venvs/ensembits-eval-esm3/bin/python -I adapter_esm3.py --selftest

Per input key `K`, one structure at a time, CPU, float32,
`torch.set_num_threads(1)`:

* `K__tokens` int64 `(L,)` — one codebook, one token per residue, `0 <= t < 4096`.
* `K__latent` float32 `(L, 128)` — the pre-quantization vector.
* `K__quantized` float32 `(L, 128)` — `z_q`, the codebook vector chosen.
* `K__error` — a sentence, if that structure failed; the adapter carries on.
* `__meta__` — JSON with everything in the table above plus per-key timings.

### What `latent` is, exactly

The output of `model.pre_vq_proj`, an `nn.Linear(1024, 128)`, captured with a
`register_forward_hook`. In `StructureTokenEncoder.encode` it is the tensor `z`
on these two lines:

    z = self.pre_vq_proj(z)
    z_q, min_encoding_indices, _ = self.codebook(z)

so it is the encoder output that is fed to the quantizer, before any codebook
lookup — not the codebook vector. The hook reads it without modifying their
code. Note that the preceding line in their `encode` zeroes rows whose frame is
invalid (`z.masked_fill(~affine_mask.unsqueeze(2), 0)`), so a residue with an
unbuildable N–CA–C frame gets a latent derived from zeros; with finite input
coordinates this does not trigger (the adapter rejects NaN/inf up front).

### Input, and what the adapter did to make it

Their `encode` asserts `coords.size(-1) == 3 and coords.size(-2) == 3`, with the
message `"need N, CA, C"` — the model's native input is already exactly the
`(L, 3, 3)` N/CA/C array this experiment stores. So:

* **No virtual atoms.** No CB, no O, no atom37 padding, no ideal-geometry
  rebuild. This is worth saying because the two Ensembits wrappers do the
  opposite: `ensembits/baselines/esm3struct.py` builds atom37 from Cα via
  `atom37_from_ca` when N/C are absent, and `mini3di_baselines.py` builds a
  virtual CB. Neither path is used here.
* **No cropping, no padding, no length cap, no re-centring.** The array is cast
  to float32 and given a batch axis.
* `attention_mask`, `sequence_id` and `residue_index` are all left at `None`:
  every residue is attended, one chain is assumed, and the relative positional
  embedding falls back to chain-order positions `0..L-1`. Chain breaks are
  therefore adjacent rows, which is what the input format specifies.
  Their `cookbook/local/raw_forwards.py` passes a real `residue_index`; passing
  one would change the tokens near a gap. **If the scoring pass wants the
  pairs' real residue numbers (`numbers_a`/`numbers_b`) used instead, that is a
  different question and needs a second run** — it is not what this adapter
  does.
* No BOS/EOS is prepended. The 5 special tokens (MASK 4096, EOS 4097, BOS 4098,
  PAD 4099, CHAINBREAK 4100) belong to the full ESM3 model; the encoder never
  emits them, and the self-test checks that.

### Why not `esm.pretrained.ESM3_structure_encoder_v0`

Their helper does two things this adapter must not: it resolves the weight path
with `huggingface_hub.snapshot_download(repo_id="EvolutionaryScale/esm3-sm-open-v1")`,
a network call at scoring time, and it calls

    torch.load(..., map_location=device)

without `weights_only=True`. On torch 2.5 that is an unrestricted unpickle of a
downloaded file. The adapter instead builds their class with their exact
hyperparameters and loads the checkpoint with
`torch.load(..., map_location="cpu", weights_only=True)`, then
`load_state_dict(strict=True)`. Zero missing and zero unexpected keys across 34
tensors is the evidence that the architecture is theirs and the checkpoint fits
it. No vendor file was edited.

## Self-test results (crambin, 1CRN, 46 residues)

Read from `data/samples/1crn.pdb`; N, CA, C parsed by the adapter itself
(altloc blank or A), 46 residues, no missing backbone atom.

* **(a) rigid-motion invariance** — 10 random SO(3) rotations + translations
  (σ = 25 Å): **0/46 residues differ, every time**; mean and max fraction
  differing both **0.0000**. Max absolute latent change 1.1e-05 to 3.5e-05,
  i.e. float32 round-off.
* **(b) determinism** — two runs on the same input: tokens identical,
  latent **bitwise** identical, quantized bitwise identical. All True.
* **(c) decoder round-trip Cα RMSD** — **not available.** The structure decoder
  (`esm3_structure_decoder_v0.pth`) is 1,237,213,098 bytes; downloading it would
  have taken about half the 2.5 GB disk budget for a number nobody asked to
  score, so it was left out. If a decode is wanted later, that one file is the
  whole cost.
* **(d) against what the authors publish** — their README and
  `cookbook/local/raw_forwards.py` show no numeric token output to compare
  against, so there is no published vector to reproduce. What is checkable, and
  checked: codebook is (4096, 128), matching their
  `VQVAE_CODEBOOK_SIZE = 4096` and the `NUM_CODES`/`CODE_DIM` in Ensembits'
  own wrapper; `strict=True` load with no key mismatch; all tokens inside
  `[0, 4096)`; `max |z_q - codebook[token]| = 1.19e-07`, confirming the token
  index really indexes the codebook vector returned; and the weight SHA-256
  equals the hash `EXTERNAL.md` records.

Crambin's 46 residues give 43 distinct tokens; first 16 are
`[2369, 2730, 3661, 2323, 2243, 718, 924, 445, 1149, 3773, 1476, 1472, 484, 3101, 1476, 3458]`.

## Speed and size

Apple silicon, CPU, one thread, one structure at a time, model already loaded:

| L | seconds |
|---|---|
| 46 | 0.15 |
| 300 | 0.84 |
| 600 | 1.70 |
| 1200 | 3.40 |

Roughly linear. **~0.8 s per 300-residue structure.** Model load is about 1.5 s
once. 92 pairs at a few hundred residues each is on the order of a couple of
minutes.

Longest structure taken: **1200 residues**, in 3.40 s, no error. No length limit
is imposed by the adapter or by the model's code; cost grows about linearly
because the encoder works on 16-neighbour patches rather than full L x L
attention.

## Limitations — read before comparing to another tokenizer

1. **Vocabulary size is not comparable.** 4096 codes, one flat codebook. The
   Ensembits comparison is against a 3-level RVQ, and 3Di has 20 states. A
   per-residue "token flip" rate means something different at each vocabulary
   size; the chance level differs.
2. **No levels.** There is no L0/L1/L2 to sum, so an Ensembits-style
   `c0+c1+c2` has no ESM3 counterpart. The nearest thing is
   `||latent_a - latent_b||` or `||quantized_a - quantized_b||` in 128-D.
3. **Latent dimension is 128**, not whatever another tokenizer exposes.
   Distances in it are not on the same scale as another model's latent; compare
   ranks or standardise per model, not raw magnitudes.
4. **Input atoms differ from the other wrappers here.** This adapter gives the
   model real N, CA, C. Ensembits' own `esm3struct.py` wrapper rebuilds N and C
   from Cα by ideal geometry when they are absent. A number from this adapter
   is not comparable with a number from that wrapper.
5. **`residue_index` is None** (chain-order positions). For a chain with gaps,
   passing real residue numbers would move the tokens near the gap. This matters
   for the gapped chains the experiment 08 note flags (EF-Tu, PGK) and should be
   stated wherever those are scored.
6. **No decoder**, so no reconstruction RMSD and no decoder-anchored error bar.
7. **Training-set overlap is unknown and probably large.** 236 million protein
   structures, no held-out statement, and the 92 pairs are PDB entries. A
   same-state noise floor from this model is not a floor on unseen data.
8. **Determinism is only guaranteed under this exact build.** One thread, torch
   2.5.1, CPU, float32. Thread count and torch version can move the last bits of
   the latent, and a latent that sits near a Voronoi boundary can then flip its
   token. Re-run the self-test after any change to the environment.
9. `torch.cuda.amp.autocast` emits a `FutureWarning` on torch 2.5 from
   `vqvae.py:286`. Harmless, and not fixed, because the vendor file is not
   edited.
