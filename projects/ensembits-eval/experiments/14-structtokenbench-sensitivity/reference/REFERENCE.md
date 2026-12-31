# The reference harness: StructTokenBench's own pipeline on the 164 kept pairs

Part (a) of README gate **G1** — *the harness reproduces*. It runs the benchmark
authors' own code (repository `KatarinaYuan/StructTokenBench`, commit
`2681b240f6a1060291be654c743649d8bfa3985e`, vendored at
`projects/ensembits-eval/vendor/aminoaseed/src/src`, never edited) on the 74
fold-switching and 90 apo-holo pairs that their own filters keep, for their own
AminoAseed checkpoint and for ESM3, and records what their code produces. No
Ensembits representation, token, alignment score or correlation is computed,
read or referred to anywhere in this directory.

Run 2026-12-28 on this Mac (Darwin 24.6.0, Apple silicon), interpreter
`.venvs/ensembits-eval-aminoaseed/bin/python` (3.11.14), every stage as
`python -I`. Nothing was installed into it.

## The answer first

| tokenizer | split | protocol | n | reference ρ | published ρ (Table 3) | difference | within G1's 0.05? |
|---|---|---|---|---|---|---|---|
| AminoAseed | fold switching | discrete | 74 | **0.758904** | 0.7589 | **+0.000004** | yes |
| AminoAseed | apo-holo | discrete | 90 | **0.548323** | 0.5488 | **−0.000477** | yes |
| ESM3 | fold switching | discrete | 74 | **0.622629** | 0.6223 | **+0.000329** | yes |
| ESM3 | apo-holo | discrete | 90 | **0.509684** | 0.5097 | **−0.000016** | yes |
| AminoAseed | fold switching | continuous | 74 | 0.633884 | — | — | no published counterpart |
| AminoAseed | apo-holo | continuous | 90 | 0.516286 | — | — | no published counterpart |
| ESM3 | fold switching | continuous | 74 | 0.623843 | — | — | no published counterpart |
| ESM3 | apo-holo | continuous | 90 | 0.510606 | — | — | no published counterpart |

G1(a) **holds for both tokenizers on both splits**, by two to four orders of
magnitude: the largest difference is 0.00048 against a tolerance of 0.05.
Nothing was tuned to make this happen — these are the numbers the first and only
run produced, and no diagnostic variant was needed.

Pearson agrees as well, which the README does not gate but Table 3 also prints:

| tokenizer | split | reference PCC | published PCC | difference |
|---|---|---|---|---|
| AminoAseed | fold switching | 0.656076 | 0.6561 | −0.000024 |
| AminoAseed | apo-holo | 0.424721 | 0.4247 | +0.000021 |
| ESM3 | fold switching | 0.571429 | 0.5712 | +0.000229 |
| ESM3 | apo-holo | 0.397640 | 0.3976 | +0.000040 |

The continuous rows are **this experiment's own re-runs**, not published
anything: the benchmark's config sets `use_continuous: false`, so no published
number exists for the continuous latent of any tokenizer that owns a codebook
(`published/PUBLISHED_NOTES.md` §6). They are here because the Ensembits rows
`E-latent`, `E-RVQ2` and `E-RVQ3` go through the continuous protocol and need a
like-for-like partner that is not the published table.

**G3, the targets agree.** The TM-scores recomputed here with the authors'
`calculate_tm_rmsd_score` against the values in the authors' own released
splits, over every kept pair:

| split | n | max \|difference\| | mean \|difference\| | pairs over 1e-6 |
|---|---|---|---|---|
| fold switching | 74 | **1.372e-12** | 2.852e-14 | 0 |
| apo-holo | 90 | **6.661e-16** | 1.129e-16 | 0 |

That is float64 round-off in `tmtools`, not a disagreement. The kept set, its
order and every residue count were already shown identical to the authors'
released splits by the data stage (`DATA_NOTES.md` §3).

## The three scripts

All code is in `experiments/14-structtokenbench-sensitivity/reference/`; all
output is in `data/14-structtokenbench-sensitivity/reference/`, which is
git-ignored. `vendored.py` holds the paths, the import of the authors' modules
and the kept-pair list, and imports nothing outside the standard library itself.

### `build_chains.py` — the chains and the targets

```sh
.venvs/ensembits-eval-aminoaseed/bin/python -I reference/build_chains.py
```

| what it does | the authors' lines it runs or mirrors |
|---|---|
| loads chain 1 and chain 2 of every kept pair from `raw/rcsb_mmcif/<pdb_id>.cif` | **runs** `dataset/base.py:218-226` `BaseDataset.get_pdb_chain`, which calls `protein_chain.py:48-148` `WrappedProteinChain.from_cif` |
| the pair list, the `prot1`/`prot2` order, the kept set | `dataset/conformational_switch.py:65-83`, `104-106`, `147-172`, as recorded in `pairs_manifest.json` |
| the TM-score target | **runs** `util.py:121-128` `calculate_tm_rmsd_score` (`tmtools.tm_align` on the CA column of `atom37_positions`), combined as `conformational_switch.py:108-110`: `(tm_norm_chain1 + tm_norm_chain2) / 2`, and `-rmsd` |

Both of those are the authors' own functions, imported and called, not copied.
`get_pdb_chain` is called as an unbound function on a two-attribute stand-in
(`PDB_DATA_DIR`, `py_logger`); the dataset class is never constructed, because
`BaseDataset.__init__` would `torch.load(..., weights_only=False)` the authors'
pickled splits — an unrestricted unpickle of a downloaded file, which the data
stage deliberately avoided, and which would also substitute their cached chains
for the ones this stage is supposed to load itself.

Writes `chains.npz` (2.7 MB): one `(L, 3, 3) float32` array per chain, key
`<split>__<csv_index:03d>__<1|2>`, `split` ∈ {`fold_switching`, `apo_holo`},
`csv_index` the CSV row index the manifest calls `index`. The values are
`atom37_positions[:, [0, 1, 2], :]` — N, CA, C in Angstrom, in chain order,
exactly as the mmCIF gives them, with no normalisation and no re-centring.
Every coordinate of all 328 chains is finite (asserted; the data stage had
already found every kept chain backbone-complete). Chain lengths: 23 / 186 / 580
residues (min / median / max).

Writes `targets.json`: per split, per pair, `index`, `key1`, `key2`,
`tm_norm_chain1`, `tm_norm_chain2`, `tm_score`, `negrmsd_score`,
`authors_tm_score`, `abs_difference`, plus the per-split max, mean and
over-tolerance count above.

Fold-switching CSV index 2 (`1nqj.B` / `1nqd.A`) is not in the kept set — the
authors' code drops it unconditionally — so no TM-score is computed for it here
either, and `tm_align` is never handed the NaN CA that `DATA_NOTES.md` §4
identifies in that chain.

### `run_reference.py` — the tokenizers

```sh
.venvs/ensembits-eval-aminoaseed/bin/python -I reference/run_reference.py aminoaseed
.venvs/ensembits-eval-aminoaseed/bin/python -I reference/run_reference.py esm3
.venvs/ensembits-eval-aminoaseed/bin/python -I reference/run_reference.py device-check --tokenizer esm3
```

| what it does | the authors' lines it runs |
|---|---|
| builds the AminoAseed tokenizer | `tokenizer.py:323-374` `WrappedOurPretrainedTokenizer` (`__init__` at 325-344), with the `model_cfg` that `script/run_supervised_task.py:72-83` builds from `script/config/pretrain.yaml`'s `model` block (loaded with OmegaConf from the authors' own file, then given exactly those overrides) |
| builds the ESM3 tokenizer | `tokenizer.py:377-451` `WrappedESM3Tokenizer`, subclassed with only `__init__` replaced (deviation 2 below) |
| turns a chain into tokens / into a latent | **runs** `dataset/conformational_switch.py:175-214` `_get_item_structural_tokens`, once per pair per protocol, on a stand-in for the dataset object carrying `tokenizer`, `use_continuous`, `use_sequence=True` (`dataset/base.py:76-79` forces it), `filter_length=600` and `target_field="tm_score"` (`script/config/data/conformational_switch.yaml:5-6`), `PDB_DATA_DIR`, and a `data` list of the authors' own shape |
| the codebook | **runs** `wrapper.get_codebook_embedding()`: AminoAseed `model.quantizer.codebook.weight` (512 × 1024, the raw codebook, not the linear-projected one), ESM3 `tokenizer_encoder.codebook.embeddings` (4096 × 128) |

The AminoAseed configuration, for the record, is the README's own AminoAseed
command line: `quantizer_codebook_size=512`, `quantizer_codebook_embed_size=1024`,
`model_encoder_dout=1024`, `quantizer_use_linear_project=true`, plus the config
defaults `model_encoder_dmodel=1024`, `_nlayers=2`, `_vheads=128`, and
`freeze_codebook=True`, `_need_init=False` as `run_supervised_task.py` sets them.
`load_state_dict` is the wrapper's own, strict.

Writes `<tokenizer>.npz` with `<key>__tokens` (int64, `(L,)`, the
`use_continuous=False` output), `<key>__latent` (float32, `(L, D)`, the
`use_continuous=True` output), `__codebook` (float32, `(K, D)`) and `__meta__`
(JSON: commit, checkpoint SHA-256, package versions, device, wall time).
AminoAseed 303 MB, ESM3 40 MB; 328 chains each; token values span the whole
codebook range (0…511 and 0…4095) and no special token is emitted.

### `reference_scores.py` — the alignment scores and the correlations

```sh
.venvs/ensembits-eval-aminoaseed/bin/python -I reference/reference_scores.py
```

| what it does | the authors' lines it runs |
|---|---|
| the alignment score per pair | **runs** `model_module.py:315-382` `ZeroshotProximityModel` — `__init__` builds the discrete substitution matrix (L2-normalise the codebook, cast to float16, `embed @ embed.T`, × 100, `biotite` `Alphabet(range(K))` + `SubstitutionMatrix`), `forward` runs `align_optimal(seq1, seq2, matrix)[0].score` |
| the correlations | **runs** `util.py:102-119` `calculate_regression_metric` (torchmetrics `SpearmanCorrCoef`, `PearsonCorrCoef`, `R2Score`), over all the pairs of one split at once, which is what `model_module.py:517`'s epoch end recomputes at lines 585-591 |
| discrete vs continuous | `script/run_supervised_task.py:121`: `codebook_embedding=None if cfg.data.use_continuous else datamodule.get_codebook_embedding()` |

`model_module.py` imports cleanly in this interpreter once three unrelated
modules are stubbed (deviation 1), so `ZeroshotProximityModel` is **imported,
not copied**. For provenance: SHA-256 of `inspect.getsource(ZeroshotProximityModel)`
is `8a27d715b237e16fb76a39a1a87157ad2112b1b42974a5eb3374259397e8f888`; of the
whole vendored `model_module.py`,
`0a60611aa4847cdeaacf8e544b50d9a7fcbb2d6d3c658cbae905f164a6cefdd5`; of
`util.py`, `0ec51f914594f30893c471766ac816fb8f4ced46bcdb5a6e2079953e42e96675`.

Writes `reference_scores.json`:
`{tokenizer: {protocol: {split: {n, rho, pearson, scores, pair_indices, seconds}}}}`,
plus the published values, the G1 verdict per tokenizer and split, versions and
timings.

## Every deviation from the authors' path

1. **Three modules are stubbed in `sys.modules` before the import.** `deepspeed`
   (a training-only import of `util.py`, `model_module.py` and `vqvae_model.py`),
   `tape` (`model_module.py:25`, the sequence baselines) and `sequence_models`
   (`tokenizer.py:31-33`, MIF's loader — the only tokenizer import that is *not*
   wrapped in a try/except, so `import tokenizer` fails without it). None is on
   the sensitivity path; experiment 09's `adapter_aminoaseed.py` stubs
   `deepspeed` for the same reason. In addition, a `dataset` package object with
   its `__path__` set is placed in `sys.modules` so that `import dataset.base`
   loads the authors' `dataset/base.py` verbatim without running
   `dataset/__init__.py`, which imports all ten dataset classes and several
   packages that are not installed. Nothing in `vendor/` is edited.

2. **`WrappedESM3Tokenizer.__init__` is replaced; the rest of the class is the
   authors'.** Theirs calls `ESM3_structure_encoder_v0` (which resolves the
   weights through `huggingface_hub`), `ESM3_structure_decoder_v0` (a 1.2 GB file
   that `encode_structure` never touches) and `ESM3.from_pretrained("esm3_sm_open_v1")`
   (the whole gated 1.4 B-parameter model) *only to read three special token ids*.
   Here, as a subclass so `encode_structure`, `hijack_continuous_reprs` and
   `get_codebook_embedding` stay theirs: the encoder is built with the same
   constructor `esm/pretrained.py:30-40` uses
   (`StructureTokenEncoder(d_model=1024, n_heads=1, v_heads=128, n_layers=2, d_out=128, n_codes=4096)`)
   and loaded from the local `esm3_structure_encoder_v0.pth`; the decoder is not
   built; and the ids come from `esm.tokenization.structure_tokenizer.StructureTokenizer()`,
   which is **the very object** `get_esm3_model_tokenizers(ESM3_OPEN_SMALL)` puts
   in `ESM3.tokenizers.structure` (`esm/tokenization/__init__.py:41`), so pad =
   4099, bos = 4098, eos = 4097 are identical to what the gated download would
   have given, not an approximation. **No download was made.** The three ids are
   in any case never read on this path: no padding happens here (deviation 4) and
   the encoder emits no special token.

3. **AminoAseed's checkpoint is loaded with `weights_only=True`.** The wrapper's
   `torch.load(pretrained_ckpt_path, map_location=device)` takes torch 2.5's
   default `weights_only=False`, i.e. an unrestricted unpickle of a 561 MB
   downloaded file. `torch.load` is wrapped for the duration of the wrapper's
   `__init__` to force `weights_only=True`, with `builtins.set` allowlisted
   (DeepSpeed stores `buffer_names` as a set); the load succeeded and
   `load_state_dict` is the wrapper's own, so the tensors are the same ones.
   Same choice, same reason, as experiment 09's adapter. The file's SHA-256 is
   checked against the pin before the load.

4. **The batch handed to `ZeroshotProximityModel.forward` is ragged, not
   padded.** `forward` reads only `.shape[0]` and `[i]` off its inputs, so a list
   subclass with a `shape` property lets a whole split go through in one call
   with no padding at all, and the metric is then computed over all its pairs —
   which is exactly what the authors' `_valid_or_test_epoch_end` recomputes from
   the concatenated per-batch outputs. For the **discrete** protocol this is
   bit-for-bit equivalent, because `forward` drops every token
   `>= real_num_tokens` and the pad token is `codebook_size + 3`. For the
   **continuous** protocol it is *not* equivalent, and the ragged form is the
   only defensible one — see the next section.

5. **CPU, not MPS, and not by choice.** Both wrappers reach
   `WrappedProteinChain.to_structure_encoder_inputs` → `normalize_coordinates` →
   `esm.utils.misc.fp32_autocast_context`, which raises
   `ValueError: Unsupported device type: mps` for anything that is not `cpu` or
   `cuda` (`esm/utils/misc.py:197`). `run_reference.py device-check` reports this
   for both tokenizers; the model itself builds on MPS, the first chain does not
   get through. So no device comparison of the tokens was possible, and none is
   needed: there is no second device this code runs on. The tokens are therefore
   not device-dependent in any way this harness could exercise.

6. **The data stage's one hoisted loop is *not* inherited.** `tools/load_check.py`
   re-implemented `from_cif` and hoisted the per-residue recomputation of
   `protein_chain.py:116` out of the loop. This stage re-implements nothing: it
   calls `from_cif` itself, so that line runs as written. Listed here only so the
   two stages' deviation lists can be read side by side.

7. **`PDB_DATA_DIR` is a directory holding a `mmcif_files` symlink.**
   `get_pdb_chain` joins `mmcif_files/{pdb_id}.cif` onto it, so
   `reference/pdb_data/mmcif_files` is symlinked to `raw/rcsb_mmcif` rather than
   copying 599 MB. (The README's own command line passes
   `data.pdb_data_dir=.../pdb_data/mmcif_files/`, which with that join would look
   for `mmcif_files/mmcif_files/<id>.cif`; the code's expectation is what is
   followed here.)

Nothing else differs. In particular: the gap penalty is biotite's default −10
with terminal gaps penalised and `max_number=1000`, because the authors pass
`align_optimal` three arguments and nothing else; the score is the raw optimal
alignment score with no length normalisation; the substitution matrix is built
from float16 cosines × 100; `use_sequence` is True; `filter_length` is 600;
`truncation_length` is 5000 (so nothing is truncated); `residue_index` is the
PDB numbering the authors' loader reads, not `arange(L)`; and coordinates go
through `normalize_coordinates` as `to_structure_encoder_inputs` does.

## Three things found in the authors' code on the way

Observations, not changes. Nothing below was altered, and the numbers in the
table above are from the authors' path exactly as it stands.

* **The substitution matrix is floored after all.** `PUBLISHED_NOTES.md` §8 and
  README note that the paper writes `⌊100·cos⌋` while the code does not floor.
  It does, one level down: `biotite`'s `SubstitutionMatrix.__init__` ends in
  `score_matrix.astype(np.int32)` (`biotite/sequence/align/matrix.py:145`), which
  truncates toward zero. Measured on these codebooks, the largest discarded
  fraction is 0.9995 and the matrix ends up with **29 distinct integer values
  for AminoAseed** (range −13…100) and **193 for ESM3** (range −92…100). So the
  paper's `⌊·⌋` is right for the non-negative entries and the code's effective
  matrix is integer; a floored-variant diagnostic was therefore never needed.
* **The continuous path would be contaminated by padding in a real batch.**
  `util.pad_structures` fills the padding of an `[L, dim]` representation with
  the scalar `pad_token_id` (517 for AminoAseed, 4099 for ESM3) and the
  continuous branch of `forward` applies no mask, so in a padded batch every
  chain shorter than the longest one in its own batch acquires extra "residues"
  whose latent is a constant vector, and the alignment score then depends on how
  the shuffle happened to group the pairs. No published number depends on this —
  every codebook-owning row in Table 3 is discrete — but it is why deviation 4
  is a correction and not a liberty.
* **The alignment is not slow here.** The concern that a tie-rich discrete
  alphabet would make `align_optimal` with `max_number=1000` expensive did not
  materialise: all eight (tokenizer × protocol × split) alignments together take
  **1.1 s** for 656 pairwise alignments, the slowest split being AminoAseed
  discrete fold-switching at 0.30 s for 74 pairs. There are no ties at all in
  the resulting scores: all 74 and all 90 raw alignment scores are distinct, for
  both tokenizers and both protocols.

## Why the two residual differences are not zero

Two of the four published cells are reproduced to the last printed digit
(AminoAseed fold switching, ESM3 apo-holo); the other two differ in the fourth
decimal. Since ρ over untied ranks is `1 − 6Σd²/(n(n²−1))` — verified here: the
closed form equals torchmetrics' value to six decimals for all four cells — the
differences can be stated as a displacement of the ranking:

| cell | Σd² here | Σd² implied by the published ρ | difference |
|---|---|---|---|
| AminoAseed, fold switching (n=74) | 16 280 | 16 280 | −0.3 (below the printed precision) |
| AminoAseed, apo-holo (n=90) | 54 872 | 54 930 | **+58.0** |
| ESM3, fold switching (n=74) | 25 482 | 25 460 | **−22.2** |
| ESM3, apo-holo (n=90) | 59 566 | 59 568 | +1.9 (below the printed precision) |

58 out of 54 872 is 0.11 %: about one pair of 90 sitting some five rank places
away from where the published run put it. There are no tied scores, so this is
not a tie-breaking artefact; it is one or two alignment scores differing a
little, which the Pearson cells (identical to the printed four digits in all four
cases) say cannot be large. The plausible causes are the ones this harness cannot
close: today's RCSB mmCIF against the 2025 OpenFold snapshot for one entry, and
float32 round-off in an encoder running on a different CPU. **It was not chased
and nothing was tuned**: G1's tolerance is 0.05 and the gap is 0.0005.

## Versions, hashes and wall times

| | |
|---|---|
| repository | `KatarinaYuan/StructTokenBench`, commit `2681b240f6a1060291be654c743649d8bfa3985e` (`git rev-parse HEAD` of the vendored checkout agrees) |
| AminoAseed checkpoint | `data/09-arxiv-closure/weights/aminoaseed/mp_rank_00_model_states.pt`, SHA-256 `d64b93eeca0899f3c9a901b394e3e00ea262b5d0f9442627ade5aebbe5063e34` (matches the pin) |
| ESM3 encoder weights | `data/09-arxiv-closure/weights/esm3/esm3_structure_encoder_v0.pth`, SHA-256 `467acbaee703ba3ccde6e75241a912a316952e5ff071355f85c1d33c68704f40` (matches experiment 09's record) |
| python | 3.11.14 |
| torch | 2.5.1 |
| numpy | 1.26.4 |
| biotite | 0.41.2 |
| tmtools | 0.2.0 |
| torchmetrics | 1.9.0 |
| esm | 3.1.1 |
| omegaconf | 2.3.0 |
| scipy | 1.17.1 |
| pandas | 3.0.6 |
| biopython | 1.89 |
| device | cpu (see deviation 5) |

Wall times, measured:

| stage | seconds |
|---|---|
| `build_chains.py`: 328 chain loads with the authors' loader | 30.0 |
| `build_chains.py`: 164 `tm_align` calls | 7.5 |
| `run_reference.py aminoaseed`: build the model | 1.0 |
| `run_reference.py aminoaseed`: 328 chains, `use_continuous=False` | 184.7 |
| `run_reference.py aminoaseed`: 328 chains, `use_continuous=True` | 190.5 |
| `run_reference.py esm3`: build the encoder | 0.1 |
| `run_reference.py esm3`: 328 chains, `use_continuous=False` | 194.6 |
| `run_reference.py esm3`: 328 chains, `use_continuous=True` | 194.4 |
| `reference_scores.py`: all 8 (tokenizer × protocol × split) alignments + metrics | 1.1 (4.9 including import and I/O) |

The two protocols are two separate passes over the 328 chains, because
`_get_item_structural_tokens` is called once per protocol as the authors' data
module calls it; the encoder forward is the cost and it is paid twice.

## Files

| path | what |
|---|---|
| `reference/vendored.py` | the authors' modules, the paths, the kept-pair list, the stubs (deviation 1) |
| `reference/build_chains.py` | the chains and the TM-score targets |
| `reference/run_reference.py` | the two tokenizers, both protocols, and `device-check` |
| `reference/reference_scores.py` | the authors' `ZeroshotProximityModel` and metric |
| `reference/REFERENCE.md` | this page |
| `data/.../reference/chains.npz` | 328 × `(L, 3, 3)` float32 N/CA/C, 2.7 MB |
| `data/.../reference/targets.json` | the recomputed targets and the G3 comparison |
| `data/.../reference/aminoaseed.npz` | tokens, latents, codebook, meta — 303 MB |
| `data/.../reference/esm3.npz` | tokens, latents, codebook, meta — 40 MB |
| `data/.../reference/reference_scores.json` | ρ, PCC, the per-pair scores, the G1 verdict |
| `data/.../reference/pdb_data/mmcif_files` | a symlink to `raw/rcsb_mmcif` (deviation 7) |

Third-party imports in these four files: `numpy`, `torch`, `omegaconf`, and
`esm` (`StructureTokenEncoder` and `StructureTokenizer`, for deviation 2 only).
`scipy` appears nowhere in them — it was used once, interactively, for the
closed-form Spearman check quoted above. Then the authors' own
`protein_chain`, `util`, `tokenizer`,
`model_module`, `dataset.base` and `dataset.conformational_switch`, which pull in
`biotite`, `tmtools`, `torchmetrics`, `esm`, `pandas`, `biopython`, `hydra`,
`transformers`, `pytorch_lightning`, `safetensors` and `scikit-learn` themselves.
