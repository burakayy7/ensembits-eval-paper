# StructTokenBench sensitivity data — what was fetched and what it is

Experiment 14 of `ensembits-eval`, data stage only. Fetched 2026-12-28.
This directory is git-ignored.

Nothing here runs a tokenizer, computes an alignment score, a TM-score or a
Spearman correlation. The one place TM-scores appear below they were read out of
a file the authors released, and they are labelled as theirs, not as ours.

The published results of the benchmark are transcribed separately, by another
agent, in `published/PUBLISHED_NOTES.md` and `published/published_sensitivity.json`
in this same directory. Where this page needs a statement from the paper it
quotes that page rather than re-deriving it.

## Summary of the counts

| split | csv rows | both chains load | after `i == 2` case | after `sanity_check` | after ProTokens patch | authors' own released split |
|---|---|---|---|---|---|---|
| `fold_switching_test` (`codnas.csv`) | **77** | 77 | 76 | **74** | 74 | **74** |
| `apo_holo_test` (`apo.csv`) | **90** | 90 | 90 | **90** | 90 | **90** |

The reproduction's kept set is **identical to the authors' own, as an ordered
list, for both splits**, and every residue count agrees with the authors' own
loaded chains (0 mismatches out of 164 pairs / 328 chain loads).

So the user's 74 / 90 is right, with one correction that matters for how the
numbers are described: **74 is the count *after* the code's filtering, not the
size of the distributed dataset.** `codnas.csv` ships 77 rows; three die inside
`load_all_structures`/`sanity_check`. `apo.csv` ships 90 and loses none.

## 1. Where the files came from

### The two sensitivity CSVs

The authors distribute the downstream datasets as a single Google Drive file,
named in `vendor/aminoaseed/src/README.md` (section "Download" → "Downstream
Datasets"):

```
gdown https://drive.google.com/uc?id=1wJ4dSNdMyuF0985ET4UuwViHgV-clF4K
unzip struct_token_bench_release_data_download.zip
```

That archive is **`struct_token_bench_release_data_download.zip`, 4 694 716 944
bytes (4.37 GiB)** — Drive's own interstitial reports "(4.4G)". It is the only
route: there is no Hugging Face copy (the API returns nothing for
`author=katarinayuan` beyond ProtST/scCello/PerturbDiff assets, and nothing at
all for `search=structtokenbench`, checked 2026-12-28), the GitHub repo
`KatarinaYuan/StructTokenBench` carries no CSV under `git ls-files`, and the
paper has no supplementary data file.

**The 4.37 GiB was not downloaded.** `drive.usercontent.google.com` honours HTTP
`Range` (`accept-ranges: bytes`, verified with a 206 for `bytes=0-1023`), so
`tools/zip_range_fetch.py` reads the ZIP64 end-of-central-directory from the tail
of the file, then the central directory (2 918 822 bytes at offset 4 691 798 024,
17 314 members), and then range-fetches only the members wanted, inflating and
checking each against its stored CRC-32 and uncompressed size. Total transferred:
about 11 MB of 4.37 GB. No login, no quota prompt, no virus-scan bypass — the
`confirm=t` parameter that Drive's own interstitial form submits is all that was
used.

The archive holds exactly eight members under `data/sensitivity/conformational/`:

| member (inside `struct_token_bench_release_data_download/`) | uncompressed | fetched |
|---|---|---|
| `data/sensitivity/conformational/codnas.csv` | 44 361 | yes |
| `data/sensitivity/conformational/apo.csv` | 47 324 | yes |
| `.../processed_structured_tm_score_fold_switching_test` | 21 967 112 | yes |
| `.../processed_structured_tm_score_apo_holo_test` | 25 240 304 | yes |
| `.../processed_structured_negrmsd_score_fold_switching_test` | 21 967 196 | no |
| `.../processed_structured_negrmsd_score_apo_holo_test` | 25 240 324 | no |
| the two directory entries | 0 | — |

The two `negrmsd_score` files were skipped: they are the same pairs with a
different `target_field`, and the `tm_score` copies already carry
`negrmsd_score` as a key.

| file on disk | bytes | sha256 |
|---|---|---|
| `raw/sensitivity_csv/codnas.csv` | 44 361 | `aba2fa4bd3f8dd29f8f3f169ed2bdfb0a77644434fa04d4a3c60fd3e8ca81f65` |
| `raw/sensitivity_csv/apo.csv` | 47 324 | `3a4ff369229f335864396f639e486f20b2da0f0d83c9b0ab944df8d61ae181c7` |
| `raw/processed_structured/processed_structured_tm_score_fold_switching_test` | 21 967 112 | `61fae344f04b0832772c7e28caf7cc9629e4cd52a52286929b3d7d1fe25e9f8f` |
| `raw/processed_structured/processed_structured_tm_score_apo_holo_test` | 25 240 304 | `968425bc8ff04803b55655c591656d0715c6c89c29c8e0e5cd2751eed1c2fe2c` |
| `raw/zip_index/central_directory.json` | 4.8 MB | `97707161050d8813480e329db68290d5da16ae6a6b3f63ceee4c5660c6b8ccbe` |

All retrieved 2026-12-28, 22:51–22:55 UTC, from
`https://drive.usercontent.google.com/download?id=1wJ4dSNdMyuF0985ET4UuwViHgV-clF4K&export=download&confirm=t`.

### The structures

`BaseDataset.get_pdb_chain` (`src/dataset/base.py:218-226`) loads
`<pdb_data_dir>/mmcif_files/{pdb_id}.cif` — one plain mmCIF per **entry**, the
chain selected after parsing. The README gets those from OpenFold's
`s3://openfold/pdb_mmcif.zip`; here each entry was fetched individually from RCSB
at `https://files.rcsb.org/download/<ID>.cif`.

- **325 distinct PDB entries** are named across the two CSVs (146 in `codnas.csv`,
  180 in `apo.csv`, overlapping in one: `1jfk`).
- **325/325 downloaded, 0 failures**, 599 127 176 bytes total, in
  `raw/rcsb_mmcif/`, 2026-12-28 22:56–23:00 UTC.
- Per-file URL, byte size and sha256 are in `raw/rcsb_download_log.json`.
  Digest of the whole set (sha256 over the sorted `"<entry> <sha256>\n"` lines):
  `84ea12fbc9d526847b289fece25e5bf1720e28d099ddb67ea9e670e18e2c6cfc`.
- No entry is obsolete or redirected: the README downloads `obsolete.dat` for the
  pre-training set, and the sensitivity loader never consults it. Today's RCSB
  copies reproduce the authors' residue counts exactly (next section), so the
  2025 OpenFold snapshot and today's RCSB agree for these 325 entries.

## 2. What is in the CSVs

Both files have 11 columns and the same shape. Read by
`process_data_from_scratch` (`src/dataset/conformational_switch.py:65-83`).

```
name,valid_alphas,seq,head,resolution,deposition_date,release_date,structure_method,seqres,seqlen,other   <- codnas.csv
name,valid_alphas,seq,head,resolution,deposition_date,release_date,structure_method,seqres,seqlen,holo    <- apo.csv
```

**The last column.** Line 70 is
`df.columns = df.columns.values.tolist()[:-1] + ["other"]`, i.e. *rename the last
column to `other` whatever it is called*. In `codnas.csv` it is already called
`other`; in `apo.csv` it is called **`holo`**. So the rename only does work for
the apo split, where it turns `holo` into `other`. The partner protein is
therefore: the other conformer of the fold-switching pair in `codnas.csv`, and
the **holo** (ligand-bound) form in `apo.csv` — meaning in `apo.csv` the `name`
column is the **apo** form and `other`/`holo` is the holo form. The code keeps
that order: `prot1` is the apo conformer, `prot2` the holo one.

**`name` and `other`** are `"<4-char pdb id>.<chain id>.pdb"` — e.g. `1k0n.A.pdb`,
`1rk4.B.pdb`. All 334 values in both files match that pattern. The code takes
`.split(".")[0]` and `[1]`, so the trailing `.pdb` is discarded; the filename
suffix is a leftover from per-chain PDB files and is **not** what gets loaded (the
loader wants `{pdb_id}.cif`). Chain ids are all one character:
`A B C D E F G H J K L M N P X Z` in `codnas.csv`, `1 A B C D E F H` in `apo.csv`
— note the numeric chain id `1`, which is a legal author chain id.

**`seq`, `seqres`, `seqlen`, `valid_alphas` all describe the `name` protein
only.** There is no column anywhere holding the partner's sequence.
- `seq` — the **resolved** residues of the `name` chain. `len(seq) ==
  valid_alphas` in every row of both files, and `seq` equals the sequence of the
  loaded `name` chain in 76/77 and 90/90 rows (the single exception is discussed
  in §4).
- `seqres` — the chain's **full SEQRES**, unobserved residues included.
  `seqlen == len(seqres)` in 77/77 and 90/90 rows.
- Consequently `seq == seqres` only when nothing is unresolved: 22/77 rows of
  `codnas.csv` and 74/90 of `apo.csv`.
- Both alphabets are the 20 standard letters only, no `X`/`B`/`Z`/`U`/`O`.
- `seqlen` runs 26–593 (`codnas.csv`) and 90–580 (`apo.csv`). **No row has
  `seqlen > 600`**, so nothing is filtered on `seqlen`; the 600 cutoff bites on
  the *loaded chain's* residue count instead (§3).

**A mislabelling in the authors' code, with no effect.** Lines 80-81 assign

```python
"prot1_seq": df.iloc[i]["seq"],
"prot2_seq": df.iloc[i]["seqres"]
```

`seqres` is prot1's SEQRES, not prot2's sequence. Measured: the loaded prot2
chain's sequence equals the value stored as `prot2_seq` in only **5/77**
fold-switching rows and **71/90** apo-holo rows (high in the apo split only
because an apo/holo pair is the same protein, so the two sequences coincide
whenever nothing is unresolved). `prot1_seq` and `prot2_seq` are written into
`self.data` and **never read again** anywhere in the repository (`grep` over
`src/`, excluding `baselines/`: the only readers of either key are these two
assignments), so the mislabelling changes no published number. It matters only as
a trap for anyone who reuses those keys.

**Other columns.** `head` (free-text molecule class), `resolution` (null for the
11 `codnas.csv` and 45 `apo.csv` rows that are NMR or otherwise unrefined),
`deposition_date`, `release_date`, `structure_method` (4 distinct values in
`codnas.csv`, 3 in `apo.csv`, including `solution nmr`). None of them is read by
the loader.

**Duplicates and degeneracies: none.** In both files, 0 duplicate rows, 0
duplicate `name`, 0 duplicate `(name, other)` pairs, 0 duplicate pairs even when
the order within a pair is ignored, and 0 self-pairs. 8 of the 77
fold-switching rows pair two chains of the *same* PDB entry; no apo-holo row
does. 0 rows have a missing `name` or `other`.

## 3. Reproducing the authors' filtering

`tools/load_check.py` re-implements the loading path without importing any of the
authors' package (it needs lightning/deepspeed). Each part names the lines it
mirrors, in the file itself; in brief:

| step | mirrors | effect here |
|---|---|---|
| build the pair list | `conformational_switch.py:65-83` | 77 / 90 rows |
| `WrappedProteinChain.from_cif` | `protein_chain.py:48-148` | biotite `CIFFile`+`convert.get_structure(model=1)`, `filter_amino_acids & ~hetero & chain_id ==`, falling back to `use_author_fields=False` when the chain id does not appear; residues via `bs.residue_iter`, letters via `Bio.Data.PDBData.protein_letters_3to1` (unknown → `X`), coordinates into esm's 37-atom frame (`MSE` selenium written into the `SD` column) |
| `get_pdb_chain` | `base.py:218-226` | bare `except:` → `None`, which kills the whole pair |
| hard-coded drop | `conformational_switch.py:104-106` | **1 fold-switching pair** |
| `sanity_check` | `conformational_switch.py:147-169`, with `filter_length: 600` from `config/data/conformational_switch.yaml:6` and `_get_selected_indices` → `np.arange(len(residue_index))` for `residue_range == [""]` (`base.py:306-313`) | **2 fold-switching pairs** |
| `patch_due_to_protokens` | `base.py:115-132`, `len_limit = 1024` | 0 |

One deliberate deviation: `protein_chain.py:116` recomputes
`chain = atom_array[atom_array.chain_id == chain_id]` inside the per-residue loop
and only asserts on it; it is hoisted out of the loop here. It cannot change a
result. (`assert all(sequence)` on line 136 is also a no-op in Python for any
string, empty one included — it can never fire.)

### What died, and why

**`fold_switching_test`, 77 → 74.**

| index | pair | residues | why it was dropped |
|---|---|---|---|
| 2 | `1nqj.B` vs `1nqd.A` | 115, 111 | hard-coded: `if self.split == "fold_switching_test" and i == 2` sets `prot1_pdb_id = None` and `continue`s, with the comment `# special case: tm_align too slow, not sure why` (`conformational_switch.py:104-106`) |
| 18 | `3o44.A` vs `1xez.A` | 581, **663** | `sanity_check`: prot2 exceeds `filter_length` 600 |
| 61 | `3j9c.A` vs `4h2a.A` | 423, **704** | `sanity_check`: prot2 exceeds `filter_length` 600 |

**`apo_holo_test`, 90 → 90.** Nothing is dropped. Every chain loads and the
longest is 580 residues.

Both chains loaded for all 167 rows; **no pair was lost to a load failure in
either split**, so `cnt_return_none` would have stayed 0 and the
`NONE_RETURN_LOAD_STRUCTURE` path (`conformational_switch.py:137-139`) never
fires. None of the 334 chain loads needed the `use_author_fields=False` fallback.

### Cross-check against the authors' own released splits

The archive ships the authors' own cached, already-filtered splits
(`processed_structured_tm_score_*`), written by `save_structured_data` after
`sanity_check`. They are `torch.save` archives; `tools/scan_pickle_globals.py`
first listed every class their pickles would import, **without executing them**
— only `numpy.core.multiarray._reconstruct` / `scalar`, `numpy.ndarray`,
`numpy.dtype`, `_codecs.encode` and the authors' own
`protein_chain.WrappedProteinChain`, and no torch storages at all — and
`tools/read_processed.py` then read them with a restricted unpickler that refuses
every other global and substitutes a local stub for `WrappedProteinChain`.
Nothing of theirs was imported or run.

They contain **74** and **90** entries, with keys
`prot{1,2}_pdb_id`, `prot{1,2}_chain_id`, `prot{1,2}_residue_range`,
`prot{1,2}_pdb_chain`, `prot{1,2}_seq`, `seqlen`, `tm_score`, `negrmsd_score`.

- The kept pairs match this reproduction **exactly, in the same order**, in both
  splits.
- Residue counts match for **every** kept chain: 0 mismatches over 164 pairs.
  That is the strongest available evidence that today's RCSB mmCIFs reproduce the
  authors' 2025 snapshot for these entries, and that the `from_cif` logic here is
  faithful.
- Their stored `tm_score` is `(tm_norm_chain1 + tm_norm_chain2) / 2`
  (`conformational_switch.py:108-109`), i.e. the mean of the two
  length-normalisations, **not** either one alone:

  | split | mean | median | min | max |
  |---|---|---|---|---|
  | fold switching (74) | 0.6609 | 0.7155 | 0.1851 | 0.9786 |
  | apo-holo (90) | 0.8094 | 0.8342 | 0.3212 | 0.9918 |

  These are *the authors' numbers, read out of their file*, carried into
  `pairs_manifest.json` as `authors_tm_score` / `authors_negrmsd_score` purely so
  a later stage can check its own `tm_align` against them. Nothing was recomputed.

## 4. Backbone completeness and the one broken chain

For the later tokenizer stage, which needs N/CA/C per residue:

> **Every residue of every chain in both kept splits has a complete N/CA/C
> backbone.** 164 pairs, 328 chains, zero gaps — nothing to pad, mask or
> interpolate.

The single exception in the raw data is, suggestively, the pair the authors
hard-coded out. `1nqj` chain B loads as 115 residues, of which only **114** have
N, CA and C. The missing one is the first, `res_id 894` (Asn): the mmCIF gives it
a backbone **C only — no N and no CA**. Its CA row therefore stays `NaN`.

`calculate_tm_rmsd_score` (`src/util.py:121-128`) feeds
`atom37_positions[..., 1, :]` — the CA column, NaN included — straight into
`tmtools.tm_align`. So the "`tm_align` too slow, not sure why" pair is the one
pair in the whole fold-switching split that hands `tm_align` a NaN coordinate.
That is a well-supported explanation for the hard-coded drop rather than a proven
one — no `tm_align` call was made here to confirm it — but it is the only
structural anomaly in the split, and it sits at exactly the dropped index.

The same residue explains the one sequence disagreement with the CSV:
`codnas.csv` row 2 has `valid_alphas = 114` and a 114-residue `seq` starting
`EKLKEK…`, while the loaded chain is 115 residues starting `NEKLKEK…`. The CSV
was built from a per-chain PDB file that excluded the CA-less residue; the mmCIF
loader keeps it. For every other row in both files the loaded `name` chain
matches `seq` character for character.

Residue counts of the loaded chains, for sizing a later run:

| split | all rows (min / median / max) | kept rows |
|---|---|---|
| fold switching | 23 / 204 / 704 | 23 / 200.5 / 552 |
| apo-holo | 90 / 176.5 / 580 | 90 / 176.5 / 580 |

## 5. Where the code and the paper disagree

1. **77 rows versus "74 pairs".** App. A.1.2 attributes 74 pairs to the
   fold-switching *dataset* (Chakravarty & Porter 2022) and Table 6 lists its
   "data size" as 74, while the distributed `codnas.csv` has **77** rows and the
   code reduces it to 74. The published 74 is the post-filter count. Nothing in
   the paper says a pair was dropped for speed or for length in the sensitivity
   evaluation — the only stated 600-residue cutoff is in App. F.1, about the
   *supervised* tasks. (Quotes and page numbers: `published/PUBLISHED_NOTES.md` §3.)
   This also settles an open question raised there: the effective N behind the
   published fold-switching correlation is exactly **74**, not "below 74", and
   behind the apo-holo correlation exactly **90**.
2. **A pair dropped with no mention.** `# special case: tm_align too slow, not
   sure why` removes `1nqj.B`/`1nqd.A` unconditionally. The paper says nothing
   about it, and nothing about `tm_align` cost at all.
3. **The TM-score statistics do not match.** App. A.1.2 says the fold-switching
   pairs have "mean TM-scores of 0.58, and median TM-scores 0.63". The authors'
   own released `tm_score` over the 74 kept pairs is **mean 0.6609, median
   0.7155**. Their stored value is the mean of the two normalisations; the paper
   does not say which normalisation its 0.58/0.63 uses, and the figures may come
   from the source dataset over a different set of pairs. **A later stage that
   recomputes TM-scores should expect ≈0.66/0.72 and should not read a mismatch
   with 0.58/0.63 as its own bug.**
4. **`codnas.csv` is named for CoDNaS; the paper never mentions CoDNaS.** It
   cites Chakravarty & Porter 2022 for the fold-switching pairs and Saldaño et
   al. 2022 for apo-holo. The CSV filename is the only place CoDNaS appears.
5. **Two logging bugs that hide the filtering.** `sanity_check`
   (`conformational_switch.py:167-172`) assigns `self.data = new_data` *before*
   logging `f"original {len(self.data)} entries are reduced to {len(new_data)}"`,
   so both numbers are the same and the log reads "74 … reduced to 74".
   `patch_due_to_protokens` (`base.py:130-132`) has the identical bug. Anyone
   reading the authors' logs would never see 77 → 76 → 74.
6. **`apo.csv`'s last column is `holo`, not `other`.** Only line 70's blind
   rename makes `getattr`-style access work for both files. Harmless, but it is
   why `apo.csv` and `codnas.csv` can share one code path.

## 6. What was not done

- **No tokenizer was run, no alignment score, no TM-score, no Spearman.** That is
  a later stage. `tmtools.tm_align` was never called.
- The two `negrmsd_score` processed files were not fetched (redundant, §1).
- The rest of the 4.37 GiB archive (CATH, functional, physicochemical/atlas,
  pretrain, structural, utility — 17 306 other members) was not fetched; the
  central directory listing of all 17 314 is kept in
  `raw/zip_index/central_directory.json` if another split is ever wanted.
- The model checkpoints (`codebook_512x1024-*.ckpt`, separate Drive folders) were
  not fetched. Experiment 09 already pins an AminoAseed checkpoint
  (`PROJECT.toml`, `paper/arxiv/tables/b_tok_setup.tex`: commit `2681b240f6`,
  checkpoint `d64b93eeca`); whether it is the one needed here was not checked.
- Nothing was verified about whether the 325 entries overlap Ensembits' training
  data. Several of these tokenizers train on the whole PDB.

## Files

| path | what |
|---|---|
| `raw/sensitivity_csv/` | the two CSVs, as distributed |
| `raw/processed_structured/` | the authors' own filtered splits, plus `authors_kept_pairs.json` (the per-pair summary read out of them) |
| `raw/rcsb_mmcif/` | 325 mmCIF entries, one per PDB id |
| `raw/rcsb_download_log.json` | URL, bytes and sha256 per entry |
| `raw/zip_index/central_directory.json` | all 17 314 archive members with offsets |
| `load_check.json`, `load_check.log` | the per-pair loading result and its stage counts |
| `pairs_manifest.json` | the machine-readable manifest (see below) |
| `tools/` | the scripts; none of them lives beside the downloaded data, and each was run with `python -I` |
| `published/` | the published-results transcription, written by a different agent |

`pairs_manifest.json` is keyed `splits.<split>.pairs[]`, each entry
`{index, chain1: {pdb_id, chain_id, residues, residues_complete_backbone,
residues_with_ca, residues_finite_ncac, sequence_length, used_author_fields,
passes_filter_length_600, load_error, matches_csv_seq, matches_csv_seqres},
chain2: {...}, csv_seqlen, kept_by_authors_code, reason_if_dropped,
authors_tm_score, authors_negrmsd_score}`, with `stage_counts`,
`authors_released_split_size` and `kept_set_identical_to_authors` per split.
`index` is the row's position in the CSV, which is also the `i` the authors'
hard-coded special case refers to.

Interpreter for everything above:
`/Users/burakayyorgun/Documents/gitclones/simulations/.venvs/ensembits-eval-aminoaseed/bin/python`
(3.11.14, pandas 3.0.6, biotite 0.41.2, esm 3.1.1). Nothing was installed into
it. The vendored benchmark code was read, never edited and never imported.
