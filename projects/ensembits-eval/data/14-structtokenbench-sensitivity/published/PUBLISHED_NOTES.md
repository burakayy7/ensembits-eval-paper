# Published StructTokenBench sensitivity results

Everything on this page was read out of a primary source that is named beside
it. Nothing here comes from memory or from a secondary source. Where a number
exists only in one version of the paper, the version is said. Machine-readable
twin: `published_sensitivity.json` in this directory.

Transcribed 2026-12-28 for experiment 14 of `ensembits-eval`. This directory is
git-ignored.

## The paper

Xinyu Yuan, Zichen Wang, Marcus D. Collins, Huzefa Rangwala,
*Protein Structure Tokenization: Benchmarking and New Recipe*.

| source | what | retrieved (UTC) | sha256 of the file read |
|---|---|---|---|
| `https://arxiv.org/pdf/2503.00089v1` | arXiv v1, 25 pp, submitted 2025-02-28 15:14:33 UTC | 2026-12-28T22:51:36Z | `c43961382ab7e414e24daf34fe7566df4a9e05b216a954b8e7b34f371a1be34c` |
| `https://arxiv.org/pdf/2503.00089v2` | arXiv v2, 26 pp, submitted 2025-06-24 18:54:25 UTC | 2026-12-28T22:51:31Z | `815e87d272de726a28c8cae0a14d0e938f50007b93149cd71f79cdea06be9e07` |
| `https://raw.githubusercontent.com/mlresearch/v267/main/assets/yuan25i/yuan25i.pdf` | PMLR v267 camera-ready (ICML 2025), PMLR 267:73645-73670, 26 pp | 2026-12-28T22:51:52Z | `59a72fa1a38253ac15817e5381ab271fc7210a11bead0c2b3b4e5a4136d2e1c6` |
| `https://arxiv.org/html/2503.00089v1` and `v2` | the LaTeXML HTML renderings | 2026-12-28T22:51 | — |
| `https://proceedings.mlr.press/v267/yuan25i.html` | PMLR landing page (abstract, BibTeX) | 2026-12-28T22:51:48Z | — |
| `vendor/aminoaseed/src/README.md` and `src/` | the released code, vendored in this repo | 2026-12-28T22:50-22:53 | — |

Two retrieval notes. `https://proceedings.mlr.press/v267/yuan25i/yuan25i.pdf`
returns **404**; the landing page's real PDF link is the `raw.githubusercontent.com`
one above. And the image the README embeds,
`vendor/aminoaseed/src/asset/main_method_structtokenbench_table.png`, is **Table 1**
(the overview of the four perspectives) in spite of its filename — it holds no
result values. It was read directly and is perfectly legible; its sensitivity row
reads `Sensitivity | Structural Similarity Consistency | PCC, Spearman's rho |
Fold Switching, Apo Holo`.

## 1. The published numbers

### Table 3 — the main sensitivity table (TM-score)

> **Table 3: Sensitivity evaluation on conformational proteins. The relative
> performance difference v.s. ESM3 is included.**

arXiv v2 PDF **p. 8**; arXiv v1 PDF **p. 8**; PMLR PDF **p. 8**. The table is
**identical in all three versions** — only the caption punctuation differs
(`Table 3.` in v1, `Table 3:` in v2 and PMLR). Values below are exactly as
printed.

| Model | Apo Holo PCC% | Apo Holo Spearman's ρ% | Fold Switching PCC% | Fold Switching Spearman's ρ% |
|---|---|---|---|---|
| ProteinMPNN | 35.80 | 45.22 | 51.46 | 55.91 |
| MIF | 35.82 | 43.55 | 54.48 | 59.27 |
| FoldSeek | 34.79 | 43.03 | 51.88 | 56.54 |
| ProTokens | 43.32 | 54.05 | 61.20 | 65.90 |
| ESM3 | 39.76 | 50.97 | 57.12 | 62.23 |
| VanillaVQ *(v.s. ESM3)* | 39.62 (−0.35%) | 50.61 (−0.71%) | 56.51 (−1.07%) | 61.51 (−1.16%) |
| AminoAseed *(v.s. ESM3)* | 42.47 (+6.82%) | 54.88 (+7.67%) | 65.61 (+14.86%) | 75.89 (+21.95%) |

### Table 12 — two baselines added after review (v2 and PMLR only)

> **Table 12: Sensitivity evaluation on conformational proteins for two
> additional baselines.**

arXiv v2 PDF **p. 26**; PMLR PDF **p. 26**. **Not present in v1** — v1 stops at
Table 10 and has no App. F.6.

| Model | Apo Holo PCC% | Apo Holo Spearman's ρ% | Fold Switching PCC% | Fold Switching Spearman's ρ% |
|---|---|---|---|---|
| AIDO.st | 43.02 | 54.25 | 61.59 | 66.11 |
| Cheap | 33.38 | 40.20 | 48.34 | 52.51 |

### Table 10 — the same evaluation against negative RMSD, not TM-score

> **Table 10: Sensitivity evaluation on conformational proteins, with conformer
> structural similarity measured by the negative RMSD instead of the TM-score
> used in Tab. 3.**

arXiv v2 PDF **p. 22**; arXiv v1 PDF **p. 21**; PMLR PDF **p. 22**. Identical in
all three. **This is not the benchmark's headline metric** and must not be mixed
with Table 3. Note the units problem: the headers say `PCC%` and `Spearman's ρ%`
but the values are on a 0–1 scale.

| Model | Apo Holo PCC% | Apo Holo Spearman's ρ% | Fold Switching PCC% | Fold Switching Spearman's ρ% |
|---|---|---|---|---|
| ProteinMPNN | -0.003 | 0.0643 | 0.0057 | 0.0504 |
| MIF | 0.0033 | 0.0517 | 0.0442 | 0.0878 |
| FoldSeek | -0.0112 | 0.0407 | 0.0073 | 0.0475 |
| ProTokens | 0.0807 | 0.1569 | 0.1022 | 0.1161 |
| ESM3 | -0.0442 | 0.133 | 0.0944 | 0.1252 |
| VanillaVQ | 0.0479 | 0.1247 | 0.0715 | 0.1080 |
| AminoAseed | 0.1207 | 0.2076 | 0.2737 | 0.3172 |

The paper's comment on it (App. F.2, v2 p. 22):

> "Using TM-score instead of the negative RMSD as structural similarity. We also
> used the negative value of RMSD as a structural similarity measure, and
> summarized the results in Tab. 10. Compared to using TM-score in Tab. 3, the
> correlation values for RMSD presented across all methods are significantly
> lower. [...] This comparison proves TM-score more suitable for assessing
> structural similarity in our StructTokenBench for sensitivity perspective
> evaluation."

That is **the complete set of published sensitivity numbers.** Nine tokenizers
in total: ProteinMPNN, MIF, FoldSeek, ProTokens, ESM3, VanillaVQ, AminoAseed
(Table 3), plus AIDO.st and Cheap (Table 12, v2/PMLR only). There is no
sensitivity number anywhere for ProstT5, SaProt, ProSST, FoldToken or Bio2Tokens
— those are mentioned only in the related-work section.

## 2. What the quantity is

### Section 3.2 Sensitivity (v2 p. 4; identical in v1 and PMLR), verbatim

> "Proteins are inherently flexible, adopting distinct conformations influenced
> by their environment. While these conformations may appear globally similar,
> they often exhibit key local structural variations that enable diverse
> biological functions (Chakravarty & Porter, 2022). Thus, PST methods must be
> sensitive to detect subtle conformational changes.
>
> To benchmark PST sensitivity, we examine the correlation between PST-extracted
> structural representation similarity and the topological similarity between
> conformations, measured using TM-score (Zhang & Skolnick, 2005). As shown in
> Fig. 1(e), PSTs encode each conformation into structural representations. Given
> that conformations may vary in length, the representation similarity is computed
> via dynamic programming alignment (details in App. D.1). The correlation
> reflects the sensitivity of PSTs in capturing subtle differences in related
> protein structures."

### Section 3.6 Metrics (v2 p. 5), the sensitivity clause, verbatim

> "(2) Sensitivity is evaluated with Pearson Correlation Coefficient (PCC) and
> Spearman's ρ to quantify the correlation"

So the published ρ is exactly the user's

    ρ = Spearman( representation similarity , TM-score )

taken **over all pairs in one split**, printed as a percentage (correlation ×
100). PCC is the same with Pearson.

### What "representation similarity" is — App. D.1 (v2 pp. 18–19), verbatim

> "To assess the similarity of the extracted structural tokens, we utilized
> Biotite (Kunzmann & Hamacher, 2018)'s "align_optimal()" function, which
> implements global alignment algorithms for pairwise sequence alignments using
> dynamic programming. The resultant alignment similarity is then used as the
> similarity for the structural tokens.
>
> This versatile function supports both global alignments using the
> Needleman-Wunsch algorithm (Likic, 2008) and local alignments via the
> Smith-Waterman algorithm (Ligowski & Rudnicki, 2009). It can align two
> "Sequence" objects with potentially different alphabets, requiring a
> "SubstitutionMatrix" object that contains two alphabets of lengths n or m,
> respectively, along with a similarity score matrix of shape (n,m). [...]
>
> For discrete structural tokens, both the two alphabets were derived from a
> learned codebook token vocabulary, and "SubstitutionMatrix" was defined using
> scaled cosine similarities between codebook vectors Q = {q_i}_{i=1}^{K}:
>
>     sim(i,j) = ⌊100 * cos(q_i, q_j)⌋,  1 ≤ i,j ≤ K.
>
> For continuous structural tokens, each token was considered as an element in
> the alphabet, creating two alphabets sized according to the lengths L1 and L2
> of the input protein structures. The similarity measure in the
> "SubstitutionMatrix" was computed similarly using the continuous latent
> representations {z_i}_{i=1}^{L1} and {ẑ_j}_{j=1}^{L2}:
>
>     sim(i,j) = ⌊100 * cos(z_i, ẑ_j)⌋,  1 ≤ i ≤ L1, 1 ≤ j ≤ L2."

So: **discrete** → a K×K substitution matrix of floored, 100-scaled codebook
cosines, Needleman–Wunsch global alignment of the two token strings.
**Continuous** → every residue is its own alphabet symbol, the substitution
matrix is the (L1+L2)×(L1+L2) block matrix holding the cross-protein residue
cosines, same Needleman–Wunsch.

### A conflicting sentence in the appendix glossary (v2 p. 17), verbatim

> "Sensitivity Metrics. Given a pair of protein conformations, structural
> similarity is measured using TM-score or the negative value of RMSD (see App.
> F.2). Sensitivity performance is then assessed by examining the correlation
> between the cosine similarity of structural representations extracted by PSTs
> and the structural similarity of input protein conformations. This correlation
> is measured using PCC and Spearman's ρ."

This says *cosine similarity*; Sec. 3.2 and App. D.1 say *alignment score built
from cosines*. The code settles it — see §5.

## 3. How many pairs

### App. A.1.2 Sensitivity Evaluation (v2 p. 13), verbatim

> "• **Fold Switching** (Chakravarty & Porter, 2022) includes **74 pairs** of
> fold-switching proteins, which contain regions capable of adopting distinct
> stable secondary and tertiary structures under varying cellular conditions, or
> alternating between two stable folds at equilibrium. These protein pairs
> exhibits extremely high levels of sequence identity (mean 99%, and median
> 100%), yet display significantly different structures (mean TM-scores of 0.58,
> and median TM-scores 0.63). This provides a solid foundation for benchmarking
> sensitivity of PST methods to detect subtle yet critical structural variations,
> essential for understanding dynamic protein behaviors in varying biological
> contexts.
>
> • **Apo Holo** (Saldaño et al., 2022) provides a comprehensive dataset for
> studying ligand-induced conformational changes in proteins. It includes **90
> pairs**, each consisting of an apo conformer (unbound state) and its
> corresponding holo form (bound to a biological relevant ligand). This dataset
> spans a wide spectrum of conformational diversity, quantified by the pairwise
> global Cα-RMSD between their conformers, with values ranging from 0 to as much
> as 15. The extensive range offers a robust foundation for detailed evaluation of
> protein structural conformational changes."

Table 6, "Data size (i.e., the number of protein samples) for all datasets used
in StructTokenBench" (v2 p. 15), under the heading **No Split**:

| Dataset | size |
|---|---|
| Fold Switching | 74 |
| Apo Holo | 90 |
| CASP14 | 35 |
| CAMEO | 189 |

**The user's 74 / 90 is right.** But the effective N behind the published
correlations is smaller and is never printed — see §5.

## 4. Confidence intervals, seeds, uncertainty

**None, for any sensitivity number.** No confidence intervals, no standard
errors, no standard deviations, no error bars, no p-values, no repeated runs, in
Tables 3, 10 or 12, in Sec. 5.3, or in App. F.2. No difference test between two
tokenizers' correlations. The N entering each correlation is not printed next to
the correlation.

The only seed statement in the paper is about the **supervised** tasks, App. F.1
(v2 p. 21), verbatim:

> "Training was managed using an Adam optimizer with a cosine annealed learning
> rate schedule, selecting peak learning rates from the set {0.1, 0.01, 0.001,
> 1e−4, 5e−5, 1e−5, 5e−5, 1e−6}. [...] **All results reported were obtained using
> seed 1,234.**"

Since the sensitivity evaluation trains nothing (§6), it is deterministic given
fixed structures and fixed checkpoints, so a seed would not add much — but that
also means the published numbers carry no estimate of how much they would move
under resampling of the 74 or 90 pairs. If we want an uncertainty for our own
numbers, we have to construct it (bootstrap over pairs), and we will have nothing
published to compare that interval with.

## 5. The headline "12.83%", and whether it matches the table

### Sec. 5.3 Sensitivity Results (v2 p. 6; identical in v1 p. 6 and PMLR p. 6), verbatim

> "Tab. 3 shows that: (1) AminoAseed outperforms all models in Apo Holo and Fold
> Switching datasets, with an average relative gain of **+12.83%** over ESM3
> across all metrics; (2) ESM3 performs second best; (3) VanillaVQ slightly
> trails ESM3 by **-0.82%**; (4) IF-based PSTs underperform most VQ-VAE-based
> PSTs because their training objective biases them to predict identical sequence
> across varied conformational structures, reducing their differentiation
> capability."

### Abstract (v2 p. 1), verbatim

> "Compared to the leading VQ-VAE model ESM3, our method achieves an average of
> 6.31% performance improvement across 24 supervised tasks, with sensitivity and
> utilization rates increased by **12.83%** and 124.03%, respectively."

(PMLR's landing-page abstract has the same numbers but reads "the leading model
ESM3". The README's Overview carries the same 12.83% in a garbled sentence.)

### Does 12.83% follow from Table 3? Yes, exactly.

It is the unweighted mean of the four per-cell relative differences printed in
the AminoAseed row:

    mean(+6.82, +7.67, +14.86, +21.95) = 51.30 / 4 = 12.825 → 12.83

and each of those four is itself consistent with the two values it compares:

| cell | recomputed | printed |
|---|---|---|
| Apo Holo PCC | (42.47 − 39.76)/39.76 = +6.816% | +6.82% |
| Apo Holo Spearman | (54.88 − 50.97)/50.97 = +7.671% | +7.67% |
| Fold Switching PCC | (65.61 − 57.12)/57.12 = +14.864% | +14.86% |
| Fold Switching Spearman | (75.89 − 62.23)/62.23 = +21.951% | +21.95% |

The VanillaVQ −0.82% checks out the same way: mean(−0.35, −0.71, −1.07, −1.16)
= −3.29/4 = −0.8225 → −0.82%, with each cell matching
(−0.352, −0.706, −1.068, −1.157).

So **12.83% is a PCC-and-Spearman-mixed, both-splits average**, not a sensitivity
number on its own split. If we quote a comparable figure for Ensembits it has to
be built the same way, or said plainly to be built differently.

### One claim the table does not support

"AminoAseed outperforms **all models** in Apo Holo and Fold Switching" is not
true cell by cell: **ProTokens leads on Apo Holo PCC (43.32 vs 42.47)**, and once
the v2-only Table 12 is included **AIDO.st also leads there (43.02 vs 42.47)**.
AminoAseed does lead the other three cells, and by a long way on Fold Switching.
Worth keeping straight, because the natural question for Ensembits is "does it
beat the best published number on this split", and on Apo Holo PCC the best
published number is ProTokens' 43.32, not AminoAseed's 42.47.

The other two headline percentages are **not** sensitivity: 6.31% is downstream
effectiveness over 24 supervised task splits (Sec. 5.2, Tab. 2), and 124.03% is
the codebook utilization rate (Sec. 5.5, Tab. 4).

## 6. Zero-shot? And discrete vs continuous?

### Zero-shot

The paper **never writes "zero-shot", "training-free" or "no training"** — a grep
over the whole v2 PDF text finds the phrase nowhere outside an unrelated citation
title. But Sec. 3.2 describes nothing but a correlation, and the probing-layer
machinery (Sec. 3.1, App. F.1) is explicitly scoped to the supervised tasks.

The released code is explicit where the paper is silent. The sensitivity task is
launched with `test_only=true` (README, "Sensitivity → Structural Similarity
Consistency"), and it is implemented by a class literally named
`ZeroshotProximityModel` (`vendor/aminoaseed/src/src/model_module.py` line 315)
whose `forward()` returns a zero loss and only computes correlation metrics.
There are no trainable parameters.

**So: zero-shot in substance, by the code; the paper does not use the word.**

### `use_continuous`

`vendor/aminoaseed/src/src/script/config/data/conformational_switch.yaml`:

```yaml
target_field: "tm_score"
filter_length: 600
use_continuous: false
```

and `src/script/run_supervised_task.py` line 121:

```python
codebook_embedding=None if cfg.data.use_continuous else datamodule.get_codebook_embedding()
```

`ZeroshotProximityModel` branches on whether that is `None`: not-`None` →
codebook-cosine substitution matrix over the token alphabet; `None` → per-residue
continuous latents aligned on an (L1+L2) alphabet.

Because `use_continuous: false` for the sensitivity task, **every tokenizer that
owns a codebook was scored on its discrete tokens**:

| scored on | tokenizers |
|---|---|
| discrete tokens + codebook-cosine substitution matrix | FoldSeek (20×2 mini3di centroids), ProTokens (512×32), ESM3 (4096×128), VanillaVQ (512×1024), AminoAseed (512×1024), AIDO.st (512×384) |
| continuous per-residue latents (no codebook exists) | ProteinMPNN, MIF, Cheap — their `get_codebook_embedding()` returns `None` |

**There is no published continuous-latent sensitivity number for any
codebook-owning tokenizer.** The paper's discrete-vs-continuous ablation
(Sec. 5.6, Fig. 5, App. F.3, Fig. 10) covers the *supervised* tasks only. App. F.1,
verbatim:

> "Ablation experiment configurations for using continuous structural
> representations. For VQ-VAE-based PSTs, we used their encoder output as the
> corresponding continuous counterparts, substituting them with the discrete
> structural representations as the input for supervised tasks. All other training
> and evaluation settings were kept the same as those in "Downstream
> Effectiveness" benchmarking for a fair comparison. Notably, ProTokens was
> excluded because its released implementation did not grant access to its encoder
> output."

**Consequence for experiment 14:** the discrete Ensembits (L0 / full RVQ) number
has a like-for-like published counterpart in Table 3. The continuous Ensembits
latent does **not** — its only published neighbours are ProteinMPNN, MIF and
Cheap, which are continuous for a different reason (they have no codebook at
all), and they are the three *weakest* entries in the table. Saying "the
continuous latent beats ESM3" would be comparing a continuous representation
against a discrete one, which the published table does not license.

## 7. Codebook sizes and dimensions in the published tables

Table 4 (v2 p. 8) for the five main VQ models, Table 13 (v2 p. 26) for AIDO.st,
Table 9 "Model comparison" (v2 p. 21) for parameter counts and inputs. The
`d_model` column is the value the README's `dmodel_list` passes for each
tokenizer.

| Model | #Code (K) | Dim (D) | #Params | README d_model | Model Input |
|---|---|---|---|---|---|
| FoldSeek | 20 | 2 | 282 | 2 | Backbone Structure |
| ProTokens | 512 | 32 | 34M | 32 | Backbone Structure |
| ESM3 | 4096 | 128 | 30M | 128 | Backbone Structure |
| VanillaVQ | 512 | 1024 | 31M | 1024 | Backbone Structure |
| AminoAseed | 512 | 1024 | 31M | 1024 | Backbone Structure |
| AIDO.st | 512 | 384 | 275M | 384 | Backbone Structure |
| ProteinMPNN | — | — | 1.7M | 128 | Backbone Structure |
| MIF | — | — | 3.4M | 256 | Backbone Structure |
| Cheap | — | — | 96M | 64 | All-atom Structure & Sequence |

(The README's `dmodel_list` is `128 2 32 128 256 64 384` for
`esm3 foldseek protokens proteinmpnn mif cheapS1D64 aido`; AminoAseed/VanillaVQ
use `d_model=1024`. For the codebook models `d_model` equals D.)

## 8. Things that will bite a reproduction

Read from the released code, which is the only source for them — the paper says
none of this.

1. **The alignment score is raw, not length-normalised.** `align_optimal(seq1,
   seq2, matrix)[0].score`, no division by length, no explicit gap penalty passed
   (biotite's default applies, and the biotite version is not pinned). The score
   grows with chain length, so the correlation is over a quantity that mixes
   similarity with size. `src/model_module.py` lines 340–382.
2. **The TM-score target is an average of two.**
   `tm_score = (res.tm_norm_chain1 + res.tm_norm_chain2) / 2`, from
   `tmtools.tm_align` on Cα coordinates only.
   `src/dataset/conformational_switch.py`, `src/util.py:calculate_tm_rmsd_score`.
3. **The effective N is below 74.** The code unconditionally drops fold-switching
   pair index 2 — comment: `# special case: tm_align too slow, not sure why` —
   and drops any pair whose chain exceeds `filter_length: 600` residues or fails
   to load. So Fold Switching is at most 73 pairs and Apo Holo at most 90, and the
   realised counts appear nowhere in the paper.
4. **`Tab. 5` in the arXiv HTML means `Tab. 3`.** The LaTeXML renderings of both
   v1 and v2 mis-render the cross-references in Sec. 4.1, Sec. 5.3, Sec. 5.5 and
   the Table 10 caption as "Tab. 5"; one place reads "Tab. 5.3". The PDF numbering
   is the right one: Table 3 = sensitivity (TM-score), Table 4 = codebook
   utilization, Table 10 = sensitivity (negative RMSD), Table 12 = sensitivity for
   AIDO.st and Cheap. Anyone citing the HTML will cite the wrong table.
5. **Table 10's header says % and its values do not.** Values run −0.003 to
   0.3172 under a `PCC%` header. Same in all three versions.
6. **Sec. 3.2/App. D.1 and the appendix glossary disagree** on whether the
   x-variable is an alignment score or a cosine similarity (see §2). The code
   implements the alignment score.

## 9. Version differences

No sensitivity number changed between v1, v2 and the PMLR camera-ready. Table 3
is identical in content in all three. A full text diff of the v2 and PMLR PDFs
shows **no numeric differences at all** — the only differences are two-column
line-wrap artifacts in the title-page footnote block and the arXiv stamp.

What v2 adds over v1 (25 → 26 pages) is App. F.6 "More Baselines" with Tables 11,
12 and 13, i.e. the AIDO.st and Cheap rows. App. F.6 says so itself (v2 pp. 25–26):

> "As suggested by anonymous reviewers, we add two more baselines: AIDO.st (Zhang
> et al., 2024d) which is a VQ-VAE-based PST, and Cheap (Lu et al., 2024) which
> replaces the quantization step with a tanh layer to get continuous embeddings
> instead of discretized embeddings used in VQ-VAE. Specifically, AIDO.st takes
> backbone structures as input and is thus directly comparable to all results in
> the main text; while Cheap models all-atom structures and protein sequences as
> input, placing it outside this benchmark's primary focus."

and (v2 p. 26):

> "Cheap beats IF-based PSTs and AminoAseed on supervised tasks, but largely lags
> behind AminoAseed in sensitivity."

## 10. What could not be verified

- **The realised N behind each published correlation.** Only the dataset sizes 74
  and 90 are printed; the code's filters reduce them and the result is never
  reported.
- **Gap penalties.** Not in the paper; the code passes none, so biotite's defaults
  apply, but the biotite version used for the published runs is not pinned
  anywhere in the repo.
- **Whether the dropped fold-switching pair (`i == 2`) was also dropped for the
  published numbers.** The comment suggests yes; no run log is published.
- **Any continuous-latent sensitivity number for a codebook-owning tokenizer.**
  None exists in any version.

Nothing in this file is an estimate or a reconstruction. Every value above was
read from the source named next to it; everything derived (the 12.83% check, the
per-cell relative differences) is shown with its arithmetic so it can be checked.
