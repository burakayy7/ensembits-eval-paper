# The six blog figures, as vector PDFs

`h_*.pdf` in this directory are the six hand-drawn figures from the tech blog, converted for the
paper. This file records where each came from, what was changed, and the stored result file behind
every number in it.

Two scripts under `../scripts/gen/figs_blog/` do the work. They are in a subfolder on purpose: `scripts/gen_all.py`
runs every `gen_*.py` directly inside `../scripts/gen/`, and these two are not part of that build.

```sh
# trace every printed and plotted number back to a stored result file
.venvs/ensembits-eval/bin/python -I paper/arxiv/scripts/gen/figs_blog/verify_blog_figures.py

# rebuild the six PDFs from the blog SVGs
.venvs/ensembits-eval/bin/python -I paper/arxiv/scripts/gen/figs_blog/build_blog_figures.py
```

The verifier makes **129 comparisons across the six figures and all 129 match.** Nothing in these
figures disagrees with the paper's final stored results.

## How the PDFs were made

No generator for these SVGs exists in either repository. They were hand-written and committed as
assets to the blog repo (`72d483d`, `563c0a3`); the repo's own `a91be75` ("figure SVGs are
reproducible") is about the matplotlib figures in `results/`, not these. So each PDF was made by
copying the SVG to a scratch directory, editing the copy, and converting it:

1. the baked-in **title** and **subtitle** (the first two `<text>` elements) are deleted, so the
   LaTeX caption carries them;
2. the `<title>`/`<desc>` accessibility metadata are deleted — they name "Experiment 04" and
   "Experiment 06", and `rsvg-convert` can carry them into the PDF;
3. the remaining artwork is lifted into the freed space and the viewBox shortened, so there is no
   white band where the header was;
4. `rsvg-convert -f pdf` writes the PDF. Text stays text (checked with `pdftotext`).

**The blog repo is never written to.** The edited copies are in
`/private/tmp/claude-501/s/756533073674/scratchpad/blogfigs/`, which is temporary; re-run
`build_blog_figures.py` to recreate them.

### Fonts: two things to know before submitting

`pdffonts` on every one of the six reports the main face as **embedded and subsetted**, plus one or
more rows reading `[none]  Type 3  Custom  ... emb no`. Both deserve a sentence.

* **The Type 3 `[none]` rows are the space character, and they are harmless.** cairo (which backs
  `rsvg-convert`) emits spaces as a Type 3 font with `FontBBox [0 0 0 0]`, one character, width
  0.2778 em and an empty resource dictionary. It draws nothing and only advances the pen. Converting
  the same text with the spaces removed produces no Type 3 font at all, which is the proof. A Type 3
  font is self-contained by definition — the glyph procedures live in the PDF — so nothing is
  actually missing, even though `pdffonts` prints `no` in its `emb` column. arXiv's Type 3 warning
  is aimed at bitmap fonts from old dvips, not at this.
* **The text face is macOS Helvetica, not the DejaVu Sans the other figures use.** The SVGs ask for
  `system-ui`, and `rsvg-convert` on this Mac resolves fonts through CoreText, which **ignores
  `FONTCONFIG_FILE`** (verified: byte-identical output with and without it). It therefore cannot see
  matplotlib's bundled DejaVu, and falls back to Helvetica. `build_blog_figures.py` already rewrites
  `font-family` to `DejaVu Sans`; that will take effect by itself on any machine whose renderer uses
  fontconfig, or if DejaVu is ever installed system-wide here. Nothing was installed to force it.

  This is a cosmetic mismatch with `b_*.pdf` / `c_*.pdf`, which embed `DejaVuSans`. If you want the
  six to match the rest of the paper exactly, the fix is to redraw them with matplotlib from the
  stored files — every number is already traced below, so that is mechanical. I did not do it
  unasked, because it would mean reworking six figures whose design you picked.

## Legibility at the paper's text width

The paper's text width is 6.5 in. Every SVG is 800 units wide, so at `\textwidth` one unit is
`468 / 800 = 0.585` pt.

| figure | page size (pt) | smallest text | at `\textwidth` | at `0.9\textwidth` |
|---|---|---|---|---|
| `h_floor.pdf` | 600 × 307.5 | 13.00 u | **7.60 pt** | 6.84 pt |
| `h_resolution.pdf` | 600 × 277.5 | 13.80 u | **8.07 pt** | 7.27 pt |
| `h_strips.pdf` | 600 × 475.5 | 13.80 u | **8.07 pt** | 7.27 pt |
| `h_auc.pdf` | 600 × 258 | 13.80 u | **8.07 pt** | 7.27 pt |
| `h_design.pdf` | 600 × 295.5 | 13.22 u | **7.74 pt** | 6.96 pt |
| `h_lambda_auc.pdf` | 600 × 310.5 | 12.65 u | **7.40 pt** | 6.66 pt |

**Nothing falls under 6.5 pt**, at `\textwidth` or at `0.9\textwidth`. No re-laying-out was needed.
`h_lambda_auc.pdf` has the least headroom: at `0.8\textwidth` its smallest text would reach 5.9 pt,
so do not set that one below `0.9\textwidth`.

---

## 1. `h_floor.pdf`

**Source** `~/Desktop/personal-website/public/techblog-imgs/ensembits-hinge/floor.svg`
**Cite in the caption** `results/03-baselines-and-hinge-panel/summary.csv`

**Removed** title ("Copies of one state already disagree on 31 to 62% of tokens"); subtitle ("Share
of the 214 residues whose level-0 token differs between two ensembles"); an empty 1 px `<text>`
placeholder. Artwork lifted 60 units; viewBox 800 × 470 → 800 × 410.

Bar heights were read back from the `<path>` geometry (y = 366 is 0.00, y = 118 is 1.00) and
inverted, so the drawn bars are checked, not just the printed labels.

| element | in figure | stored value | source | match |
|---|---|---|---|---|
| crystal copies, same state (bar + label) | 0.3061 / "0.31" | 0.3061 | `summary.csv` `AdK crystals P=1` `flip_same` | yes |
| crystal copies, between states | 0.6285 / "0.63" | 0.6285 | same row, `flip_between` | yes |
| MD replicas 1 frame, same state | 0.6231 / "0.62" | 0.6231 | `AdK MD P=1` `flip_same` | yes |
| MD replicas 1 frame, between states | 0.7015 / "0.70" | 0.7015 | `AdK MD P=1` `flip_between` | yes |
| MD replicas 10 frames, same state | 0.4712 / "0.47" | 0.4712 | `AdK MD P=10` `flip_same` | yes |
| MD replicas 10 frames, between states | 0.6397 / "0.64" | 0.6397 | `AdK MD P=10` `flip_between` | yes |
| "gap 0.32" | 0.32 | 0.3224 | difference of the two above | yes |
| "gap 0.08" | 0.08 | 0.0784 | difference | yes |
| "gap 0.17" | 0.17 | 0.1685 | difference | yes |
| "214 residues" (subtitle, now removed) | 214 | 214 | `summary.csv` `residues`, all three AdK rows | yes |

These are the same numbers as the paper's table 24, which rounds to three decimals (0.306 / 0.628,
0.623 / 0.702, 0.471 / 0.640) where the figure rounds to two.

## 2. `h_resolution.pdf`

**Source** `.../ensembits-noise/resolution.svg`
**Cite in the caption** `results/04-single-chain-hinge-benchmark/scores.result.json` and
`pairs_manifest.csv`

**Removed** title ("The blurrier the structure, the noisier the tokenizer"); subtitle. Artwork
lifted 60 units; viewBox 800 × 430 → 800 × 370. The in-plot "Spearman ρ = +0.62" block is part of
the data display and was kept.

All 35 dots were inverted from their pixel positions and matched as a multiset against the stored
per-pair values — not just the count.

| element | in figure | stored value | source | match |
|---|---|---|---|---|
| dot count | 35 | 35 X-ray control pairs | `scores.result.json`, `role=control`, `subgroup≠em` | yes |
| x of all 35 dots | 35 values | `max(resolution_a, resolution_b)` per pair | `pairs_manifest.csv` | all 35 |
| y of all 35 dots | 35 values | `whole.latent.mean` per pair | `scores.result.json` | all 35 |
| "Spearman ρ = +0.62" | +0.62 | +0.6172, recomputed from those 35 pairs | — | yes |
| "n = 35" (subtitle, removed) | 35 | 35 | — | yes |

The paper quotes the same +0.62 for the latent over the 35 X-ray controls.

## 3. `h_strips.pdf`

**Source** `.../ensembits-noise/strips.svg`
**Cite in the caption** `results/04-single-chain-hinge-benchmark/scores.result.json`

**Removed** title; subtitle ("One dot per pair, one frame each (experiment 04). Black tick:
median."). Artwork lifted 56 units; viewBox 800 × 690 → 800 × 634. **The caption should say that
the black tick is the median**, since that was the only place it was written.

Every one of the 276 dots was inverted and matched as a multiset against the stored per-pair
numbers, in all six panels; the 12 median ticks were inverted and compared with the recomputed
median; the six printed AUCs were recomputed from the per-pair values with a Mann-Whitney count.

| element | in figure | stored / recomputed | match |
|---|---|---|---|
| 276 dots (3 measures × 2 groups × 2 roles) | 276 | all 276 matched pairwise to `whole.{latent,flip,jaccard}.mean` | all |
| median tick, latent / X-ray / control | 1.6703 | 1.6704 | yes |
| median tick, latent / X-ray / hinge | 2.6183 | 2.6182 | yes |
| median tick, latent / cryo-EM / control | 2.4952 | 2.4953 | yes |
| median tick, latent / cryo-EM / hinge | 4.1140 | 4.1141 | yes |
| median tick, flip / X-ray / control | 0.2566 | 0.2566 | yes |
| median tick, flip / X-ray / hinge | 0.4103 | 0.4103 | yes |
| median tick, flip / cryo-EM / control | 0.4825 | 0.4825 | yes |
| median tick, flip / cryo-EM / hinge | 0.6696 | 0.6696 | yes |
| median tick, Jaccard / X-ray / control | 0.0397 | 0.0397 | yes |
| median tick, Jaccard / X-ray / hinge | 0.0921 | 0.0920 | yes |
| median tick, Jaccard / cryo-EM / control | 0.0730 | 0.0730 | yes |
| median tick, Jaccard / cryo-EM / hinge | 0.1711 | 0.1711 | yes |
| "AUC 0.92" latent / X-ray | 0.92 | 0.91518 | yes |
| "AUC 0.94" latent / cryo-EM | 0.94 | 0.93590 | yes |
| "AUC 0.86" flip / X-ray | 0.86 | 0.86429 | yes |
| "AUC 0.87" flip / cryo-EM | 0.87 | 0.86538 | yes |
| "AUC 0.98" Jaccard / X-ray | 0.98 | 0.98214 | yes |
| "AUC 0.98" Jaccard / cryo-EM | 0.98 | 0.98077 | yes |
| "X-ray (35 controls, 32 hinges)" | 35 / 32 | 35 / 32 | yes |
| "cryo-EM (12 controls, 13 hinges)" | 12 / 13 | 12 / 13 | yes |

The X-ray control medians (flip 0.2566, latent 1.6703) are the paper's "median 0.257" and "median
1.670"; the cryo-EM control medians (0.4825, 2.4952) are its "0.482 and 2.495".

## 4. `h_auc.pdf`

**Source** `.../ensembits-noise/auc.svg`
**Cite in the caption** `results/09-arxiv-closure/fig1_exp04_whole_protein_auc.csv`

**Removed** title; subtitle ("Whole-protein AUC, 92 pairs (experiment 04). Bars: 95% interval over
proteins. Chance = 0.5.") — this carried the **"experiment 04"** label. Artwork lifted 56 units;
viewBox 800 × 400 → 800 × 344. The caption should restate that the bars are 95 % intervals and
chance is 0.5.

Marker positions were inverted from pixels (x = 250 is 0.5, x = 640 is 1.0). Every interval endpoint
also reproduces the stored `ci_low`/`ci_high` exactly, which is what confirms this figure was drawn
from this CSV.

| measure | X-ray marker / label | stored `auc` | cryo-EM marker / label | stored `auc` | match |
|---|---|---|---|---|---|
| Cα RMSD | 0.9937 / "0.99" | 0.99375 | 0.9872 / "0.99" | 0.98718 | yes |
| 16-neighbour Jaccard | 0.9821 / "0.98" | 0.98214 | 0.9808 / "0.98" | 0.98077 | yes |
| Ensembits latent z | 0.9152 / "0.92" | 0.91518 | 0.9359 / "0.94" | 0.93590 | yes |
| raw descriptor | 0.9125 / "0.91" | 0.91250 | 0.8910 / "0.89" | 0.89103 | yes |
| level-0 codeword | 0.9009 / "0.90" | 0.90089 | 0.9167 / "0.92" | 0.91667 | yes |
| level-0 token flip | 0.8643 / "0.86" | 0.86429 | 0.8654 / "0.87" | 0.86538 | yes |
| counts | 32 movers, 35 controls | 32 / 35 | 13 movers, 12 controls | 13 / 12 | yes |

Note the cryo-EM flip label: the stored value is 0.86538, which rounds **up** to 0.87. The figure is
right; it is just the one cell where two-decimal rounding changes the second digit.

## 5. `h_design.pdf`

**Source** `.../ensembits-noise/design.svg`
**Cite in the caption** `results/04-single-chain-hinge-benchmark/scores.result.json`;
`ensembits_eval/model.py`; `ensembits_eval/vendor.py`

**Removed** title ("What is measured for one pair of structures"); subtitle ("Experiment 04: two PDB
entries of one protein, one frame each, no molecular dynamics.") — this carried the **"Experiment
04"** label, and the caption should pick up "two PDB entries of one protein, one frame each, no
molecular dynamics". Artwork lifted 56 units; viewBox 800 × 450 → 800 × 394.

This is a schematic, so the numbers in it are counts and model facts rather than plotted data.

| element | in figure | stored value | source | match |
|---|---|---|---|---|
| "92 pairs" | 92 | 92 | `scores.result.json`, `pairs` | yes |
| "45 hinge pairs" | 45 | 45 | `role = mover` | yes |
| "47 same-state controls" | 47 | 47 | `role = control` | yes |
| "16 nearest neighbours" | 16 | 16 | `definitions.neighbours` | yes |
| "one chain, one frame" | 1 | 1 | `definitions.frames_per_structure` | yes |
| "128 numbers per residue" | 128 | 128 | `ensembits_eval/model.py` `LATENT = 128` | yes |
| "one of 2048 codes" | 2048 | 2048 | `model.py`, level-0 codebook `(2048, 128)` | yes |
| (checkpoint behind it) | — | `bioemu_cath_misato_lam10` | matches `vendor.py` `CHECKPOINT` | yes |

The "128 numbers per residue" is worth a note: the paper also discusses a **192-D** model, but that
is the authors' superseded `combined_esm3`, which was never loaded or scored here. The pinned λ = 10
checkpoint every number comes from has a 128-D latent, so the figure is correct.

## 6. `h_lambda_auc.pdf`

**Source** `.../ensembits-noise/lambda-auc.svg`
**Cite in the caption** `results/06-paper-closure/exp04_by_lambda.csv`, rows with
`scope = "all 92 scored"`, column `mover_vs_control_auc`

**Removed** title ("Rescoring the 92 pairs with each checkpoint"); subtitle ("Whole-protein AUC at
P = 1 (experiments 04, 06). The Jaccard line is flat: it uses no network.") — this carried the
**"experiments 04, 06"** label. The caption should keep "whole-protein AUC at P = 1" and the reason
the Jaccard line is flat. Artwork lifted 56 units; viewBox 800 × 470 → 800 × 414.

All 36 plotted points (3 series × 12 checkpoints) were inverted from pixels (y = 340 is 0.5,
y = 120 is 1.0) and compared with the stored AUC to four decimals. Every one matches.

| series | checkpoints 0 → 500, then "none" | stored `mover_vs_control_auc` | match |
|---|---|---|---|
| 16-neighbour Jaccard | 0.9447 at all twelve | 0.9446809, identical at every checkpoint | all 12 |
| latent z | .8563 .8615 .8359 .8705 .8686 .8733 .8719 .8761 .8804 .8766 .8255 / .7707 | same to 4 dp | all 12 |
| level-0 token | .7872 .7764 .7707 .7858 .7806 .7880 .7967 .8010 .8340 .8927 .5000 / .7605 | same to 4 dp | all 12 |
| "λ = 100: token 0.89" | 0.89 | 0.8926714 | yes |
| "passes z 0.88" | 0.88 | 0.8765957 | yes |
| "no distillation: z falls to 0.77" | 0.77 | 0.7706856 | yes |

Two things in this figure that look like drawing errors but are real:

* **The token point at λ = 500 sits exactly on the chance line.** The stored value is exactly 0.5:
  that checkpoint collapses to a single token, so `mover_mean_whole_protein_change` is 0.0 and the
  AUC is 0.5 by definition. `paper_tables.md` describes it as degenerate and shown for completeness.
  It is not clipped to the axis floor.
* **The Jaccard line is perfectly flat.** It uses no network, so the checkpoint cannot change it;
  the stored column has one distinct value across all twelve.

The two open markers at "none" (no SFTD) overlap, because 0.7707 and 0.7605 are 0.01 apart. That is
in the original drawing and is faithful to the data, but it is the one cramped spot in the figure.
