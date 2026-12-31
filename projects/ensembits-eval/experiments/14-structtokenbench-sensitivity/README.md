# 14-structtokenbench-sensitivity

**What it asks.** StructTokenBench (Yuan, Wang, Collins, Rangwala, ICML 2025, arXiv 2503.00089) scores a protein-structure
tokenizer's *sensitivity* as one Spearman correlation per split of protein pairs: ρ = Spearman(representation similarity, TM-score),
on a **fold-switching** split and an **apo-holo** split, zero-shot. Where does Ensembits land on that published scale, and does
it land there as its continuous latent, as its level-0 token, or as its full residual (RVQ) representation?

(The user's name for the benchmark, "ProtTokenBench", is not a benchmark that exists; the one with the sensitivity metric, the
AminoAseed / ESM3 / ProTokens / FoldSeek table and the 74 and 90 pairs is StructTokenBench, and that is what is reproduced.)

Written 2026-12-28, **before any Ensembits representation, any alignment score or any Spearman correlation on any of these pairs
was computed**. The part above `## Changes after this was frozen` is frozen by its hash (`preregistered.json`); every scoring stage
of `run.py` refuses to run if it changes. Anything added later goes under that heading, dated, with the reason.

## What was known when this was written, and what was not

* **Known.** The benchmark's own code (`vendor/aminoaseed/src/src/model_module.py` `ZeroshotProximityModel`, `util.py`
  `calculate_tm_rmsd_score`, `dataset/conformational_switch.py`), read on 2026-12-28; it is what "the published metric" means
  below, not the paper's prose. Experiments 03 to 09 ran Ensembits on single frames (P = 1) of 92 hinge pairs and on MD frames, and
  experiment 09 ran AminoAseed, ESM3 and DPLM-2 on those 92 pairs. None of those pairs is in these two splits as far as is known
  (not checked).
* **Not known.** Any Ensembits output on any structure of these two splits; any number of this experiment. The published table
  had not been read when the tolerance in G1 below was chosen (it was read after, the same day, by a helper agent; the order is
  recorded in `published/PUBLISHED_NOTES.md`'s retrieval time and in this file's git history).
* **Not excluded: overlap with training data.** AminoAseed and ESM3 were trained on PDB structures, which very probably include
  these chains. Ensembits was trained on BioEmu-CATH and MISATO MD ensembles; CATH domains may overlap these chains. This is not
  tested here and a high ρ is not evidence against it.

## The published metric, as the code computes it

For each pair (chain 1, chain 2) of a split, the benchmark builds each chain's per-residue representation and computes one
**alignment score**; the split's ρ is the Spearman correlation (`torchmetrics.SpearmanCorrCoef`) between the scores and the pairs'
TM-scores.

* **TM-score target** = (TM-score normalised by chain 1 + TM-score normalised by chain 2) / 2, from `tmtools.tm_align` on the C-alpha
  coordinates and sequences of the two chains as the authors' loader reads them. The same targets are used for every tokenizer.
* **Discrete tokenizers** (a token per residue): substitution matrix `S[i, j] = 100 · cos(codebook_i, codebook_j)` (stored in
  float16), then `biotite.sequence.align.align_optimal` (Needleman-Wunsch, global, gap penalty -10 as in biotite's default,
  terminal gaps penalised) between the two token sequences. The score is the **raw** optimal alignment score, not normalised by
  length.
* **Continuous representations**: a per-residue vector for each chain; `S[a, b] = 100 · cos(u_a, v_b)` between every residue of
  chain 1 and every residue of chain 2; the same global alignment on that matrix; the same raw score.

`run.py gate` holds this implementation to the authors' code on the authors' tokenizers before anything about Ensembits is read.

## The measures

Ensembits is applied to **one frame per chain (P = 1)**: the deposited structure. That is outside the setting it was trained for
(sets of up to ten frames) and it is what a structural benchmark of single structures can ask; experiments 03 to 09 already
measured P = 1 behaviour. Residues without a complete N/CA/C are dropped before encoding and the number dropped is recorded per
pair; chains that Ensembits refuses (fewer than 16 residues) are excluded from the Ensembits rows and the table says how many.

| row | representation | alignment protocol |
|---|---|---|
| `E-latent` | the encoder's continuous latent *z* (128-D), before quantization | continuous |
| `E-L0` | the level-0 token (one of 2048) | discrete, substitution matrix from the level-0 codebook |
| `E-RVQ2` | codebook vectors `c0 + c1` per residue | continuous, over those vectors |
| `E-RVQ3` | `c0 + c1 + c2` per residue (what the decoder reads) | continuous, over those vectors |
| `E-L0-vec` | `c0` per residue | continuous, over those vectors: **must equal `E-L0` up to float16** (G2) |

"Full RVQ" has no single token in the benchmark's sense (the code is a triple, 2048 · 128 · 128 combinations, so no substitution
matrix exists); the quantized vector the decoder reads is the faithful stand-in and is labelled as such. Two non-published
**secondary** rows, labelled in every table as not part of the published metric, and nothing else is added:

* `S1`: the same as the primary rows, with the mean of the representation over *all residues of all pairs* subtracted before the
  cosine, because a latent with a large common component makes every cosine high and the raw score then mostly counts residues.
* `S2`: the length-only baseline, Spearman(`len1 + len2`, TM-score) on the same pairs: how much of any ρ is length.

## Gates, before any Ensembits number is read

* **G1, the metric reproduces.** Run through this experiment's code, the authors' AminoAseed (their checkpoint, the pinned commit)
  gives ρ within **0.05 absolute** of the published value on **each** split. 0.05 is about half the sampling standard error of one ρ over
  ~80 pairs (≈ 1/√79 = 0.11 near ρ = 0), so it asks for the same pairs and the same code to give nearly the same number, not
  merely agreement within noise. The same for ESM3 if it is run. If G1 fails, the Ensembits numbers are still written, labelled *not on the published
  scale*, and the report says which part of the harness differs; no comparison with the published table is drawn from them.
* **G2, two code paths agree.** `E-L0` and `E-L0-vec` differ by less than 0.01 in ρ on each split. If they do not, one of them is
  wrong.
* **G3, the targets agree.** This experiment's TM-score targets equal what the authors' loader gives for every pair, to 1e-6, and
  the counts of pairs kept by the authors' own filters are stated next to the 74 and 90 the request quoted.
* **G4, an independent re-derivation.** An agent that is given only the paper's description and the benchmark's README (not this
  code) re-derives the alignment scores of a sample of pairs; they must match this code's to 1e-4 relative.

## What is reported, and how it is read

* ρ per row per split with a 95 % percentile bootstrap interval over pairs (10 000 resamples, seed 20261228), and n.
* For every Ensembits row and each tokenizer this experiment itself ran on the same pairs (AminoAseed, ESM3 if G1 holds): the
  difference in ρ with a **paired** bootstrap interval. "Distinguishable" means that interval excludes 0; "lower" or "higher"
  without it is not said. That is the only comparison with a stated chance level: the chance level of a Spearman is 0 and its
  interval is the bootstrap one.
* Against the published numbers of FoldSeek, ProTokens and every other tokenizer in the paper's table, which this experiment does
  **not** re-run: the published value beside Ensembits' value and interval, labelled *published, not re-run, different
  chain-loading and PDB snapshot possible*. No difference is called significant from a comparison with a number that has no
  interval.
* Each split on its own. They are different questions (a fold switch against a ligand-induced change) and are never pooled.

## What this experiment does not do

* It does not show that Ensembits is more or less *sensitive to conformational change* in any sense beyond this benchmark's ρ. A
  single deposited frame per chain gives Ensembits no motion to summarise; whether the token of an *ensemble* separates two
  conformations is what experiments 03 to 12 asked, on different data.
* It does not retrain or modify Ensembits, or choose among checkpoints (`vendor.py` pins one).
* It does not re-run FoldSeek or ProTokens.
* It does not say anything about function, binding or affinity.

## How it was run

```sh
# interpreters: .venvs/ensembits-eval (Ensembits), .venvs/ensembits-eval-aminoaseed (the benchmark's own metric code)
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/14-structtokenbench-sensitivity/run.py freeze
# further stages are added to run.py as they exist; see the section below
```

## What it found

Nothing yet.

## Changes after this was frozen

### 2026-12-28, after the freeze and before any Ensembits representation of these pairs (only crambin had been encoded, to test `represent_ensembits.py`)

Two helper agents (Opus 5.0) fetched the data and read the paper; their reports were checked against files (the CSV hashes, the 325
structure files, the pair manifest, Table 3 re-read from the arXiv v2 PDF) before any of it is used here. Nothing below changes a gate's
threshold; it records what was found and how the gates are read.

* **The published numbers (Table 3, identical in arXiv v1, v2 and the PMLR version).** Printed as ρ in percent; this experiment reports ρ
  in 0 to 1, so divide by 100. Apo-holo / fold-switching: AminoAseed 54.88 / 75.89, ProTokens 54.05 / 65.90, ESM3 50.97 / 62.23,
  FoldSeek 43.03 / 56.54, VanillaVQ 50.61 / 61.51, MIF 43.55 / 59.27, ProteinMPNN 45.22 / 55.91; v2 only: AIDO.st 54.25 / 66.11, CHEAP
  40.20 / 52.51. No interval, standard error or repeat is given for any of them. G1's 0.05 is 5 points of that table.
* **How many pairs.** The 74 and 90 are real and are the counts **after the benchmark's own filters**: `codnas.csv` has 77 rows, the code
  drops index 2 (a hard-coded "tm_align too slow" case) and the two pairs with a chain over 600 residues (indices 18 and 61); `apo.csv`
  has 90 and loses none. The kept sets equal the authors' own released processed splits as ordered lists, and every residue count agrees.
  Effective n = **74** (fold-switching) and **90** (apo-holo). The paper's appendix calls 74 the dataset's size; it is the post-filter count.
* **Nothing is dropped for Ensembits.** Every chain in both kept splits has a complete N/CA/C backbone, and the shortest chain has 23
  residues (the minimum Ensembits takes is 16), so no pair is excluded from any Ensembits row and no residue is removed.
* **Which protocol the published numbers are.** The benchmark's config sets `use_continuous: false`, so every tokenizer with a
  codebook in Table 3 (FoldSeek, ProTokens, ESM3, VanillaVQ, AminoAseed) was scored on its **discrete tokens**. Only ProteinMPNN, MIF and
  CHEAP, which have no codebook, went through the continuous path. **No published number exists for the continuous latent of any
  tokenizer that has a codebook.** So: `E-L0` has a like-for-like published row; `E-latent` and `E-RVQ2`/`E-RVQ3` (continuous protocol)
  have none. Their paired comparison is with this experiment's own continuous re-runs of AminoAseed and ESM3, labelled as ours and not
  published; the published continuous rows (ProteinMPNN, MIF, CHEAP) are shown for context and are not like-for-like either.
* **What the authors' pipeline feeds the discrete matrix.** AminoAseed: `model.quantizer.codebook.weight` (512 x 1024, the raw
  codebook, not the linear-projected one); ESM3: `tokenizer_encoder.codebook.embeddings` (4096 x 128). The continuous representation is
  AminoAseed's encoder output before quantization (`reprs`) and ESM3's `pre_vq_proj` output. For Ensembits the analogue is level-0
  codebook (`E-L0`) and the encoder's latent *z* (`E-latent`), as already listed.
* **The paper and the code differ on the substitution matrix.** The appendix writes `⌊100 · cos⌋`; the code does not floor (float16, times
  100). The code is what produced Table 3, so G1 follows the code; a floored variant is computed only as a diagnostic if G1 fails.
* **G3 gets stronger.** The authors' released splits carry their own `tm_score` for each kept pair (read with a restricted unpickler;
  mean 0.6609 and median 0.7155 over the 74 fold-switching pairs, 0.8094 and 0.8342 over the 90 apo-holo pairs). G3 compares this
  experiment's recomputed targets with those, pair by pair. The paper's appendix says the fold-switching mean is 0.58 and the median 0.63;
  the released values differ, and that gap is the paper's, not a bug here.
* **G1 has two parts that are kept apart.** (a) *The harness:* the authors' own wrappers and their own `ZeroshotProximityModel`, run on
  these pairs with the pinned commit and checkpoint (`reference/`), give ρ within 0.05 of Table 3. (b) *This experiment's scoring code:*
  `score.py` gives the same alignment scores as the authors' `ZeroshotProximityModel` on the same inputs, to 1e-6 relative. If (a) fails
  and (b) holds, the harness (data, checkpoint, tokenization) differs from the published one and Ensembits is on the harness's scale,
  not the published one. If (b) fails, the code is wrong.

### 2026-12-28, correction to the substitution-matrix note above, and two definitions fixed before any score

* **The substitution scores are integers, by truncation.** biotite's `SubstitutionMatrix` does `score_matrix.astype(np.int32)` (read in
  biotite 0.41.2, the installed version), so the matrix the authors align with is `trunc(100 · cos)`, toward zero, after the codebook
  cosines are computed in float16 (discrete) or float32 (continuous). The appendix's `⌊100 · cos⌋` is the same for non-negative cosines
  and differs for negative ones. The note above that the code "does not floor" was incomplete: it truncates, inside biotite. `score.py`
  makes the cast explicit, and a floored variant is no longer a separate diagnostic, because truncation is the published behaviour.
* **S1 (centring) is defined as:** per row, the mean of the representation over every residue of every kept chain of both splits (for a
  discrete row, the mean of the codebook vectors of those residues' tokens) is subtracted from every vector (for a discrete row, from
  every codebook row) before the cosine. One mean per row, the same for both splits.
* **Ties and the Spearman.** Alignment scores are integers and tie often; ρ uses average ranks (as `torchmetrics.SpearmanCorrCoef` and
  `scipy.stats.spearmanr` do). The headline ρ is computed in float64 from the ranks and held equal to `torchmetrics`' value to 1e-6 by
  `checks/check_sensitivity.py`.

### 2026-12-28, after the reference run and the alignment of every set, before G4, `gate`, or any Ensembits correlation was computed or read

`align` wrote the integer alignment score of every pair for every set and printed no correlation; `represent` encoded all 328 chains
(none refused, 11 s on the CPU). The reference harness (`reference/`, written and run by an Opus 5.0 agent, its numbers re-computed here
from the per-pair scores it saved) gave, for the authors' own pipeline on these pairs and discrete tokens: AminoAseed 0.7589 (fold-switching)
and 0.5483 (apo-holo) against 0.7589 and 0.5488 published; ESM3 0.6226 and 0.5097 against 0.6223 and 0.5097. **G1(a) holds**, with the
largest difference 0.0005. No raw alignment score is tied in any of the eight reference cells. Read from `reference/REFERENCE.md`:

* **The reference continuous rows are not what a padded run would give.** The authors' continuous path pads a batch of `[L, D]`
  representations with a scalar token id and applies no mask, so in their own batched run a shorter chain gains constant "residues". The
  harness fed ragged (unpadded) batches, so its continuous ρ is the representation's own, and no published number depends on it. The
  continuous rows of this experiment are likewise unpadded.
* **CPU only.** The authors' wrappers raise on Apple's `mps` device (`fp32_autocast_context`), so the reference tokens are CPU tokens.
* **Two reference cells are not exactly the published value** (AminoAseed apo-holo, −0.0005; ESM3 fold-switching, +0.0003): a rank
  displacement of about one pair of 90 in the first. Not chased; both are inside G1 by two orders of magnitude.
* **The effective n is exactly 74 and 90**, not "at most 73" as the first extraction of the paper's text inferred: the CSV has 77 rows and
  three are dropped (see above). `published/` still carries the earlier caveat; this entry supersedes it.

**How the Ensembits rows are read, fixed now.** Comparisons are made in the same units for every row (ρ, 0 to 1), per split, never pooled.

* *Protocol-matched* pairs: `E-L0` against `AminoAseed-discrete` and `ESM3-discrete`; `E-latent`, `E-RVQ2`, `E-RVQ3` against
  `AminoAseed-continuous` and `ESM3-continuous`. These eight contrasts per split (sixteen in all) are the **headline contrasts**. Every
  other Ensembits-minus-reference difference is computed too and marked `protocol_matched = false`, and none is quoted as a finding
  without saying so.
* Each difference has its paired 95 % percentile bootstrap interval and a two-sided bootstrap p-value (twice the smaller tail share of the
  10 000 resampled differences, floor 1/10 000). Over the sixteen headline contrasts a Holm-Bonferroni adjustment at 0.05 is applied and
  reported beside the unadjusted interval, as experiment 09 did; "distinguishable" in the tables means the interval excludes 0 **and**
  the Holm step passes, and the interval alone is shown separately.
* `S2` (length-only baseline) and `S1` rows are secondary and are reported in their own table, not in the headline.
* A row that is *higher* than another with an interval that includes 0 is described as not distinguishable, in those words.
* Also reported per row: the correlation between its alignment scores and the two chains' summed lengths, so a reader can see how much
  of a ρ is length.

### 2026-12-28, G4's first result, before `gate` was run and before any Ensembits correlation was read

The independent re-derivation (`g4/rederive.py`, `g4/G4_NOTES.md`, an Opus 5.0 agent that was not shown `score.py` or any stage code and wrote its
scores before opening this experiment's) compared **1 640** alignment scores (the ten Ensembits sets, all 164 pairs). Result as first made,
kept in `data/.../g4/g4_first_run.json`:

* **Exact, 0 of 164 pairs differing, in seven sets:** all five primary rows (`E-latent`, `E-L0`, `E-L0-vec`, `E-RVQ2`, `E-RVQ3`), `E-latent+S1`
  and `E-L0+S1`. Its own numpy alignment equals biotite's on all 1 640.
* **Not exact in three secondary sets:** `E-L0-vec+S1`, `E-RVQ2+S1`, `E-RVQ3+S1`: 322 of 1 640 pairs differ by a few integer points of alignment
  score, up to **8.1 × 10⁻⁴ relative**, over the gate's 1 × 10⁻⁴. **G4 as frozen was not met by those three rows.** The agent's account (not yet
  confirmed here): the README did not say in what dtype the mean is subtracted; the agent subtracted a float32 copy of the float64 mean in
  float32, `score.centre` subtracts in float64 and rounds once; `trunc(100 · cos)` turns that last-bit difference into whole blocks of ±1 score
  changes where one cosine value recurs in many cells, which is the case for vectors drawn from a 2 048-entry codebook and not for the encoder's
  latent, whose vectors are all distinct (and `E-latent+S1` matched). Using the agent's own Spearman on its own scores, ρ differs from this
  code's by at most 9 × 10⁻⁵ in those sets and by 0 in the rest.

**What is done about it.** The gate is not loosened and the first result stays on record in `gates.json`. The S1 definition above was under-specified
at the dtype, so it is now fixed, as `score.centre` has always done it: **the mean is taken in float64 over every residue of every kept chain
entry (a chain that is in two pairs counts twice; 73 214 residues), the vectors are cast to float64, the mean is subtracted in float64, and the
result is rounded once to float32; the cosine is then float32 as in every other continuous row.** (For `E-L0+S1`, the mean is over the codewords
of the residues' tokens, and is subtracted from all 2 048 codebook rows, in float64, before the one rounding to float32; this set matched.) The
agent is asked to re-derive the three S1 sets under this pinned definition. Both results are reported: the first as the result of the README as
frozen, the second as the result for the pinned definition. If the second is exact, the S1 rows are reproduced by an independent implementation
**of that definition**; if not, the S1 rows are labelled as not reproduced and read with the 9 × 10⁻⁵ caveat above.

### 2026-12-28, the result, and in what order it was read

**The findings are in `results/14-structtokenbench-sensitivity/report.md`** (built by `report.py` from the result files); the sentence "Nothing yet" under "What it
found" above is part of the frozen text and is superseded by it. Order of events, so that what was pre-registered and what was not can be told apart:

1. Before any Ensembits correlation was computed: the frozen README (including S1 and S2 as secondary rows), the dated entries above (the published numbers,
   the pinned S1 construction, the headline contrasts and Holm, the score-to-length correlation as a per-row report), the reference run, the alignment of every
   set, G4 twice, `gate`. All gates held (`gates.json`).
2. Then `analyse` was run, and the primary result was read: all five raw Ensembits rows within 0.001 of one another and within 0.03 of the length-only baseline
   (ρ of score with summed length above 0.99); all 16 headline contrasts negative with Holm passing.
3. **After reading it, to explain it** (post hoc, labelled so in the report and in `result.json`'s `post_hoc` list): `run.py diagnose` (the spread of the
   substitution scores per set, `substitution_scores.csv`) and the partial rank correlation of score with TM-score given summed length (`partial_table.csv`,
   `partial_paired_table.csv`). Their definitions were written after the raw result was seen. Nothing in 1 was changed after reading 2.
4. The figure and the report were written last.

**One departure from the frozen text, recorded for the same reason:** G4 as frozen was not met on its first run (three secondary S1 sets, up to 8.1e-4
relative; see above), and was met after the S1 definition was pinned and the three sets re-derived. `gates.json` holds both runs.

### 2026-12-28, after an independent review of the report: corrections to the frozen text, and what was added

An Opus 5.0 agent re-derived 202 numbers from the raw scores (all matched to under 5e-7), re-ran the bootstrap with a different seed (agreeing to under 0.01), and attacked the
wording. What it found that changes this README or the record, in order:

1. **The frozen text's two pointers to the order of events do not hold.** "Known / Not known" says the published table was read after G1's tolerance was chosen, "recorded in
   `published/PUBLISHED_NOTES.md`'s retrieval time and in this file's git history". The experiment directory was **untracked** in git when this was written, so there is no history, and the
   papers were retrieved at 22:51:31 to 22:51:52 UTC, under a minute **before** `frozen_utc` (22:52:27), so the retrieval time does not show it either. What the files do show: the frozen text
   (115 lines above the "Changes" heading) contains no published Table 3 value, and the first mention of one is the first dated entry below it. That is weaker than what the frozen text claims
   and it is all this record can support. Committing this directory would make the order checkable from here on; it has not been committed.
2. **"None of those pairs is in these two splits as far as is known (not checked)" is wrong for one pair.** Apo-holo index 8 (1GQZ chain A, 2GKE chain A) is experiment 04's
   `mov-xray-dapf-1gqz-2gke`. Counted by PDB entry id, 5 apo-holo pairs and 0 fold-switching pairs share an entry with experiment 04's included panel (`run.py robustness`,
   `training_overlap.csv`). Immaterial to ρ (one pair of 164 in the clearest case) and nothing was changed because of it.
3. **The report credited the frozen text with more than it holds.** Hash-frozen: S1 and S2 as rows, the gates, the reading rules. **Not** hash-frozen, though written before `analyse` was run:
   the per-row score-to-length correlation, the 16 headline contrasts and Holm, the pinned S1 dtype. `report.md` now says so under "What was decided when".
4. **G4 as frozen failed on its first run** and the definition was pinned afterwards; the report now says that the passing re-derivation of the three S1 sets implemented the pinned definition
   (it checks implementation, not the choice), and that "1640 scores, all equal" combines seven sets from the first run and three from the second.
5. **Report and figure claims that were stronger than the files, now reworded:** "within 0.03 of ESM3" held only against ESM3's *raw* score (the like-for-like gap to the centred ESM3 re-runs
   is up to 0.035 on apo-holo); the figure title now states the measured rise instead, and the report says "within 0.03 of ESM3's published values". "Lower than every published tokenizer on
   fold switching" now says it is below CHEAP by 0.002, inside a ±0.20 interval, so level with it. The substitution-spread explanation ("a set whose scores sit near one value can only count
   residues") was contradicted by AminoAseed's tokens, which are narrower; the discriminating fact is that every Ensembits cross-chain score is positive against a gap penalty of −10, and
   the text now says that. "0.994 or more" was rounded up from 0.9938 and now reads "at least 0.993". Added: the chance level, that the 16 contrasts are four distinct comparisons, the
   continuous protocol's padding departure and CPU-only running, that S1's mean is estimated on the evaluation chains, that the quantizer's own distance is Euclidean, the `E-L0-vec` row, and
   the centred partial-ρ contrasts (7 of 16 of whose intervals include 0, which had been computed and not printed).
6. **Added after the result was read, post hoc, with the review's suggestion as the reason:** `run.py robustness` (partial ρ given min and max of the two chains' lengths as well as their sum;
   training overlap by PDB entry id from experiment 09's list, and ρ with those pairs left out). Outputs: `partial_by_length_summary.csv`, `training_overlap.csv`,
   `rho_without_training_overlap.csv`. The partial correlation for Ensembits' raw rows moves with the length summary (fold switching, latent: +0.31 given the sum, +0.20 given the shorter chain),
   so it is reported as fragile.

Still true after all of the above: no frozen part of this file changed (`common.check_frozen()` passes), no Ensembits gate or primary number changed, and nothing was re-run except the two new
post-hoc tables, the figure and the report.

### 2026-12-28, later: a width claim in the report and in the entry above was wrong

The review entry above, item 5, and `report.md` said AminoAseed's discrete token scores are "narrower" than Ensembits'. `substitution_scores.csv` says the
opposite by standard deviation: AminoAseed tokens sd 7.0, Ensembits sd 3.1 to 3.2 (the 5th to 95th percentile ranges, -5 to 5 and 88 to 98, are both 10 wide).
Noticed by a second reader of the manuscript. The conclusion drawn from it is not changed and rests on the same file: what separates Ensembits' raw rows is where the
scores sit (every sampled score positive, mean 94, against a gap penalty of -10) and not how wide they are, because AminoAseed's wider tokens are centred near 0.5.
`report.py` now states the widths from the file and `report.md` was rebuilt (`python3 -I report.py`); no number and no table changed. The frozen part of this file is untouched.

### 2026-12-29: two more wording errors found by a reviewer of the manuscript, both in `report.md`

* **"The 16 contrasts are four distinct comparisons" (the review entry above, item 5, and `report.md`) undercounts.** The sixteen are cells of (split, reference model, protocol): two splits
  x two reference models x discrete or continuous = **eight** distinct comparisons. The four discrete ones are the level-0 token against the discrete re-runs; each of the four continuous ones is
  repeated for three Ensembits rows (latent, RVQ depth 2, RVQ depth 3) whose rho differ from one another by under 0.001. The discrete and the continuous comparisons give different sizes (fold switching
  against AminoAseed: -0.236 discrete, -0.111 continuous), which is why the sixteen deltas span 0.10 to 0.24 in size. `report.py` now counts the cells from `paired_table.csv` and asserts eight; the
  sixteen remain not independent.
* **The averaged value of about 94 is a substitution score, not a cosine.** It is `trunc(100 * cos)`, the integer the alignment uses, averaged over 20,000 sampled residue pairs; `report.md` said "cosine".
  Corrected. No number changed.

The frozen part of this file is untouched.

