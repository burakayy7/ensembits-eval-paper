# G4: independent re-derivation of the Ensembits alignment scores

What this is: gate G4 of experiment 14, done by a helper agent that was forbidden to
open this experiment's scoring code (`score.py`, `sets.py`, `stages.py`, `run.py`,
`common.py`, `analyse.py`, `represent_ensembits.py`, `reference/*`,
`data/.../scores/*`) before writing its own scores. It re-implements the alignment from
the README's description plus the benchmark authors' own code, which the README names
as the definition of the published metric.

## What was read, and in what order

1. Repository `CLAUDE.md`, the project's `CLAUDE.md`, then this experiment's
   `README.md` in full, including both dated sections under *Changes after this was
   frozen*.
2. The authors' code the README points at: `vendor/aminoaseed/src/src/model_module.py`,
   class `ZeroshotProximityModel` (lines 315-382) — the only part of it that computes
   the metric — and biotite 0.41.2's `SubstitutionMatrix.__init__` and `align_optimal`
   signature, read out of the installed interpreter.
3. `data/14-structtokenbench-sensitivity/reference/targets.json` (the pair list and the
   TM-score targets) and `data/14-structtokenbench-sensitivity/ensembits.npz` (the
   representations, 328 chain keys = 164 pairs x 2, plus `__codebook0`).
4. `rederive.py scores` was written and run; it wrote
   `data/.../g4/rederived_scores.json` and `data/.../g4/own_dp_vs_biotite.json`.
5. Only then: `ls` of `data/.../scores/`, a hand-written `name_map.json` mapping the
   README's row names to those file names, and `rederive.py compare`, which read the
   experiment's own scores and wrote `data/.../g4/g4.json`.
6. Diagnostics after the comparison (kept in `data/.../g4/diagnostics/`), none of which
   changed a single submitted score.

## What was implemented

* Substitution scores: `trunc(100 * cos)` to int32, as biotite's `SubstitutionMatrix`
  does with `score_matrix.astype(np.int32)`.
  - continuous rows: `F.normalize(..., p=2, dim=-1)` and `torch.matmul` in **float32**,
    `* 100` in float32, then the int32 cast.
  - the discrete row (`E-L0`): the 2048 x 128 level-0 codebook normalized in float32,
    cast to **float16**, `torch.matmul` in float16, `* 100` in float16, then int32 —
    the authors' sequence exactly.
* Alignment: Needleman-Wunsch, global, linear gap penalty -10, terminal gaps
  penalised, **raw** score. Primary path is a dynamic program written here (`nw_score`,
  row-wise and vectorised: the left-neighbour dependency is unrolled into a running
  maximum), arithmetic in int64. Second path is `biotite.sequence.align.align_optimal`
  called the way `ZeroshotProximityModel` calls it — token sequences over an
  `Alphabet(range(2048))` for the discrete row, and for continuous rows the authors'
  `(L1+L2) x (L1+L2)` block matrix with the cross-similarity in the top-right block.
* S1: one mean per row over every residue of every kept chain of **both** splits
  (328 chain entries, 73 214 residues), subtracted from every vector before the
  cosine; for the discrete row, the mean of the level-0 codebook vectors of those
  residues' tokens, subtracted from every one of the 2048 codebook rows.

## First run: the result of the README as frozen

All 164 pairs (74 fold-switching + 90 apo-holo) x 10 sets = 1640 comparisons.

* **Own DP vs biotite: 0 of 1640 disagree.** The two alignment paths give the same raw
  score on every pair of every set.
* **7 of 10 sets match this experiment's own scores exactly, pair for pair**: every
  primary row (`E-latent`, `E-L0`, `E-L0-vec`, `E-RVQ2`, `E-RVQ3` — the rows that carry
  the published protocol), plus `E-latent+S1` and `E-L0+S1`.
* **3 sets differ slightly**: `E-L0-vec+S1` (139 of 164 pairs), `E-RVQ2+S1` (104),
  `E-RVQ3+S1` (79). The differences are a few integer points on scores of order
  10^3-10^4: largest absolute difference 16, mean absolute difference 2.0-4.2 over the
  differing pairs, largest **relative** difference 8.09e-4 (`E-L0-vec+S1`,
  fold-switching). `max_relative_difference` in `g4.json` is therefore 8.09e-4, above
  the README's 1e-4.
* **What it does to the reported quantity**: recomputing Spearman rho from my scores
  against the same TM-score targets gives rho identical to this experiment's for 8 of
  the 10 sets, and differs by **4.3e-5** (`E-L0-vec+S1`, apo-holo) and **8.9e-5**
  (`E-L0-vec+S1`, fold-switching). `E-RVQ2+S1` and `E-RVQ3+S1` give exactly the same
  rho despite the differing raw scores. No conclusion of the experiment can turn on
  this.

### Hypothesis for the three S1 rows, from the README alone

The disagreement is a last-bit difference in the **centring mean** (or in the order of
the centred float32 arithmetic), amplified by the metric's integer truncation, and it
shows up only where the cosines sit on integer boundaries in bulk. Evidence, all from
my own code:

* Changing nothing but the dtype the mean is accumulated in (float64 vs float32, a
  change of 4e-6 in the mean) moves 153/164 `E-L0-vec+S1` pairs, 112 `E-RVQ2+S1` and 90
  `E-RVQ3+S1` pairs, by up to 6.3e-3 relative, while leaving `E-latent+S1` at 0/164 and
  `E-L0+S1` at 6/164 — the same pattern of fragility as the disagreement.
* For the quantized rows the per-residue vectors are drawn from a 2048-entry codebook,
  so the same cosine value recurs in many cells of one pair's matrix: 0.42-0.43 % of
  `c0` cells land within 1e-4 of an integer, against 0.03 % for `z`. One boundary value
  tipping therefore moves a whole block of cells, and the alignment score with it.
* A difference in *which* chains the mean covers is ruled out: a mean over the 327
  unique chains instead of the 328 chain slots (chain `1jfk.A` appears in both
  `fold_switching__056__1` and `apo_holo__012__2`) shifts the mean by 2e-3 and moves
  103/164 `E-latent+S1` pairs — but `E-latent+S1` matches this experiment exactly, so
  the chain set is the same. An unweighted mean over the 2048 codebook rows is ruled
  out the same way (164/164 differ).

Eight candidate readings of the mean were tested against the experiment's numbers for
these rows and **none reproduced them**: float64 loop, float64 and float32 `np.mean`
over the concatenated residues, `torch.mean` in float32, mean of per-chain means,
counts-weighted `counts @ codebook` in float32 and float64, float32 accumulation in the
reverse split order, and float64 centring with a float64 cosine. So the exact
construction cannot be pinned down from the README, and this agent did not look at the
code to find out — as instructed. The README's S1 definition is reproducible only up to
this last-bit sensitivity; whichever of the two numbers is "right", both are the same
measurement.

## Second run: the three S1 sets under the pinned definition

After the first comparison the README's last dated section pinned the S1 dtype that it
had left open, and this agent was asked to re-derive the three sets that differed under
it. Order of work, and nothing else was touched:

1. Read the README's new dated section ("G4's first result") — the only new thing read.
   No stage or scoring file of the experiment was opened, then or now.
2. Added `residue_mean64` and phase `pinned` to `rederive.py`; phase `scores` is byte
   for byte what it was, and the seven sets it produced are reused unchanged.
   The one change: the mean is still taken in float64 over the same 73 214 residues of
   the same 328 chain entries, but the vectors are now **cast to float64, the mean is
   subtracted in float64, and the result is rounded once to float32** (the first run
   rounded the mean to float32 first and subtracted in float32). The cosine, the
   truncation, the DP and the biotite cross-check are untouched.
3. Ran phase `pinned`, which wrote `data/.../g4/rederived_scores_pinned.json` and
   `own_dp_vs_biotite_pinned.json` **before** the experiment's scores were re-opened.
4. Ran phase `compare2`, which read my first and pinned score files, then the
   experiment's, and overwrote `data/.../g4/g4.json` (nine keys: the original eight plus
   `pinned_definition_rederivation: true`). `g4_first_run.json` was not touched.

**Result: all ten sets now agree exactly.** `pairs_compared` 1640,
`pairs_that_differ` **0**, `max_relative_difference` **0.0**,
`own_dp_vs_biotite_pairs_that_differ` **0** (0 of 492 in the pinned run as well). No set
still disagrees.

This also confirms the hypothesis above rather than merely fitting it: the 322 pairs
that changed between my first run and my pinned run are **exactly** the 322 that had
disagreed, and each moved onto the experiment's value. Nothing but the dtype of the
centring subtraction was changed, and the two S1 rows that already matched
(`E-latent+S1`, `E-L0+S1`) were left on the first run's float32 subtraction, so their
agreement is still the agreement of the definition as frozen.

## Ambiguities in the README that had to be resolved

1. **S1 mean weighting.** "the mean of the representation over every residue of every
   kept chain of both splits" was read as residue-weighted (sum of all residue vectors
   / total residues), over the 328 chain entries as the splits list them, i.e. a chain
   occurring in two pairs counted twice. The alternatives (unweighted mean of per-chain
   means; one entry per unique chain) were computed as diagnostics and both disagree
   far more strongly, so the reading above is the one this experiment used too.
2. **Dtype of the mean itself.** Not stated in the README as frozen. Accumulated in
   float64 and cast to float32 before subtraction, so the cosine stays float32 as the
   README requires. This is the one choice the first run's disagreement is attributed
   to; the README now pins it (subtract in float64, round once), and the second run
   under that pinned reading agrees exactly, which confirms the attribution.
3. **Which codebook rows are centred for `E-L0+S1`.** The README says the mean is
   subtracted from every codebook row; read as all 2048 rows (not only the rows that
   occur), and the row matches exactly.
4. **`max_number` in `align_optimal`.** The authors use the default (1000 tracebacks)
   and read `[0].score`; this code passes `max_number=1` for speed. Checked to give the
   identical score on small random matrices and on real pairs — it changes only how
   many optimal alignments are returned, not the optimum.
5. **Negative scores.** Truncation toward zero (the README's correction note) was
   applied as `astype(np.int32)`, i.e. biotite's own behaviour, including for negative
   cosines; no flooring anywhere.
6. **Residue dropping.** The README's post-freeze note says nothing is dropped for
   Ensembits, and the npz bears that out (328 chain keys, shortest 23 residues), so no
   filtering was applied. The authors' `lst < real_num_tokens` padding filter is a
   no-op on these arrays and was not needed.

## Files

* `experiments/14-structtokenbench-sensitivity/g4/rederive.py` — the re-derivation
  (phase `scores`, then phase `compare`), run with
  `.venvs/ensembits-eval-aminoaseed/bin/python -I`.
* `data/14-structtokenbench-sensitivity/g4/rederived_scores.json` — my scores for all
  ten sets under the README as frozen, written before the experiment's were opened.
* `data/14-structtokenbench-sensitivity/g4/rederived_scores_pinned.json` — the three S1
  sets under the pinned definition, likewise written before the experiment's scores
  were re-opened.
* `data/14-structtokenbench-sensitivity/g4/own_dp_vs_biotite.json` and
  `own_dp_vs_biotite_pinned.json` — the two-path checks (0 and 0).
* `data/14-structtokenbench-sensitivity/g4/name_map.json` — README row name to score
  file name.
* `data/14-structtokenbench-sensitivity/g4/g4.json` — the gate's numbers, now covering
  all ten sets with the three S1 rows under the pinned definition
  (`pinned_definition_rederivation: true`). The experiment keeps the first run beside it
  as `g4_first_run.json`, which this agent did not touch after it was saved.
* `data/14-structtokenbench-sensitivity/g4/diagnostics/` — the six diagnostic scripts
  run after the comparison.
