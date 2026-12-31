# Adversarial review of experiment 14 (StructTokenBench sensitivity)

Written 2026-12-28 by a reviewer asked to attack, not to confirm. Everything below was
re-derived from the files; nothing was taken from the report's own text. My scripts are in
`/private/tmp/claude-501/s/436913653567/scratchpad/review14/` (`recheck.py`, `boot.py`,
`report_check.py`, `latent.py`, `lengthform.py`), run with
`.venvs/ensembits-eval-aminoaseed/bin/python -I`. No file of the experiment was changed and no
stage of `run.py` was run.

---

## A. What I checked and found sound

This is the honest part: the arithmetic of this experiment is clean. I could not break it.

1. **Every ρ in `rho_table.csv` (38 cells)** re-derived with `scipy.stats.spearmanr` directly from
   `data/.../scores/*.json` and `data/.../reference/targets.json`: all agree to < 5e-7.
2. **Every `rho_of_score_with_length` (38 cells)**: same, all < 5e-7.
3. **Every `partial_rho_given_length` (38 cells)** recomputed from my own three Spearmans and the
   standard partial formula: all < 5e-7.
4. **Every `delta` in `paired_table.csv` (88 rows)**: 0 mismatches.
5. **Every number printed in report.md's two "ρ per row" tables** (point estimate, both interval
   ends, the S1 column, the length column) parsed out of the markdown and compared with the CSVs:
   0 mismatching cells. Both published rankings re-sorted from `published_table.csv` +
   `rho_table.csv` reproduce the report's two ordered lists exactly, to the last decimal.
6. **The gate figures quoted in the report's table**: largest G1(a) difference 0.000477 → "0.0005";
   G1(b) 0 of 656 (296 + 360) scores differ; G2 0.0000 and 0.0014981; G3 1.37e-12; G4 1640.
7. **All eight S1 contrast triples in "In brief" bullet 4** and the four contrasts in "Against chain
   length alone": every value and both interval ends match `paired_table.csv`.
8. **The bootstrap**: 10 000 of my own resamples with a *different* seed (7) reproduce 20 row
   intervals to ≤ 0.0085 (median ~0.003) and 7 paired-difference intervals to ≤ 0.003. The p-value
   rule and the Holm step reproduce (15 contrasts at the 1e-4 floor, one at 0.0012; the strictest
   Holm threshold is 0.05/16 = 0.0031, so the floor is not doing any work).
9. **The freeze itself**: `sha256` of README.md above `\n## Changes after this was frozen` is
   `3ff1522b…`, equal to `preregistered.json`. `preregistered.json` (mtime 17:52:27 local =
   22:52:27Z, matching its own `frozen_utc`) predates `ensembits.npz` (18:50) and every
   `scores/*.json` (18:50). The frozen text has not been touched since.
10. **Data integrity**: pair order identical in all 18 score files and `targets.json`; n = 74 / 90;
    no ties in TM-score; every chain's encoded length equals `residues1/2` (0 of 328 differ); 328
    chains, shortest 23, longest 580, no NaN; 0 refused; 325 mmCIF files; the published extraction
    has exactly 18 "Spearman rho%" rows matching the two ranked lists.
11. **The latent extraction is faithful** (finding 4 below is about what the report *doesn't* say
    about it, not about a bug). `Encoded.z` is `self.model.encoder(x)` verbatim; the vendor's
    `_quantize` (`vendor/Ensembits/ensembits/tokenizer/rvqvae.py:203`) takes raw `z` and measures
    Euclidean distance — there is no normalisation anywhere in the model's own path that this
    experiment skipped. The near-constant cosine is real: over 9 224 residues, 94.3 % of E|x|² lies
    along the mean direction (AminoAseed's latent 0.5 %, ESM3's 7.6 %); random cross-residue cosine
    0.9438 ± 0.0304, matching the diagnostic's 93.8 ± 3.1 after truncation. The level-0 codebook has
    the same offset (mean pairwise cosine 0.932).
12. **The "counts residues" diagnosis is true and is in fact understated.** The Ensembits alignment
    score is predicted by `94·min(L1,L2) − 10·|L1−L2|` with Pearson r = 0.99983 (fold switching) and
    0.99999 (apo-holo). That is a much sharper statement than either the length-only baseline or the
    substitution-score spread, and it is not in the report.

---

## B. Findings, ranked

### 1. OVERCLAIM — "within 0.03 of ESM3" holds only against an *uncentred* ESM3

*Where:* report.md "In brief" bullet 4, "**Mean-centred … Ensembits rises to ρ = 0.619–0.627 and
0.481–0.486**, within 0.03 of ESM3 on both splits"; the same claim is the **figure's title**;
`report.py:70` is the assertion behind it.

*Evidence:* the assertion compares the centred Ensembits rows with `rho["ESM3-discrete"]` — the
**raw** re-run. Max gaps:

| comparison | fold switching | apo-holo |
|---|---|---|
| centred Ensembits vs ESM3-discrete (raw) | 0.0040 | **0.0284** |
| centred Ensembits vs ESM3-discrete**+S1** | 0.0117 | **0.0326** |
| centred Ensembits vs ESM3-continuous**+S1** | 0.0163 | **0.0354** |
| centred Ensembits vs published ESM3 (0.6223 / 0.5097) | 0.0044 | 0.0284 |

Under the same treatment the claim is false, and the report says so two lines later in the same
bullet: "ESM3 tokens −0.033 [−0.065, −0.007]". Centring also lifts ESM3 (0.6226 → 0.6307 fold,
0.5097 → 0.5139 apo), so the headline applies the fix to one side only. The figure makes this
worse: it plots the centred Ensembits rows (orange) but **not** the `+S1` reference rows, which
exist in `rho_table.csv`.

*Fix:* say which ESM3. Either "within 0.03 of the published ESM3 value (which is not centred)" or,
better, quote the like-for-like number: centred Ensembits is 0.012–0.035 below ESM3 under the same
centring, and all four apo-holo S1 contrasts have intervals excluding 0. Add the `+S1` reference
rows to the figure, or drop "within 0.03 of ESM3" from its title.

### 2. OVERCLAIM — "lower than every published tokenizer's value on fold switching"

*Where:* report.md "In brief" bullet 2, immediately after the clause about Holm-corrected intervals.

*Evidence:* the margin against the lowest published value (CHEAP 0.5251) is 0.0020–0.0025, against a
bootstrap interval ~0.40 wide; `published_table.csv` records
`E-RVQ2_published_inside_ci = True` for CHEAP on both splits. The report's own "Against the
published table" section says "none of the comparisons below is a test" — the brief does not carry
that caveat, and sits it next to "paired bootstrap intervals exclude 0, Holm over the 16 passes", so
the inferential language bleeds across. The frozen README's reading rule is explicit: "No difference
is called significant from a comparison with a number that has no interval", and "A row that is
*higher* than another with an interval that includes 0 is described as not distinguishable, in those
words."

*Fix:* "…and below every published tokenizer's point value on fold switching, though the margin
against the lowest (CHEAP, 0.525) is 0.002 and the published values carry no interval."

### 3. BLURRED PRE-REGISTRATION — the report credits the frozen text with rules that are not in it

*Where:* report.md line 3 ("The question, the gates and the reading rules are in `README.md`, frozen
before any Ensembits number existed") and "In brief" bullet 5 ("**Fixed before the raw result was
read** (README): S1, the length-only baseline and the score-to-length correlations").

*Evidence:* I checked each of the four claims the task named against the hashed text.

| item | in the hash-frozen text? | where it actually is |
|---|---|---|
| S1 (mean-centring) | **yes**, frozen README "The measures" | — |
| S2 (length-only baseline) | **yes**, same section | — |
| per-row score-to-length correlation | **no** | dated entry 3, written *after* the reference run and *after* "the alignment of every set" |
| partial correlations, substitution-score spread | **no**, and labelled post hoc | dated entry 5 |

The same dated entry 3 also introduces the **16 "headline contrasts", the Holm family, and the
pinned S1 dtype** — i.e. most of the reading rules the report presents as pre-registered. They were
fixed before any Ensembits *correlation* was read, which is the honest and important claim, but they
were not frozen and are not hash-protected. The frozen text's own evidence for ordering does not
hold up either:

- **"this file's git history"** (frozen README, "What was known when this was written"): the whole
  experiment directory is **untracked** — `git ls-files projects/ensembits-eval/experiments/14-…`
  and `git log -- …` are both empty. There is no git history.
- **"`published/PUBLISHED_NOTES.md`'s retrieval time"**: the three PDFs were retrieved at
  **22:51:31 – 22:51:52 UTC**, and `preregistered.json`'s `frozen_utc` is **22:52:27 UTC**. The cited
  evidence shows the published table was fetched ~40 s *before* the freeze, not after. (The notes
  file itself was written at ~23:01 UTC, which is all that postdates the freeze.) The claim may well
  be true — a helper agent fetching in parallel while the main session wrote G1 — but the two things
  the README offers as proof are, respectively, non-existent and pointing the other way.
- README.md's own mtime is **19:10:51**, 14 s *after* report.md (19:10:37): the post-freeze section
  is mutable and was still being edited after the results were written.
- No copy of the first `analyse` output was kept. `substitution_scores.csv` (19:06:34) predates
  `rho_table.csv` (19:06:46), because the final `analyse` re-ran with the post-hoc code already in
  `analyse.py` (mtime 19:06:26) and overwrote the earlier tables. So "Nothing in 1 was changed after
  reading 2" cannot be verified from the files. The G4 first run *was* preserved
  (`g4_first_run.json`), which shows the authors know how to do this.

*Fix:* in report.md line 3, say "the question and the gates are hash-frozen; the reading rules
(headline contrasts, Holm, the score-to-length column, the pinned S1 dtype) are in the dated section,
written before any Ensembits correlation was computed". In bullet 5, split the three items into
"frozen" (S1, S2) and "fixed after the freeze but before the result" (score-to-length, Holm, the
16). In the frozen README's dated section, correct the "git history" sentence (commit the
experiment, or say the order rests on `preregistered.json`'s timestamp alone) and the
PUBLISHED_NOTES retrieval-time sentence. Keep the first `analyse` output beside `g4_first_run.json`.

### 4. MISSING CAVEAT — the partial correlations cannot bear the weight put on them

*Where:* report.md "Post hoc: what is left once length is taken out", and the claim in "What this
does and does not show": "the partial correlations above are the comparison that removes it".

*Evidence:* three separate problems.

(a) **Numerical amplification.** On apo-holo r(score, length) = 0.99977, so the partial divides by
√(1−r²) = 0.0215. The five raw Ensembits rows differ by 0.0026 in ρ — the brief calls them "alike" —
and that becomes a spread of **0.134 to 0.234** in partial ρ, printed in the report's table as
+0.15 / +0.23 / +0.16 as if the rows differed. Moving ρ by one part in a thousand moves the partial
by ~0.05.

(b) **It is not robust to which length summary you condition on.** Conditioning on `min(L1,L2)` or on
the constant-matrix predictor `94·min − 10·|Δ|` instead of the pre-registered `L1+L2`:

| row / split | sum (reported) | min(L1,L2) | 94·min − 10·|Δ| |
|---|---|---|---|
| E-latent, fold switching | **+0.305** | +0.204 | +0.382 |
| E-L0, fold switching | **+0.306** | +0.206 | +0.379 |
| E-latent, apo-holo | **+0.153** | +0.125 | +0.122 |
| AminoAseed-discrete, fold switching | +0.769 | +0.755 | +0.757 |
| ESM3-discrete, fold switching | +0.674 | +0.623 | +0.624 |

The reference rows barely move; the Ensembits rows swing by up to 0.18. The quantity is fragile
exactly on the rows it is used to describe.

(c) **The paired comparison exists and is not shown.** `partial_paired_table.csv` is written by
`analyse.py`, listed in `result.json`'s `files` and `post_hoc`, and *read by `report.py` (line 51)
into a variable that is never used*. The report shows only per-row intervals, which invites
overlap-of-intervals reasoning when a paired test is in the folder. Its contents matter: under S1 the
partial gap to ESM3 is **not** distinguishable in 5 of 8 contrasts (p = 0.09–0.62).

*Fix:* add the sentence "conditioning on the sum of lengths is one choice; on min(L1,L2) the
Ensembits fold-switching partial is +0.20 and on a constant-matrix predictor +0.38", print the
paired partial differences (or say in one line why they are omitted), and replace "the comparison
that removes it" with "one comparison that removes a length summary".

### 5. MISSING CAVEAT — training-set overlap is testable with data already in this project

*Where:* report.md, "Possible overlap between these chains and each tokenizer's training data is not
tested."

*Evidence:* the project already holds the Ensembits training-cache id lists
(`data/09-arxiv-closure/atlas/training_overlap_ids.json`, built from
`results/06-paper-closure/authors_archive_cache_names.json.gz`; experiment 06 ran exactly this check
on its own pairs). I ran it on experiment 14's 319 distinct PDB entries in 20 seconds:

- **19 entries** are in the MISATO / BioEmu-CATH training caches: `1aj7 1aw1 1b6h 1hsh 1jm4 1lah 1njf
  1p7m 1pun 1rpj 1wd7 1wum 1y3n 2dri 2h44 2k0g 2lkk 3njq 4ydq`.
- **15 of 90 apo-holo pairs** and **3 of 74 fold-switching pairs** have at least one chain with an id
  in those caches; one apo-holo pair has both.
- 9 further entries are in the mdCATH *evaluation* cache.

(The id-level caveat in that file applies: an id in a cache folder is not proof the same chain or
frames were trained on.) This cuts *against* an "Ensembits had never seen these" reading of the low
ρ, so reporting it costs the authors nothing and closes an obvious hole.

*Fix:* run the existing overlap check and state the counts, with the id-level caveat, instead of
"not tested".

### 6. BLURRED PRE-REGISTRATION — "All four gates (five checks) in the README held"

*Where:* report.md "In brief" bullet 1, last sentence.

*Evidence:* G4 **as frozen** did not hold: 322 of 1640 scores differed by up to 8.1e-4 relative on
three secondary S1 sets, over the 1e-4 gate. It held only after the S1 dtype was pinned and those
three sets re-derived. The brief states the pass flatly; the correction is three sections later. My
view of the pinning itself: **defensible**, because (i) what was pinned is a dtype/rounding
convention that the frozen text genuinely left open, (ii) the first run is preserved in
`gates.json` and `g4_first_run.json`, (iii) the affected rows are secondary, and (iv) the README
reports that ρ moved by ≤ 9e-5 in those sets, so no conclusion turns on it. It is *not* fitting. But
the one-sentence summary in the brief is not what happened.

Two smaller things the gate row hides, both of which `g4.json` itself records honestly:

- "1640 scores compared, all equal" is a **composite**: `g4.json`'s `per_set` marks 7 sets
  "unchanged from the first run (phase scores)" and 3 sets "S1 pinned". No single run compared 1640
  scores under one definition.
- For those three sets the re-deriving agent was handed a prose transcription of `score.centre`
  ("mean in float64 over 73 214 residues … one rounding to float32"), so for them the gate tests
  transcription of a definition, not independence from `score.py`. The frozen README says this
  carefully ("an independent implementation **of that definition**"); the report's gate row, "an
  independent re-derivation, written without reading `score.py`", does not.

*Fix:* in bullet 1 write "All four gates held; G4 only on its second run, after an under-specified
dtype in S1 was pinned (below)". In the gate row add "7 sets from the first run, 3 re-derived under
the pinned definition".

### 7. OVERCLAIM — the substitution-spread diagnostic is refuted by its own table

*Where:* report.md, "A set whose scores sit near one value can only count residues", and "In brief"
bullet 3, "…so the substitution matrix is nearly constant and the alignment counts residues;
AminoAseed's and ESM3's cosines have standard deviations of 39 to 44 (tokens: 7 for AminoAseed)".

*Evidence:* in the report's own table, **AminoAseed-discrete has the smallest spread of any set**
(sd 7.0, 5th–95th percentile −5 to +5) and the **highest ρ** (0.759 / 0.548). So low spread does not
imply "can only count residues". The discriminating quantity is the spread *relative to the mean*,
against the −10 gap penalty: Ensembits sits at 94 ± 3 (every cross-chain cosine positive —
`share_positive = 1.0` in `substitution_scores.csv`, a column the report's table drops), AminoAseed
at 0.5 ± 7. Also, "39 to 44" is two hand-picked sets rounded to integers; the report's own table
prints 38.8 for AminoAseed-continuous.

*Fix:* restate as "a matrix whose scores sit near one *large positive* value, so that every
match beats a gap by the same amount, can only count residues", keep the `share_positive` column,
and use my §A.12 result (`score ≈ 94·min(L) − 10·|ΔL|`, Pearson r ≥ 0.9998) which proves the point
outright.

### 8. MISSING CAVEAT — the continuous protocol is not the authors' continuous protocol, and the
report never says so

*Where:* report.md, gate row G1(b) and "What was run" bullet 3. Eight of the sixteen headline
contrasts are continuous.

*Evidence:* `reference/REFERENCE.md` §"The continuous path would be contaminated by padding in a real
batch": the authors' `util.pad_structures` fills padding of an `[L, D]` representation with the
scalar `pad_token_id` and the continuous branch of `forward` applies no mask, so the authors' own
batched continuous run gives a shorter chain constant extra "residues". The harness deliberately fed
ragged batches. This is the right call, but it means G1(b)'s "equals the authors'
`ZeroshotProximityModel`" is, on the continuous side, equality with the authors' code *run in a way
they never run it*. The report mentions padding nowhere. Related and also unmentioned: the authors'
wrappers raise on `mps`, so all reference tokens are CPU tokens.

*Fix:* one line in "What was run": "the continuous rows are unpadded; the authors' own batched
continuous path pads with a scalar id and applies no mask, so no published number corresponds to it
(`reference/REFERENCE.md`)".

### 9. OVERCLAIM (presentation) — a secondary, non-published-protocol row is ranked inside the
published leaderboard

*Where:* report.md "Against the published table", fold switching: "… ProTokens 0.659; **Ensembits
latent z (continuous), centred (S1)** 0.627; ESM3 0.622; …"; and the figure, where the orange S1
marks share a panel with the open published marks.

*Evidence:* the centred rows are (i) not the published metric, (ii) mostly the *continuous* protocol,
for which the frozen README states "**No published number exists for the continuous latent of any
tokenizer that has a codebook**", and (iii) centred using a mean estimated on these very evaluation
chains. The ranked list nevertheless places them above eight of the nine published values on fold
switching. The labels are correct and the caveat sentence is directly above, but this is the single
most quotable-out-of-context line in the report.

*Fix:* either split the ranking into "published, discrete, as published" and a separate block for
this experiment's rows, or drop the centred rows from the ranking (they are already in the ρ tables
and the figure) and keep only the raw rows, which are the like-for-like ones.

### 10. WRONG NUMBER (small) — "correlate 0.994 or more with the summed chain length"

*Where:* report.md "In brief" bullet 3. Generated by `report.py:103`, which takes the minimum over
the four Ensembits raw rows and both splits and formats it to three decimals.

*Evidence:* the minimum is **0.993824** (E-RVQ2 / E-RVQ3, fold switching); 0.993824 is not "0.994 or
more". The same rounding appears in the tables, where it is harmless; in a sentence of the form
"X or more" it is a false statement.

*Fix:* "0.9938 or more", or "about 0.994".

### 11. MISSING CAVEAT — the chance level is never stated in the report

*Where:* report.md throughout; the figure's x axis runs 0.15–0.92.

*Evidence:* the project's CLAUDE.md requires that every comparison be quoted with its chance level;
the frozen README states it ("the chance level of a Spearman is 0 and its interval is the bootstrap
one"). report.md never says 0, and the figure cuts the axis so that 0 is off-scale. A reader with
only the report cannot tell whether ρ = 0.40 is near chance or far from it.

*Fix:* one clause in "In brief" ("the chance level of a Spearman is 0; every interval here excludes
it"), and either extend the figure's axis to 0 or mark the chance level in the caption.

### 12. MISSING CAVEAT — "16 protocol-matched contrasts" overstates how much independent evidence
there is

*Where:* report.md "In brief" bullet 2 and the "The 16 protocol-matched contrasts" table.

*Evidence:* the four Ensembits rows differ by ≤ 0.0006 in ρ (the report says so itself: "for the
continuous latent, the level-0 token and RVQ depths 2 and 3 alike"). The 16 contrasts are therefore
2 splits × 2 reference models × 4 near-duplicate rows: effectively four distinct comparisons, each
reported four times. Holm over 16 is conservative for family-wise error, so nothing is wrong
statistically; the problem is that "all 16" reads as sixteen confirmations.

*Fix:* "…in all 16 protocol-matched contrasts — four reference comparisons repeated over the four
near-identical Ensembits rows".

### 13. MISSING CAVEAT — three smaller omissions a careful reader would ask about

- **S1's mean is estimated on the evaluation chains themselves** (73 214 residues of both splits).
  With one global mean over 73 k vectors the leakage is negligible, but a published tokenizer could
  not have applied this fix without these chains. One clause would cover it.
- **The model's own quantizer measures Euclidean distance, not cosine**
  (`vendor/Ensembits/ensembits/tokenizer/rvqvae.py:203`), so the benchmark's cosine is off-metric for
  Ensembits by construction. This is a sharper and more defensible version of the report's "a latent
  with a large common component", and it also explains why centring (which does not change Euclidean
  geometry) recovers most of the signal.
- **`E-L0-vec` is a primary row in the frozen README's table and appears in no table of the report**
  — only inside the G2 line. Its apo-holo ρ (0.403) and S1 ρ (0.481) are in `rho_table.csv`. If the
  frozen plan says "ρ per row per split", the row should be in the report or its absence explained.

### 14. COSMETIC

- "every difference is under 0.0005" (In brief) sits next to a gate table printing "largest
  difference 0.0005". Both come from 0.000477; as literally read they contradict each other. The
  `0.0005` in the prose is a **hard-coded literal** in `report.py` (lines 97 and 188), which breaks
  the file's own stated discipline ("Prose is here, numbers are not"); if a gate changed, that
  sentence would not.
- "The authors' pipeline … gives AminoAseed 0.759 / 0.548" quotes `score.py`'s re-run rows, not the
  reference harness's. They agree to 7 decimal places (G1(b): 0 of 656 scores differ), so this is
  only a matter of attribution.
- "AminoAseed's and ESM3's cosines have standard deviations of 39 to 44" vs the report's own table
  printing 38.8.
- The substitution-score table shows 9 of the 18 sets in the CSV without saying it is a selection,
  and drops the `share_positive` column, which is the most striking number in the file (1.0 for every
  raw Ensembits set).
- `result.json` has no `written_utc`, unlike `gates.json`; adding one would make the ordering story
  checkable.

### 15. FACTUAL CORRECTION to the frozen text (checkable, and now checked)

*Where:* frozen README, "What was known when this was written": "Experiments 03 to 09 ran Ensembits
on single frames (P = 1) of 92 hinge pairs … **None of those pairs is in these two splits as far as
is known (not checked)**."

*Evidence:* it is checkable in two minutes and one pair overlaps. `1GQZ.A / 2GKE.A` is **apo-holo
pair index 8** here and is `mov-xray-dapf-1gqz-2gke` in
`results/04-single-chain-hinge-benchmark/pairs_manifest.csv` (and in experiment 09's tokenizer
runs). Six PDB entries are shared with experiment 04's panel (`1gqz 1jej 1z15 2gke 2lao 4ake`). One
pair of 164 changes nothing, and "(not checked)" was an honest label — but it is the sort of thing a
reader checks first.

*Fix:* add a line to the dated section: "now checked: one pair (apo-holo 8, 1GQZ.A/2GKE.A) is also
experiment 04's `mov-xray-dapf-1gqz-2gke`; six entries are shared."

---

## C. Sentence-by-sentence verdicts

### "In brief"

| sentence | verdict |
|---|---|
| "The benchmark's own metric was reproduced… every difference is under 0.0005." | **Supported.** All eight numbers re-derived; max \|difference\| 0.000477. Attribution nit (§14) and the literal-0.0005 nit. |
| "All four gates (five checks) in the README held." | **Partly supported.** G4 as frozen failed; see §6. |
| "On that raw metric Ensembits scores ρ = 0.523 … and 0.402–0.405 …, for the continuous latent, the level-0 token and RVQ depths 2 and 3 alike." | **Supported.** Spans match (0.5226–0.5231, 0.4020–0.4046). |
| "lower than AminoAseed and ESM3 in all 16 protocol-matched contrasts (paired bootstrap intervals exclude 0, Holm over the 16 passes)" | **Supported** (I verified all 16 and the Holm step), but "16" overstates independent evidence — §12. |
| "and lower than every published tokenizer's value on fold switching" | **Partly supported.** Point estimates only; 0.002 margin; no test — §2. |
| "on apo-holo it is level with CHEAP, the lowest published." | **Supported.** −0.00004 to +0.0026 vs CHEAP 0.402. |
| "The raw score is almost entirely chain length for Ensembits." | **Supported**, and provable more strongly (§A.12). Note the fold-switching excess over length, +0.026 [+0.003, +0.053], does exclude 0. |
| "Its alignment scores correlate 0.994 or more with the summed chain length" | **Not supported as written.** Minimum 0.993824 — §10. |
| "and chain length alone gets ρ = 0.496 / 0.399." | **Supported.** |
| "Between residues of different chains Ensembits' cosines average 93.8 (sd 3.1)" | **Supported**, and independently confirmed as a real property of the latent, not an extraction artefact (§A.11). |
| "so the substitution matrix is nearly constant and the alignment counts residues" | **Supported.** |
| "AminoAseed's and ESM3's cosines have standard deviations of 39 to 44 (tokens: 7 for AminoAseed)." | **Supported numerically** (38.8 → "39"), but the inference drawn from spread is refuted by AminoAseed-discrete — §7. |
| "Mean-centred … rises to ρ = 0.619–0.627 and 0.481–0.486" | **Supported.** |
| "within 0.03 of ESM3 on both splits" | **Not supported like-for-like** — §1. |
| the eight S1 contrasts listed after it | **Supported**, each value and interval verified. |
| "Fixed before the raw result was read (README): S1, the length-only baseline and the score-to-length correlations." | **Partly supported.** The first two are hash-frozen; the third is not — §3. |
| "Added after it was read … the partial correlations … and the spread of the substitution scores" | **Supported** as a statement of intent and consistent with `result.json`'s `post_hoc`; not checkable from file times, because no copy of the first `analyse` output was kept — §3. |

### "What this does and does not show"

| sentence | verdict |
|---|---|
| "It shows where Ensembits' single-frame representation lands … and that the landing is length…" | **Supported.** "a usable similarity" is loose: raw ρ = 0.52 / 0.40 is far from the chance level 0, just not above length. |
| "It does **not** show that Ensembits is worse at representing conformational change." | **Supported**, and the most important sentence in the report. |
| "The cause is the raw cosine on a latent with a large common component." | **Partly supported.** It is a *sufficient* explanation, demonstrated by the centred rows; it is not shown to be the only one — even centred, Ensembits is 0.140 [−0.232, −0.065] below AminoAseed tokens on fold switching. Say "a sufficient explanation" and name the Euclidean-vs-cosine mismatch (§13). |
| "centring is one kind of fix … others, such as whitening, were not tried." | **Supported**, good disclosure. |
| "It does not test what Ensembits is for…" | **Supported.** |
| "The raw score is confounded with length for every tokenizer here … 0.87 or more" | **Supported.** Minimum 0.872. |
| "the partial correlations above are the comparison that removes it" | **Not supported as stated** — §4. |
| "Possible overlap … is not tested." | **True but avoidable** — §5. |
| "The published rows are not re-run …; FoldSeek and ProTokens in particular are shown only as published values." | **Supported.** |
| "The 16 headline contrasts are protocol-matched and corrected (Holm); every other difference … is unadjusted and marked." | **Supported** in `paired_table.csv`, but contradicted by the report's own gloss in "Against chain length alone": "(An interval that excludes 0 is a distinguishable difference…)". The README pins "distinguishable" to mean interval-excludes-0 **and** the Holm step passes; the length contrasts are outside the Holm family, so that parenthetical redefines the word. |

### The figure

| element | verdict |
|---|---|
| title "…centred, it lands within 0.03 of ESM3" | **Overclaim** — §1; and no centred reference row is plotted. |
| filled/open marks, intervals, "published values come with no interval" | **Sound and clearly explained.** |
| row ordering by published fold-switching value, footnoted | **Sound.** |
| "E-RVQ2 and E-RVQ3 differ by under 0.001 in ρ" | **Verified** (0 and 0.00056). |
| x range 0.15–0.92 | **Misleading in one respect:** the chance level 0 is off the axis — §11. The dashed length-only line is a good reference and partly compensates. |
| centred Ensembits (orange) in the same panel as the published open marks | **Risk** — §9. |
| both panels share an axis, splits never pooled | **Sound.** |

---

## D. The three things I would fix before anyone else reads this

1. "within 0.03 of ESM3" in the brief **and in the figure title** (§1) — it is the one claim that is
   false under a like-for-like comparison, and it is the most prominent sentence in the figure.
2. The pre-registration framing (§3) — the frozen README cites two pieces of evidence for its
   ordering, one of which does not exist and one of which points the other way. Everything else about
   the freeze is clean, so this is a two-sentence fix that removes the only real foothold for a
   sceptic.
3. The partial correlations (§4) — add the robustness line and print `partial_paired_table.csv`, or
   stop calling them "the comparison that removes" length.
