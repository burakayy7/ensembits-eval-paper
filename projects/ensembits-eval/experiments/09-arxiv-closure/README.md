# 09-arxiv-closure

The last pass before the paper goes to arXiv. Experiments 01 to 08 left four things that a reader will ask and that can be
answered **on data that already exists, on a CPU, with no new molecular dynamics**: (1) the tokenizer quantizes in three
levels and every comparison so far used the first one, so is the gap between the continuous latent and the level-0 token
just the two levels nobody scored, and are the level-0 flips that happen between two replicas of one state small steps
between neighbouring codes or large jumps; (2) is any of this particular to Ensembits, or do other public structure
tokenizers show the same floors and the same dependence on resolution; (3) is the same-state floor an artefact of
0.2 ns of implicit-solvent dynamics, or does it survive explicit solvent and 100 ns; (4) do the headline contrasts survive
a correction for how many were looked at, and are the tables the paper will quote labelled correctly and checked.

Written 2026-12-25, **before any depth-2 or depth-3 score, any other tokenizer's output on any of the 92 pairs, any ATLAS floor
or any multiplicity-adjusted p-value was computed**. The part above `## Changes after this was frozen` is frozen by its hash
(`preregistered.json`); every scoring stage of `run.py` refuses to run if it changes. Anything added afterwards goes under that
heading, dated, with the reason. Nothing here changes a rule of experiments 04 to 08: the decision rules are theirs and are
applied unchanged to the new measures; what is new is which measures, and which data.

## What was already known when this was written, and what was not

Said first because it limits what "pre-registered" means here.

* **Known:** everything experiments 01 to 08 stored (all their scores, labels and tables); experiment 04's manifest, including the
  geometry of the 92 pairs and the domain-fit of every mover; the headline of every earlier report. In particular the stored
  whole-protein means of experiment 04 were read: the median same-state control has a level-0 flip rate of 0.257 and a mean
  level-0 codeword distance of 1.22 (X-ray), which together put the mean distance of a flip at about 4.7 in codebook units. The
  rule in 1.2 below was written knowing that, and its two reference distances are computed from the codebook alone (below), not
  tuned to it.
* **Not known, and not looked at:** any `flip2`, `flip3`, `cw2`, `cw3` number on any data; the level-0 codes of any structure
  or frame (the distance of a flip, or the rank of one code among another's neighbours); any output of ESM3, DPLM-2 or AminoAseed
  on any of the 92 pairs (the helper programs that built the adapters ran each tokenizer on crambin and on rotated or concatenated copies of
  crambin only, and were told not to tokenize a pair); any property of any ATLAS trajectory (none was fetched: Part 3);
  any p-value of Part 4.
* **Known, and not pre-registered:** the outcome of the independent recomputation of the neural outputs (4.4b), which finished first;
  and that the ATLAS host disallows the agent that was to download it (Part 3), so that part cannot be run here.
* **Who did what.** The adapters (`tokenizers/`), the ATLAS download and frame extraction (`atlas_prep/`) and the independent
  recomputation of the neural outputs for four MD proteins (`results/09-arxiv-closure/audit/`) were made by Opus 5.0 agents; their
  reports are in this directory and have not been taken on trust: what they said was checked against files before it was used.
  The scoring is this directory's code, written by one author and reviewed by none; the thresholds below are conventions that nobody
  but the author has attacked.

## Part 1. The three levels, and how far a flip goes

**The model.** Ensembits quantizes each residue's latent *z* (128-D) in three levels, with codebooks of 2048, 128 and 128 vectors:
the level-0 code is the nearest of 2048 centroids, level 1 codes what level 0 left over, level 2 what was left after that, and the
decoder reads the **sum** of the three codebook vectors. Everything scored so far used level 0 only: `flip` is whether the level-0
code differs, and `codeword` is the distance between the two level-0 codebook vectors. **`codeword` was labelled "sum of codes" in
`paper_tables.py` (experiment 06); that label is wrong. It is the level-0 codeword (`c0`), and Part 4 corrects it.**

**Measures.** Per residue, between two encodings, for depth *k* = 1, 2, 3 (`ensembits_eval/rvq.py`):

| name | what it is | depth 1 is |
|---|---|---|
| `flip1` `flip2` `flip3` | 1 if any of the first *k* codes differs (the tuple of codes is not equal), else 0: "L0", "L0+L1", "L0+L1+L2" | `flip`, bit for bit |
| `cw1` `cw2` `cw3` | the distance between the sums of the first *k* codebook vectors: "c0", "c0+c1", "c0+c1+c2" | `codeword`, bit for bit |

`cw3` is the distance between the quantized latents the decoder reads. `latent` is the distance between the unquantized latents
and is what `cw3` approximates; the difference between them is the quantization error of both encodings.

**Data, nothing new run.**
(i) Experiment 04: its 92 pairs (frozen manifest, SHA-256 `4e428666b42750b724efcef6b5527309bd2c1b83cc1ab32b8b248b9192b05de3`),
P = 1, rebuilt by `hingebench.build_pair` from the same files, 45 movers and 47 controls, X-ray (32 and 35) and cryo-EM (13 and 12).
(ii) The five proteins whose two states stayed apart in the same MD (experiments 05 and 08): AdK, ARF6, LIVBP, EF-Tu and PGK,
from their sealed ensembles through `assay.ensembles`, at experiment 05's 29 frame choices (P = 1, 5, 10 even; ten fps; the ten
single-frame draws; five random sets each of 1, 5 and 10), with experiment 05's classes. The **blind macro** is ARF6, LIVBP, EF-Tu
and PGK (AdK's gaps were known beforehand); the macro over all five is shown beside it. The ensembles are cited in the result files.

**Gates, before any new number is read.** (G1) For all 92 pairs, the whole-protein mean, median and 90th percentile of the five
measures of experiment 04 and their hinge-against-unchanged AUC reproduce experiment 04's stored values to 1e-6. (G2) For every
protein and all 29 frame choices, the held-out score, same-state mean, between-state mean, residue-level AUC and pair-level AUC of the
seven measures of experiment 05 reproduce its stored values (experiment 05's for AdK and ARF6, experiment 08's for the other three)
to 1e-6. (G3) `flip1` and `cw1` equal `flip` and `codeword` bit for bit (`checks/check_rvq.py`). If a gate fails, nothing further is
scored and the report says which.

### 1.1 Does a deeper token close the gap to the latent?

*The gap.* Experiment 05's Q: held-out `latent` minus held-out `flip`; in experiment 04, AUC(`latent`) minus AUC(`flip`).

*The contrasts.* For each depth *k* of each family (flip: `flip1`, `flip2`, `flip3`; codeword: `cw1`, `cw2`, `cw3`): `latent` minus the
depth-*k* measure, by the rules that already exist, unchanged:

* **Five MD proteins**, held-out score at P = 1, 5, 10: per protein `multiframe.verdict` on the 36 per-triple gaps (`adds` if every one
  is above 0 and their mean at least +0.05; `loses` the mirror; else `reflects`); the macro label by `multiframe.macro_verdict`
  (the mean of the per-protein gaps at least +0.05 and every protein's above 0); and **the label that survives a change of frames**
  (`sweep.robust_label`: at P = 10 the even set, the farthest-point set and at least four of five random sets must agree; at P = 1 the
  even frame, the ten draws averaged and at least four of five random frames; at P = 5 the even set and at least four of five random
  sets). The same for the gain from one frame to ten (V2: Δ`latent` − Δ depth-*k*). The primary reading is **the blind macro at P = 10,
  robust label**; P = 1 and P = 5 and the all-five macro are shown beside it and decide nothing.
* **Experiment 04**, whole-protein mean at one frame, X-ray as primary and cryo-EM beside it: the difference of the two AUCs with
  experiment 04's paired bootstrap (movers and controls resampled separately, 4000 draws, seed 0) and its rule
  (`hingebench.verdict`: `adds` if the difference is at least +0.05 and the interval is above 0; `loses` the mirror; else `reflects`).
  And the localisation (hinge against backbone-unchanged residues): the per-mover AUC of each measure, and the mean difference over
  movers with the same rule, read only where at least 8 movers have both classes.
* **Does a deeper level help the token itself:** `flip2` and `flip3` against `flip1`, `cw2` and `cw3` against `cw1`, held-out, by the
  same rules in the MD proteins.

*The reading.* In a data set, the latent's lead over the depth-*k* measure is **closed** at *k* if its label that survives a change of
frames (MD) or its label (experiment 04) is not `adds`; **narrowed** if it is still `adds` and the macro gap (MD) or the difference
of AUCs (experiment 04) is at most half of the depth-1 one; **not closed** otherwise. The report gives this status for each family and
depth in the two primary readings (the blind macro at P = 10, and experiment 04's X-ray whole-protein AUC) side by side, and says
whether they agree. Where they agree the sentence is that a deeper token *closes*, *narrows* or *does not close* the gap; where they differ
the sentence says they differ and no summary is made. `closed` is never stronger than "the latent does not clearly lead", which is not
"equal" (`reflects` means *could not tell*). It is said separately for the flip family and the codeword family.

*What is also reported, because a deeper exact match can look better only by running out of room.* For every measure at every depth: the
same-state floor (the mean over same-state pairs and residues), the between-state mean, their ratio, the pair-level AUC, the share
of residue decisions of the held-out test that were not ties, and, for the flips, the chance level of two independent codes at that
depth matching (the sum of squared usage of the depth-*k* code tuples among the residues scored). A deeper flip whose floor is near 1
cannot lead to anything and is reported as saturated.

### 1.2 How far does a level-0 flip go?

*Reference distances, computed from the level-0 codebook alone before any data was touched:* `nearest`, the median over the 2048 codes
of the distance to the nearest other code (3.58); `pair`, the median over all pairs of distinct codes (14.95); `midpoint`, their
geometric mean (7.31), the convention used below to call a distance small or large. For a flip from code *a* to code *b*: its
**distance** ‖*c*<sub>a</sub> − *c*<sub>b</sub>‖ and its **rank**, the place of *b* among *a*'s neighbours in the codebook (1 = the nearest
other code, 2047 = the farthest); a flip to one of the *k* nearest codes would happen by chance with probability *k*/2047.

*What is computed.* Over the flipped residues only (the conditional distribution, given `flip` = 1): the number of flips, the median, mean and
quartiles of their distance, and the share with rank at most 1, 3 and 10 against their chance.
**Experiment 04**: pooled per group (X-ray controls, X-ray movers, cryo-EM controls, cryo-EM movers), over the unmasked residues; and as a per-pair
median (pairs with at least 5 flips), with the AUC that a mover's median conditional distance exceeds a control's and its bootstrap
interval. **MD**: for each protein at P = 1, 5, 10 even, pooled over the same-state pairs and over the between-state pairs, and the
between-state flips at the hinge and at the backbone-unchanged residues of experiment 05's trimmed classes.

*The reading* (a convention, said so): the flips of a group are **minor** if their median distance is at most the midpoint (7.31) and
**large** if it is above; the shares of rank at most 3 and 10 against chance are reported as the second look and a group is called
**neighbour-code flips** only if it is minor and the share of rank at most 10 is at least 25 times its chance (0.49%), that is 12%
or more. Movers' flips **go farther than** controls' if the AUC of the per-pair medians is above 0.5 with its interval above 0.5.
Said in a sentence per group, with the numbers; a flip of a residue at a hinge is not expected to be small and the report says
whether it is.

## Part 2. Other public structure tokenizers on experiment 04's pairs

**What is run.** The 184 structures of experiment 04's 92 pairs: the aligned N, CA, C array of each side exactly as Ensembits was given it
(`dump_inputs.py pairs`, from the frozen manifest; the dump's index hash is recorded in `tokenizers/tokenizers.json`), one frame each, P = 1. Each tokenizer runs
through its own adapter (`tokenizers/adapter_*.py`), in its own interpreter (`-I`), on the authors' code at a pinned commit and their released weights, unchanged;
the adapter prepares the input, calls their model and reads what it returns, and writes one token per residue and, where the model exposes one, the continuous
vector **before** quantization (the "latent"). No licence was accepted and no login used for any of them. A tokenizer is used only if its adapter passed its own
self-test before any pair was tokenized (the same tokens after a random rotation and translation, and on a second run; recorded in its `*.md`) and tokenizes at
least 95% of the 184 structures; below that it is reported **incomplete** with the reasons, never as a zero or a pass. Tokens are compared residue by residue over
the pair's unmasked residues, exactly the residues experiment 04 used.

**The tokenizers.** Candidates, in the priority order of the request: the DPLM-2 structure tokenizer, AminoAseed, and ESM3 (GeoBPE and Foldseek's 3Di were the reserve
if fewer than two of these were usable; they are not needed). The list that is used is `tokenizers/tokenizers.json`, each with the commit of its code, the SHA-256 of its
weights, its vocabulary size, whether it exposes a continuous latent, and the SHA-256 of its adapter. That file, the adapters and `part2.py` are **frozen by their hash in
`tokenizers_frozen.json`** (`run.py freezetokenizers`) after the adapters' self-tests and **before any of the 184 structures is tokenized**, and `tokenize` and `tokscore` refuse to run
if any of them has changed: a second freeze, later than this README's because the adapters did not exist when it was written, and earlier than any number they produce. A candidate that
is dropped is dropped with its reason in the report; one that is listed and passes its self-test is scored and reported whatever it shows. No tokenizer is added after its numbers are seen.

**What is computed, per tokenizer, for X-ray and cryo-EM separately** (`part2.py`), with experiment 04's rules and resampling (movers and controls resampled
separately, 4000 draws, seed 0), whole-protein mean at one frame:
1. **Same-state floor:** the median, quartiles and range over the control pairs of the per-pair mean `flip` (token differs) and, where exposed, `latent` (the
   distance between the two pre-quantization vectors), and the **chance flip** beside it: one minus the probability that two residues drawn from that tokenizer's own token usage over
   these 184 structures get the same token.
2. **Resolution:** the Spearman correlation, over the X-ray controls (and separately the movers) with a resolution on both sides, of the pair's mean `flip` and `latent`
   with the *worse* of the two resolutions (experiment 04's post hoc choice, kept), where at least 8 pairs have one. Descriptive; no label.
3. **Whole-protein AUC** that a mover's pair mean is above a control's, for `flip` and for `latent`, with the bootstrap interval; and the difference `latent` minus `flip`
   by experiment 04's rule (`adds` if at least +0.05 with an interval above 0; `loses` the mirror; else `reflects`).
4. **Rigid-domain against local movers** (the definition in 4.2: a dynamic domain found with a rotation of 20 degrees or more, or not), each group's AUC
   against all controls of the same method.
5. **Against Ensembits on the same pairs:** this tokenizer's `flip` and `latent` AUC minus Ensembits' (level-0 `flip` and `latent`, stored by experiment 04), with the same resamples
   and the same rule. Said as a difference between two models on a small sample, not as a ranking.

*What is not compared:* raw floors across tokenizers (vocabularies differ: Ensembits' level 0 has 2048 codes, the others their own; the chance flip is quoted with every floor), and
raw latent distances (the scales differ; AUCs and ranks are compared). *The reading of "the same pattern as Ensembits"* is three statements, each scored on its own in
X-ray: the median control `flip` is at least 0.20 (a floor not near zero); the resolution Spearman correlation of the controls' `latent` is at least +0.3 (worse structures move more); and
`latent` is not `loses` against `flip` in whole-protein AUC (the continuous vector separates movers at least as well as the token). *Training data:* none of these tokenizers' training
sets is known to exclude the 92 pairs (several train on the whole PDB); the floors are floors on possibly-seen structures and say nothing about unseen proteins. The one that states its
corpus (ESM3, 236 million structures) states no hold-out.

*What binds the rule:* this README's hash, and `tokenizers_frozen.json`, which holds the hash of `part2.py`, of `tokenizers/tokenizers.json` and of every adapter.

## Part 3. Explicit solvent: is the floor an artefact of 0.2 ns of implicit solvent?

**Where this stands at the time of writing, said first.** The trajectories are **not in hand and cannot be fetched by the agent that
prepares them**: `https://www.dsimb.inserm.fr/robots.txt` (807 bytes, SHA-256 `862cf390f5d21d23247efe256c0f30e2f4e15d759a4600ec87b7fc54f2db5455`,
read 2026-12-25) lists 23 user agents, three of them Claude's (`ClaudeBot`, `anthropic-ai`, `Claude-Web`), each with `Disallow: /`, and has no entry
for any other. The helper stopped there; it made three requests, all for that file, and none to any ATLAS page, and **nothing was fetched by another route**
(not with another user-agent, not through a mirror, not by a second agent). The robots file restricts this agent, not a person: the data are
published for this use and the site ships its own downloader. What is finished is everything that does not need the files: the rule that
chooses the chains, the training-overlap filter, the scripts that turn a download into frames, the scoring and the decision labels
below. They are frozen with this README so that whoever supplies the files cannot choose the chains or the labels after seeing them.
**If no one supplies them, this part is reported as not done, and no sentence of the report rests on it.**

*The chains.* ATLAS's own chain list, as downloaded by whoever fetches it, filtered by `atlas_prep/select_chains.py` (frozen by the hash below),
in this order: (F1) drop a chain whose PDB id is among the ids of the MISATO or BioEmu-CATH caches of the authors' archive (17,983 ids, from
`results/06-paper-closure/authors_archive_cache_names.json.gz`; the mdCATH evaluation ids are recorded and not filtered on); (F2) 16 to 350 residues;
(F3) one chain per PDB entry; (F4) drop a chain the list marks as holding modelled residues, where the list says so. Then three length buckets
(16-120, 121-200, 201-350) crossed with the structural class the list gives (or none, and the rule then uses length alone, said here in advance);
within a bucket chains sorted by (PDB id, chain id); a round-robin over buckets, one chain a turn, until **20** (at least 15 are needed, below which
this part is not run). A chain that fails a download or an extraction check is dropped with its reason and replaced by the next in the same bucket.
The rule uses metadata only, and was written before any ATLAS chain list was seen. Which package of the trajectories is used (the one with
1,000 frames a replica or the one with 10,000) is whatever the person downloads and is **named on every number**; the frames are
`backbone.choose_frames(n, P, "even")` of the `n` frames each replica has, so the ten frames of P = 10 are spread over the whole 100 ns either way.

*What is computed* (`part3.py`, from `frames.npz` of each chain, three replicas R1, R2, R3 of one chain, the N, CA, C of the chosen frames, and each replica's
C-alpha RMSF over every frame it has): for P = 1, 5, 10, the three same-state pairs R1-R2, R1-R3, R2-R3, and per chain the **floor** (the mean over the three pairs
and all residues) of `flip` (L0), `flip3` (L0+L1+L2), `latent`, `z_pool` and `jaccard` (and `codeword`, `c0+c1+c2` and `descriptor` beside them); the chance
level of the level-0 flip from the token usage in that chain; and, over the residues without the first and last five, the **Spearman correlation** between each
measure's per-residue floor (mean over the three pairs) and the mean over replicas of the RMSF, for chains with at least 30 such residues.
**Compared with** the five MD proteins' floors (experiment 05 and 08, even frames, the same measures, from this experiment's own scores, which reproduce them to 1e-6).

*The reading* (conventions, said so). For each measure and P, the ATLAS **median** floor over the chains against the **range** of the five proteins: `below`, `within` or `above`,
with how many chains are outside. "The floor falls with P" if it is lower at P = 10 than at P = 1 in at least 80% of the chains. "The floor tracks flexibility" if the median
RMSF correlation of a measure is at least +0.3 and at least 75% of the chains have a positive one, with an exact (or, above 20 chains, seeded Monte Carlo) two-sided sign-flip p over
the chains' correlations. The comparison is across a **settings change on purpose** (explicit TIP3P-type water and 100 ns against implicit GBn2 and 0.2 ns, different proteins, and
frames spread over a hundred times as much time): it is the question asked, so it is described and **never subtracted into a verdict**; a floor in ATLAS that is above the MD
range says the floor is not an artefact of short implicit-solvent runs, one that is below says it is smaller in explicit solvent or over these chains, and neither is a statement about
the tokenizer's noise on a different protocol.

*What binds the rule:* this README's hash, and `atlas_frozen.json` (`run.py freezeatlas`), written once the chain list and every chain's `frames.npz` are in hand and before any
floor is scored: it holds the hash of `atlas_prep/select_chains.py`, `extract_frames.py`, `training_overlap_sets.py`, `chains.json`, `part3.py` and each `frames.npz`, and `atlas` refuses to run if
any has changed. Until then `atlas` writes only a result that says **not done**.

## Part 4. Statistics and table hygiene

**4.1 Holm-Bonferroni on the headline contrasts.** One family of **15** tests, α = 0.05, Holm's step-down on the p-values below, and
also within each experiment's own family (8 and 7). Whatever is adjusted is a *check* on a rule that already decided; it adds no label.

* *Experiment 04 (8):* the AUC of `latent` against the AUC of each of `flip`, `jaccard`, `descriptor` and `codeword`, in X-ray and in
  cryo-EM (whole-protein mean, one frame). The p-value is the two-sided tail of experiment 04's own paired bootstrap (4000 draws, seed 0):
  2 × min(P(*d*\* ≤ 0), P(*d*\* ≥ 0)), each tail counted as (1 + hits)/(4001). An approximation, not an exact test.
* *Experiments 05 and 08, the blind macro (7), at P = 10 even, from the stored per-triple gaps:* M1 `latent` − `flip` (held-out);
  M2 `latent` − `jaccard`; M3 `latent` − `descriptor`; M4 Δ(1→10) `latent` − Δ `flip`; M5 the same against `jaccard`; M6 against `descriptor`;
  M7 `latent` − `z_pool`. Per protein, the unit is the **reference replica** (six per protein; the 36 triples are six blocks of six that
  share one reference): the mean gap of each block, and an exact two-sided sign-flip test over the six values (smallest possible
  p = 2/64 = 0.031). The four proteins' p-values are combined by **Fisher's method**. Beside it, the exact sign-flip test over the four
  protein means, whose smallest possible two-sided p is **2/16 = 0.125**: no test that treats proteins as the units can reach 0.05 with four
  of them, and the report says so rather than leaving the reader to find out. Over all five proteins the smallest is 0.0625.
* *The limits, said where the numbers are:* the six reference replicas of a protein share held-out and other-state replicas, so the
  sign-flip test treats as exchangeable values that are not independent, and is anti-conservative by an amount not measured here;
  Fisher's combination asks whether the effect is there in *these four systems*, not whether it would be in a new protein; and the
  family is the set of contrasts I chose to headline, which is itself a choice.

**4.2 Experiment 04 without the pairs that share an entry with the tokenizer's training data, and by type of motion.**
(a) The 8 pairs (4 movers, 4 controls, all X-ray) with an entry whose PDB id is in the MISATO or BioEmu-CATH caches of the authors' archive
(`results/06-paper-closure/exp04_training_overlap.csv`, `either_in_training`) are left out; AUCs, their differences and labels are recomputed.
It **changes** if any AUC moves by 0.02 or more or any label changes; either is shown first. (b) Movers are split by experiment 04's own
domain-fit, written before any score of that experiment: **rigid-domain** if a dynamic domain was found that turns by 20° or more (its
`medium` and `large` motions: 22 X-ray and 8 cryo-EM movers), **local** otherwise (`small`, under 20°, or none found: 10 X-ray and 5
cryo-EM). The AUC of each group of movers against all controls of the same method, for every measure of experiment 04 and the depth
measures of 1.1, with intervals; and, in the localisation, the median per-mover AUC. Descriptive: no label is attached to a comparison
between the two groups, because they are of different sizes and are not independent samples of motions.

**4.3 Experiment 08's chain gap.** A table of intact chains (AdK, ARF6, LIVBP) against gapped ones (EF-Tu, PGK: a loop built from SEQRES,
simulated, and left out of every frame's backbone): the held-out scores, the flip floor, Q and the P = 1 to P = 10 gain, per protein.
Three proteins against two is a table, not a test; the report says whether the two gapped proteins sit inside the range of the intact
ones on each quantity and nothing more.

**4.4 Labels, audit, tables.**
(a) The `codeword` label is corrected to "L0 codeword (c0)" everywhere it is quoted; `paper_tables.py` is the only place that called it
a sum, and the correction is recorded in `results/09-arxiv-closure/label_correction.md` with the lines changed.
(b) The independent recomputation of neural outputs (experiment 06's C1) did not keep a token-by-token check against the authors' own
inference script for ARF6 and was never run on experiment 08. It is run for **ARF6, LIVBP, EF-Tu and PGK** at P = 1, 5, 10 by a second
author with their own code and the authors' library (`results/09-arxiv-closure/audit/`): the seven measures' floors, between-state means,
ratios, pair AUC, residue AUC and held-out scores at tolerance 1e-5, and every token against the authors' inference script. If it does not
finish, it is reported **not done**, not passed.
(c) `paper_tables.md` and its figures are rebuilt by a script from the stored results of **experiments 01 to 09**, to
`results/09-arxiv-closure/`, including the five-protein P = 10 contrasts, the λ sweep over five proteins (experiment 08) and this
experiment's results; hashes, frozen-README checks, git state of every experiment, sealed ensembles and input structures as before.

## Predictions, written before any of the numbers above was computed

Stated with the confidence I have now; each is scored against the result and none changes a rule.

1. The summed codeword distance closes the gap: `cw3` is not `adds` against `latent` in the blind macro at P = 10, robust label (**65%**);
   `cw2` is not (**50%**).
2. An exact-match flip does not: `flip2` and `flip3` are `adds` against, at P = 10, in the blind macro (**80%**); the same-state floor of `flip3` at
   P = 10 is above 0.8 in at least four of the five proteins (**75%**); and `flip3`'s held-out score is not above `flip1`'s (**70%**).
3. Experiment 04, X-ray: `latent` − `cw3` is not `adds` in whole-protein AUC (**70%**); `latent` − `flip3` is `adds` or the AUC of `flip3` is at most 0.80 (**65%**).
4. The median level-0 flip of a same-state X-ray control is **minor** (at most 7.31) (**80%**); of a cryo-EM control (**75%**); of a same-state MD pair at P = 10 in
   at least four of five proteins (**75%**). Movers' flips go farther than controls' in X-ray (**55%**).
5. At least two of the three tokenizers finish and are scored (**85%**). For each, the same-state flip floor of X-ray controls is above 0.2 (**70%**), the resolution
   correlation (Spearman, X-ray controls, worse-of-two resolution) of the whole-protein latent mean is above +0.3 (**65%**), and the continuous latent separates
   movers from controls at least as well as the discrete token (**60%**).
6. ATLAS: the median level-0 flip floor at P = 10 lies within the range of the five MD proteins' (0.33 to 0.47) (**40%**), above it (**40%**), below it (**20%**);
   the floor falls from P = 1 to P = 10 in at least 80% of the chains (**85%**); the median Spearman correlation of the P = 10 same-state `latent` with the RMSF is
   above +0.3 (**75%**).
7. Holm: every across-protein test over four proteins has a two-sided p of at least 0.125, by construction (**certain**); M1 survives the 15-test family
   (**75%**); none of M5 and M6 does (**85%**); at least five of the eight experiment-04 contrasts survive (**60%**).
8. Experiment 04 without the 8 overlapping pairs: no AUC moves by 0.02 or more (**55%**) and no label changes (**75%**).

Not predicted, because its outcome was known when this README was frozen: **the independent recomputation (4.4b) had already finished**, and its summary was read before this was written
(all 504 required fields of ARF6, LIVBP, EF-Tu and PGK agree to 1.7e-7 at most; 23,094 tokens, none different from the authors' inference script; one residue of PGK sits
6.4e-5 from a level-0 decision boundary and flips between float32 and float64 arithmetic). It is reported in the report as done, from the files it left in `results/09-arxiv-closure/audit/`,
and it is not counted among the pre-registered predictions. Prediction 6 is scored only if ATLAS frames are supplied (Part 3); otherwise it is **not scored**, not wrong.

## What this cannot show

No new simulation was run: the MD proteins are the five that stayed apart for 0.2 ns in implicit solvent, without their ligands, so the
pool is not hinge proteins in general. A depth-3 token in an RVQ is a code *tuple*, whose exact match is a much stricter test than a
single code's, and a floor of 1 for it says the test cannot be passed, not that the tokenizer is noisy. Other tokenizers are run on
the same aligned N, CA, C arrays Ensembits was given, with the choices their adapters record; their numbers are not on one scale, their
training data may contain these structures, and none of this ranks tokenizers. ATLAS is 100 ns of explicit solvent for single chains
chosen by a rule from its metadata; a floor between its replicas is a floor of that protocol, and the comparison with the implicit-solvent
floors is across a settings change on purpose (it is the question), so it is described and not subtracted. P-values here are checks
on stored decisions, with the limits of 4.1. Experiment 04's pair-level and protein-level samples are small (45 movers, 47 controls).

## How it is run

```sh
cd projects/ensembits-eval
.venvs/ensembits-eval/bin/python -I experiments/09-arxiv-closure/run.py freeze        # once, after this README is final
.venvs/ensembits-eval/bin/python -I experiments/09-arxiv-closure/run.py rvq04
.venvs/ensembits-eval/bin/python -I experiments/09-arxiv-closure/run.py rvqmd
.venvs/ensembits-eval/bin/python -I experiments/09-arxiv-closure/run.py rvqcontrasts
.venvs/ensembits-eval/bin/python -I experiments/09-arxiv-closure/run.py freezetokenizers   # adapters' hashes, before any pair is tokenized
.venvs/ensembits-eval/bin/python -I experiments/09-arxiv-closure/run.py tokenize NAME      # per tokenizer, then tokscore
.venvs/ensembits-eval/bin/python -I experiments/09-arxiv-closure/run.py tokscore
.venvs/ensembits-eval/bin/python -I experiments/09-arxiv-closure/run.py freezeatlas        # only if ATLAS frames are supplied
.venvs/ensembits-eval/bin/python -I experiments/09-arxiv-closure/run.py atlas
.venvs/ensembits-eval/bin/python -I experiments/09-arxiv-closure/run.py holm
.venvs/ensembits-eval/bin/python -I experiments/09-arxiv-closure/run.py splits
.venvs/ensembits-eval/bin/python -I experiments/09-arxiv-closure/run.py gapnote
```

## Changes after this was frozen

Written 2026-12-25, after the freeze (`preregistered.json`), each before or beside the stage it concerns. None changes a rule above.

**1. The tokenizer adapters and the ATLAS inputs are frozen by a second hash.** As the README says (Part 2 and Part 3): `tokenizers_frozen.json` was written by `run.py freezetokenizers`
after the three adapters' self-tests and before any of the 184 structures was tokenized; it holds the SHA-256 of `tokenizers/tokenizers.json`, `part2.py` and the three adapters.
No `atlas_frozen.json` exists, because no ATLAS frames exist; `run.py atlas` therefore wrote `atlas_floors.result.json` saying **not done**.

**2. `sweep._p1_average` was widened (a bug that stopped the first `rvqcontrasts` run).** It averaged the ten single-frame draws over the seven measures of experiments 05 and 08 only, so a contrast
that asked for `flip2` on the "P1 averaged over ten draws" basis raised a `KeyError` and no table was written. It now averages whichever measures the stored scores hold. For the seven it behaves as before
(`checks/check_multiframe.py` passes; the stored experiment 05 and 08 scores are not recomputed by it). Found and fixed before any contrast table existed.

**3. The chance level of a deeper flip was added as a stage (`run.py chance`, after `rvqmd`).** Part 1.1 says it is reported; `rvqmd` did not write it. It is the sum of squared usage of the code tuples
(1 − Σp²) over the structures of experiment 04 (per group) and over the frames of each MD protein (P = 1, 5, 10), and changes no label. Result: `rvq_chance.result.json`.

**4. `PROJECT.toml` `imports` and `env/requirements-tokenizers.txt`.** The layout check requires every third-party import to be declared. The adapters import the authors' own packages (`esm`, `vqvae_model`, `byprot`) and `omegaconf`;
they were declared, with a comment saying they are used only by the adapters in their own interpreters (`.venvs/ensembits-eval-{esm3,aminoaseed,dplm2}`), whose `pip freeze` is in `env/requirements-tokenizers.txt`. No existing layout rule was changed. Declaring them made `checks/check_project.py` skip (it looks every declared import up in `.venvs/ensembits-eval`, where these four are not installed); the check now looks up these four in the interpreter that is meant to hold each (`OTHER_INTERPRETERS` in that file), so it passes when those environments are built and skips, as before, when they are not.

**6. `exp08_chain_gap_note.result.json` now cites the ten ensembles behind experiment 08's numbers** (the same list `rvq_md_scores.result.json` carries). It was first written with `ensembles = []` and no reason, which `check_layout` refuses; found by `tools/check_all.py` and fixed before anything read the file.

**5. Deviations of the adapters from a plain run, as their authors (Opus 5.0 agents) reported them and as I checked them against files** (hashes of weights, commits and loading calls were re-checked; the self-test numbers are theirs):
DPLM-2's environment is Python 3.10 (3.11 breaks one of its dependencies), with the authors' CUDA kernel stubbed for CPU, and its cached ESM-IF1 checkpoint is a copy that keeps only `args` and `model`
(the optimizer state, 1.13 GB, is never read: the nine structures tried gave bitwise identical tokens and latents with the whole file and the trimmed one); AminoAseed's training-only `deepspeed` import is stubbed and its checkpoint is loaded
with `weights_only=True` plus `set` allowed; ESM3 runs the pinned v3.1.3 code, not the later MIT-relicensed main branch. All three feed N, CA, C only, with chain-order residue indices, so a chain with a gap is treated as continuous.
They are in each tokenizer's note under `tokenizers/`.

**7. DPLM-2 as it was run: the deviations and the identity check** (from `tokenizers/dplm2.md`; the hashes and the loading calls were re-checked against the files, the nine-structure test is the adapter author's own and was not re-run).
The authors' code is at the pinned commit `8a2e15e53416b4536f03f79ad1f6f6a9cbd5e19d` and the released checkpoint is used as downloaded. What differs from their stated environment, and was kept as run:
(a) **Python 3.10 and torch 2.9**, not their 3.9 and 2.2.0 (cu121): on 3.11 one of their dependencies (`fair-esm`) does not import, and 3.10 does. The run is on CPU.
(b) **The openfold CUDA kernel is stubbed** (`attn_core_inplace_cuda`): `openfold` imports it at module level; encoding never calls it.
(c) **The cached ESM-IF1 file is trimmed.** The tokenizer's constructor downloads the 1,700,450,121-byte ESM-IF1 file (SHA-256 `be4ba36edec22a9bfaa4946ff6b2815f1f19d8a3d7e0eada8b796d5a0eae9fd4`); the copy used keeps only the `args` and `model` entries (566,825,393 bytes, SHA-256 `3f8fb2a5a8b6fd12bd1fa6026f2176ba94f6028dc0516fdcede6dfc88c489c31`),
dropping 1.13 GB of optimizer state that the loader never reads, to stay inside the disk allowance. The authors' loader reports that every parameter of the constructed model is overwritten by the DPLM-2 checkpoint ("0 missing and 0 unexpected keys"), so the pretrained ESM-IF1 values do not reach the output.
(d) **The identity check:** nine structures (the adapter's length sweep, not the 92 pairs) were tokenized once with the untouched 1.7 GB file and once with the trimmed one; **all tokens and all latents were bitwise identical.** The 92 pairs were tokenized with the trimmed file only.
Two runs of the adapter on crambin also gave identical tokens and bitwise identical latents, and 0 of 46 tokens changed under a random rotation and translation. A property of the quantizer, not of these deviations: it takes the sign of 13 latent coordinates, and about 0.29% of the residues the adapter tried lie within 4e-4 of a sign boundary, so a small part of the same-state floor can come from rounding alone.

**8. ESM3: what was run, and the licence wording** (written 2026-12-25, at the request of the person running this; no legal reading is chosen here).
The ESM3 structure encoder was run from the pinned `v3.1.3` code with the `esm3-sm-open-v1` weights (SHA-256 `467acbae…704f40`, matching the file named in `tokenizers/tokenizers.json`). The release text at `v3.1.3` designates the weights as non-commercial; they were used strictly for non-commercial academic evaluation, and no weights are redistributed (none is in this repository: `vendor/` and `data/` are git-ignored).
The project's current `main` branch and its model card state the MIT licence. Nothing in this experiment depends on which reading is the right one, and none is asserted.

**9. Part 3 is still not done, and why** (2026-12-25). `www.dsimb.inserm.fr/robots.txt` disallows the whole host to three agent names that are Claude's (`ClaudeBot`, `anthropic-ai`, `Claude-Web`) and to twenty others, with no catch-all entry. The person running this said the directive is aimed at bots and can be ignored; the file does name Claude agents, so this agent did not fetch from the host, with its own name or any other. ATLAS ships its own downloader, so the data can be fetched by a person; `atlas_prep/README.md` section 9 lists the steps, and everything after the download is local and already written. Part 3 and every sentence that depends on it stay "not done" until frames exist (`atlas_frozen.json` is written by `run.py freezeatlas` when they do).

**10. One ATLAS chain was supplied (2026-12-26); Part 3 is still not done.** The person running this downloaded `2wzb_A` (human PGK1, 416 residues) from ATLAS
(`2wzb_A_analysis.zip`, SHA-256 `b3c2127e23cc16cd34adef9f16917bd239a4094edf19a0ccf4f9e77816ac7422`; the package's own README prints the licence as CC-BY-NC 4.0). One chain does not meet
Part 3's "at least 15", and this one is outside its rule (F2: 416 residues, the limit is 350). It was run as its own matched pilot, **experiment 10** (`experiments/10-atlas-pgk-pilot/`, README frozen by hash before
any frame was opened; `results/10-atlas-pgk-pilot/report.md`). Nothing here changed: `run.py atlas` still writes "not done", prediction 6 is still not scored, and no sentence of this experiment's report rests on the pilot.
**A correction to item 9 and to `atlas_prep/README.md`:** "nothing was fetched by another route" and "no ATLAS page was fetched" describe this experiment's helper and nothing else. An earlier session
(the experiment 06 survey, 2026-12-23) had fetched ATLAS site pages, `parsable.zip` and the table of 1,938 chains with the client name `survey-client`, before the robots file was read on 2026-12-25; that table, left in a
temporary directory of that session and not in the repository, is what `2wzb_A` was chosen from. The licence line is therefore taken from the package's own README, as downloaded by the person running this.

