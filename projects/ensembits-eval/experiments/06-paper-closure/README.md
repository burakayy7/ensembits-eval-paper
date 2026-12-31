# 06-paper-closure

Closes the evaluation so a paper can be written from it. Experiment 05 left
four things open: the P = 10 results rest on **two** proteins that stayed apart
(AdK and ARF6); a heavy loss weight (λ = 10) in the one checkpoint that was
used might be what makes the level-0 token coarse and the set encoder look
worse than pooling single frames; three of its numbers were never recomputed
by anyone but me; and the 16-neighbour sets include the residue itself, where
the brief says they do not. This experiment does the part of each that can be
done without a new design, and says plainly which part cannot.

It has three parts.

- **A. More movers** (the P = 10 sample size). Public multi-frame MD is checked
  first; new short simulations only if that cannot serve. **Not yet decided**:
  see "Part A" below and the heading "Changes after this was frozen", where its
  rule is written, dated, and frozen separately, before any new frame is read.
- **B. Other checkpoints** (the λ sweep), on frames that already exist. CPU only.
- **C. Audit and packaging**: an independent recomputation of the neural
  outputs for LAO, MBP and ARF6, a sensitivity table for slot 0 of the
  neighbour sets, and `paper_tables.md` with figures, every hash, and a
  list of what was not tested.

This file was written **before any Ensembits score of this experiment was
computed** (Parts B and C), at the time recorded in `preregistered.json`, which
holds the SHA-256 of everything above the heading "Changes after this was
frozen". `run.py` refuses to score if that text has changed. Anything added
afterwards goes under that heading, dated, with the reason. Nothing below uses a
result of this experiment; where it uses an earlier one it says which.

**Review.** The design of this experiment has had no independent review. Agents
asked to screen candidate movers and to recompute the neural outputs were
stopped by the model's safeguards (a platform message, not a finding) on Opus;
what could be rerun is rerun, and the report says what ran on which model. The
thresholds below are conventions that nobody but the author has attacked.

## Part B: do the other published checkpoints change the answer?

**The question.** Experiment 05 found, on AdK and ARF6 at ten frames, that
(i) the continuous latent beats the level-0 token flip by about +0.17 and +0.20 in
the held-out test (the "quantization gap"), (ii) the plain mean of ten
single-frame latents scores slightly *higher* than the set encoder's latent
(`z_pool` against `latent`: +0.019 and +0.016), and (iii) the level-0 token still
flips for 47% and 39% of residues between two replicas of one state at ten frames
(the "flip floor"). The reported checkpoint was trained with a loss weight
λ = 10 on the SFTD term. If that weight is what makes the token coarse or the
set encoder different from a pooled one, the checkpoints trained with a smaller
weight will not show it.

**The checkpoints.** The authors' Zenodo deposit (DOI 10.5281/zenodo.23936269, one
zip, 25.5 GB, archive SHA-256 as given in their README `844dcd53…aea787c`) holds
the "λ sweep and ablation runs" as `output/ensembits_bm_lam<λ>_rv/{best.pt,
config.json, stats.npz}`. Only those three small files per checkpoint were read,
by HTTP range requests against the zip (the zip's CRC-32 of each member is
checked when it is read); the 25 GB archive was not downloaded and its hash was
not verified here. Checkpoints used, 11 of them plus one, all `RVQVAETokenizer`, three
levels [2048, 128, 128], 256-D descriptor, 128-D latent, identical `stats.npz`.
The weight is `args.consistency_mse_weight` in each `config.json` (that is the
SFTD weight; the check below reads it and refuses a member whose folder name and
config disagree):

| λ | 0 | 0.05 | **0.1** | 0.25 | 0.5 | 1 | 5 | **10** | 50 | 100 | 500 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| member | `…lam0_rv` | `…lam0p05_rv` | `…e0_rv` | `…lam0p25_rv` | `…lam0p5_rv` | `…lam1_rv` | `…lam5_rv` | `…lam10_rv` | `…lam50_rv` | `…lam100_rv` | `…lam500_rv` |

`…e0_rv` is the λ = 0.1 model: its config says `consistency_mse_weight` 0.1 and
the authors' own test file labels it "λ = 0.1 (e0)". (An earlier draft of this
file said there was no λ = 0.1 checkpoint in the archive; that was wrong, and
was corrected before anything was scored.) One more member, `…nosftd_rv`, is run
beside them and is **not** one of the eleven: it is trained without SFTD at all
(no random frame count in training, weight 0), where λ = 0 still runs both SFTD
branches. Every published checkpoint is 256-D; **no 192-D checkpoint is in the
archive**, so whether the arXiv v1 model the brief mentions is the same weights as
`e0` cannot be told from here and is not claimed.

Not used: `vq2048` (a one-level quantizer: a different question) and the
AminoAseed / ESM3-struct retrains (other tokenizers).

The SHA-256 of every file used is recorded in `checkpoints.json` when the
checkpoints are verified. **Gate 1:** the archive's `lam10` `best.pt` must be
byte-identical to the pinned `bioemu_cath_misato_lam10/best.pt`
(`f2023eb6…61d39b4`); if it is not, the λ = 10 arm is a different model and the
whole Part B is reported as "not the pinned model". Loading goes through
`model.Tokenizer(checkpoint=(directory, expected_sha256))`, which refuses a
different hash and uses the authors' own `load_model` (weights loaded with
`weights_only=True`).

**The frames and measures.** Experiment 05's sealed ensembles of the two proteins
that stayed apart: AdK (`run_0118_4ake_sample`, `run_0119_1ake_sample`) and ARF6
(`run_0120…`, `run_0121…`; ids as in `experiments/05-…/runs.json`). Frame
choices `P1` (frame 50), `P5` (0, 25, 50, 74, 99) and `P10` (0, 11, …, 99), the
choice Experiment 05 called `even`; nothing else. All seven measures, from
`multiframe.py`, computed exactly as in Experiment 05. Three of them (`jaccard`,
`descriptor`, `angle`) do not use a trained checkpoint's weights and must come
out **bit-identical at every λ**; if they do not, something other than the
checkpoint changed and the run stops.

**Gate 2.** With the λ = 10 arm, every held-out score, same-state mean,
between-state mean, pair AUC and residue AUC at P1, P5, P10 for both proteins must equal
`results/05-multiframe-hinge-benchmark/scores.result.json` to 1e-6.

**Contrasts and the decision rule** (the rule of Experiment 05, `multiframe.verdict`
on the 36 per-triple gaps, margin 0.05, per protein, at P10; P1 and P5 are
descriptive):

| name | quantity | what it says |
|---|---|---|
| Q | held-out `latent` − held-out `flip` | the quantization gap |
| W | held-out `z_pool` − held-out `latent` | the pooling advantage over the set encoder |
| F | same-state mean of `flip` (the floor) | how many level-0 tokens differ between two replicas of one state |
| G | held-out `latent` at P10 − at P1 | what ten frames add to the encoder |

For Q and W the label of Experiment 05 (`adds`, `loses`, `reflects`) is computed
at every λ for each protein. For F and G the quantity itself is compared.
For a contrast *X*, write *x(λ)* for its value (or its label) at λ and call a
checkpoint **different from λ = 10** if its label differs from the λ = 10 label
(Q, W) or if |*x*(λ) − *x*(10)| ≥ 0.05 (F, G), in *both* proteins, in the same
direction for F and G.

- *X depends on λ*: at least 4 of the 7 checkpoints with λ ≤ 5 (0, 0.05, 0.1, 0.25, 0.5, 1, 5) are different from λ = 10.
- *X does not depend on λ*: none of the 10 other λ checkpoints is different from λ = 10 in either protein.
- *Mixed*: anything else.

`nosftd` is reported beside the others with the same difference test and does not
enter either count. The λ = 10 labels are Experiment 05's (Q: `adds` in both; W:
`reflects` in both). Whatever the labels are, the report gives the numbers for
every checkpoint in a table, the Spearman correlation of each quantity with log λ
over the ten nonzero values (λ = 0 shown separately), and the absolute held-out
scores (a checkpoint that separates the states less well in absolute terms changes
the contrasts for a reason that is not the one being asked about, and the report
says so).

**Experiment 04 subset.** At one frame per structure the pooling contrast is
empty (`z_pool` equals `latent` at P = 1), so only the quantization gap can be
asked. The ten pairs are fixed by a rule: among the included X-ray proteins that
have both a mover pair and a control pair in the manifest (`matched`), the five
with the fewest aligned residues in the mover pair, ties broken by pair id,
each with its control pair. (By the manifest of 2026-12-22 that is AdK, LAO, GluA2, DapF and GGBP; the
code derives the list and stops if it differs.) For each λ the report gives, over the five
movers, the mean per-residue `flip`, `latent` and `codeword` change, the mean
localisation AUC (hinge against unchanged residues; Experiment 04's definition) of
each, and over movers against controls the whole-protein separation. **Gate 3:** at
λ = 10 the per-pair whole-protein means must equal `results/04-…/scores.result.json`
to 1e-6. No decision label is attached; the report says whether the order
`latent` > `flip` in localisation changes with λ, and by how much. As an
extension that decides nothing, the same is run on every pair Experiment 04 scored
(92; it took 28 s for one checkpoint).

## Part C: audit and packaging

**C1. Independent recomputation of the neural outputs.** A second author's code,
written from this file and Experiment 05's definitions and the authors' own
library (nothing imported from `ensembits_eval`), recomputes `flip`, `latent`,
`codeword`, `descriptor` and `z_pool` for LAO, MBP and ARF6 at P1, P5, P10 and
compares every stored floor, held-out, localisation and rigid number to
`scores.result.json`. The tolerance is 1e-5 (CPU float32); any larger difference is
reported with its cause, whichever side it favours. This was assigned to an agent
(see the report for which model ran it and whether it finished); if it does not
finish it is reported as **not done**, not as passed.

**C2. Slot 0.** The 16-neighbour sets of this project follow the authors' descriptor
code and include the residue itself (15 others); the paper's text describes 16
nearest neighbours of a residue and the brief says "excluding". Everything in
Experiments 03 to 05 used the set as the authors' code builds it. Here
`baselines.neighbour_sets(include_self=False)` takes the residue out and uses the
15 others, and the following is recomputed both ways:
- Experiment 05, all four proteins, P1, P5, P10: the `jaccard` same-state floor,
  between-state mean and held-out score, the class sizes (hinge, unchanged,
  rigid, after the trimming rules of Experiment 05), the localisation excess AUC
  of `jaccard`, the rigid-core AUC and leak of all seven measures, and the labels
  of Experiment 05's V2 contrasts that involve `jaccard`.
- Experiment 04, every pair it scored: the class sizes (moving, rigid), the
  `jaccard` whole-protein mean per pair, its mover-against-control separation, and
  the mean localisation AUC of `jaccard` and of the other four measures against
  the moving-against-rigid classes.
- **Gate 4:** computed with the residue in its own set (the default), every number
  above must equal Experiment 05's and Experiment 04's stored scores to 1e-6 and the
  class sizes must be equal; otherwise the without-slot-0 numbers are not interpreted.
- A change is **flagged** if any held-out score or AUC moves by 0.02 or more, any
  class size by 10% or more, or any V2 label changes. Anything flagged is shown
  first; nothing is hidden because it is small. The neural measures do not change
  with slot 0 (they use the authors' descriptor, which is unchanged); only the
  classes they are scored against can.

**C3. `paper_tables.md`.** Written by a script from the result files and not by
hand: `paper_tables.py` reads the JSON and CSV results of Experiments 02 to 06
and prints their numbers, the frozen-README SHA-256 of each experiment, every
ensemble's spec hash and code revision (`Ensemble.cite()`), the pinned commit
and checkpoint hash, the SHA-256 of every input structure and result file, the git
commit of each experiment's directory (an experiment whose files are not committed
is marked so; no commit hash is invented), and figures as PNG and SVG with the
same numbers in a CSV beside each. It ends with "Scope and not tested". Figures
are for print: no colour-only encoding, labels in the figure, the number of
proteins in the caption.

## Part A: more movers (rule written later, frozen separately)

Two things are written here and nothing else, because the rest depends on
facts not yet in hand.

1. **The check for public ensembles comes first**, and its result is reported
   whichever way it goes: which public multi-frame MD sets exist for open/closed
   single-chain hinges, which overlap the tokenizer's training data
   (BioEmu-CATH, MISATO) or its evaluation data (mdCATH), and what an ingestion
   into this project would need. Any such frames would have to be sealed by the
   platform (`assay.ensembles`) before this project may read them, which is a
   platform change made on its own; this experiment does not make it.
2. **New simulations are run only if the total estimated molecular dynamics time
   is under 3 hours**, from the wall times measured here (ARF6 16 min per state,
   LAO 24 to 25, MBP 44 to 50, each for three replicas) and not from a guess about
   a protein of another size. The simulation settings, the stay-apart rule (C1,
   C2, C3 of Experiment 05, thresholds 0.90, 1.25 × and 0.5 ×) and the scoring
   code are those of Experiment 05, unchanged. A protein whose states do not stay
   apart is reported as `incomplete — did not stay apart` and is never pooled.
   Which proteins, and why, is written under "Changes after this was frozen"
   before the first run starts, with the screening evidence.

The brief's other option, "keep the closing ligand parameterised", is **not done**:
`openmm.sample` has `keep_hetero`, which keeps ligands only for those whose
residue templates the force field already has (ions, standard residues). A
bound sugar or an ATP analogue has none, and a ligand pipeline in the platform is
its own change with its own tests (root CLAUDE.md, "Work in one project at a
time"). A mover held shut by a metal ion could use `keep_hetero`; none is on a
list yet.

## Predictions, written before any score

Held with the confidence shown. They are about Part B and C2; Part A has
nothing to predict until its movers are named.

1. Gate 1 passes (the archive's λ = 10 is the pinned file), 90%.
2. Gates 2 and 3 pass, 95%.
3. `jaccard`, `descriptor`, `angle` are bit-identical across checkpoints, 95%.
4. **Q does not depend on λ**: the quantization gap stays above +0.10 at every λ in both
   proteins, 65%. The alternative (it is much smaller at λ ≤ 1) is what the heavy-SFTD
   story would predict, and I give it 25%.
5. **F does not depend on λ**: the flip floor at P10 stays between 0.30 and 0.55 at every
   checkpoint in both proteins, 70%. A floor this high is the discretisation of a
   2048-way choice made from a latent that moves, which does not obviously depend on λ.
6. **W is `reflects` at every λ**: the set encoder is within 0.05 of the pooled
   single-frame latents at every checkpoint, 55%. Of the three this is the one
   I understand least; at λ = 0 (no SFTD term) the encoder is not trained to treat
   frames as a set in the way λ = 10 does, so it could be well below the pooled mean.
7. Slot 0: the `jaccard` held-out scores move by less than 0.02 and no V2 label
   changes, 70%; the rigid class changes size by more than 10% in at least one
   Experiment 05 protein, 80% (the independent check already suggested ARF6 22 → 30, an
   estimate and not a result of this experiment).
8. C1 (the neural recomputation) agrees within 1e-5 on every field, 85%. **This is
   not a prediction**: the Sonnet agent that ran C1 finished while this file was
   being written and I read its summary (3,465 fields compared; largest numeric
   difference 6.9e-7; none above 1e-6) before freezing. The tolerance of 1e-5 above
   was written before I saw it. I wrote both sides of it from the same definitions,
   which is why my prior was not higher.

## What would count as an answer

- **B says something about λ** only through the labels above. "Q does not depend
  on λ" means that in two proteins and eleven checkpoints, the gap between the
  continuous latent and the token is not produced by the λ = 10 choice; it
  does not mean the gap is a property of the architecture in general, or that the
  paper's other experiments (RMSF, EC, GO) are unaffected by λ.
- **No decision about the paper's claims** follows from two proteins, whatever
  the labels. The report must say "two proteins" wherever it says "λ".
- **C1 passes** only if the comparison finished; an unfinished one is "not
  done". **C2 passes** if nothing is flagged; flagged items are listed in the
  main text, not the appendix.

## What this does not show, whatever it finds

- Nothing about the paper's downstream tasks (RMSF, EC, GO, binding), cross-protein
  vocabulary (does a token mean the same thing in two proteins), P = 1 RMSF, or function.
- Nothing about explicit solvent or longer simulations: the frames are 0.2 ns per
  replica in implicit solvent (GBn2), 100 frames at 2 ps.
- Nothing about proteins that did not stay apart. LAO and MBP stay in Experiment 05
  as `incomplete — did not stay apart`; nothing here reclassifies them.
- Nothing from a checkpoint trained on a different corpus or with a different
  architecture. The λ checkpoints are the authors' own runs on the same corpus.

## How to run

```sh
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/06-paper-closure/run.py freeze
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/06-paper-closure/run.py checkpoints   # hashes, gate 1
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/06-paper-closure/run.py sweep         # Part B, AdK and ARF6, gate 2
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/06-paper-closure/run.py exp04         # Part B, the ten pairs and the extension, gate 3
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/06-paper-closure/run.py slot0         # Part C2
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/06-paper-closure/run.py report       # report.md
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/06-paper-closure/paper_tables.py    # Part C3
```

## Changes after this was frozen

**1. A second reading of "excluding slot 0", added after the first had been scored (post hoc).**
Written 2026-12-23, after `run.py slot0` had run and before `run.py slot0b` was written. What was
seen first: with the residue taken out of its own 16-set (leaving the 15 others, which is exactly what
the model's descriptor sees), the class sizes of Experiments 04 and 05 did not move at all (for
example ARF6's rigid class, 22 residues, is 22 residues). That is not a finding about proteins: those
classes are built from one frame per start structure, where the residue is slot 0 of *both* sets, so
whether the two sets are equal does not depend on whether slot 0 is counted. The pre-registered
variant therefore could not have changed the classes, and the prediction above that it would
(prediction 7, second half) was wrong for that reason. The independent check mentioned there had
read "excluding" as 16 *others* (the 17 nearest, the residue removed); that reading was not
pre-registered, and it is run here as `run.py slot0b` and reported as **post hoc**, beside the
pre-registered one and never in place of it, with the same quantities and the same flags
(0.02 for scores, 10% for counts, any changed label). It asks the model nothing new: the tokenizer
still sees what it always saw, and only the Jaccard measure and the classes use the 16 others.
`baselines.neighbour_sets` and the objects that call it gained a `neighbours` argument for this
(default unchanged, held by `checks/check_closure.py`).

**2. A count of training-set overlap in Experiment 04 (post hoc, descriptive).** Added 2026-12-23 after reading
the survey's finding that MISATO covers several panel proteins. `training_overlap.py` matches the PDB entries of
Experiment 04's 92 pairs against the names of the backbone caches in the authors' archive (MISATO and BioEmu-CATH are
the training sets, mdCATH the evaluation set, by the authors' naming). Nothing is scored with it and no result is
split by it; it only says how much of Experiment 04 shares an entry id with the training data. Result:
`results/06-paper-closure/exp04_training_overlap.{csv,json}`.

**3. A correction to my own earlier summary of the independent recomputation.** I had written that its token search
agreed on 13,896 tokens and that float16 rounding changed 1 of 14,040. Neither number is in any file I kept. The
agent's run log (kept as `results/06-paper-closure/c1_neural_run_log.txt`) shows 10,944 tokens in two proteins'
blocks with 0 mismatches and 0 changed by float16, and no block for the third protein; `paper_tables.md` quotes the
log, not the earlier numbers.

**4. Matplotlib** was installed into the project's own environment for the figures (`env/requirements.txt`
says so). Nothing in `ensembits_eval/` imports it.

**5. A look at what the authors' public archive does and does not contain, and at the 192-D model (post hoc, descriptive).**
Added 2026-12-23 after the user pointed to a second Zenodo record that may ship the arXiv v1 (192-D) checkpoint.
`archive_members.py` lists the member names of the public archive (10.5281/zenodo.23936269) from its zip directory and
reads the 13 small `config.json` files, without downloading the archive or loading a checkpoint
(`results/06-paper-closure/archive_members.json`). What it shows: thirteen Ensembits checkpoints, all with
`input_dim` 256, none with `combined` in its name; the twelve swept here plus `vq2048` (a one-level 2048-code
quantiser, deliberately not used, as the frozen text says). So the frozen sentence "no 192-D checkpoint is in the
archive" stands for the public archive. The wider sentence I had written in my own summaries, "no 192-D checkpoint is
published", is **not** supported and is withdrawn: the authors' code at the pinned commit has a comment equating
`combined_esm3` with the "ENSEMBITS 192-D (paper)" row, and a second Zenodo record (10.5281/zenodo.20160175,
"Ensembits — reproduction data bundle", 2026-05-13) is named for it. That record is `restricted`: its public
metadata lists no files and `/files` answers 403, so whether it ships `ckpt/combined_esm3/` was **not checked**, and
no 192-D checkpoint was loaded or scored. Running one would also need a 192-D descriptor path in `model.py`
(it accepts 256-D only), so it is not a quick rerun, and none was made. The λ sweep above is on the 256-D public
checkpoints; `e0` (λ = 0.1, same quantiser) is the nearest public stand-in and is not the v1 model.

**6. Part A, decided by the user (2026-12-23): not pursued.** P = 10 is reported as resting on two stay-apart
proteins (AdK and ARF6), with LAO and MBP `incomplete` and not pooled. This changes nothing that was scored.

**7. The independent recomputation's coverage, stated exactly.** Its 3,000-number comparison covers LAO, MBP and
ARF6. Its direct token-by-token check against the authors' tokens is in the kept log for LAO and MBP only (10,944
tokens, 0 mismatches, 0 changed by float16); ARF6's token check is not in the kept log and is unchecked.

## What it found

Run 2026-12-23 on CPU; no new molecular dynamics was run (see Part A), so the 3 hour limit on simulations was never
approached. Every number below is in `results/06-paper-closure/` and, with its source, in `paper_tables.md`.
Two proteins (AdK, ARF6) carry every statement about λ and about P = 10.

**Gates.** All four passed. The archive's λ = 10 checkpoint is byte-identical to the pinned one (gate 1). Run through
this code at λ = 10, the 210 numbers of Experiment 05 and the 1,380 of Experiment 04 are reproduced with a largest
difference of 0 (gates 2, 3), and slot 0 included reproduces both (gate 4, 4b). The three measures that use no model
(`jaccard`, `descriptor`, `angle`) are bit-identical across all twelve checkpoints.

**Part B, the λ sweep (11 λ values plus a model trained without SFTD; AdK and ARF6 at P = 10, even frames).**

| contrast | verdict by the pre-registered rule | what the numbers are |
|---|---|---|
| Q, latent − flip held-out | does not depend on λ | `adds` at every checkpoint in both proteins; +0.14 to +0.22 from λ = 0 to 100, smaller only at λ = 500 (+0.068 AdK, +0.107 ARF6), where the model has collapsed to one token |
| W, z_pool − latent held-out | does not depend on λ | `reflects` at every checkpoint; +0.003 to +0.032 for AdK and −0.002 to +0.022 for ARF6 over the eleven λ; −0.051 and −0.049 without SFTD |
| F, flip same-state floor | **depends on λ** | falls steadily as λ rises (Spearman against log λ −0.98 AdK, −0.99 ARF6): 0.576 and 0.492 at λ = 0, 0.471 and 0.391 at λ = 10, 0.292 and 0.310 at λ = 100, 0.000 at λ = 500 |
| G, latent held-out gain P = 1 → 10 | mixed | +0.11 to +0.16 at every λ from 0 to 100 in both proteins; lowest at λ = 500 |

What this lets me say, and no more. The pooled set of ten latents does not do better than the model's own Set Encoder
by more than the 0.05 margin at any weight, so "z_pool beats the Set Encoder" is not supported beyond AdK and ARF6 by
this sweep either; it is a small positive difference whose label is `reflects`. The gap between the latent and the
level-0 token (Q) does not come from the choice of λ = 10: it is there at λ = 0. The high flip floor at ten frames is
not produced by heavy SFTD either: lighter weights give a *higher* floor, and the held-out flip score hardly moves
(0.56 to 0.59 across λ = 0 to 100 in AdK) while the floor falls. λ = 500 is a degenerate model and is shown for
completeness. Without SFTD W is about −0.05 (the Set Encoder ahead of the pooled latents); in ARF6 it is within 0.002 of zero at λ = 50 and 100.

**Part B, the same checkpoints on Experiment 04** (descriptive; no label is attached because five movers and five
controls move an AUC by 0.04 per pair). On all 92 scored pairs (45 movers, 47 controls) the whole-protein
mover-versus-control AUC of the latent is 0.84 to 0.88 for λ = 0 to 100 (0.826 at λ = 500, 0.771 without SFTD),
against 0.876 at λ = 10; of the flip, 0.77 to 0.89 for λ = 0 to 100 (0.893 at λ = 100, above the latent's 0.877 there;
0.500 at λ = 500, 0.761 without SFTD); of Jaccard, which uses no model, 0.945 throughout. The checkpoint Experiment 04 used is among the best for the latent, not an outlier.

**Part C1, independent recomputation.** Passed: 3,000 numeric fields for LAO, MBP and ARF6 agree to a largest
difference of 6.9e-7 (none above 1e-6), `flip` exactly, 270 counts and 150 flags without a mismatch. AdK was not
recomputed. See `paper_tables.md` §7 for what the agent's log does and does not cover.

**Part C2, slot 0.** Under the reading that was pre-registered (the 15 others), **nothing is flagged** and no label
changes, because a residue class is built from one frame per start structure where slot 0 is the same in both. Under
the reading I added afterwards (16 others, post hoc), no label changes either, but 70 of 575 quantities are flagged:
the rigid class changes size (AdK 39 → 25, ARF6 22 → 30, LAO 116 → 114, MBP 163 → 158) and with it the rigid-core
ratios (largest change 0.149), two localisation AUCs and a few pair-level AUCs.

**Part C3.** `paper_tables.md` (tables for Experiments 01-06, every hash, the scope list), three figures as PNG, SVG
and CSV, `exp04_training_overlap.*` (8 of Experiment 04's 92 pairs share an entry id with a training cache, all through
MISATO).

**Part A, not done (and, by the user's decision of 2026-12-23, not pursued).** Public data: nothing usable
(`public_md_survey.md`). New movers: the screening step was not completed, so no simulation was started; P = 10
still rests on two proteins (AdK, ARF6), and the paper says so.

### The predictions, scored

1. Held. 2. Held. 3. Held.
4. Held for ten of the eleven λ and by the rule's label; wrong as worded ("above +0.10 at every λ in both proteins"):
   AdK at λ = 500 is +0.068.
5. **Wrong.** The floor depends strongly on λ and sits outside 0.30-0.55 in both proteins at several checkpoints.
6. Held as a label at every checkpoint (`reflects`); without SFTD the mean differences are −0.051 and −0.049, at the
   edge of the 0.05 margin.
7. First half held (no `jaccard` held-out score moved by 0.02 under either reading, no V2 label changed). Second half
   **wrong as pre-registered**: the rigid class did not change size under the 15-others reading, for the structural
   reason given above; it changed under the post hoc reading.
8. Not a prediction (the result had been read); the tolerance 1e-5 was met with a margin of more than ten.

**N. The label "codeword (sum of codes)" in `paper_tables.py` was wrong (found and noted 2026-12-25, experiment 09).**
`codeword` is the distance between the two level-0 codebook vectors, not a sum over the three levels. The numbers are right; the name was not. This file's
`paper_tables.py` and `results/06-paper-closure/paper_tables.md` are left as they were run (so their hashes still describe them); the corrected label is
"c0 (level-0 codeword distance)" in `results/09-arxiv-closure/paper_tables.md`, and `results/09-arxiv-closure/label_correction.md` lists every line that carried the old name.

