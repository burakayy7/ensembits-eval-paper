# Experiment 05: multi-frame ensembles (P = 1, 5, 10) on a hinge panel

Ensembits `bioemu_cath_misato_lam10` at commit `99ce2047dbee8f752b50439a29ea6095c93be320`, scored on CPU on 2026-12-23. The frames are from `openmm.sample` (implicit solvent, 310 K, 3 replicas of 0.2 ns per state, a frame every 2 ps), read through `assay.ensembles`. The decoder was not run. `README.md` in the experiment folder is the pre-registration (frozen 2026-12-23T00:09:59Z) and its "Changes after this was frozen" section lists every change made after an independent design review, all before any new frame was opened. This report follows them.

## What it found

1. **Only two of the four proteins stayed two states, so (a), (b) and (c) have no pooled answer.** AdK (the reproduction) and ARF6 stayed apart. **LAO and MBP are `incomplete — did not stay apart`**: in LAO two of the three open replicas fail the own-side check (80% and 39% of their frames nearer their own start; the 39% one spent 61% nearer the closed start), and in MBP the closed state drifted toward the open one (one replica 89% of its frames nearer the open start, between-state RMSD 1.73 Å against 1.70 Å within a state). Prediction 11 said the opposite. Their numbers are in every table below, marked *not pooled*, and are in no macro-average and no verdict. The only blind protein that is pooled is ARF6, and the README requires at least two for an answer, so **(a), (b) and (c) are "could not tell" as the pre-registration defines them**; what the two proteins that stayed apart show is reported below as description.
2. **The reproduction holds.** AdK at P = 1 and P = 10 reproduces experiment 03 to 7.1e-8 and 2.8e-7 (limit 1e-6): held-out `latent` 0.620 and 0.753.
3. **More frames help every measure, `latent` included.** Held-out score at P = 1 → 10 (chance 0.5), AdK / ARF6: `latent` 0.620 → 0.753 / 0.712 → 0.830; `jaccard` 0.651 → 0.782 / 0.756 → 0.846; `descriptor` 0.562 → 0.751 / 0.661 → 0.839; `flip` 0.539 → 0.584 / 0.579 → 0.628; `codeword` 0.586 → 0.631 / 0.640 → 0.696. The same-state floor falls for every measure in both.
4. **The gain is mostly not the set encoder's.** Δ(P = 1 → 10), AdK / ARF6: `latent` +0.133 / +0.118, `jaccard` +0.131 / +0.090, `descriptor` +0.189 / +0.178. In V2, `latent` *reflects* against `jaccard` in both (+0.002, +0.028) and is *below* `descriptor` in both (−0.055, −0.060; *reflects* per protein, *loses* in the two-protein macro on every frame choice). The plain mean of the ten single-frame latents (`z_pool`) scores *higher* than the set encoder at P = 10 in both (0.772 vs 0.753; 0.846 vs 0.830), so V3 is *reflects*: nothing here says the set encoder uses more than the mean.
5. **The level-0 tokens gain least.** `flip` +0.045 / +0.048 and `codeword` +0.045 / +0.056 over the same step, against +0.09 to +0.19 for `jaccard` and `descriptor`. V2b's four comparisons are all `loses` in the two-protein macro on every frame choice, but per protein only ARF6's `flip` − `descriptor` is a stable `loses`; the others are `reflects` (AdK's `flip` − `descriptor` and `codeword` − `jaccard` are `loses` on the even choice and unstable). The `flip` same-state floor at P = 10 is still **0.471 (AdK) and 0.391 (ARF6)**: 39% to 47% of residues have a different level-0 token between two replicas of one state, from 0.623 and 0.576 at P = 1. Between states it is 0.640 and 0.646.
6. **`latent` still beats `flip` at ten frames.** V1 at P = 10, `latent` − `flip`: AdK +0.168 and ARF6 +0.202, `adds` on the even choice and on fps in both, and on every random set of ten in the macro. That is a difference in a held-out score, not a statement about what the tokens are for.
7. **Localisation (ARF6, the one blind protein that stayed apart).** On the excess AUC (hinge ≥ 30° against unchanged < 10°, the first and last five residues left out), `latent` is 0.89 at P = 1 and 0.88 at P = 10, `jaccard` 0.81 and 0.79, `descriptor` 0.74 and 0.84, `flip` 0.77 and 0.77, the `angle` baseline 0.71 and 0.75. Ten frames do not improve `latent`'s localisation. In AdK `latent` is 0.62 and 0.64, `flip` 0.44 at both (0.59 at P = 5), `angle` 0.49 and 0.65. ARF6 is a nucleotide switch rather than a hinge, and LAO's four-residue hinge class makes its localisation not estimable.
8. **The rigid core leaks more as frames are added.** `latent` rigid-core AUC (chance 0.5) rises from 0.53 to 0.65 in ARF6 and from 0.54 to 0.61 in AdK; `z_pool` reaches 0.64 to 0.69. At P = 1 it is not above `jaccard`'s (prediction 9 was wrong).
9. **LAO and MBP, shown and not pooled.** The two states barely separate in token space: the between / same-state ratio of `latent` at P = 10 is 1.20 (LAO) and 1.10 (MBP), against 1.49 (AdK) and 1.90 (ARF6). Their pair-level rescue labels are in the table in section 4; they are not an answer to (b), because the states they compare did not stay apart.

## The brief's four questions

- **(a) Does P = 1 → 10 improve `latent` and the level-0 tokens more than `jaccard` and `descriptor`? Could not tell** (one blind protein stayed apart; the rule needs two). In the two proteins that did, the answer was no: `latent` gains about what `jaccard` gains and less than `descriptor`, and `flip` and `codeword` gain far less than either in raw terms (their V2b verdicts are mostly `reflects` per protein). No comparator is at its ceiling (0.95 or above at P = 1) in either protein.
- **(b) Does P = 10 rescue the low-z rigid hinges above their MD floor? Could not tell**: the two proteins this asks about, LAO and MBP, are the two that did not stay apart. ARF6 is not a low-z rigid hinge, and in it every measure is already at pair-level AUC 1.0 at P = 1 (nothing to rescue). What the unpooled frames show is in section 4.
- **(c) Does `flip` still lose to `latent` at ten frames, and how big is the floor? Could not tell as a macro; the two proteins that stayed apart say yes**: `latent` − `flip` at P = 10 is +0.168 and +0.202 (`adds`, stable). The `flip` floor at P = 10 is 0.471 and 0.391; the unpooled LAO and MBP are 0.294 and 0.367. Across all four proteins that is a range of 0.29 to 0.47 at ten frames, where one frame gives 0.48 to 0.62.
- **(d) The caveats** are in section 7, and apply whatever the numbers say.

## Predictions, against what happened

Read under README "Changes after this was frozen" item 9. Predictions about AdK are not blind; the rest are. "Not scoreable as written" means the prediction counts proteins that did not stay apart.

| # | prediction (written before scoring) | outcome |
|---|---|---|
| 1 | the same-state floor falls from P = 1 to 10 | **held**, in all 28 protein-by-measure floors (four proteins, seven measures, unpooled LAO and MBP included). Reported, not evidence: averaging does it |
| 2 | the between / same ratio of `latent` is larger at P = 10 | **held**: 1.18 → 1.49 (AdK), 1.40 → 1.90 (ARF6); unpooled LAO 1.05 → 1.20, MBP 1.04 → 1.10 |
| 3 | ten frames help `latent`, macro gain at least 0.05 | **held**: +0.133 and +0.118, macro +0.125; unpooled LAO +0.080, MBP +0.029 |
| 4 | (a) `latent` does not add over `jaccard` or `descriptor` in two of three non-AdK proteins, and does add over `flip` in V2 in a majority | **first half not scoreable as written** (only ARF6 of the three stayed apart); in ARF6 and AdK it holds, `reflects` against both. **Second half wrong**: V2 `latent` − `flip` is `reflects` in both AdK (+0.088, unstable) and ARF6 (+0.070); both gaps are over 0.05 but not in every one of the 36 triples |
| 5 | (c) `latent` adds over `flip` in V1 at P = 10 in a majority, and the `flip` floor is at least 0.30 in every protein | **held** in AdK and ARF6 (+0.168, +0.202; 0.471, 0.391). **Fails in unpooled LAO**, whose floor is 0.294 |
| 6 | V3 `reflects` at P = 10 in a majority | **held**: `latent` − `z_pool` is −0.020 (AdK), −0.016 (ARF6); unpooled −0.007, −0.010 |
| 7 | (b) `latent`'s pair-level AUC is below 0.9 at P = 1 in both LAO and MBP and at least 0.9 at P = 10 in one; `jaccard` and `descriptor` reach 1.0 at P = 10 in every protein that stayed apart | **first half wrong** (LAO 0.96, MBP 0.78), **second half true** (LAO `rescued`, 1.00; MBP `not`, 0.81), **third held** (AdK, ARF6). Both halves are on proteins that did not stay apart |
| 8 | localisation: `angle` at least as large as `latent` (by construction, not counted); `latent` above `flip` by 0.05 on the excess AUC in two of the three non-AdK proteins | the second half **held in the one that could be scored** (ARF6, +0.11; AdK +0.20; unpooled MBP +0.14; LAO not estimable); **not scoreable as written** |
| 9 | `latent`'s rigid-core AUC is at least 0.10 above `jaccard`'s at P = 1 in two of four | **wrong**: AdK 0.54 / 0.53, ARF6 0.53 / 0.54, LAO 0.51 / 0.51, MBP 0.52 / 0.51 |
| 10 | held-out scores within 0.03 of the fps choice, and the same V1 verdicts | **held** in AdK (0.020) and ARF6 (0.012) with the same verdicts. Unpooled: MBP 0.020, same; LAO 0.024 but its `flip` verdict differs (`adds` against `reflects`) |
| 11 | LAO and MBP stay apart; ARF6 is the one likely to fail (about 40%) | **wrong**: LAO and MBP failed, ARF6 stayed apart |

## 1. What was run

{{manifest}}

Every closed state is simulated without the ligand that closes it (Ap5A, lysine, maltose, GSP), and ARF6 is nucleotide-free in both; HETATM records and waters were dropped, and the open state of ARF6 has its first nine residues removed to match the closed one. The MD took 175 minutes of platform wall time for the six new runs (24.1 + 24.8 for LAO, 44.0 + 49.5 for MBP, 15.8 + 16.6 for ARF6), against the 2.5 h estimated before launch. LIVBP (1Z15 → 1Z16) has a plan and prepared inputs and was **not run**: it was held back for time, not for any result, and nothing here was changed to make room for it.

### Did the two states stay two states?

{{stay}}

The thresholds were fixed before any new frame was opened: C1 asks that every replica has at least 90% of its frames nearer its own start than the other; C2 that the between-state RMSD is at least 1.25 times the within-state one and at least half the start-to-start RMSD (the first and last five residues left out). The change of C2 from 1.5 to 1.25 was made before any new run was read and did not decide a protein: at 1.5 the four statuses are the same (ratios 3.53, 2.23, 1.02, 3.66). **LAO fails C1 on two replicas** (open replica 1, 80% of frames nearer its own start; open replica 2, 39%, with a median RMSD of 2.19 Å to the closed start and 3.48 Å to its own; open replica 3 and all three closed replicas are at 100%). **MBP fails C1 and C2**: closed replica 1 is nearer the open start for 89% of its frames (1.72 Å from the open start, 3.00 Å from its own), closed replica 2 sits between the two (53%), and the other four replicas are at 0.89 to 0.97, two of them just under the 0.90 line. In both, the drifting replica moved *toward the other state's crystal structure*; the frames show that, and no test here says why. A closed state simulated without its ligand is the obvious candidate and not a measured cause. Input checks: LAO's Cys38–Cys45 disulfide stays intact (SG–SG 2.03 Å); MBP's closed peptide ω 312–313, deposited at 99.9°, relaxes to about −10° while the open one stays trans.

{{classes}}

## 2. The held-out score and the floor, per protein and pooled

Held-out score: for each of the 36 triples (a reference replica, a held-out replica of its own state, a replica of the other state) the fraction of residues for which the held-out replica is nearer the reference than the other-state one is; 0.5 is chance. `P=10 fps` is farthest-point sampling at ten frames, `Δ 1→10` the gain from the single middle frame.

{{heldout}}

Macro over the proteins that stayed apart (AdK and ARF6, one vote each; the range is the two values, not an interval):

{{macro_heldout_all}}

The same-state floor (mean per-residue shift between two replicas of one state) and the between-state / same-state ratio:

{{macro_floor_all}}

{{macro_ratio_all}}

Per-protein floors, including the unpooled LAO and MBP, are in table A1 (appendix). The P = 10 same-state floor of the level-0 flip is 0.471 (AdK), 0.391 (ARF6), 0.367 (MBP, not pooled) and 0.294 (LAO, not pooled).

## 3. The verdicts

V1 compares `latent` with another measure at each P; V2 compares its gain from P = 1 to 10; V2b compares the gains of the level-0 tokens with those of the raw baselines. `adds` and `loses` need every one of the 36 triples to agree and a mean gap of at least 0.05; otherwise `reflects`, which means the experiment could not tell, not that the two are equal. After the review a label stands only if the even choice, fps, the ten-draw P = 1 and four of five random sets agree; if not it is `reflects`, marked `unstable`.

{{v1}}

{{v2}}

{{v2b}}

The two-protein macros (one vote per protein; the rule needs the macro gap to be at least 0.05 and every protein's mean on the same side) are in tables A2 and A3 of the appendix. Of those, Δ`latent` − Δ`flip` is `adds` (+0.079), Δ`latent` − Δ`jaccard` `reflects` (+0.015), Δ`latent` − Δ`descriptor` `loses` (−0.058), and the four level-0-token comparisons of V2b are all `loses`. With two proteins, one of them AdK whose gaps were known, none of these is an answer; the blind macro has one protein (A3).

## 4. (b): the rescue of a low-z hinge, as far as it can be read

Pair-level AUC: the chance that a between-state pair of ensembles has a larger mean shift than a same-state pair, 9 against 6. 1.0 means every between-state pair is above every same-state pair. The margin is the lowest between-state pair mean over the highest same-state pair mean, minus one. This floor is between replicas that share one starting structure, not between independent crystals as in experiment 04, so it is lower than experiment 04's.

{{rescue}}

AdK and ARF6 are `already above at P=1` for every measure except `descriptor` in AdK (0.96 → 1.00, margin −0.007 → +0.025), so there is nothing to rescue in a protein that stayed apart. The unpooled LAO is labelled `rescued` for `latent`, `jaccard`, `descriptor` and `z_pool` and `not` for `flip`; MBP is `not` for `latent`, `jaccard`, `flip` and `z_pool`, `partly rescued` for `descriptor`; four of MBP's five labels, and LAO's `flip`, are not consistent across the fps and random choices (last column). **None of this answers (b)**: in LAO two open replicas drifted toward the closed start and in MBP the two states overlap, so the labels compare ensembles that were not two states.

## 5. Localisation and the rigid-core leak

Excess AUC: the shift of a residue minus its same-state shift, hinge (backbone turn of 30° or more between the two starts) against unchanged (under 10°), with the first and last five residues (and MBP's 311 to 314) left out of both classes. 0.5 is chance. LAO's hinge class is four residues (two after the ends are cut), under the ten the rule needs, so LAO is `n/a`.

{{loc}}

The raw AUC (the shift without the same-state shift subtracted; it rewards residues that are floppy in both states) is in table A4. For example, the raw `angle` baseline is 0.82 to 0.84 in AdK, above `latent` (0.65 to 0.69), `flip` and `jaccard` there (the raw `descriptor` reaches 0.85 at P = 10), and 0.85 to 0.89 in ARF6 (`latent` 0.83 to 0.87).

Rigid core (residues whose 16-nearest-neighbour set is the same in both starts and whose backbone turn is under 30°) should *not* shift between states; an AUC above 0.5 means it does, a leak of the representation.

{{rigid}}

## 6. Does the choice of frames change the answer?

{{agreement}}

Every held-out score is within 0.03 of its fps value in all four proteins. The robust label is `reflects (unstable)` for AdK's V2 `latent` − `flip` (`adds` on the even choice, `reflects` on fps and on the ten-draw P = 1), as the review expected: the middle frame is one draw. The random sets of ten frames (one time index shared by all six replicas) are in `per_protein_frame_robustness.csv`.

## 7. Caveats (d)

- **Two proteins are pooled and one is blind.** No interval is quoted on a two-protein mean. Every verdict here is about AdK and ARF6, and ARF6 is a nucleotide switch, not a hinge (experiment 04 found no rigid domain in it), whose open state also lacks nine residues.
- **0.2 ns of implicit solvent.** The frames are 2 ps apart over 200 ps after a 100 ps warm-up. The same-state floor is a floor between replicas that share their start and differ only in their velocities, so it is probably *lower* than independent starts would give and the held-out test easier. Nothing here samples the open-closed transition.
- **One starting structure per state, and unliganded closed states.** A closed backbone without the ligand that closes it is not the closed protein. In two of the three new proteins a replica moved toward the other state's crystal structure within 0.2 ns, which is what makes this caveat concrete (the frames do not say that the missing ligand is why).
- **Stay-apart thresholds are conventions** (90%, 1.25 times, half the start RMSD), not calibrated. At 1.5 the statuses would be the same.
- **The 36 triples reuse six ensembles** and are not independent; the frame-choice robustness is the only variance this experiment estimates, and it is the variance of one set of simulations.
- **The 16-nearest-neighbour set includes the residue itself** (slot 0), as in experiments 03 and 04; the brief's "excluding" is not what the code does and nothing changes.
- **Not shown:** that the implicit-solvent frames resemble Ensembits' training frames; anything about proteins other than these four or movements outside 3.8 to 7.1 Å; any claim about function.

## 8. How it was checked

- **Before any new frame was opened:** the design was reviewed by an independent agent (Sonnet; two Opus 5 agents were stopped by the safeguards on the broad brief), and the changes it led to are in the README under "Changes after this was frozen", with its findings in `recipes/design_review_summary.md`. The cleaned inputs were checked against their sources (`recipes/input_check_*.txt`).
- **AdK, before scoring anything new:** an independent re-derivation (Sonnet; an Opus 5 agent was stopped by the safeguards before it produced a number) of 96 model-free numbers found one tie-handling error in my AUC, fixed under README item 11.
- **LAO, MBP and ARF6, after scoring** (an Opus 5 agent, which completed): from the saved coordinates and the README's written definitions it wrote its own numpy for the `jaccard` and `angle` measures, the stay-apart numbers and the residue classes, at P = 1, 5, 10 on the even choice, and compared them with `scores.result.json` and `separation.result.json`. **1,311 numbers (and 18 more by an inferred field meaning), 141 integer counts and 126 flags, no disagreement above 1e-9**: the largest difference is 7.1e-15, in the circular-mean angle pair means, and every AUC, held-out score and per-triple value is identical. It used none of the pipeline's measure, sweep or run code. It found that the item-11 rounding changes exactly one set of numbers, MBP's `jaccard` localisation at P = 1 (by about 2e-4), and that the pipeline's value equals its exact-fraction arithmetic. I recomputed the largest difference from its comparison table.
- **Nothing was changed after the first new frame was opened.** `run.py`, `multiframe.py`, `sweep.py` and the checks were last modified at 20:06 to 20:23 local time on 2026-12-22 and the first new frame was read at 21:54; the thresholds, the classes and the decision rules were not touched after it, and the frozen part of the README still matches its recorded hash. After scoring, only this text and the "What it found" parts of the two READMEs were written.
- **What that check did not cover.** The five measures that need the tokenizer's code (`flip`, `latent`, `codeword`, `descriptor` and `z_pool`) are held only by the reproduction of experiment 03 on AdK and by the project's own tests, not independently recomputed for LAO, MBP or ARF6. The verdict labels, the macros and this text were not recomputed independently either. Both sides read the trajectories through `frames.get` and `backbone.load` and the starts through `backbone.read_pdb` (the agent's own PDB parse agrees to 3.8e-6 Å).
- **One sensitivity, from the checking agent and not in the pipeline.** The 16-nearest-neighbour set includes the residue itself. Leaving it out would change every `jaccard` number and the rigid-core classes (ARF6 22 → 30 residues, MBP 163 → 158, LAO 116 → 114); the agent put the move in held-out scores at about 0.01 and ARF6's P = 10 rigid-core `jaccard` AUC at 0.64 (from 0.58). The other readings it tried of ambiguous definitions (the C2 median, time-matched pairs, an untrimmed start RMSD, leaving MBP 311 to 314 out of the stay-apart RMSD) change no stay-apart verdict.

## Appendix: tables

**A1. Same-state floor, per protein** (mean per-residue shift between two replicas of one state)

{{floor_same}}

**A2. Macro, two proteins that stayed apart (AdK and ARF6)**

{{macro_all}}

**A3. Macro, blind proteins that stayed apart (ARF6 only)**

{{macro_blind}}

**A4. Raw localisation AUC (not the excess)**

{{loc_raw}}

**Files.** `manifest.csv`, `per_protein_p_sweep.csv`, `per_protein_frame_robustness.csv`, `verdicts.csv`, `verdicts_macro.csv`, `macro_summary.csv`, `rescue.csv`, `even_vs_fps.csv`, `separation.result.json`, `scores.result.json` (each cites its eight ensembles by run, spec hash and code revision).
