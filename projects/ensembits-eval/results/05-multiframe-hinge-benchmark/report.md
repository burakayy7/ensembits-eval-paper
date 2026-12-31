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

| protein | open → closed | residues / atoms | runs (open, closed) | platform verdict | wall min | stay apart |
|---|---|---|---|---|---|---|
| AdK | 4AKE → 1AKE | 214 / 3341 | run_0118_4ake_sample, run_0119_1ake_sample | pass, pass | 18.5, 22.5 | stayed apart |
| LAO | 2LAO → 1LST | 238 / 3649 | run_0122_lao_open_sample, run_0123_lao_closed_sample | pass, pass | 24.1, 24.8 | incomplete — did not stay apart |
| MBP | 1OMP → 1ANF | 370 / 5737 | run_0124_mbp_open_sample, run_0125_mbp_closed_sample | pass, pass | 44.0, 49.5 | incomplete — did not stay apart |
| ARF6 | 1E0S → 2J5X | 164 / 2675 | run_0120_arf6_open_sample, run_0121_arf6_closed_sample | pass, pass | 15.8, 16.6 | stayed apart |

Every closed state is simulated without the ligand that closes it (Ap5A, lysine, maltose, GSP), and ARF6 is nucleotide-free in both; HETATM records and waters were dropped, and the open state of ARF6 has its first nine residues removed to match the closed one. The MD took 175 minutes of platform wall time for the six new runs (24.1 + 24.8 for LAO, 44.0 + 49.5 for MBP, 15.8 + 16.6 for ARF6), against the 2.5 h estimated before launch. LIVBP (1Z15 → 1Z16) has a plan and prepared inputs and was **not run**: it was held back for time, not for any result, and nothing here was changed to make room for it.

### Did the two states stay two states?

| protein | status | between-state RMSD | within-state RMSD | ratio (need ≥ 1.25) | start-to-start RMSD | between / start (need ≥ 0.5) | own side, worst replica (need ≥ 0.90) | C1 | C2 | C3 |
|---|---|---|---|---|---|---|---|---|---|---|
| AdK | stayed apart | 8.61 | 2.44 | 3.53 | 7.25 | 1.19 | 1.00 | yes | yes | yes |
| LAO | incomplete — did not stay apart | 3.56 | 1.60 | 2.23 | 4.68 | 0.76 | 0.39 | NO | yes | yes |
| MBP | incomplete — did not stay apart | 1.73 | 1.70 | 1.02 | 3.74 | 0.46 | 0.11 | NO | NO | yes |
| ARF6 | stayed apart | 4.91 | 1.34 | 3.66 | 4.27 | 1.15 | 1.00 | yes | yes | yes |

The thresholds were fixed before any new frame was opened: C1 asks that every replica has at least 90% of its frames nearer its own start than the other; C2 that the between-state RMSD is at least 1.25 times the within-state one and at least half the start-to-start RMSD (the first and last five residues left out). The change of C2 from 1.5 to 1.25 was made before any new run was read and did not decide a protein: at 1.5 the four statuses are the same (ratios 3.53, 2.23, 1.02, 3.66). **LAO fails C1 on two replicas** (open replica 1, 80% of frames nearer its own start; open replica 2, 39%, with a median RMSD of 2.19 Å to the closed start and 3.48 Å to its own; open replica 3 and all three closed replicas are at 100%). **MBP fails C1 and C2**: closed replica 1 is nearer the open start for 89% of its frames (1.72 Å from the open start, 3.00 Å from its own), closed replica 2 sits between the two (53%), and the other four replicas are at 0.89 to 0.97, two of them just under the 0.90 line. In both, the drifting replica moved *toward the other state's crystal structure*; the frames show that, and no test here says why. A closed state simulated without its ligand is the obvious candidate and not a measured cause. Input checks: LAO's Cys38–Cys45 disulfide stays intact (SG–SG 2.03 Å); MBP's closed peptide ω 312–313, deposited at 99.9°, relaxes to about −10° while the open one stays trans.

| protein | residues | hinge (≥30°) all / without ends | backbone-unchanged (<10°) all / without ends | strictly rigid all / without ends | NN-changed | Cα RMSD between starts |
|---|---|---|---|---|---|---|
| AdK | 214 | 26 / 24 | 84 / 80 | 43 / 39 | 170 | 7.13 |
| LAO | 238 | 4 / 2 | 167 / 163 | 120 / 116 | 118 | 4.70 |
| MBP | 370 | 17 / 11 | 219 / 217 | 168 / 163 | 197 | 3.77 |
| ARF6 | 164 | 45 / 40 | 58 / 57 | 22 / 22 | 135 | 4.17 |

## 2. The held-out score and the floor, per protein and pooled

Held-out score: for each of the 36 triples (a reference replica, a held-out replica of its own state, a replica of the other state) the fraction of residues for which the held-out replica is nearer the reference than the other-state one is; 0.5 is chance. `P=10 fps` is farthest-point sampling at ten frames, `Δ 1→10` the gain from the single middle frame.

| protein | measure | P=1 | P=5 | P=10 | P=10 fps | Δ 1→10 |
|---|---|---|---|---|---|---|
| AdK | flip | 0.539 | 0.584 | 0.584 | 0.604 | +0.045 |
| AdK | latent | 0.620 | 0.727 | 0.753 | 0.767 | +0.133 |
| AdK | codeword | 0.586 | 0.627 | 0.631 | 0.648 | +0.045 |
| AdK | jaccard | 0.651 | 0.749 | 0.782 | 0.795 | +0.131 |
| AdK | descriptor | 0.562 | 0.707 | 0.751 | 0.761 | +0.189 |
| AdK | angle | 0.531 | 0.596 | 0.607 | 0.599 | +0.077 |
| AdK | z_pool | 0.620 | 0.742 | 0.772 | 0.789 | +0.153 |
| LAO (not pooled) | flip | 0.514 | 0.516 | 0.519 | 0.524 | +0.006 |
| LAO (not pooled) | latent | 0.541 | 0.586 | 0.621 | 0.604 | +0.080 |
| LAO (not pooled) | codeword | 0.519 | 0.523 | 0.524 | 0.526 | +0.004 |
| LAO (not pooled) | jaccard | 0.548 | 0.604 | 0.643 | 0.635 | +0.095 |
| LAO (not pooled) | descriptor | 0.529 | 0.578 | 0.629 | 0.605 | +0.099 |
| LAO (not pooled) | angle | 0.508 | 0.529 | 0.538 | 0.538 | +0.029 |
| LAO (not pooled) | z_pool | 0.541 | 0.587 | 0.628 | 0.609 | +0.087 |
| MBP (not pooled) | flip | 0.510 | 0.509 | 0.524 | 0.512 | +0.014 |
| MBP (not pooled) | latent | 0.542 | 0.559 | 0.571 | 0.567 | +0.029 |
| MBP (not pooled) | codeword | 0.521 | 0.521 | 0.535 | 0.520 | +0.015 |
| MBP (not pooled) | jaccard | 0.521 | 0.548 | 0.562 | 0.562 | +0.041 |
| MBP (not pooled) | descriptor | 0.514 | 0.552 | 0.580 | 0.573 | +0.066 |
| MBP (not pooled) | angle | 0.517 | 0.528 | 0.538 | 0.518 | +0.021 |
| MBP (not pooled) | z_pool | 0.542 | 0.561 | 0.581 | 0.579 | +0.039 |
| ARF6 | flip | 0.579 | 0.615 | 0.628 | 0.629 | +0.048 |
| ARF6 | latent | 0.712 | 0.797 | 0.830 | 0.818 | +0.118 |
| ARF6 | codeword | 0.640 | 0.679 | 0.696 | 0.694 | +0.056 |
| ARF6 | jaccard | 0.756 | 0.817 | 0.846 | 0.835 | +0.090 |
| ARF6 | descriptor | 0.661 | 0.794 | 0.839 | 0.835 | +0.178 |
| ARF6 | angle | 0.552 | 0.597 | 0.661 | 0.652 | +0.109 |
| ARF6 | z_pool | 0.712 | 0.813 | 0.846 | 0.839 | +0.134 |

Macro over the proteins that stayed apart (AdK and ARF6, one vote each; the range is the two values, not an interval):

| measure (macro of the proteins that stayed apart; range, n) | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|
| flip | 0.559 (0.539–0.579; n=2) | 0.600 (0.584–0.615; n=2) | 0.606 (0.584–0.628; n=2) | 0.617 (0.604–0.629; n=2) |
| latent | 0.666 (0.620–0.712; n=2) | 0.762 (0.727–0.797; n=2) | 0.791 (0.753–0.830; n=2) | 0.793 (0.767–0.818; n=2) |
| codeword | 0.613 (0.586–0.640; n=2) | 0.653 (0.627–0.679; n=2) | 0.663 (0.631–0.696; n=2) | 0.671 (0.648–0.694; n=2) |
| jaccard | 0.704 (0.651–0.756; n=2) | 0.783 (0.749–0.817; n=2) | 0.814 (0.782–0.846; n=2) | 0.815 (0.795–0.835; n=2) |
| descriptor | 0.611 (0.562–0.661; n=2) | 0.750 (0.707–0.794; n=2) | 0.795 (0.751–0.839; n=2) | 0.798 (0.761–0.835; n=2) |
| angle | 0.541 (0.531–0.552; n=2) | 0.597 (0.596–0.597; n=2) | 0.634 (0.607–0.661; n=2) | 0.626 (0.599–0.652; n=2) |
| z_pool | 0.666 (0.620–0.712; n=2) | 0.777 (0.742–0.813; n=2) | 0.809 (0.772–0.846; n=2) | 0.814 (0.789–0.839; n=2) |

The same-state floor (mean per-residue shift between two replicas of one state) and the between-state / same-state ratio:

| measure (macro of the proteins that stayed apart; range, n) | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|
| flip | 0.600 (0.576–0.623; n=2) | 0.459 (0.441–0.477; n=2) | 0.431 (0.391–0.471; n=2) | 0.415 (0.374–0.456; n=2) |
| latent | 3.978 (3.973–3.982; n=2) | 2.932 (2.911–2.952; n=2) | 2.754 (2.694–2.814; n=2) | 2.690 (2.656–2.724; n=2) |
| codeword | 2.974 (2.923–3.025; n=2) | 2.137 (2.124–2.150; n=2) | 2.027 (1.901–2.153; n=2) | 1.915 (1.781–2.049; n=2) |
| jaccard | 0.161 (0.150–0.171; n=2) | 0.120 (0.108–0.132; n=2) | 0.110 (0.099–0.121; n=2) | 0.110 (0.102–0.118; n=2) |
| descriptor | 8.497 (8.420–8.573; n=2) | 7.566 (7.547–7.585; n=2) | 7.184 (7.183–7.185; n=2) | 7.239 (7.194–7.285; n=2) |
| angle | 24.302 (21.516–27.087; n=2) | 13.699 (11.777–15.621; n=2) | 11.680 (9.933–13.426; n=2) | 11.672 (9.920–13.424; n=2) |
| z_pool | 3.978 (3.973–3.982; n=2) | 2.210 (2.191–2.229; n=2) | 1.953 (1.938–1.969; n=2) | 1.918 (1.917–1.918; n=2) |

| measure (macro of the proteins that stayed apart; range, n) | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|
| flip | 1.20 (1.13–1.28; n=2) | 1.44 (1.35–1.52; n=2) | 1.50 (1.36–1.65; n=2) | 1.57 (1.46–1.69; n=2) |
| latent | 1.29 (1.18–1.40; n=2) | 1.61 (1.42–1.79; n=2) | 1.69 (1.49–1.90; n=2) | 1.71 (1.53–1.90; n=2) |
| codeword | 1.39 (1.24–1.54; n=2) | 1.75 (1.53–1.97; n=2) | 1.82 (1.52–2.12; n=2) | 1.94 (1.64–2.23; n=2) |
| jaccard | 1.65 (1.36–1.93; n=2) | 2.02 (1.56–2.49; n=2) | 2.16 (1.66–2.65; n=2) | 2.13 (1.70–2.57; n=2) |
| descriptor | 1.04 (1.03–1.06; n=2) | 1.08 (1.06–1.11; n=2) | 1.10 (1.07–1.13; n=2) | 1.09 (1.07–1.12; n=2) |
| angle | 1.24 (1.14–1.35; n=2) | 1.57 (1.34–1.80; n=2) | 1.70 (1.42–1.98; n=2) | 1.68 (1.42–1.95; n=2) |
| z_pool | 1.29 (1.18–1.40; n=2) | 1.75 (1.52–1.98; n=2) | 1.89 (1.64–2.15; n=2) | 1.91 (1.68–2.14; n=2) |

Per-protein floors, including the unpooled LAO and MBP, are in table A1 (appendix). The P = 10 same-state floor of the level-0 flip is 0.471 (AdK), 0.391 (ARF6), 0.367 (MBP, not pooled) and 0.294 (LAO, not pooled).

## 3. The verdicts

V1 compares `latent` with another measure at each P; V2 compares its gain from P = 1 to 10; V2b compares the gains of the level-0 tokens with those of the raw baselines. `adds` and `loses` need every one of the 36 triples to agree and a mean gap of at least 0.05; otherwise `reflects`, which means the experiment could not tell, not that the two are equal. After the review a label stands only if the even choice, fps, the ten-draw P = 1 and four of five random sets agree; if not it is `reflects`, marked `unstable`.

| protein | latent minus | P=1 | P=5 | P=10 | P=10 fps alone |
|---|---|---|---|---|---|
| AdK | flip | adds (+0.080) | adds (+0.143) | adds (+0.168) | adds (+0.164) |
| AdK | jaccard | reflects (-0.031) | reflects (-0.022) | reflects (-0.029) | reflects (-0.027) |
| AdK | descriptor | reflects (+0.058) | reflects (+0.020) | reflects (+0.002) | reflects (+0.006) |
| AdK | z_pool | reflects (+0.000) | reflects (-0.015) | reflects (-0.020) | reflects (-0.022) |
| AdK | codeword | reflects (+0.033) | reflects (+0.100) | adds (+0.122) | adds (+0.119) |
| AdK | angle | adds (+0.089) | reflects (+0.131) | adds (+0.145) | adds (+0.168) |
| LAO (not pooled) | flip | reflects (+0.027) | reflects (+0.070) | reflects (+0.102, unstable) | reflects (+0.080) |
| LAO (not pooled) | jaccard | reflects (-0.007) | reflects (-0.017) | reflects (-0.022) | reflects (-0.031) |
| LAO (not pooled) | descriptor | reflects (+0.011) | reflects (+0.009) | reflects (-0.008) | reflects (-0.001) |
| LAO (not pooled) | z_pool | reflects (+0.000) | reflects (-0.001) | reflects (-0.007) | reflects (-0.006) |
| LAO (not pooled) | codeword | reflects (+0.022) | reflects (+0.063) | reflects (+0.097) | reflects (+0.078) |
| LAO (not pooled) | angle | reflects (+0.033) | reflects (+0.057) | reflects (+0.083) | reflects (+0.065) |
| MBP (not pooled) | flip | reflects (+0.032) | reflects (+0.050) | reflects (+0.047) | reflects (+0.055) |
| MBP (not pooled) | jaccard | reflects (+0.021) | reflects (+0.012) | reflects (+0.009) | reflects (+0.005) |
| MBP (not pooled) | descriptor | reflects (+0.028) | reflects (+0.008) | reflects (-0.009) | reflects (-0.005) |
| MBP (not pooled) | z_pool | reflects (+0.000) | reflects (-0.002) | reflects (-0.010) | reflects (-0.012) |
| MBP (not pooled) | codeword | reflects (+0.021) | reflects (+0.039) | reflects (+0.036) | reflects (+0.048) |
| MBP (not pooled) | angle | reflects (+0.025) | reflects (+0.032) | reflects (+0.033) | reflects (+0.049) |
| ARF6 | flip | adds (+0.132) | adds (+0.182) | adds (+0.202) | adds (+0.189) |
| ARF6 | jaccard | reflects (-0.045) | reflects (-0.020) | reflects (-0.016) | reflects (-0.017) |
| ARF6 | descriptor | reflects (+0.051) | reflects (+0.003) | reflects (-0.009) | reflects (-0.017) |
| ARF6 | z_pool | reflects (+0.000) | reflects (-0.016) | reflects (-0.016) | reflects (-0.021) |
| ARF6 | codeword | reflects (+0.072) | adds (+0.118) | adds (+0.134) | adds (+0.124) |
| ARF6 | angle | adds (+0.160) | adds (+0.200) | adds (+0.169) | adds (+0.166) |

| protein | Δ latent minus Δ | label that survives a change of frames (gap of the even choice) | even | fps | P=1 averaged over ten draws | five random sets |
|---|---|---|---|---|---|---|
| AdK | flip | reflects (+0.088, unstable) | adds (+0.088) | reflects (+0.083) | reflects (+0.063) | reflects/reflects/reflects/reflects/reflects |
| AdK | jaccard | reflects (+0.002) | reflects (+0.002) | reflects (+0.004) | reflects (-0.022) | reflects/reflects/reflects/reflects/reflects |
| AdK | descriptor | reflects (-0.055) | reflects (-0.055) | reflects (-0.051) | reflects (-0.063) | reflects/reflects/reflects/loses/reflects |
| AdK | z_pool | reflects (-0.020) | reflects (-0.020) | reflects (-0.022) | reflects (-0.020) | reflects/reflects/reflects/reflects/reflects |
| AdK | codeword | reflects (+0.089, unstable) | adds (+0.089) | adds (+0.086) | adds (+0.066) | reflects/reflects/reflects/reflects/reflects |
| AdK | angle | reflects (+0.056) | reflects (+0.056) | reflects (+0.079) | reflects (+0.033) | reflects/reflects/reflects/reflects/reflects |
| LAO (not pooled) | flip | reflects (+0.074) | reflects (+0.074) | reflects (+0.053) | reflects (+0.058) | reflects/reflects/reflects/reflects/reflects |
| LAO (not pooled) | jaccard | reflects (-0.015) | reflects (-0.015) | reflects (-0.024) | reflects (-0.021) | reflects/reflects/reflects/reflects/reflects |
| LAO (not pooled) | descriptor | reflects (-0.019) | reflects (-0.019) | reflects (-0.012) | reflects (-0.029) | reflects/reflects/reflects/reflects/reflects |
| LAO (not pooled) | z_pool | reflects (-0.007) | reflects (-0.007) | reflects (-0.006) | reflects (-0.007) | reflects/reflects/reflects/reflects/reflects |
| LAO (not pooled) | codeword | reflects (+0.076) | reflects (+0.076) | reflects (+0.056) | reflects (+0.066) | reflects/reflects/reflects/reflects/reflects |
| LAO (not pooled) | angle | reflects (+0.051) | reflects (+0.051) | reflects (+0.033) | reflects (+0.034) | reflects/reflects/reflects/reflects/reflects |
| MBP (not pooled) | flip | reflects (+0.015) | reflects (+0.015) | reflects (+0.023) | reflects (+0.018) | reflects/reflects/reflects/reflects/reflects |
| MBP (not pooled) | jaccard | reflects (-0.012) | reflects (-0.012) | reflects (-0.016) | reflects (-0.010) | reflects/reflects/reflects/reflects/reflects |
| MBP (not pooled) | descriptor | reflects (-0.037) | reflects (-0.037) | reflects (-0.033) | reflects (-0.021) | reflects/reflects/reflects/reflects/reflects |
| MBP (not pooled) | z_pool | reflects (-0.010) | reflects (-0.010) | reflects (-0.012) | reflects (-0.010) | reflects/reflects/reflects/reflects/reflects |
| MBP (not pooled) | codeword | reflects (+0.014) | reflects (+0.014) | reflects (+0.027) | reflects (+0.015) | reflects/reflects/reflects/reflects/reflects |
| MBP (not pooled) | angle | reflects (+0.008) | reflects (+0.008) | reflects (+0.025) | reflects (+0.013) | reflects/reflects/reflects/reflects/reflects |
| ARF6 | flip | reflects (+0.070) | reflects (+0.070) | reflects (+0.056) | adds (+0.056) | adds/reflects/reflects/reflects/reflects |
| ARF6 | jaccard | reflects (+0.028) | reflects (+0.028) | reflects (+0.028) | reflects (+0.008) | reflects/reflects/reflects/reflects/reflects |
| ARF6 | descriptor | reflects (-0.060) | reflects (-0.060) | reflects (-0.067) | loses (-0.081) | reflects/reflects/reflects/reflects/reflects |
| ARF6 | z_pool | reflects (-0.016) | reflects (-0.016) | reflects (-0.021) | reflects (-0.016) | reflects/reflects/reflects/reflects/reflects |
| ARF6 | codeword | reflects (+0.062) | reflects (+0.062) | reflects (+0.052) | adds (+0.061) | adds/reflects/reflects/reflects/reflects |
| ARF6 | angle | reflects (+0.009) | reflects (+0.009) | reflects (+0.006) | reflects (+0.019) | reflects/reflects/reflects/reflects/reflects |

| protein | Δ … minus Δ | label that survives a change of frames | even | fps | P=1 averaged over ten draws | five random sets |
|---|---|---|---|---|---|---|
| AdK | flip − jaccard | reflects (-0.086) | reflects (-0.086) | reflects (-0.079) | loses (-0.085) | loses/reflects/reflects/reflects/reflects |
| AdK | flip − descriptor | reflects (-0.144, unstable) | loses (-0.144) | loses (-0.134) | loses (-0.126) | reflects/loses/reflects/loses/loses |
| AdK | codeword − jaccard | reflects (-0.087, unstable) | loses (-0.087) | reflects (-0.082) | loses (-0.088) | loses/reflects/reflects/reflects/reflects |
| AdK | codeword − descriptor | reflects (-0.144) | reflects (-0.144) | loses (-0.137) | loses (-0.128) | loses/loses/reflects/loses/loses |
| LAO (not pooled) | flip − jaccard | reflects (-0.089, unstable) | loses (-0.089) | reflects (-0.077) | loses (-0.080) | reflects/reflects/reflects/reflects/reflects |
| LAO (not pooled) | flip − descriptor | reflects (-0.094) | reflects (-0.094) | reflects (-0.065) | loses (-0.088) | reflects/reflects/reflects/reflects/reflects |
| LAO (not pooled) | codeword − jaccard | reflects (-0.091, unstable) | loses (-0.091) | reflects (-0.081) | loses (-0.087) | reflects/reflects/reflects/reflects/reflects |
| LAO (not pooled) | codeword − descriptor | reflects (-0.095, unstable) | loses (-0.095) | reflects (-0.069) | loses (-0.095) | reflects/reflects/reflects/reflects/reflects |
| MBP (not pooled) | flip − jaccard | reflects (-0.027) | reflects (-0.027) | reflects (-0.039) | reflects (-0.027) | reflects/reflects/reflects/reflects/reflects |
| MBP (not pooled) | flip − descriptor | reflects (-0.052) | reflects (-0.052) | reflects (-0.056) | reflects (-0.038) | reflects/reflects/reflects/reflects/reflects |
| MBP (not pooled) | codeword − jaccard | reflects (-0.026) | reflects (-0.026) | reflects (-0.042) | reflects (-0.025) | reflects/reflects/reflects/reflects/reflects |
| MBP (not pooled) | codeword − descriptor | reflects (-0.051) | reflects (-0.051) | reflects (-0.060) | reflects (-0.036) | reflects/reflects/reflects/reflects/reflects |
| ARF6 | flip − jaccard | reflects (-0.042) | reflects (-0.042) | reflects (-0.029) | reflects (-0.049) | reflects/reflects/reflects/reflects/reflects |
| ARF6 | flip − descriptor | loses (-0.130) | loses (-0.130) | loses (-0.124) | loses (-0.138) | reflects/loses/loses/loses/loses |
| ARF6 | codeword − jaccard | reflects (-0.034) | reflects (-0.034) | reflects (-0.025) | reflects (-0.054) | reflects/reflects/reflects/reflects/reflects |
| ARF6 | codeword − descriptor | reflects (-0.122, unstable) | loses (-0.122) | loses (-0.120) | loses (-0.142) | reflects/reflects/loses/loses/loses |

The two-protein macros (one vote per protein; the rule needs the macro gap to be at least 0.05 and every protein's mean on the same side) are in tables A2 and A3 of the appendix. Of those, Δ`latent` − Δ`flip` is `adds` (+0.079), Δ`latent` − Δ`jaccard` `reflects` (+0.015), Δ`latent` − Δ`descriptor` `loses` (−0.058), and the four level-0-token comparisons of V2b are all `loses`. With two proteins, one of them AdK whose gaps were known, none of these is an answer; the blind macro has one protein (A3).

## 4. (b): the rescue of a low-z hinge, as far as it can be read

Pair-level AUC: the chance that a between-state pair of ensembles has a larger mean shift than a same-state pair, 9 against 6. 1.0 means every between-state pair is above every same-state pair. The margin is the lowest between-state pair mean over the highest same-state pair mean, minus one. This floor is between replicas that share one starting structure, not between independent crystals as in experiment 04, so it is lower than experiment 04's.

| protein | measure | pair-level AUC P=1 | P=5 | P=10 | P=10 fps | P=10 random sets (min–max) | P=1 ten draws (min–max) | margin P=1 | margin P=10 | label | consistent with fps and random sets |
|---|---|---|---|---|---|---|---|---|---|---|---|
| AdK | flip | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.86–1.00 | +0.021 | +0.149 | already above at P=1 | yes |
| AdK | latent | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.094 | +0.273 | already above at P=1 | yes |
| AdK | jaccard | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.156 | +0.298 | already above at P=1 | yes |
| AdK | descriptor | 0.96 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.85–1.00 | -0.007 | +0.025 | rescued | yes |
| AdK | z_pool | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.094 | +0.430 | already above at P=1 | yes |
| LAO (not pooled) | flip | 0.77 | 0.80 | 0.89 | 0.95 | 0.89–0.95 | 0.56–0.89 | -0.173 | -0.076 | not | NO |
| LAO (not pooled) | latent | 0.96 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.78–1.00 | -0.001 | +0.090 | rescued | yes |
| LAO (not pooled) | jaccard | 0.96 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.78–1.00 | -0.006 | +0.185 | rescued | yes |
| LAO (not pooled) | descriptor | 0.78 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.65–0.98 | -0.020 | +0.020 | rescued | yes |
| LAO (not pooled) | z_pool | 0.96 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.78–1.00 | -0.001 | +0.123 | rescued | yes |
| MBP (not pooled) | flip | 0.74 | 0.69 | 0.84 | 0.82 | 0.77–1.00 | 0.65–0.78 | -0.113 | -0.079 | not | NO |
| MBP (not pooled) | latent | 0.78 | 0.93 | 0.81 | 0.89 | 0.89–1.00 | 0.70–0.85 | -0.033 | -0.062 | not | NO |
| MBP (not pooled) | jaccard | 0.67 | 0.76 | 0.78 | 0.81 | 0.76–0.87 | 0.57–0.85 | -0.108 | -0.141 | not | yes |
| MBP (not pooled) | descriptor | 0.69 | 0.81 | 0.91 | 0.91 | 0.87–1.00 | 0.69–0.85 | -0.023 | -0.011 | partly rescued | NO |
| MBP (not pooled) | z_pool | 0.78 | 0.91 | 0.89 | 0.93 | 0.89–0.94 | 0.70–0.85 | -0.033 | -0.054 | not | NO |
| ARF6 | flip | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.98–1.00 | +0.097 | +0.403 | already above at P=1 | yes |
| ARF6 | latent | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.317 | +0.653 | already above at P=1 | yes |
| ARF6 | jaccard | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.699 | +1.240 | already above at P=1 | yes |
| ARF6 | descriptor | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.98–1.00 | +0.025 | +0.090 | already above at P=1 | yes |
| ARF6 | z_pool | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.317 | +0.831 | already above at P=1 | yes |

AdK and ARF6 are `already above at P=1` for every measure except `descriptor` in AdK (0.96 → 1.00, margin −0.007 → +0.025), so there is nothing to rescue in a protein that stayed apart. The unpooled LAO is labelled `rescued` for `latent`, `jaccard`, `descriptor` and `z_pool` and `not` for `flip`; MBP is `not` for `latent`, `jaccard`, `flip` and `z_pool`, `partly rescued` for `descriptor`; four of MBP's five labels, and LAO's `flip`, are not consistent across the fps and random choices (last column). **None of this answers (b)**: in LAO two open replicas drifted toward the closed start and in MBP the two states overlap, so the labels compare ensembles that were not two states.

## 5. Localisation and the rigid-core leak

Excess AUC: the shift of a residue minus its same-state shift, hinge (backbone turn of 30° or more between the two starts) against unchanged (under 10°), with the first and last five residues (and MBP's 311 to 314) left out of both classes. 0.5 is chance. LAO's hinge class is four residues (two after the ends are cut), under the ten the rule needs, so LAO is `n/a`.

| protein | measure | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|---|
| AdK | flip | 0.44 | 0.59 | 0.44 | 0.55 |
| AdK | latent | 0.62 | 0.64 | 0.64 | 0.62 |
| AdK | codeword | 0.48 | 0.58 | 0.49 | 0.55 |
| AdK | jaccard | 0.53 | 0.64 | 0.66 | 0.63 |
| AdK | descriptor | 0.58 | 0.52 | 0.58 | 0.58 |
| AdK | angle | 0.49 | 0.50 | 0.65 | 0.59 |
| AdK | z_pool | 0.62 | 0.65 | 0.66 | 0.63 |
| LAO (not pooled) | flip | n/a | n/a | n/a | n/a |
| LAO (not pooled) | latent | n/a | n/a | n/a | n/a |
| LAO (not pooled) | codeword | n/a | n/a | n/a | n/a |
| LAO (not pooled) | jaccard | n/a | n/a | n/a | n/a |
| LAO (not pooled) | descriptor | n/a | n/a | n/a | n/a |
| LAO (not pooled) | angle | n/a | n/a | n/a | n/a |
| LAO (not pooled) | z_pool | n/a | n/a | n/a | n/a |
| MBP (not pooled) | flip | 0.48 | 0.40 | 0.44 | 0.64 |
| MBP (not pooled) | latent | 0.40 | 0.59 | 0.58 | 0.69 |
| MBP (not pooled) | codeword | 0.48 | 0.41 | 0.49 | 0.65 |
| MBP (not pooled) | jaccard | 0.46 | 0.45 | 0.57 | 0.59 |
| MBP (not pooled) | descriptor | 0.35 | 0.41 | 0.45 | 0.52 |
| MBP (not pooled) | angle | 0.48 | 0.62 | 0.68 | 0.67 |
| MBP (not pooled) | z_pool | 0.40 | 0.63 | 0.61 | 0.70 |
| ARF6 | flip | 0.77 | 0.78 | 0.77 | 0.73 |
| ARF6 | latent | 0.89 | 0.89 | 0.88 | 0.88 |
| ARF6 | codeword | 0.83 | 0.85 | 0.84 | 0.82 |
| ARF6 | jaccard | 0.81 | 0.81 | 0.79 | 0.81 |
| ARF6 | descriptor | 0.74 | 0.87 | 0.84 | 0.88 |
| ARF6 | angle | 0.71 | 0.79 | 0.75 | 0.75 |
| ARF6 | z_pool | 0.89 | 0.89 | 0.88 | 0.89 |

The raw AUC (the shift without the same-state shift subtracted; it rewards residues that are floppy in both states) is in table A4. For example, the raw `angle` baseline is 0.82 to 0.84 in AdK, above `latent` (0.65 to 0.69), `flip` and `jaccard` there (the raw `descriptor` reaches 0.85 at P = 10), and 0.85 to 0.89 in ARF6 (`latent` 0.83 to 0.87).

Rigid core (residues whose 16-nearest-neighbour set is the same in both starts and whose backbone turn is under 30°) should *not* shift between states; an AUC above 0.5 means it does, a leak of the representation.

| protein | measure | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|---|
| AdK | flip | 0.52 | 0.56 | 0.52 | 0.56 |
| AdK | latent | 0.54 | 0.63 | 0.61 | 0.65 |
| AdK | codeword | 0.52 | 0.57 | 0.53 | 0.57 |
| AdK | jaccard | 0.53 | 0.55 | 0.59 | 0.60 |
| AdK | descriptor | 0.52 | 0.59 | 0.58 | 0.60 |
| AdK | angle | 0.51 | 0.56 | 0.56 | 0.55 |
| AdK | z_pool | 0.54 | 0.62 | 0.64 | 0.68 |
| LAO (not pooled) | flip | 0.51 | 0.50 | 0.50 | 0.51 |
| LAO (not pooled) | latent | 0.51 | 0.54 | 0.55 | 0.52 |
| LAO (not pooled) | codeword | 0.50 | 0.50 | 0.50 | 0.51 |
| LAO (not pooled) | jaccard | 0.51 | 0.54 | 0.56 | 0.55 |
| LAO (not pooled) | descriptor | 0.51 | 0.51 | 0.54 | 0.53 |
| LAO (not pooled) | angle | 0.50 | 0.52 | 0.52 | 0.52 |
| LAO (not pooled) | z_pool | 0.51 | 0.54 | 0.56 | 0.53 |
| MBP (not pooled) | flip | 0.51 | 0.50 | 0.51 | 0.51 |
| MBP (not pooled) | latent | 0.52 | 0.53 | 0.53 | 0.53 |
| MBP (not pooled) | codeword | 0.51 | 0.50 | 0.51 | 0.51 |
| MBP (not pooled) | jaccard | 0.51 | 0.52 | 0.54 | 0.53 |
| MBP (not pooled) | descriptor | 0.50 | 0.52 | 0.53 | 0.53 |
| MBP (not pooled) | angle | 0.51 | 0.50 | 0.52 | 0.50 |
| MBP (not pooled) | z_pool | 0.52 | 0.53 | 0.54 | 0.54 |
| ARF6 | flip | 0.53 | 0.53 | 0.55 | 0.56 |
| ARF6 | latent | 0.53 | 0.60 | 0.65 | 0.66 |
| ARF6 | codeword | 0.50 | 0.52 | 0.56 | 0.57 |
| ARF6 | jaccard | 0.54 | 0.54 | 0.58 | 0.59 |
| ARF6 | descriptor | 0.55 | 0.62 | 0.65 | 0.63 |
| ARF6 | angle | 0.45 | 0.50 | 0.59 | 0.59 |
| ARF6 | z_pool | 0.53 | 0.60 | 0.69 | 0.67 |

## 6. Does the choice of frames change the answer?

| protein | largest held-out difference, even vs fps | measure | within 0.03 | V1 verdicts at P=10, even / fps | all agree |
|---|---|---|---|---|---|
| AdK | 0.020 | flip | yes | flip adds/adds; jaccard reflects/reflects; descriptor reflects/reflects | yes |
| LAO | 0.024 | descriptor | yes | flip adds/reflects; jaccard reflects/reflects; descriptor reflects/reflects | NO |
| MBP | 0.020 | angle | yes | flip reflects/reflects; jaccard reflects/reflects; descriptor reflects/reflects | yes |
| ARF6 | 0.012 | latent | yes | flip adds/adds; jaccard reflects/reflects; descriptor reflects/reflects | yes |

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

| protein | measure | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|---|
| AdK | flip | 0.623 | 0.477 | 0.471 | 0.456 |
| AdK | latent | 3.973 | 2.952 | 2.814 | 2.724 |
| AdK | codeword | 3.025 | 2.150 | 2.153 | 2.049 |
| AdK | jaccard | 0.171 | 0.132 | 0.121 | 0.118 |
| AdK | descriptor | 8.420 | 7.547 | 7.185 | 7.194 |
| AdK | angle | 21.516 | 11.777 | 9.933 | 9.920 |
| AdK | z_pool | 3.973 | 2.229 | 1.969 | 1.917 |
| LAO (not pooled) | flip | 0.475 | 0.320 | 0.294 | 0.312 |
| LAO (not pooled) | latent | 3.492 | 2.408 | 2.113 | 2.178 |
| LAO (not pooled) | codeword | 2.321 | 1.469 | 1.346 | 1.435 |
| LAO (not pooled) | jaccard | 0.131 | 0.093 | 0.082 | 0.084 |
| LAO (not pooled) | descriptor | 8.208 | 7.258 | 6.850 | 6.919 |
| LAO (not pooled) | angle | 22.087 | 11.581 | 9.579 | 9.986 |
| LAO (not pooled) | z_pool | 3.492 | 1.794 | 1.480 | 1.536 |
| MBP (not pooled) | flip | 0.568 | 0.414 | 0.367 | 0.384 |
| MBP (not pooled) | latent | 3.710 | 2.622 | 2.399 | 2.398 |
| MBP (not pooled) | codeword | 2.758 | 1.888 | 1.687 | 1.747 |
| MBP (not pooled) | jaccard | 0.154 | 0.108 | 0.096 | 0.098 |
| MBP (not pooled) | descriptor | 8.345 | 7.464 | 7.035 | 7.064 |
| MBP (not pooled) | angle | 22.395 | 12.529 | 10.597 | 10.570 |
| MBP (not pooled) | z_pool | 3.710 | 1.971 | 1.690 | 1.694 |
| ARF6 | flip | 0.576 | 0.441 | 0.391 | 0.374 |
| ARF6 | latent | 3.982 | 2.911 | 2.694 | 2.656 |
| ARF6 | codeword | 2.923 | 2.124 | 1.901 | 1.781 |
| ARF6 | jaccard | 0.150 | 0.108 | 0.099 | 0.102 |
| ARF6 | descriptor | 8.573 | 7.585 | 7.183 | 7.285 |
| ARF6 | angle | 27.087 | 15.621 | 13.426 | 13.424 |
| ARF6 | z_pool | 3.982 | 2.191 | 1.938 | 1.918 |

**A2. Macro, two proteins that stayed apart (AdK and ARF6)**

| verdict | lead | comparator | at | macro gap (even) | label that survives a change of frames | even choice alone | proteins | adds / reflects / loses (even) | ceiling in n proteins | per-protein mean gap (even) | other bases |
|---|---|---|---|---|---|---|---|---|---|---|---|
| level | latent | flip | P1 | +0.106 | adds | adds | 2 | 2 / 0 / 0 | 0 | adk +0.080; arf6 +0.132 | P1 averaged over ten draws: adds; R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| level | latent | flip | P5 | +0.162 | adds | adds | 2 | 2 / 0 / 0 | 0 | adk +0.143; arf6 +0.182 | R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| level | latent | flip | P10 | +0.185 | adds | adds | 2 | 2 / 0 / 0 | 0 | adk +0.168; arf6 +0.202 | fps: adds; R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| Δ 1→10 | latent | flip | 1->10 | +0.079 | adds | adds | 2 | 1 / 1 / 0 | 0 | adk +0.088; arf6 +0.070 | fps: adds; P1 averaged over ten draws: adds; R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| level | latent | jaccard | P1 | -0.038 | reflects | reflects | 2 | 0 / 2 / 0 | 0 | adk -0.031; arf6 -0.045 | P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | jaccard | P5 | -0.021 | reflects | reflects | 2 | 0 / 2 / 0 | 0 | adk -0.022; arf6 -0.020 | R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | jaccard | P10 | -0.023 | reflects | reflects | 2 | 0 / 2 / 0 | 0 | adk -0.029; arf6 -0.016 | fps: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | latent | jaccard | 1->10 | +0.015 | reflects | reflects | 2 | 0 / 2 / 0 | 0 | adk +0.002; arf6 +0.028 | fps: reflects; P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | descriptor | P1 | +0.054 | adds | adds | 2 | 0 / 2 / 0 | 0 | adk +0.058; arf6 +0.051 | P1 averaged over ten draws: adds; R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| level | latent | descriptor | P5 | +0.012 | reflects | reflects | 2 | 0 / 2 / 0 | 0 | adk +0.020; arf6 +0.003 | R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | descriptor | P10 | -0.004 | reflects | reflects | 2 | 0 / 2 / 0 | 0 | adk +0.002; arf6 -0.009 | fps: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | latent | descriptor | 1->10 | -0.058 | loses | loses | 2 | 0 / 2 / 0 | 0 | adk -0.055; arf6 -0.060 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |
| level | latent | z_pool | P5 | -0.016 | reflects | reflects | 2 | 0 / 2 / 0 | 0 | adk -0.015; arf6 -0.016 | R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | z_pool | P10 | -0.018 | reflects | reflects | 2 | 0 / 2 / 0 | 0 | adk -0.020; arf6 -0.016 | fps: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | latent | z_pool | 1->10 | -0.018 | reflects | reflects | 2 | 0 / 2 / 0 | 0 | adk -0.020; arf6 -0.016 | fps: reflects; P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | flip | jaccard | 1->10 | -0.064 | loses | loses | 2 | 0 / 2 / 0 | 0 | adk -0.086; arf6 -0.042 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |
| Δ 1→10 | flip | descriptor | 1->10 | -0.137 | loses | loses | 2 | 0 / 0 / 2 | 0 | adk -0.144; arf6 -0.130 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |
| Δ 1→10 | codeword | jaccard | 1->10 | -0.060 | loses | loses | 2 | 0 / 1 / 1 | 0 | adk -0.087; arf6 -0.034 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |
| Δ 1→10 | codeword | descriptor | 1->10 | -0.133 | loses | loses | 2 | 0 / 1 / 1 | 0 | adk -0.144; arf6 -0.122 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |

**A3. Macro, blind proteins that stayed apart (ARF6 only)**

| verdict | lead | comparator | at | macro gap (even) | label that survives a change of frames | even choice alone | proteins | adds / reflects / loses (even) | ceiling in n proteins | per-protein mean gap (even) | other bases |
|---|---|---|---|---|---|---|---|---|---|---|---|
| level | latent | flip | P1 | +0.132 | adds | adds | 1 | 1 / 0 / 0 | 0 | arf6 +0.132 | P1 averaged over ten draws: adds; R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| level | latent | flip | P5 | +0.182 | adds | adds | 1 | 1 / 0 / 0 | 0 | arf6 +0.182 | R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| level | latent | flip | P10 | +0.202 | adds | adds | 1 | 1 / 0 / 0 | 0 | arf6 +0.202 | fps: adds; R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| Δ 1→10 | latent | flip | 1->10 | +0.070 | adds | adds | 1 | 0 / 1 / 0 | 0 | arf6 +0.070 | fps: adds; P1 averaged over ten draws: adds; R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| level | latent | jaccard | P1 | -0.045 | reflects | reflects | 1 | 0 / 1 / 0 | 0 | arf6 -0.045 | P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | jaccard | P5 | -0.020 | reflects | reflects | 1 | 0 / 1 / 0 | 0 | arf6 -0.020 | R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | jaccard | P10 | -0.016 | reflects | reflects | 1 | 0 / 1 / 0 | 0 | arf6 -0.016 | fps: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | latent | jaccard | 1->10 | +0.028 | reflects | reflects | 1 | 0 / 1 / 0 | 0 | arf6 +0.028 | fps: reflects; P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | descriptor | P1 | +0.051 | adds | adds | 1 | 0 / 1 / 0 | 0 | arf6 +0.051 | P1 averaged over ten draws: adds; R1: adds; R2: reflects; R3: adds; R4: adds; R5: adds |
| level | latent | descriptor | P5 | +0.003 | reflects | reflects | 1 | 0 / 1 / 0 | 0 | arf6 +0.003 | R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | descriptor | P10 | -0.009 | reflects | reflects | 1 | 0 / 1 / 0 | 0 | arf6 -0.009 | fps: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | latent | descriptor | 1->10 | -0.060 | loses | loses | 1 | 0 / 1 / 0 | 0 | arf6 -0.060 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |
| level | latent | z_pool | P5 | -0.016 | reflects | reflects | 1 | 0 / 1 / 0 | 0 | arf6 -0.016 | R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | z_pool | P10 | -0.016 | reflects | reflects | 1 | 0 / 1 / 0 | 0 | arf6 -0.016 | fps: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | latent | z_pool | 1->10 | -0.016 | reflects | reflects | 1 | 0 / 1 / 0 | 0 | arf6 -0.016 | fps: reflects; P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | flip | jaccard | 1->10 | -0.042 | reflects | reflects | 1 | 0 / 1 / 0 | 0 | arf6 -0.042 | fps: reflects; P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: loses |
| Δ 1→10 | flip | descriptor | 1->10 | -0.130 | loses | loses | 1 | 0 / 0 / 1 | 0 | arf6 -0.130 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |
| Δ 1→10 | codeword | jaccard | 1->10 | -0.034 | reflects | reflects | 1 | 0 / 1 / 0 | 0 | arf6 -0.034 | fps: reflects; P1 averaged over ten draws: loses; R1: reflects; R2: loses; R3: reflects; R4: reflects; R5: loses |
| Δ 1→10 | codeword | descriptor | 1->10 | -0.122 | loses | loses | 1 | 0 / 0 / 1 | 0 | arf6 -0.122 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |

**A4. Raw localisation AUC (not the excess)**

| protein | measure | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|---|
| AdK | flip | 0.46 | 0.47 | 0.50 | 0.49 |
| AdK | latent | 0.67 | 0.69 | 0.66 | 0.65 |
| AdK | codeword | 0.54 | 0.53 | 0.54 | 0.55 |
| AdK | jaccard | 0.61 | 0.68 | 0.71 | 0.70 |
| AdK | descriptor | 0.76 | 0.81 | 0.85 | 0.83 |
| AdK | angle | 0.84 | 0.83 | 0.83 | 0.82 |
| AdK | z_pool | 0.67 | 0.69 | 0.70 | 0.67 |
| LAO (not pooled) | flip | n/a | n/a | n/a | n/a |
| LAO (not pooled) | latent | n/a | n/a | n/a | n/a |
| LAO (not pooled) | codeword | n/a | n/a | n/a | n/a |
| LAO (not pooled) | jaccard | n/a | n/a | n/a | n/a |
| LAO (not pooled) | descriptor | n/a | n/a | n/a | n/a |
| LAO (not pooled) | angle | n/a | n/a | n/a | n/a |
| LAO (not pooled) | z_pool | n/a | n/a | n/a | n/a |
| MBP (not pooled) | flip | 0.56 | 0.46 | 0.49 | 0.59 |
| MBP (not pooled) | latent | 0.54 | 0.53 | 0.62 | 0.62 |
| MBP (not pooled) | codeword | 0.58 | 0.47 | 0.49 | 0.57 |
| MBP (not pooled) | jaccard | 0.53 | 0.57 | 0.64 | 0.61 |
| MBP (not pooled) | descriptor | 0.64 | 0.57 | 0.59 | 0.60 |
| MBP (not pooled) | angle | 0.72 | 0.82 | 0.80 | 0.75 |
| MBP (not pooled) | z_pool | 0.54 | 0.53 | 0.63 | 0.65 |
| ARF6 | flip | 0.79 | 0.79 | 0.81 | 0.82 |
| ARF6 | latent | 0.83 | 0.86 | 0.86 | 0.87 |
| ARF6 | codeword | 0.82 | 0.84 | 0.84 | 0.86 |
| ARF6 | jaccard | 0.79 | 0.82 | 0.82 | 0.81 |
| ARF6 | descriptor | 0.80 | 0.84 | 0.84 | 0.84 |
| ARF6 | angle | 0.85 | 0.89 | 0.88 | 0.87 |
| ARF6 | z_pool | 0.83 | 0.89 | 0.87 | 0.88 |

**Files.** `manifest.csv`, `per_protein_p_sweep.csv`, `per_protein_frame_robustness.csv`, `verdicts.csv`, `verdicts_macro.csv`, `macro_summary.csv`, `rescue.csv`, `even_vs_fps.csv`, `separation.result.json`, `scores.result.json` (each cites its eight ensembles by run, spec hash and code revision).
