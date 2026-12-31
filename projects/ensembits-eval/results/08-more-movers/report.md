# Experiment 08 — more movers

Written 2026-12-25 from the sealed ensembles of LIVBP, EF-Tu, ArgK and PGK. The README is the pre-registration (frozen by hash
at 03:15 UTC, before any frame of these simulations was opened); its "Changes after this was frozen" section lists
everything done after that, in order. Ensembits `bioemu_cath_misato_lam10` at commit
`99ce2047dbee8f752b50439a29ea6095c93be320`, scored on the CPU; the frames are from `openmm.sample` (implicit solvent, 310 K,
3 replicas of 0.2 ns per state, a frame every 2 ps) read through `assay.ensembles`; the decoder was not run.

## The answer

1. **Three of the four new proteins stayed two states: LIVBP, EF-Tu and PGK. ArgK did not.** ArgK failed the rule in one
   replica (an open copy that spent 60% of its frames nearer the closed start, 0.40 on its own side), it is
   `incomplete — did not stay apart`, it is shown and not pooled, and it was not re-run. **MurD was not run**: the rule
   written beforehand was to run it only if fewer than three of the four stayed apart, and three did.
2. **The pool that experiment 05 and 06 rested on goes from two proteins to five** (AdK, ARF6, LIVBP, EF-Tu, PGK), and the
   *blind* macro, the one that answers the questions because AdK's results were known beforehand, **from one protein to
   four** (ARF6, LIVBP, EF-Tu, PGK). Experiment 05 had to say "could not tell" to (a), (b) and (c) for want of proteins;
   that is no longer the case for (a) and (c).
3. **(a) Does one → ten frames help `latent` and the level-0 tokens more than `jaccard` and `descriptor`? No.** Blind macro,
   Δ(P = 1 → 10): `latent` − `jaccard` +0.002 and `latent` − `descriptor` −0.043, both `reflects`; `flip` − `jaccard` −0.058 and `flip` − `descriptor` −0.103, `codeword` the same, all four `loses` on every
   choice. The two raw baselines gain at least as much as the set encoder, and the level-0 tokens gain much less.
4. **(c) Does `flip` still lose to `latent` at ten frames? Yes, and its floor is high.** `latent` − `flip` at P = 10: blind
   macro +0.143, `adds` on every choice of frames (ARF6 +0.202, LIVBP +0.112, EF-Tu +0.182, PGK +0.078). The `flip`
   same-state floor at P = 10 is 0.32 to 0.47 in all five proteins (AdK 0.471, ARF6 0.391, PGK 0.373, EF-Tu 0.333, LIVBP
   0.323): between a third and a half of the residues carry a different level-0 token in two replicas of one state, from
   0.53 to 0.62 at one frame.
5. **(b) Is a low-z hinge rescued? Partly, in the one protein that had something to rescue, and by the rule's own
   consistency test not shown.** In ARF6, LIVBP and EF-Tu the `latent` pair-level AUC is already 1.0 at P = 1. In PGK
   it is 0.85 at P = 1 and 0.98 at P = 10 (`partly rescued`; 1.00 on the fps choice, 0.96 to 0.98 on the five random
   sets), so the direction is the same on every choice but the label is not, and the README's test counts that as
   not consistent. `jaccard` goes 0.91 → 1.00 there, consistently. Section 5.
6. **One result that experiment 05 did not have: Δ`latent` − Δ`flip` is `adds` in the blind macro (+0.060)** and in the
   macro over all five (+0.066), because every protein's mean gap is above zero (ARF6 +0.070, LIVBP +0.048, EF-Tu
   +0.080, PGK +0.041). It is a statement about a consistent direction, not about size: none of the four is `adds` on its own
   on every choice of frames (EF-Tu is `adds` on the even choice only), and the gap is under +0.05 in two of them.
7. **The set encoder still does nothing the plain mean of the ten latents does not.** `latent` − `z_pool` at P = 10 is
   −0.012 to −0.016 in each of the four, macro −0.014, `reflects`.
8. **The λ sweep (Part C), over the five proteins.** Experiment 06's procedure and rules, unchanged, over the five stay-apart
   proteins (its eleven published checkpoints and `nosftd` beside the pinned λ = 10 model): **three of its four labels carry
   over unchanged and one moves.** W (`z_pool` − `latent`) *does not depend on λ*: `reflects` in every protein at every
   checkpoint. F (the `flip` floor) *depends on λ*: it falls as λ rises in all five (Spearman with log λ −0.98 to −0.99) and is
   0.000 at the degenerate λ = 500. G (`latent`'s gain from one to ten frames) is *mixed*, as before. **Q (`latent` −
   `flip`) moves from *does not depend on λ* to *mixed*,** for two reasons the larger pool brought: PGK's label is
   `reflects` at λ = 10 (+0.078) and `adds` at λ = 5 (+0.093), and LIVBP's `adds` becomes `reflects` at λ = 500. At every
   other checkpoint every protein's Q label is its λ = 10 label. Section 7.

What this does not show is in section 8: the pool is proteins that stayed apart in 0.2 ns of implicit solvent without their
ligands, picked from experiment 04's verified list by a rule written beforehand, and it is five proteins.

## 1. What was run

| protein | state | entry | residues / atoms | loop residues built (left out of the backbone) | run | platform verdict | wall min |
|---|---|---|---|---|---|---|---|
| LIVBP | open | 1Z15 | 344 / 5163 | 0 | run_0128_livbp_open_sample | pass | 34.1 |
| LIVBP | closed | 1Z16 | 344 / 5163 | 0 | run_0129_livbp_closed_sample | pass | 38.2 |
| EF-Tu | open | 6EZE | 385 / 5945 | 13 | run_0130_eftu_open_sample | pass | 41.9 |
| EF-Tu | closed | 2BVN | 385 / 5945 | 13 | run_0131_eftu_closed_sample | pass | 42.4 |
| ArgK | open | 3M10 | 356 / 5617 | 9 | run_0132_argk_open_sample | pass | 39.6 |
| ArgK | closed | 1M15 | 356 / 5617 | 9 | run_0133_argk_closed_sample | pass | 41.3 |
| PGK | open | 2XE6 | 413 / 6275 | 10 | run_0134_pgk_open_sample | pass | 44.9 |
| PGK | closed | 2WZB | 413 / 6275 | 10 | run_0135_pgk_closed_sample | pass | 50.9 |

All eight runs have the platform's verdict `pass` (every replica met every check; the numbers are in `manifest.csv`). The
four plans (`plans/hinge-livbp.toml`, `-eftu`, `-argk`, `-pgk`) differ from experiment 05's LAO plan only in the input
files. The seeds were left at 0, which draws a fresh one per replica and records it. The runs went one after another on the
local GPU (M4, OpenCL single precision): from 03:05 UTC when LIVBP started to 08:39 when PGK sealed, 5.6 hours (the README
estimated about 6). Nothing was repeated and no seed was chosen.

Three of the four have a gap in the chain that the crystal did not resolve (EF-Tu 13 residues, ArgK 9, PGK 10). The platform
built each from the chain's SEQRES records, and **the built residues are left out of every frame before anything is
compared** (`backbone.load(..., numbers=...)`), so the tokenizer sees the chain with its gap open, as a crystal structure
with a break is given to it everywhere else in this project. LIVBP, AdK and ARF6 have no gap. This is the one structural
difference inside the pool, and it is said wherever a pooled number is quoted. The inputs were checked by three
independent agents (section 9).

## 2. Did the two states stay two states?

Experiment 05's rule, unchanged: **C1** every replica has at least 90% of its frames closer (Cα RMSD, the first and last
five residues left out) to its own start than to the other state's; **C2** the between-state median RMSD is at least 1.25
times the within-state one and at least half the RMSD between the starts; **C3** the platform's verdict is `pass` for
both runs. AdK, ARF6, LAO and MBP are experiment 05's numbers and MBP + maltose is experiment 07's, shown for scale.

| protein | status | between-state RMSD | within-state RMSD | ratio (need ≥ 1.25) | start-to-start RMSD | between / start (need ≥ 0.5) | own side, worst replica (need ≥ 0.90) | C1 | C2 | C3 |
|---|---|---|---|---|---|---|---|---|---|---|
| AdK (Exp 05) | stayed apart | 8.61 | 2.44 | 3.53 | 7.25 | 1.19 | 1.00 | yes | yes | yes |
| ARF6 (Exp 05) | stayed apart | 4.91 | 1.34 | 3.66 | 4.27 | 1.15 | 1.00 | yes | yes | yes |
| LIVBP | stayed apart | 6.21 | 1.66 | 3.75 | 6.44 | 0.96 | 1.00 | yes | yes | yes |
| EF-Tu | stayed apart | 11.49 | 1.94 | 5.93 | 11.26 | 1.02 | 1.00 | yes | yes | yes |
| ArgK | incomplete — did not stay apart | 2.23 | 1.52 | 1.47 | 3.02 | 0.74 | 0.40 | NO | yes | yes |
| PGK | stayed apart | 4.44 | 1.56 | 2.84 | 3.78 | 1.17 | 1.00 | yes | yes | yes |
| LAO, no lysine (Exp 05) | incomplete — did not stay apart | 3.56 | 1.60 | 2.23 | 4.68 | 0.76 | 0.39 | NO | yes | yes |
| MBP, no maltose (Exp 05) | incomplete — did not stay apart | 1.73 | 1.70 | 1.02 | 3.74 | 0.46 | 0.11 | NO | NO | yes |
| MBP + maltose (Exp 07) | incomplete — did not stay apart | 2.76 | 1.61 | 1.71 | 3.74 | 0.74 | 0.52 | NO | yes | yes |

Per replica, the fraction of frames nearer the replica's own start (the new proteins):

| replica | LIVBP | EF-Tu | ArgK | PGK |
|---|---|---|---|---|
| closed_r1 | 1.00 | 1.00 | 1.00 | 1.00 |
| closed_r2 | 1.00 | 1.00 | 1.00 | 1.00 |
| closed_r3 | 1.00 | 1.00 | 1.00 | 1.00 |
| open_r1 | 1.00 | 1.00 | 1.00 | 1.00 |
| open_r2 | 1.00 | 1.00 | 1.00 | 1.00 |
| open_r3 | 1.00 | 1.00 | 0.40 | 1.00 |

- **LIVBP, EF-Tu and PGK passed everything**, every replica at 1.00. The state ratio is largest in EF-Tu (5.9: an 11.3 Å
  turn of one domain against the other) and smallest in PGK (2.8; the starts are 3.8 Å apart, and the between-state median
  is 4.4 Å against 1.6 Å within a state).
- **ArgK fails C1 in one replica of six.** `open_r3` starts on the open side, crosses over between frames 20 and 40, and sits
  on the closed side for the rest (0.64 of frames 0 to 49 and 0.16 of frames 50 to 99 nearer its own start; its median RMSD is 2.08 Å from the open start and
  1.93 Å from the closed one, which are 3.02 Å apart). C2 and C3 hold, and the other five replicas are at 1.00. This is the
  failure that LAO's open state had in experiment 05: a ligand-free state drifting toward the other. One replica is
  enough to fail the rule, as it was for MBP with its maltose in experiment 07.
- **Against the predictions in the README** (LIVBP 45%, EF-Tu 65%, ArgK 30%, PGK 40% to stay apart): LIVBP, EF-Tu and PGK
  stayed apart and ArgK did not, so the two I put under 50% went one each way. Of the two pairs near the 3 Å floor of the
  selection rule, PGK (3.78 Å) stayed apart and ArgK (3.09 Å) did not; two cases cannot say where the floor belongs.

**The README's predictions, against what happened** (written before any frame was looked at; none changed a rule):

| # | prediction | outcome |
|---|---|---|
| 1 | LIVBP stays apart, 45% | **yes** |
| 2 | EF-Tu stays apart, 65% | **yes** |
| 3 | ArgK stays apart, 30% | **no**: one open replica drifted to the closed side |
| 4 | PGK stays apart, 40% | **yes** (the one I rated least likely of the three that did) |
| 5 | at least two of the four stay apart, 60% | **yes**: three |
| 6 | the platform's verdict is `pass` in all eight runs, 70% | **yes**: all eight pass, native contacts 0.970 to 0.987 |
| 7 | in every new protein that stays apart, V1 `latent` − `flip` at P = 10 is `adds`, 65% | **no**: LIVBP (+0.112) and EF-Tu (+0.182) are `adds`, PGK is `reflects` on the even choice (+0.078; `adds` on fps, +0.083) |
| MurD | stays apart 50%, platform `pass` 60% | **not scoreable**: MurD was not run |

An Opus 5.0 agent recomputed C1 and C2 with its own code, before looking at any of these numbers, for LIVBP, EF-Tu and ArgK,
and another for PGK (section 9): every number agrees.

## 3. The held-out score, the floor, and the pooled answer

The held-out score is the chance that, for a held-out replica, the measure is closer to the same-state replicas than to the
other state's (0.5 is chance; 36 triples). **More frames help every measure in every protein.** `latent` goes 0.576 → 0.655
(LIVBP), 0.658 → 0.785 (EF-Tu), 0.541 → 0.603 (PGK), against ARF6's 0.712 → 0.830 and AdK's 0.620 → 0.753; the same-state
floor falls for every measure in all five proteins, which averaging does by itself and is reported, not counted as evidence.

| protein | measure | P=1 | P=5 | P=10 | P=10 fps | Δ 1→10 |
|---|---|---|---|---|---|---|
| AdK (Exp 05) | flip | 0.539 | 0.584 | 0.584 | 0.604 | +0.045 |
| AdK (Exp 05) | latent | 0.620 | 0.727 | 0.753 | 0.767 | +0.133 |
| AdK (Exp 05) | codeword | 0.586 | 0.627 | 0.631 | 0.648 | +0.045 |
| AdK (Exp 05) | jaccard | 0.651 | 0.749 | 0.782 | 0.795 | +0.131 |
| AdK (Exp 05) | descriptor | 0.562 | 0.707 | 0.751 | 0.761 | +0.189 |
| AdK (Exp 05) | angle | 0.531 | 0.596 | 0.607 | 0.599 | +0.077 |
| AdK (Exp 05) | z_pool | 0.620 | 0.742 | 0.772 | 0.789 | +0.153 |
| ARF6 (Exp 05) | flip | 0.579 | 0.615 | 0.628 | 0.629 | +0.048 |
| ARF6 (Exp 05) | latent | 0.712 | 0.797 | 0.830 | 0.818 | +0.118 |
| ARF6 (Exp 05) | codeword | 0.640 | 0.679 | 0.696 | 0.694 | +0.056 |
| ARF6 (Exp 05) | jaccard | 0.756 | 0.817 | 0.846 | 0.835 | +0.090 |
| ARF6 (Exp 05) | descriptor | 0.661 | 0.794 | 0.839 | 0.835 | +0.178 |
| ARF6 (Exp 05) | angle | 0.552 | 0.597 | 0.661 | 0.652 | +0.109 |
| ARF6 (Exp 05) | z_pool | 0.712 | 0.813 | 0.846 | 0.839 | +0.134 |
| LIVBP | flip | 0.512 | 0.533 | 0.543 | 0.537 | +0.031 |
| LIVBP | latent | 0.576 | 0.628 | 0.655 | 0.653 | +0.079 |
| LIVBP | codeword | 0.524 | 0.548 | 0.557 | 0.546 | +0.032 |
| LIVBP | jaccard | 0.559 | 0.612 | 0.649 | 0.646 | +0.090 |
| LIVBP | descriptor | 0.550 | 0.602 | 0.641 | 0.652 | +0.091 |
| LIVBP | angle | 0.518 | 0.548 | 0.576 | 0.563 | +0.058 |
| LIVBP | z_pool | 0.576 | 0.641 | 0.670 | 0.662 | +0.095 |
| EF-Tu | flip | 0.555 | 0.594 | 0.603 | 0.607 | +0.048 |
| EF-Tu | latent | 0.658 | 0.753 | 0.785 | 0.781 | +0.128 |
| EF-Tu | codeword | 0.605 | 0.636 | 0.636 | 0.640 | +0.030 |
| EF-Tu | jaccard | 0.662 | 0.746 | 0.786 | 0.774 | +0.124 |
| EF-Tu | descriptor | 0.596 | 0.733 | 0.789 | 0.779 | +0.193 |
| EF-Tu | angle | 0.554 | 0.614 | 0.645 | 0.630 | +0.090 |
| EF-Tu | z_pool | 0.658 | 0.765 | 0.798 | 0.790 | +0.140 |
| PGK | flip | 0.504 | 0.517 | 0.525 | 0.530 | +0.021 |
| PGK | latent | 0.541 | 0.573 | 0.603 | 0.614 | +0.063 |
| PGK | codeword | 0.515 | 0.526 | 0.539 | 0.545 | +0.024 |
| PGK | jaccard | 0.545 | 0.598 | 0.621 | 0.619 | +0.076 |
| PGK | descriptor | 0.505 | 0.569 | 0.601 | 0.612 | +0.096 |
| PGK | angle | 0.493 | 0.524 | 0.555 | 0.551 | +0.062 |
| PGK | z_pool | 0.541 | 0.593 | 0.616 | 0.619 | +0.075 |

The floor, as the same-state mean of each measure (lower is better; `flip` is the fraction of residues whose level-0 token
differs between two replicas of one state):

| protein | measure | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|---|
| AdK (Exp 05) | flip | 0.623 | 0.477 | 0.471 | 0.456 |
| AdK (Exp 05) | latent | 3.973 | 2.952 | 2.814 | 2.724 |
| AdK (Exp 05) | codeword | 3.025 | 2.150 | 2.153 | 2.049 |
| AdK (Exp 05) | jaccard | 0.171 | 0.132 | 0.121 | 0.118 |
| AdK (Exp 05) | descriptor | 8.420 | 7.547 | 7.185 | 7.194 |
| AdK (Exp 05) | angle | 21.516 | 11.777 | 9.933 | 9.920 |
| AdK (Exp 05) | z_pool | 3.973 | 2.229 | 1.969 | 1.917 |
| ARF6 (Exp 05) | flip | 0.576 | 0.441 | 0.391 | 0.374 |
| ARF6 (Exp 05) | latent | 3.982 | 2.911 | 2.694 | 2.656 |
| ARF6 (Exp 05) | codeword | 2.923 | 2.124 | 1.901 | 1.781 |
| ARF6 (Exp 05) | jaccard | 0.150 | 0.108 | 0.099 | 0.102 |
| ARF6 (Exp 05) | descriptor | 8.573 | 7.585 | 7.183 | 7.285 |
| ARF6 (Exp 05) | angle | 27.087 | 15.621 | 13.426 | 13.424 |
| ARF6 (Exp 05) | z_pool | 3.982 | 2.191 | 1.938 | 1.918 |
| LIVBP | flip | 0.567 | 0.391 | 0.323 | 0.336 |
| LIVBP | latent | 3.331 | 2.383 | 2.040 | 2.034 |
| LIVBP | codeword | 2.535 | 1.651 | 1.348 | 1.374 |
| LIVBP | jaccard | 0.123 | 0.089 | 0.078 | 0.077 |
| LIVBP | descriptor | 8.061 | 7.240 | 6.827 | 6.835 |
| LIVBP | angle | 20.472 | 10.127 | 7.961 | 8.290 |
| LIVBP | z_pool | 3.331 | 1.724 | 1.389 | 1.374 |
| EF-Tu | flip | 0.527 | 0.354 | 0.333 | 0.324 |
| EF-Tu | latent | 3.679 | 2.488 | 2.236 | 2.236 |
| EF-Tu | codeword | 2.576 | 1.612 | 1.519 | 1.475 |
| EF-Tu | jaccard | 0.144 | 0.104 | 0.094 | 0.095 |
| EF-Tu | descriptor | 8.354 | 7.405 | 6.979 | 7.022 |
| EF-Tu | angle | 22.645 | 12.104 | 10.192 | 10.457 |
| EF-Tu | z_pool | 3.679 | 1.916 | 1.633 | 1.635 |
| PGK | flip | 0.581 | 0.417 | 0.373 | 0.374 |
| PGK | latent | 3.368 | 2.381 | 2.053 | 2.075 |
| PGK | codeword | 2.650 | 1.817 | 1.609 | 1.614 |
| PGK | jaccard | 0.127 | 0.090 | 0.077 | 0.079 |
| PGK | descriptor | 8.219 | 7.278 | 6.843 | 6.865 |
| PGK | angle | 21.638 | 10.942 | 8.743 | 8.794 |
| PGK | z_pool | 3.368 | 1.704 | 1.388 | 1.402 |

And as the ratio of the between-state mean to the same-state mean, which is how far apart the two states are in token space
compared with the noise between replicas of one state:

| protein | measure | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|---|
| AdK (Exp 05) | flip | 1.13 | 1.35 | 1.36 | 1.46 |
| AdK (Exp 05) | latent | 1.18 | 1.42 | 1.49 | 1.53 |
| AdK (Exp 05) | codeword | 1.24 | 1.53 | 1.52 | 1.64 |
| AdK (Exp 05) | jaccard | 1.36 | 1.56 | 1.66 | 1.70 |
| AdK (Exp 05) | descriptor | 1.03 | 1.06 | 1.07 | 1.07 |
| AdK (Exp 05) | angle | 1.14 | 1.34 | 1.42 | 1.42 |
| AdK (Exp 05) | z_pool | 1.18 | 1.52 | 1.64 | 1.68 |
| ARF6 (Exp 05) | flip | 1.28 | 1.52 | 1.65 | 1.69 |
| ARF6 (Exp 05) | latent | 1.40 | 1.79 | 1.90 | 1.90 |
| ARF6 (Exp 05) | codeword | 1.54 | 1.97 | 2.12 | 2.23 |
| ARF6 (Exp 05) | jaccard | 1.93 | 2.49 | 2.65 | 2.57 |
| ARF6 (Exp 05) | descriptor | 1.06 | 1.11 | 1.13 | 1.12 |
| ARF6 (Exp 05) | angle | 1.35 | 1.80 | 1.98 | 1.95 |
| ARF6 (Exp 05) | z_pool | 1.40 | 1.98 | 2.15 | 2.14 |
| LIVBP | flip | 1.04 | 1.17 | 1.27 | 1.22 |
| LIVBP | latent | 1.09 | 1.18 | 1.25 | 1.24 |
| LIVBP | codeword | 1.07 | 1.22 | 1.33 | 1.29 |
| LIVBP | jaccard | 1.16 | 1.27 | 1.35 | 1.36 |
| LIVBP | descriptor | 1.02 | 1.02 | 1.03 | 1.03 |
| LIVBP | angle | 1.05 | 1.18 | 1.27 | 1.24 |
| LIVBP | z_pool | 1.09 | 1.20 | 1.28 | 1.28 |
| EF-Tu | flip | 1.21 | 1.53 | 1.62 | 1.66 |
| EF-Tu | latent | 1.29 | 1.65 | 1.80 | 1.78 |
| EF-Tu | codeword | 1.41 | 1.91 | 2.06 | 2.10 |
| EF-Tu | jaccard | 1.54 | 1.89 | 2.03 | 2.01 |
| EF-Tu | descriptor | 1.04 | 1.08 | 1.10 | 1.09 |
| EF-Tu | angle | 1.36 | 1.84 | 2.05 | 2.03 |
| EF-Tu | z_pool | 1.29 | 1.78 | 1.99 | 1.97 |
| PGK | flip | 1.01 | 1.08 | 1.13 | 1.16 |
| PGK | latent | 1.06 | 1.15 | 1.22 | 1.21 |
| PGK | codeword | 1.05 | 1.14 | 1.22 | 1.23 |
| PGK | jaccard | 1.13 | 1.27 | 1.32 | 1.30 |
| PGK | descriptor | 1.00 | 1.02 | 1.02 | 1.03 |
| PGK | angle | 1.06 | 1.17 | 1.29 | 1.28 |
| PGK | z_pool | 1.06 | 1.20 | 1.29 | 1.27 |

At ten frames the ratio of `latent` is 1.49 (AdK), 1.90 (ARF6), 1.80 (EF-Tu), 1.25 (LIVBP) and 1.22 (PGK). **LIVBP and PGK
sit close to the unpooled LAO (1.20) and MBP (1.10) although they passed the stay-apart rule, and the ratio does not follow the
size of the motion**: LIVBP's starts are 6.4 Å apart and its ratio is 1.25, ARF6's are 4.2 Å apart and its ratio is 1.90. What
the stay-apart rule measures (the backbone stays near its own start) and how far apart the tokenizer puts the two states are
different quantities, and passing the first does not imply much of the second. Why LIVBP, whose motion is large but is carried
by 6 to 7 residues of a 344-residue chain (section 6), separates so little is not tested here.

## 4. The verdicts (a) and (c)

V1 compares `latent` with another measure at each P; V2 compares its gain from P = 1 to 10; V2b compares the gains of the
level-0 tokens with those of the raw baselines. `adds` and `loses` need every one of the 36 triples to agree and a mean gap
of at least 0.05; otherwise `reflects`, which means the experiment could not tell, not that the two are equal. A label stands
only if it survives a change of frames (the even choice, fps, the ten-draw P = 1 and at least four of five random sets);
otherwise it is `reflects`, marked unstable. The macro label needs a mean gap of at least 0.05 and **every protein's mean gap
on the same side of zero**, and one vote per protein: with four proteins that is a weaker condition than "every protein is
`adds` on its own".

**The blind macro (ARF6, LIVBP, EF-Tu, PGK), the answer:**

| verdict | lead | comparator | at | macro gap (even) | label that survives a change of frames | even choice alone | proteins | adds / reflects / loses (even) | ceiling in n proteins | per-protein mean gap (even) | other bases |
|---|---|---|---|---|---|---|---|---|---|---|---|
| level | latent | flip | P1 | +0.084 | adds | adds | 4 | 2 / 2 / 0 | 0 | arf6 +0.132; livbp +0.063; eftu +0.102; pgk +0.037 | P1 averaged over ten draws: adds; R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| level | latent | flip | P5 | +0.123 | adds | adds | 4 | 3 / 1 / 0 | 0 | arf6 +0.182; livbp +0.094; eftu +0.160; pgk +0.056 | R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| level | latent | flip | P10 | +0.143 | adds | adds | 4 | 3 / 1 / 0 | 0 | arf6 +0.202; livbp +0.112; eftu +0.182; pgk +0.078 | fps: adds; R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| Δ 1→10 | latent | flip | 1->10 | +0.060 | adds | adds | 4 | 1 / 3 / 0 | 0 | arf6 +0.070; livbp +0.048; eftu +0.080; pgk +0.041 | fps: adds; P1 averaged over ten draws: adds; R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| level | latent | jaccard | P1 | -0.009 | reflects | reflects | 4 | 0 / 4 / 0 | 0 | arf6 -0.045; livbp +0.017; eftu -0.004; pgk -0.004 | P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | jaccard | P5 | -0.006 | reflects | reflects | 4 | 0 / 4 / 0 | 0 | arf6 -0.020; livbp +0.016; eftu +0.007; pgk -0.025 | R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | jaccard | P10 | -0.007 | reflects | reflects | 4 | 0 / 4 / 0 | 0 | arf6 -0.016; livbp +0.006; eftu -0.000; pgk -0.018 | fps: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | latent | jaccard | 1->10 | +0.002 | reflects | reflects | 4 | 0 / 4 / 0 | 0 | arf6 +0.028; livbp -0.010; eftu +0.004; pgk -0.013 | fps: reflects; P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | descriptor | P1 | +0.043 | reflects | reflects | 4 | 0 / 4 / 0 | 0 | arf6 +0.051; livbp +0.025; eftu +0.062; pgk +0.036 | P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | descriptor | P5 | +0.013 | reflects | reflects | 4 | 0 / 4 / 0 | 0 | arf6 +0.003; livbp +0.025; eftu +0.020; pgk +0.004 | R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | descriptor | P10 | +0.001 | reflects | reflects | 4 | 0 / 4 / 0 | 0 | arf6 -0.009; livbp +0.014; eftu -0.004; pgk +0.002 | fps: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | latent | descriptor | 1->10 | -0.043 | reflects | reflects | 4 | 0 / 4 / 0 | 0 | arf6 -0.060; livbp -0.011; eftu -0.066; pgk -0.033 | fps: reflects; P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | z_pool | P5 | -0.016 | reflects | reflects | 4 | 0 / 4 / 0 | 0 | arf6 -0.016; livbp -0.014; eftu -0.012; pgk -0.020 | R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | z_pool | P10 | -0.014 | reflects | reflects | 4 | 0 / 4 / 0 | 0 | arf6 -0.016; livbp -0.015; eftu -0.013; pgk -0.012 | fps: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | latent | z_pool | 1->10 | -0.014 | reflects | reflects | 4 | 0 / 4 / 0 | 0 | arf6 -0.016; livbp -0.015; eftu -0.013; pgk -0.012 | fps: reflects; P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | flip | jaccard | 1->10 | -0.058 | loses | loses | 4 | 0 / 4 / 0 | 0 | arf6 -0.042; livbp -0.059; eftu -0.076; pgk -0.055 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |
| Δ 1→10 | flip | descriptor | 1->10 | -0.103 | loses | loses | 4 | 0 / 2 / 2 | 0 | arf6 -0.130; livbp -0.060; eftu -0.145; pgk -0.075 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |
| Δ 1→10 | codeword | jaccard | 1->10 | -0.059 | loses | loses | 4 | 0 / 3 / 1 | 0 | arf6 -0.034; livbp -0.058; eftu -0.094; pgk -0.052 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |
| Δ 1→10 | codeword | descriptor | 1->10 | -0.104 | loses | loses | 4 | 0 / 2 / 2 | 0 | arf6 -0.122; livbp -0.059; eftu -0.163; pgk -0.072 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |

The same over all five, with AdK, whose gaps were known:

| verdict | lead | comparator | at | macro gap (even) | label that survives a change of frames | even choice alone | proteins | adds / reflects / loses (even) | ceiling in n proteins | per-protein mean gap (even) | other bases |
|---|---|---|---|---|---|---|---|---|---|---|---|
| level | latent | flip | P1 | +0.083 | adds | adds | 5 | 3 / 2 / 0 | 0 | adk +0.080; arf6 +0.132; livbp +0.063; eftu +0.102; pgk +0.037 | P1 averaged over ten draws: adds; R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| level | latent | flip | P5 | +0.127 | adds | adds | 5 | 4 / 1 / 0 | 0 | adk +0.143; arf6 +0.182; livbp +0.094; eftu +0.160; pgk +0.056 | R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| level | latent | flip | P10 | +0.148 | adds | adds | 5 | 4 / 1 / 0 | 0 | adk +0.168; arf6 +0.202; livbp +0.112; eftu +0.182; pgk +0.078 | fps: adds; R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| Δ 1→10 | latent | flip | 1->10 | +0.066 | adds | adds | 5 | 2 / 3 / 0 | 0 | adk +0.088; arf6 +0.070; livbp +0.048; eftu +0.080; pgk +0.041 | fps: adds; P1 averaged over ten draws: adds; R1: adds; R2: adds; R3: adds; R4: adds; R5: adds |
| level | latent | jaccard | P1 | -0.014 | reflects | reflects | 5 | 0 / 5 / 0 | 0 | adk -0.031; arf6 -0.045; livbp +0.017; eftu -0.004; pgk -0.004 | P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | jaccard | P5 | -0.009 | reflects | reflects | 5 | 0 / 5 / 0 | 0 | adk -0.022; arf6 -0.020; livbp +0.016; eftu +0.007; pgk -0.025 | R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | jaccard | P10 | -0.011 | reflects | reflects | 5 | 0 / 5 / 0 | 0 | adk -0.029; arf6 -0.016; livbp +0.006; eftu -0.000; pgk -0.018 | fps: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | latent | jaccard | 1->10 | +0.002 | reflects | reflects | 5 | 0 / 5 / 0 | 0 | adk +0.002; arf6 +0.028; livbp -0.010; eftu +0.004; pgk -0.013 | fps: reflects; P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | descriptor | P1 | +0.046 | reflects | reflects | 5 | 0 / 5 / 0 | 0 | adk +0.058; arf6 +0.051; livbp +0.025; eftu +0.062; pgk +0.036 | P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: adds; R5: reflects |
| level | latent | descriptor | P5 | +0.015 | reflects | reflects | 5 | 0 / 5 / 0 | 0 | adk +0.020; arf6 +0.003; livbp +0.025; eftu +0.020; pgk +0.004 | R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | descriptor | P10 | +0.001 | reflects | reflects | 5 | 0 / 5 / 0 | 0 | adk +0.002; arf6 -0.009; livbp +0.014; eftu -0.004; pgk +0.002 | fps: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | latent | descriptor | 1->10 | -0.045 | reflects | reflects | 5 | 0 / 5 / 0 | 0 | adk -0.055; arf6 -0.060; livbp -0.011; eftu -0.066; pgk -0.033 | fps: reflects; P1 averaged over ten draws: reflects; R1: loses; R2: reflects; R3: reflects; R4: loses; R5: reflects |
| level | latent | z_pool | P5 | -0.015 | reflects | reflects | 5 | 0 / 5 / 0 | 0 | adk -0.015; arf6 -0.016; livbp -0.014; eftu -0.012; pgk -0.020 | R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| level | latent | z_pool | P10 | -0.015 | reflects | reflects | 5 | 0 / 5 / 0 | 0 | adk -0.020; arf6 -0.016; livbp -0.015; eftu -0.013; pgk -0.012 | fps: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | latent | z_pool | 1->10 | -0.015 | reflects | reflects | 5 | 0 / 5 / 0 | 0 | adk -0.020; arf6 -0.016; livbp -0.015; eftu -0.013; pgk -0.012 | fps: reflects; P1 averaged over ten draws: reflects; R1: reflects; R2: reflects; R3: reflects; R4: reflects; R5: reflects |
| Δ 1→10 | flip | jaccard | 1->10 | -0.063 | loses | loses | 5 | 0 / 5 / 0 | 0 | adk -0.086; arf6 -0.042; livbp -0.059; eftu -0.076; pgk -0.055 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |
| Δ 1→10 | flip | descriptor | 1->10 | -0.111 | loses | loses | 5 | 0 / 2 / 3 | 0 | adk -0.144; arf6 -0.130; livbp -0.060; eftu -0.145; pgk -0.075 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |
| Δ 1→10 | codeword | jaccard | 1->10 | -0.065 | loses | loses | 5 | 0 / 3 / 2 | 0 | adk -0.087; arf6 -0.034; livbp -0.058; eftu -0.094; pgk -0.052 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |
| Δ 1→10 | codeword | descriptor | 1->10 | -0.112 | loses | loses | 5 | 0 / 3 / 2 | 0 | adk -0.144; arf6 -0.122; livbp -0.059; eftu -0.163; pgk -0.072 | fps: loses; P1 averaged over ten draws: loses; R1: loses; R2: loses; R3: loses; R4: loses; R5: loses |

- **(a):** `latent` − `jaccard` and `latent` − `descriptor` in V2 are `reflects` in the macro (the label that survives a change
  of frames) and in each of the four proteins (EF-Tu's gap against `descriptor` is `loses` on the fps and the ten-draw
  choices and `reflects` on the even one, so it is marked unstable); the gaps are negative against `descriptor` in all four
  (−0.060, −0.011, −0.066, −0.033) and straddle zero against `jaccard` (+0.028, −0.010, +0.004, −0.013). `flip` and `codeword` lose to both comparators in the macro on every choice. No
  comparator is at its ceiling (0.95 at P = 1) in any protein. **So ten frames do not give `latent` or the level-0 tokens
  more than `jaccard` and `descriptor` get from them.** This is experiment 05's answer for AdK and ARF6, now with four
  proteins behind it, and it is the answer to the paper's claim that the set encoder is what ten frames are for.
- **(c):** `latent` beats `flip` at P = 10 in V1 in the macro on every frame choice; per protein ARF6, LIVBP and EF-Tu are
  `adds` (PGK `reflects` on the even choice, +0.078, and `adds` on fps, +0.083). That is a difference in a held-out score,
  not a statement about what the tokens are for.
- **V3:** `latent` − `z_pool` is `reflects` in every protein at P = 10.

Per protein, V1, V2 and V2b of the three new ones (and the old ones for scale) are in the appendix.

## 5. (b): the rescue of a low-z hinge, as far as it can be read

Pair-level AUC: the chance that a between-state pair of ensembles has a larger mean shift than a same-state pair, 9 against 6.
1.0 means every between-state pair is above every same-state pair; the margin is the lowest between-state pair mean over the
highest same-state pair mean, minus one. This floor is between replicas that share one starting structure, not between
independent crystals as in experiment 04, so it is easier to clear than experiment 04's.

| protein | measure | pair-level AUC P=1 | P=5 | P=10 | P=10 fps | P=10 random sets (min–max) | P=1 ten draws (min–max) | margin P=1 | margin P=10 | label | consistent with fps and random sets |
|---|---|---|---|---|---|---|---|---|---|---|---|
| AdK (Exp 05) | flip | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.86–1.00 | +0.021 | +0.149 | already above at P=1 | yes |
| AdK (Exp 05) | latent | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.094 | +0.273 | already above at P=1 | yes |
| AdK (Exp 05) | jaccard | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.156 | +0.298 | already above at P=1 | yes |
| AdK (Exp 05) | descriptor | 0.96 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.85–1.00 | -0.007 | +0.025 | rescued | yes |
| AdK (Exp 05) | z_pool | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.094 | +0.430 | already above at P=1 | yes |
| ARF6 (Exp 05) | flip | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.98–1.00 | +0.097 | +0.403 | already above at P=1 | yes |
| ARF6 (Exp 05) | latent | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.317 | +0.653 | already above at P=1 | yes |
| ARF6 (Exp 05) | jaccard | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.699 | +1.240 | already above at P=1 | yes |
| ARF6 (Exp 05) | descriptor | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.98–1.00 | +0.025 | +0.090 | already above at P=1 | yes |
| ARF6 (Exp 05) | z_pool | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.317 | +0.831 | already above at P=1 | yes |
| LIVBP | flip | 0.74 | 1.00 | 1.00 | 1.00 | 0.94–1.00 | 0.56–0.97 | -0.086 | +0.040 | rescued | yes |
| LIVBP | latent | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.70–1.00 | +0.018 | +0.088 | already above at P=1 | yes |
| LIVBP | jaccard | 0.94 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.81–1.00 | -0.091 | +0.104 | rescued | yes |
| LIVBP | descriptor | 0.93 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.70–0.91 | -0.009 | +0.012 | rescued | yes |
| LIVBP | z_pool | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.70–1.00 | +0.018 | +0.078 | already above at P=1 | yes |
| EF-Tu | flip | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.077 | +0.331 | already above at P=1 | yes |
| EF-Tu | latent | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.199 | +0.579 | already above at P=1 | yes |
| EF-Tu | jaccard | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.357 | +0.870 | already above at P=1 | yes |
| EF-Tu | descriptor | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.004 | +0.076 | already above at P=1 | yes |
| EF-Tu | z_pool | 1.00 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 1.00–1.00 | +0.199 | +0.742 | already above at P=1 | yes |
| PGK | flip | 0.61 | 0.74 | 0.83 | 0.94 | 0.81–0.85 | 0.48–0.79 | -0.167 | -0.212 | not | NO |
| PGK | latent | 0.85 | 0.96 | 0.98 | 1.00 | 0.96–0.98 | 0.70–0.91 | -0.060 | -0.008 | partly rescued | NO |
| PGK | jaccard | 0.91 | 1.00 | 1.00 | 1.00 | 1.00–1.00 | 0.78–0.96 | -0.061 | +0.079 | rescued | yes |
| PGK | descriptor | 0.63 | 0.89 | 0.93 | 0.96 | 0.89–0.93 | 0.48–0.63 | -0.068 | -0.015 | partly rescued | NO |
| PGK | z_pool | 0.85 | 0.96 | 1.00 | 1.00 | 0.98–1.00 | 0.70–0.91 | -0.060 | +0.037 | rescued | yes |

LIVBP and EF-Tu leave nothing to rescue for `latent` (1.0 at one frame), and neither does ARF6. In PGK `latent` is 0.85 at one
frame and 0.98 at ten; `flip` is 0.61 → 0.83 (`not`, and not consistent across frame choices); `jaccard` is rescued and
consistent (0.91 → 1.00, margin +0.079); `descriptor` is partly rescued and not consistent. **That is a partial rescue, by the
even choice, whose label the fps choice would call a rescue, so the rule's own consistency test fails and (b) is "could not
tell" in the strict reading; every choice of ten frames lifts PGK's `latent` above 0.95.** Experiment 05's (b) was about
two proteins that did not stay apart, and this is the first protein in the pool that has something to rescue.

## 6. Localisation and the rigid core

Excess AUC of the per-residue change against the hinge class (≥ 30°) versus the unchanged class (< 10°), the first and last
five residues left out, chance 0.5:

| protein | measure | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|---|
| AdK (Exp 05) | flip | 0.44 | 0.59 | 0.44 | 0.55 |
| AdK (Exp 05) | latent | 0.62 | 0.64 | 0.64 | 0.62 |
| AdK (Exp 05) | codeword | 0.48 | 0.58 | 0.49 | 0.55 |
| AdK (Exp 05) | jaccard | 0.53 | 0.64 | 0.66 | 0.63 |
| AdK (Exp 05) | descriptor | 0.58 | 0.52 | 0.58 | 0.58 |
| AdK (Exp 05) | angle | 0.49 | 0.50 | 0.65 | 0.59 |
| AdK (Exp 05) | z_pool | 0.62 | 0.65 | 0.66 | 0.63 |
| ARF6 (Exp 05) | flip | 0.77 | 0.78 | 0.77 | 0.73 |
| ARF6 (Exp 05) | latent | 0.89 | 0.89 | 0.88 | 0.88 |
| ARF6 (Exp 05) | codeword | 0.83 | 0.85 | 0.84 | 0.82 |
| ARF6 (Exp 05) | jaccard | 0.81 | 0.81 | 0.79 | 0.81 |
| ARF6 (Exp 05) | descriptor | 0.74 | 0.87 | 0.84 | 0.88 |
| ARF6 (Exp 05) | angle | 0.71 | 0.79 | 0.75 | 0.75 |
| ARF6 (Exp 05) | z_pool | 0.89 | 0.89 | 0.88 | 0.89 |
| LIVBP | flip | n/a | n/a | n/a | n/a |
| LIVBP | latent | n/a | n/a | n/a | n/a |
| LIVBP | codeword | n/a | n/a | n/a | n/a |
| LIVBP | jaccard | n/a | n/a | n/a | n/a |
| LIVBP | descriptor | n/a | n/a | n/a | n/a |
| LIVBP | angle | n/a | n/a | n/a | n/a |
| LIVBP | z_pool | n/a | n/a | n/a | n/a |
| EF-Tu | flip | 0.71 | 0.71 | 0.76 | 0.75 |
| EF-Tu | latent | 0.84 | 0.84 | 0.83 | 0.84 |
| EF-Tu | codeword | 0.75 | 0.76 | 0.80 | 0.79 |
| EF-Tu | jaccard | 0.77 | 0.77 | 0.77 | 0.76 |
| EF-Tu | descriptor | 0.78 | 0.86 | 0.83 | 0.85 |
| EF-Tu | angle | 0.83 | 0.84 | 0.86 | 0.85 |
| EF-Tu | z_pool | 0.84 | 0.85 | 0.84 | 0.85 |
| PGK | flip | 0.59 | 0.70 | 0.64 | 0.64 |
| PGK | latent | 0.63 | 0.73 | 0.71 | 0.66 |
| PGK | codeword | 0.58 | 0.71 | 0.68 | 0.68 |
| PGK | jaccard | 0.74 | 0.87 | 0.84 | 0.79 |
| PGK | descriptor | 0.54 | 0.72 | 0.76 | 0.72 |
| PGK | angle | 0.68 | 0.65 | 0.67 | 0.58 |
| PGK | z_pool | 0.63 | 0.73 | 0.69 | 0.65 |

- **LIVBP is not estimable**: its hinge class is 6 residues after the ends are left out (the rule needs 10), the same
  situation as LAO's. EF-Tu and PGK are estimable (47 and 18 hinge residues).
- `latent` is the best measure in ARF6 (0.88), level with `descriptor` in EF-Tu (0.83 each; the `angle` baseline, which is
  defined from the same angles as the classes, is 0.86), and **below `jaccard` in PGK (0.71 against 0.84)**. `latent` − `flip`
  is +0.11 (ARF6), +0.07 (EF-Tu) and +0.06 (PGK), AdK +0.20. Ten frames do not improve `latent`'s localisation in
  ARF6 (0.89 → 0.88) or EF-Tu (0.84 → 0.83), and raise it in PGK (0.63 → 0.71).

The rigid-core AUC (how well the per-residue change separates strictly rigid residues from the rest, chance 0.5; a value
above 0.5 is the tokenizer reporting change where the backbone does not move) at P = 1 → 10:

| protein | measure | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|---|
| AdK (Exp 05) | flip | 0.52 | 0.56 | 0.52 | 0.56 |
| AdK (Exp 05) | latent | 0.54 | 0.63 | 0.61 | 0.65 |
| AdK (Exp 05) | codeword | 0.52 | 0.57 | 0.53 | 0.57 |
| AdK (Exp 05) | jaccard | 0.53 | 0.55 | 0.59 | 0.60 |
| AdK (Exp 05) | descriptor | 0.52 | 0.59 | 0.58 | 0.60 |
| AdK (Exp 05) | angle | 0.51 | 0.56 | 0.56 | 0.55 |
| AdK (Exp 05) | z_pool | 0.54 | 0.62 | 0.64 | 0.68 |
| ARF6 (Exp 05) | flip | 0.53 | 0.53 | 0.55 | 0.56 |
| ARF6 (Exp 05) | latent | 0.53 | 0.60 | 0.65 | 0.66 |
| ARF6 (Exp 05) | codeword | 0.50 | 0.52 | 0.56 | 0.57 |
| ARF6 (Exp 05) | jaccard | 0.54 | 0.54 | 0.58 | 0.59 |
| ARF6 (Exp 05) | descriptor | 0.55 | 0.62 | 0.65 | 0.63 |
| ARF6 (Exp 05) | angle | 0.45 | 0.50 | 0.59 | 0.59 |
| ARF6 (Exp 05) | z_pool | 0.53 | 0.60 | 0.69 | 0.67 |
| LIVBP | flip | 0.50 | 0.52 | 0.53 | 0.52 |
| LIVBP | latent | 0.54 | 0.56 | 0.57 | 0.57 |
| LIVBP | codeword | 0.51 | 0.52 | 0.53 | 0.52 |
| LIVBP | jaccard | 0.52 | 0.53 | 0.55 | 0.55 |
| LIVBP | descriptor | 0.53 | 0.53 | 0.54 | 0.54 |
| LIVBP | angle | 0.52 | 0.52 | 0.54 | 0.53 |
| LIVBP | z_pool | 0.54 | 0.56 | 0.59 | 0.58 |
| EF-Tu | flip | 0.53 | 0.56 | 0.55 | 0.56 |
| EF-Tu | latent | 0.55 | 0.63 | 0.66 | 0.64 |
| EF-Tu | codeword | 0.53 | 0.56 | 0.56 | 0.57 |
| EF-Tu | jaccard | 0.53 | 0.58 | 0.61 | 0.60 |
| EF-Tu | descriptor | 0.52 | 0.58 | 0.61 | 0.59 |
| EF-Tu | angle | 0.52 | 0.54 | 0.58 | 0.57 |
| EF-Tu | z_pool | 0.55 | 0.64 | 0.67 | 0.65 |
| PGK | flip | 0.50 | 0.51 | 0.52 | 0.52 |
| PGK | latent | 0.51 | 0.53 | 0.55 | 0.56 |
| PGK | codeword | 0.51 | 0.51 | 0.52 | 0.53 |
| PGK | jaccard | 0.50 | 0.51 | 0.53 | 0.54 |
| PGK | descriptor | 0.48 | 0.51 | 0.52 | 0.54 |
| PGK | angle | 0.50 | 0.50 | 0.53 | 0.53 |
| PGK | z_pool | 0.51 | 0.54 | 0.56 | 0.57 |

`latent`'s rises with ten frames in every protein: ARF6 0.53 → 0.65, EF-Tu 0.55 → 0.66, LIVBP 0.54 → 0.57, PGK 0.51 → 0.55
(AdK 0.54 → 0.61), and in each it is at least `jaccard`'s at ten frames.

## 7. Part C: the λ sweep, over the pool

Experiment 06's Part B, run again over every protein that stayed apart, with its procedure and its decision rules
unchanged except that "in both proteins" is read "in every protein of the sweep" (README, Part C). The checkpoints are
experiment 06's own files (the eleven published ones, λ from 0 to 500, and `nosftd`; the `lam10` file is checked against
the pinned `best.pt`, `f2023eb6…61d39b4`). The four contrasts at P = 10 are **Q**, held-out `latent` − held-out `flip`
(as a label); **W**, held-out `z_pool` − held-out `latent` (a label); **F**, the same-state mean of `flip` (the floor);
**G**, `latent`'s held-out gain from P = 1 to P = 10. A contrast **depends on λ** if at least 4 of the 7 checkpoints with
λ ≤ 5 differ from λ = 10 in every protein (a different label for Q and W, a difference of at least 0.05 in the same
direction for F and G), **does not depend on λ** if none of the other ten differs in any protein, and is **mixed**
otherwise. Gate 2, λ = 10 against the scores these frames already have (experiment 05's for AdK and ARF6, this
experiment's for the others): 525 numbers, largest difference 0.0; `jaccard`, `descriptor` and `angle`, which use no
checkpoint weights, are bit-identical under all twelve.

| contrast | what it is | label (experiment 06's rule, every protein of the sweep) | low-λ checkpoints (of 7) that differ from λ = 10 in every protein | some checkpoint differs in some protein | Spearman with log λ, per protein | nosftd differs from λ = 10 in |
|---|---|---|---|---|---|---|
| Q | held-out latent − held-out flip (label) | mixed | 0 of 7 | yes | AdK (Exp 05) -0.28; ARF6 (Exp 05) -0.24; LIVBP +0.30; EF-Tu +0.12; PGK +0.32 | none |
| W | held-out z_pool − held-out latent (label) | does not depend on lambda | 0 of 7 | no | AdK (Exp 05) -0.07; ARF6 (Exp 05) -0.76; LIVBP -0.48; EF-Tu -0.71; PGK -0.67 | none |
| F | same-state mean of flip at P = 10 (the floor) | depends on lambda | 5 of 7 | yes | AdK (Exp 05) -0.98; ARF6 (Exp 05) -0.99; LIVBP -0.99; EF-Tu -0.98; PGK -0.99 | AdK (Exp 05), ARF6 (Exp 05), LIVBP, EF-Tu, PGK |
| G | held-out latent, P = 10 minus P = 1 | mixed | 0 of 7 | yes | AdK (Exp 05) -0.88; ARF6 (Exp 05) -0.93; LIVBP -0.01; EF-Tu -0.90; PGK -0.26 | ARF6 (Exp 05), EF-Tu |

- **Q is mixed, and the reason is two edges.** Q is `adds` at λ = 10 in AdK, ARF6, LIVBP and EF-Tu and `reflects` in PGK,
  and at every checkpoint with λ ≤ 100, and at `nosftd`, every protein keeps its λ = 10 label except PGK at λ = 5
  (`adds`, +0.093 against +0.078, the 0.05 margin and "every triple above zero" being the whole difference). At λ = 500, which
  experiment 06 showed to be a collapsed model, LIVBP's `adds` becomes `reflects` (+0.036). No checkpoint with λ ≤ 5 differs in
  every protein (0 of 7), so the rule's "depends" is far from met; it is "mixed" and not "does not depend" because two
  checkpoints differ in one protein each. **The sign and rough size of `latent` − `flip` do not move with λ over
  0 to 100**: +0.08 to +0.22 at every such checkpoint in AdK, ARF6, LIVBP and EF-Tu, and +0.06 to +0.09 in PGK.
- **W does not depend on λ.** `z_pool` − `latent` is `reflects` in all five proteins at all twelve checkpoints, from −0.051 to
  +0.032; the set encoder does not beat its own mean at any λ. (`nosftd` is lowest, −0.02 to −0.05.)
- **F depends on λ, as in experiment 06.** The `flip` floor at P = 10 falls from 0.46 to 0.58 at λ = 0 through 0.32 to 0.47 at
  λ = 10 to 0.22 to 0.31 at λ = 100 and 0.000 at λ = 500, in all five proteins (Spearman with log λ −0.98 to −0.99). Five of
  the seven low-λ checkpoints differ from λ = 10 by 0.05 or more in the same direction in every protein (λ ≤ 0.5), one
  (λ = 1) in four of five, and λ = 5 in one: at λ = 5 the floors are within 0.05 of λ = 10's in four proteins. **So the 0.32 to
  0.47 floor of section 3 is a property of λ = 10; the authors' other published checkpoints give a floor of 0.4 to 0.6 at λ ≤ 1 and
  0.2 to 0.3 at λ = 100**, with `nosftd` at 0.47 to 0.57.
- **G is mixed.** `latent`'s gain from one to ten frames is +0.06 to +0.16 at every λ up to 100 in all five proteins, and 0.03 to
  0.07 at λ = 500; it differs from λ = 10's by 0.05 or more at λ = 500 (AdK, ARF6, EF-Tu) and at `nosftd` (ARF6 +0.208 against
  +0.118; EF-Tu +0.181 against +0.128), and at none of the seven low-λ checkpoints. The correlations with log λ (−0.88, −0.93,
  −0.90 in AdK, ARF6 and EF-Tu; −0.01 and −0.26 in LIVBP and PGK) are driven by λ = 500.
- **The pinned λ = 10 is at or near the top in absolute terms**: the held-out `latent` at P = 10 is highest at λ = 10 in AdK
  (0.753), ARF6 (0.830), LIVBP (0.655) and EF-Tu (0.785), and in PGK it is 0.615 at λ = 5 against 0.603 at λ = 10. λ = 500 is
  worst everywhere (0.53 to 0.61). A checkpoint that separates the states less well changes a contrast for a reason that is
  not the one being asked about, which is why these are shown.

Q, held-out `latent` − `flip` (label, mean gap):

| checkpoint | λ | AdK (Exp 05) | ARF6 (Exp 05) | LIVBP | EF-Tu | PGK |
|---|---|---|---|---|---|---|
| lam0 | 0 | adds (+0.154) | adds (+0.181) | adds (+0.092) | adds (+0.158) | reflects (+0.066) |
| lam0p05 | 0.05 | adds (+0.145) | adds (+0.182) | adds (+0.084) | adds (+0.150) | reflects (+0.058) |
| e0 | 0.1 | adds (+0.156) | adds (+0.190) | adds (+0.082) | adds (+0.164) | reflects (+0.057) |
| lam0p25 | 0.25 | adds (+0.156) | adds (+0.200) | adds (+0.086) | adds (+0.162) | reflects (+0.062) |
| lam0p5 | 0.5 | adds (+0.152) | adds (+0.201) | adds (+0.093) | adds (+0.175) | reflects (+0.066) |
| lam1 | 1 | adds (+0.150) | adds (+0.200) | adds (+0.085) | adds (+0.172) | reflects (+0.078) |
| lam5 | 5 | adds (+0.170) | adds (+0.219) | adds (+0.119) | adds (+0.194) | adds (+0.093) |
| lam10 | 10 | adds (+0.168) | adds (+0.202) | adds (+0.112) | adds (+0.182) | reflects (+0.078) |
| lam50 | 50 | adds (+0.143) | adds (+0.178) | adds (+0.104) | adds (+0.181) | reflects (+0.076) |
| lam100 | 100 | adds (+0.150) | adds (+0.185) | adds (+0.110) | adds (+0.163) | reflects (+0.079) |
| lam500 | 500 | adds (+0.068) | adds (+0.107) | reflects (+0.036) | adds (+0.074) | reflects (+0.033) |
| nosftd | — | adds (+0.147) | adds (+0.214) | adds (+0.086) | adds (+0.166) | reflects (+0.072) |

W, held-out `z_pool` − `latent`:

| checkpoint | λ | AdK (Exp 05) | ARF6 (Exp 05) | LIVBP | EF-Tu | PGK |
|---|---|---|---|---|---|---|
| lam0 | 0 | reflects (+0.009) | reflects (+0.012) | reflects (+0.011) | reflects (+0.024) | reflects (+0.014) |
| lam0p05 | 0.05 | reflects (+0.020) | reflects (+0.015) | reflects (+0.015) | reflects (+0.019) | reflects (+0.006) |
| e0 | 0.1 | reflects (+0.013) | reflects (+0.022) | reflects (+0.012) | reflects (+0.020) | reflects (+0.016) |
| lam0p25 | 0.25 | reflects (+0.025) | reflects (+0.019) | reflects (+0.014) | reflects (+0.020) | reflects (+0.006) |
| lam0p5 | 0.5 | reflects (+0.025) | reflects (+0.018) | reflects (+0.019) | reflects (+0.016) | reflects (+0.009) |
| lam1 | 1 | reflects (+0.032) | reflects (+0.017) | reflects (+0.017) | reflects (+0.014) | reflects (+0.015) |
| lam5 | 5 | reflects (+0.026) | reflects (+0.014) | reflects (+0.016) | reflects (+0.018) | reflects (+0.004) |
| lam10 | 10 | reflects (+0.020) | reflects (+0.016) | reflects (+0.015) | reflects (+0.013) | reflects (+0.012) |
| lam50 | 50 | reflects (+0.006) | reflects (-0.001) | reflects (+0.003) | reflects (-0.008) | reflects (-0.002) |
| lam100 | 100 | reflects (+0.003) | reflects (-0.002) | reflects (+0.001) | reflects (-0.002) | reflects (+0.004) |
| lam500 | 500 | reflects (+0.030) | reflects (+0.010) | reflects (-0.006) | reflects (+0.017) | reflects (-0.009) |
| nosftd | — | reflects (-0.051) | reflects (-0.049) | reflects (-0.022) | reflects (-0.043) | reflects (-0.023) |

F, the same-state mean of `flip` at P = 10:

| checkpoint | λ | AdK (Exp 05) | ARF6 (Exp 05) | LIVBP | EF-Tu | PGK |
|---|---|---|---|---|---|---|
| lam0 | 0 | 0.576 | 0.492 | 0.459 | 0.469 | 0.455 |
| lam0p05 | 0.05 | 0.582 | 0.517 | 0.477 | 0.452 | 0.481 |
| e0 | 0.1 | 0.570 | 0.542 | 0.453 | 0.462 | 0.489 |
| lam0p25 | 0.25 | 0.578 | 0.510 | 0.440 | 0.451 | 0.457 |
| lam0p5 | 0.5 | 0.526 | 0.490 | 0.445 | 0.437 | 0.427 |
| lam1 | 1 | 0.539 | 0.463 | 0.417 | 0.414 | 0.406 |
| lam5 | 5 | 0.484 | 0.418 | 0.365 | 0.392 | 0.394 |
| lam10 | 10 | 0.471 | 0.391 | 0.323 | 0.333 | 0.373 |
| lam50 | 50 | 0.386 | 0.345 | 0.311 | 0.333 | 0.307 |
| lam100 | 100 | 0.292 | 0.310 | 0.223 | 0.280 | 0.234 |
| lam500 | 500 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| nosftd | — | 0.568 | 0.529 | 0.501 | 0.470 | 0.485 |

G, `latent`'s held-out gain from P = 1 to P = 10:

| checkpoint | λ | AdK (Exp 05) | ARF6 (Exp 05) | LIVBP | EF-Tu | PGK |
|---|---|---|---|---|---|---|
| lam0 | 0 | +0.143 | +0.159 | +0.085 | +0.152 | +0.060 |
| lam0p05 | 0.05 | +0.137 | +0.160 | +0.077 | +0.152 | +0.071 |
| e0 | 0.1 | +0.135 | +0.149 | +0.082 | +0.150 | +0.060 |
| lam0p25 | 0.25 | +0.135 | +0.143 | +0.081 | +0.142 | +0.078 |
| lam0p5 | 0.5 | +0.138 | +0.157 | +0.083 | +0.151 | +0.078 |
| lam1 | 1 | +0.130 | +0.148 | +0.068 | +0.149 | +0.069 |
| lam5 | 5 | +0.126 | +0.132 | +0.079 | +0.144 | +0.084 |
| lam10 | 10 | +0.133 | +0.118 | +0.079 | +0.128 | +0.063 |
| lam50 | 50 | +0.114 | +0.113 | +0.091 | +0.124 | +0.075 |
| lam100 | 100 | +0.124 | +0.117 | +0.083 | +0.122 | +0.069 |
| lam500 | 500 | +0.036 | +0.068 | +0.037 | +0.068 | +0.026 |
| nosftd | — | +0.167 | +0.208 | +0.101 | +0.181 | +0.084 |

The absolute held-out `latent` at P = 10, and how many of the five proteins differ from λ = 10 at each checkpoint (descriptive;
the rule above counts a checkpoint only if it differs in every protein):

| checkpoint | λ | AdK (Exp 05) | ARF6 (Exp 05) | LIVBP | EF-Tu | PGK |
|---|---|---|---|---|---|---|
| lam0 | 0 | 0.717 | 0.791 | 0.618 | 0.738 | 0.583 |
| lam0p05 | 0.05 | 0.711 | 0.793 | 0.616 | 0.747 | 0.584 |
| e0 | 0.1 | 0.717 | 0.787 | 0.610 | 0.748 | 0.578 |
| lam0p25 | 0.25 | 0.722 | 0.798 | 0.621 | 0.750 | 0.594 |
| lam0p5 | 0.5 | 0.721 | 0.808 | 0.631 | 0.759 | 0.593 |
| lam1 | 1 | 0.721 | 0.814 | 0.621 | 0.764 | 0.596 |
| lam5 | 5 | 0.749 | 0.824 | 0.649 | 0.783 | 0.615 |
| lam10 | 10 | 0.753 | 0.830 | 0.655 | 0.785 | 0.603 |
| lam50 | 50 | 0.737 | 0.793 | 0.640 | 0.766 | 0.606 |
| lam100 | 100 | 0.740 | 0.792 | 0.642 | 0.762 | 0.607 |
| lam500 | 500 | 0.568 | 0.607 | 0.536 | 0.574 | 0.533 |
| nosftd | — | 0.711 | 0.808 | 0.614 | 0.747 | 0.589 |

| checkpoint | λ | Q: proteins that differ from λ = 10 | W: proteins that differ from λ = 10 | F: proteins that differ from λ = 10 | G: proteins that differ from λ = 10 |
|---|---|---|---|---|---|
| lam0 | 0 | 0 of 5 | 0 of 5 | 5 of 5 | 0 of 5 |
| lam0p05 | 0.05 | 0 of 5 | 0 of 5 | 5 of 5 | 0 of 5 |
| e0 | 0.1 | 0 of 5 | 0 of 5 | 5 of 5 | 0 of 5 |
| lam0p25 | 0.25 | 0 of 5 | 0 of 5 | 5 of 5 | 0 of 5 |
| lam0p5 | 0.5 | 0 of 5 | 0 of 5 | 5 of 5 | 0 of 5 |
| lam1 | 1 | 0 of 5 | 0 of 5 | 4 of 5 | 0 of 5 |
| lam5 | 5 | 1 of 5 | 0 of 5 | 1 of 5 | 0 of 5 |
| lam50 | 50 | 0 of 5 | 0 of 5 | 2 of 5 | 0 of 5 |
| lam100 | 100 | 0 of 5 | 0 of 5 | 5 of 5 | 0 of 5 |
| lam500 | 500 | 1 of 5 | 0 of 5 | 5 of 5 | 3 of 5 |
| nosftd | — | 0 of 5 | 0 of 5 | 5 of 5 | 2 of 5 |

## 8. What this does not show

- **Anything about hinge proteins in general.** The pool is five proteins, chosen from experiment 04's 45 verified movers by
  a geometric rule written beforehand, and then **selected again by what the MD did**: a protein enters only if its two
  simulated states stay apart for 0.2 ns in implicit solvent without their ligands. ArgK, LAO and MBP (twice) did not.
  Whatever the tokenizer does on the five is conditioned on that.
- **That the states would stay apart for longer, or in water**, or that the open-to-closed motion happens: the closed states
  are simulated without the nucleotide and substrate that close them in the crystal.
- **That a built loop is right.** Two of the five (EF-Tu and PGK) have a built loop
  that is simulated and left out of the comparison, and LIVBP, AdK and ARF6 do not. With four proteins the pooled macro
  cannot separate that difference from any other between the proteins.
- **That the numbers are noise-free.** Each protein is six ensembles, one MD draw each; the 36 triples reuse them. A
  per-protein verdict is about those simulations, and a macro of four is about these four proteins.
- **Anything about the paper's other tasks, cross-protein vocabulary or function.**

## 9. How it was checked

- **Reproduction gate.** ARF6 at P = 1 and P = 10, from experiment 05's own runs, with this code: every held-out score,
  same-state and between-state mean and residue-level AUC of all seven measures equal experiment 05's stored scores
  (largest difference 0.0 over 28 numbers at each P; the limit was 1e-6).
- **A trial scoring of LIVBP** was made when it sealed, before the other runs existed, to test the code; the final scoring
  over all stay-apart proteins reproduces it exactly (15,122 numbers, largest difference 0.0). The README records that this
  was done and what was seen.
- **Inputs.** The clean files of EF-Tu, ArgK, PGK and MurD were checked by independent agents with their own parsers (two
  Sonnet agents and one Opus 5.0 agent, which was shown nothing of the others): hashes, content, residue numbers, every
  coordinate against the original chain (0.0000 Å), SEQRES, gaps, geometry. MurD's inputs were prepared and checked and
  its plan was not run.
- **The stay-apart numbers** (C1 and C2) were recomputed by an Opus 5.0 agent with its own Kabsch fit before it saw
  mine, for LIVBP, EF-Tu and ArgK, and by a second for PGK: all six `closer_to_own_start` equal 1.00 and the medians agree to 3e-8 Å (it also explained that the 3.74 Å of the README and the 3.78 Å here are the same quantity over 403 and 393 residues).
- **The platform and project checks**: `python3 tools/check_all.py` was run on 2026-12-25 after all of this experiment's code was in (the platform's every suite, and the project's 10 checks, including the new case for `backbone.load(..., numbers=...)`): all passed (137 s). `--slow` was not run, because no adapter was changed by this experiment.
- **Not checked**: that the built loops are right; that the starts match RCSB (no network; hashes only); the platform's
  verdict C3 by an independent route.

## Appendix: tables

### Residue classes of each start pair

| protein | residues | hinge (≥30°) all / without ends | backbone-unchanged (<10°) all / without ends | strictly rigid all / without ends | NN-changed | Cα RMSD between starts |
|---|---|---|---|---|---|---|
| AdK (Exp 05) | 214 | 26 / 24 | 84 / 80 | 43 / 39 | 170 | 7.13 |
| ARF6 (Exp 05) | 164 | 45 / 40 | 58 / 57 | 22 / 22 | 135 | 4.17 |
| LIVBP | 344 | 7 / 6 | 267 / 261 | 195 / 191 | 147 | 6.45 |
| EF-Tu | 372 | 49 / 47 | 195 / 191 | 126 / 126 | 239 | 11.27 |
| PGK | 403 | 19 / 18 | 313 / 305 | 205 / 198 | 195 | 3.74 |

### V1, per protein

| protein | latent minus | P=1 | P=5 | P=10 | P=10 fps alone |
|---|---|---|---|---|---|
| AdK (Exp 05) | flip | adds (+0.080) | adds (+0.143) | adds (+0.168) | adds (+0.164) |
| AdK (Exp 05) | jaccard | reflects (-0.031) | reflects (-0.022) | reflects (-0.029) | reflects (-0.027) |
| AdK (Exp 05) | descriptor | reflects (+0.058) | reflects (+0.020) | reflects (+0.002) | reflects (+0.006) |
| AdK (Exp 05) | z_pool | reflects (+0.000) | reflects (-0.015) | reflects (-0.020) | reflects (-0.022) |
| AdK (Exp 05) | codeword | reflects (+0.033) | reflects (+0.100) | adds (+0.122) | adds (+0.119) |
| AdK (Exp 05) | angle | adds (+0.089) | reflects (+0.131) | adds (+0.145) | adds (+0.168) |
| ARF6 (Exp 05) | flip | adds (+0.132) | adds (+0.182) | adds (+0.202) | adds (+0.189) |
| ARF6 (Exp 05) | jaccard | reflects (-0.045) | reflects (-0.020) | reflects (-0.016) | reflects (-0.017) |
| ARF6 (Exp 05) | descriptor | reflects (+0.051) | reflects (+0.003) | reflects (-0.009) | reflects (-0.017) |
| ARF6 (Exp 05) | z_pool | reflects (+0.000) | reflects (-0.016) | reflects (-0.016) | reflects (-0.021) |
| ARF6 (Exp 05) | codeword | reflects (+0.072) | adds (+0.118) | adds (+0.134) | adds (+0.124) |
| ARF6 (Exp 05) | angle | adds (+0.160) | adds (+0.200) | adds (+0.169) | adds (+0.166) |
| LIVBP | flip | reflects (+0.063) | adds (+0.094) | adds (+0.112) | adds (+0.116) |
| LIVBP | jaccard | reflects (+0.017) | reflects (+0.016) | reflects (+0.006) | reflects (+0.006) |
| LIVBP | descriptor | reflects (+0.025) | reflects (+0.025) | reflects (+0.014) | reflects (+0.001) |
| LIVBP | z_pool | reflects (+0.000) | reflects (-0.014) | reflects (-0.015) | reflects (-0.010) |
| LIVBP | codeword | reflects (+0.051) | reflects (+0.079) | adds (+0.098) | adds (+0.107) |
| LIVBP | angle | reflects (+0.058) | reflects (+0.080) | reflects (+0.079) | reflects (+0.090) |
| EF-Tu | flip | adds (+0.102) | adds (+0.160) | adds (+0.182) | adds (+0.174) |
| EF-Tu | jaccard | reflects (-0.004) | reflects (+0.007) | reflects (-0.000) | reflects (+0.007) |
| EF-Tu | descriptor | reflects (+0.062) | reflects (+0.020) | reflects (-0.004) | reflects (+0.002) |
| EF-Tu | z_pool | reflects (+0.000) | reflects (-0.012) | reflects (-0.013) | reflects (-0.009) |
| EF-Tu | codeword | reflects (+0.052, unstable) | adds (+0.117) | adds (+0.149) | adds (+0.141) |
| EF-Tu | angle | adds (+0.103) | adds (+0.139) | adds (+0.140) | adds (+0.151) |
| PGK | flip | reflects (+0.037) | reflects (+0.056) | reflects (+0.078) | adds (+0.083) |
| PGK | jaccard | reflects (-0.004) | reflects (-0.025) | reflects (-0.018) | reflects (-0.005) |
| PGK | descriptor | reflects (+0.036) | reflects (+0.004) | reflects (+0.002) | reflects (+0.002) |
| PGK | z_pool | reflects (+0.000) | reflects (-0.020) | reflects (-0.012) | reflects (-0.006) |
| PGK | codeword | reflects (+0.025) | reflects (+0.047) | reflects (+0.064) | reflects (+0.069) |
| PGK | angle | reflects (+0.047) | reflects (+0.049) | reflects (+0.048) | reflects (+0.062) |

### V2, the gain from one to ten frames

| protein | Δ latent minus Δ | label that survives a change of frames (gap of the even choice) | even | fps | P=1 averaged over ten draws | five random sets |
|---|---|---|---|---|---|---|
| AdK (Exp 05) | flip | reflects (+0.088, unstable) | adds (+0.088) | reflects (+0.083) | reflects (+0.063) | reflects/reflects/reflects/reflects/reflects |
| AdK (Exp 05) | jaccard | reflects (+0.002) | reflects (+0.002) | reflects (+0.004) | reflects (-0.022) | reflects/reflects/reflects/reflects/reflects |
| AdK (Exp 05) | descriptor | reflects (-0.055) | reflects (-0.055) | reflects (-0.051) | reflects (-0.063) | reflects/reflects/reflects/loses/reflects |
| AdK (Exp 05) | z_pool | reflects (-0.020) | reflects (-0.020) | reflects (-0.022) | reflects (-0.020) | reflects/reflects/reflects/reflects/reflects |
| AdK (Exp 05) | codeword | reflects (+0.089, unstable) | adds (+0.089) | adds (+0.086) | adds (+0.066) | reflects/reflects/reflects/reflects/reflects |
| AdK (Exp 05) | angle | reflects (+0.056) | reflects (+0.056) | reflects (+0.079) | reflects (+0.033) | reflects/reflects/reflects/reflects/reflects |
| ARF6 (Exp 05) | flip | reflects (+0.070) | reflects (+0.070) | reflects (+0.056) | adds (+0.056) | adds/reflects/reflects/reflects/reflects |
| ARF6 (Exp 05) | jaccard | reflects (+0.028) | reflects (+0.028) | reflects (+0.028) | reflects (+0.008) | reflects/reflects/reflects/reflects/reflects |
| ARF6 (Exp 05) | descriptor | reflects (-0.060) | reflects (-0.060) | reflects (-0.067) | loses (-0.081) | reflects/reflects/reflects/reflects/reflects |
| ARF6 (Exp 05) | z_pool | reflects (-0.016) | reflects (-0.016) | reflects (-0.021) | reflects (-0.016) | reflects/reflects/reflects/reflects/reflects |
| ARF6 (Exp 05) | codeword | reflects (+0.062) | reflects (+0.062) | reflects (+0.052) | adds (+0.061) | adds/reflects/reflects/reflects/reflects |
| ARF6 (Exp 05) | angle | reflects (+0.009) | reflects (+0.009) | reflects (+0.006) | reflects (+0.019) | reflects/reflects/reflects/reflects/reflects |
| LIVBP | flip | reflects (+0.048) | reflects (+0.048) | reflects (+0.053) | reflects (+0.071) | reflects/adds/reflects/reflects/reflects |
| LIVBP | jaccard | reflects (-0.010) | reflects (-0.010) | reflects (-0.010) | reflects (+0.005) | reflects/reflects/reflects/reflects/reflects |
| LIVBP | descriptor | reflects (-0.011) | reflects (-0.011) | reflects (-0.024) | reflects (-0.003) | reflects/reflects/reflects/reflects/reflects |
| LIVBP | z_pool | reflects (-0.015) | reflects (-0.015) | reflects (-0.010) | reflects (-0.015) | reflects/reflects/reflects/reflects/reflects |
| LIVBP | codeword | reflects (+0.047) | reflects (+0.047) | reflects (+0.056) | reflects (+0.069) | reflects/adds/reflects/reflects/reflects |
| LIVBP | angle | reflects (+0.022) | reflects (+0.022) | reflects (+0.032) | reflects (+0.045) | reflects/reflects/reflects/reflects/reflects |
| EF-Tu | flip | reflects (+0.080, unstable) | adds (+0.080) | reflects (+0.072) | adds (+0.070) | reflects/adds/adds/reflects/reflects |
| EF-Tu | jaccard | reflects (+0.004) | reflects (+0.004) | reflects (+0.011) | reflects (-0.006) | reflects/reflects/reflects/reflects/reflects |
| EF-Tu | descriptor | reflects (-0.066) | reflects (-0.066) | loses (-0.060) | loses (-0.060) | reflects/loses/reflects/reflects/reflects |
| EF-Tu | z_pool | reflects (-0.013) | reflects (-0.013) | reflects (-0.009) | reflects (-0.013) | reflects/reflects/reflects/reflects/reflects |
| EF-Tu | codeword | adds (+0.097) | adds (+0.097) | adds (+0.089) | adds (+0.084) | adds/adds/adds/adds/reflects |
| EF-Tu | angle | reflects (+0.037) | reflects (+0.037) | reflects (+0.048) | reflects (+0.026) | reflects/reflects/reflects/reflects/reflects |
| PGK | flip | reflects (+0.041) | reflects (+0.041) | reflects (+0.047) | reflects (+0.056) | reflects/reflects/reflects/reflects/reflects |
| PGK | jaccard | reflects (-0.013) | reflects (-0.013) | reflects (-0.001) | reflects (-0.006) | reflects/reflects/reflects/reflects/reflects |
| PGK | descriptor | reflects (-0.033) | reflects (-0.033) | reflects (-0.034) | reflects (-0.020) | reflects/reflects/reflects/reflects/reflects |
| PGK | z_pool | reflects (-0.012) | reflects (-0.012) | reflects (-0.006) | reflects (-0.012) | reflects/reflects/reflects/reflects/reflects |
| PGK | codeword | reflects (+0.039) | reflects (+0.039) | reflects (+0.044) | reflects (+0.053) | reflects/reflects/reflects/reflects/reflects |
| PGK | angle | reflects (+0.001) | reflects (+0.001) | reflects (+0.015) | reflects (+0.016) | reflects/reflects/reflects/reflects/reflects |

### V2b, the gains of the level-0 tokens

| protein | Δ … minus Δ | label that survives a change of frames | even | fps | P=1 averaged over ten draws | five random sets |
|---|---|---|---|---|---|---|
| AdK (Exp 05) | flip − jaccard | reflects (-0.086) | reflects (-0.086) | reflects (-0.079) | loses (-0.085) | loses/reflects/reflects/reflects/reflects |
| AdK (Exp 05) | flip − descriptor | reflects (-0.144, unstable) | loses (-0.144) | loses (-0.134) | loses (-0.126) | reflects/loses/reflects/loses/loses |
| AdK (Exp 05) | codeword − jaccard | reflects (-0.087, unstable) | loses (-0.087) | reflects (-0.082) | loses (-0.088) | loses/reflects/reflects/reflects/reflects |
| AdK (Exp 05) | codeword − descriptor | reflects (-0.144) | reflects (-0.144) | loses (-0.137) | loses (-0.128) | loses/loses/reflects/loses/loses |
| ARF6 (Exp 05) | flip − jaccard | reflects (-0.042) | reflects (-0.042) | reflects (-0.029) | reflects (-0.049) | reflects/reflects/reflects/reflects/reflects |
| ARF6 (Exp 05) | flip − descriptor | loses (-0.130) | loses (-0.130) | loses (-0.124) | loses (-0.138) | reflects/loses/loses/loses/loses |
| ARF6 (Exp 05) | codeword − jaccard | reflects (-0.034) | reflects (-0.034) | reflects (-0.025) | reflects (-0.054) | reflects/reflects/reflects/reflects/reflects |
| ARF6 (Exp 05) | codeword − descriptor | reflects (-0.122, unstable) | loses (-0.122) | loses (-0.120) | loses (-0.142) | reflects/reflects/loses/loses/loses |
| LIVBP | flip − jaccard | reflects (-0.059) | reflects (-0.059) | reflects (-0.063) | loses (-0.065) | reflects/reflects/reflects/reflects/loses |
| LIVBP | flip − descriptor | reflects (-0.060) | reflects (-0.060) | reflects (-0.077) | loses (-0.074) | reflects/reflects/reflects/reflects/loses |
| LIVBP | codeword − jaccard | reflects (-0.058) | reflects (-0.058) | reflects (-0.066) | loses (-0.064) | reflects/reflects/reflects/reflects/loses |
| LIVBP | codeword − descriptor | reflects (-0.059) | reflects (-0.059) | reflects (-0.080) | loses (-0.072) | reflects/reflects/reflects/reflects/loses |
| EF-Tu | flip − jaccard | reflects (-0.076) | reflects (-0.076) | reflects (-0.061) | loses (-0.076) | loses/loses/loses/reflects/loses |
| EF-Tu | flip − descriptor | loses (-0.145) | loses (-0.145) | loses (-0.132) | loses (-0.130) | loses/loses/loses/loses/reflects |
| EF-Tu | codeword − jaccard | loses (-0.094) | loses (-0.094) | loses (-0.078) | loses (-0.090) | loses/loses/loses/loses/loses |
| EF-Tu | codeword − descriptor | loses (-0.163) | loses (-0.163) | loses (-0.149) | loses (-0.145) | loses/loses/loses/loses/loses |
| PGK | flip − jaccard | reflects (-0.055) | reflects (-0.055) | reflects (-0.047) | reflects (-0.063) | reflects/reflects/reflects/reflects/reflects |
| PGK | flip − descriptor | reflects (-0.075) | reflects (-0.075) | reflects (-0.081) | reflects (-0.076) | reflects/reflects/reflects/reflects/reflects |
| PGK | codeword − jaccard | reflects (-0.052) | reflects (-0.052) | reflects (-0.044) | reflects (-0.060) | reflects/reflects/reflects/reflects/reflects |
| PGK | codeword − descriptor | reflects (-0.072) | reflects (-0.072) | loses (-0.078) | reflects (-0.073) | reflects/reflects/reflects/reflects/reflects |

### Between-state means, pair-level AUC and residue-level AUC

| protein | measure | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|---|
| AdK (Exp 05) | flip | 0.701 | 0.644 | 0.640 | 0.664 |
| AdK (Exp 05) | latent | 4.706 | 4.202 | 4.182 | 4.155 |
| AdK (Exp 05) | codeword | 3.754 | 3.291 | 3.281 | 3.369 |
| AdK (Exp 05) | jaccard | 0.234 | 0.205 | 0.201 | 0.200 |
| AdK (Exp 05) | descriptor | 8.638 | 7.987 | 7.678 | 7.698 |
| AdK (Exp 05) | angle | 24.425 | 15.768 | 14.073 | 14.086 |
| AdK (Exp 05) | z_pool | 4.706 | 3.377 | 3.229 | 3.223 |
| ARF6 (Exp 05) | flip | 0.735 | 0.671 | 0.646 | 0.633 |
| ARF6 (Exp 05) | latent | 5.584 | 5.208 | 5.107 | 5.046 |
| ARF6 (Exp 05) | codeword | 4.513 | 4.190 | 4.034 | 3.976 |
| ARF6 (Exp 05) | jaccard | 0.290 | 0.268 | 0.263 | 0.262 |
| ARF6 (Exp 05) | descriptor | 9.119 | 8.411 | 8.104 | 8.130 |
| ARF6 (Exp 05) | angle | 36.613 | 28.180 | 26.618 | 26.178 |
| ARF6 (Exp 05) | z_pool | 5.584 | 4.339 | 4.157 | 4.100 |
| LIVBP | flip | 0.591 | 0.457 | 0.410 | 0.409 |
| LIVBP | latent | 3.619 | 2.805 | 2.552 | 2.525 |
| LIVBP | codeword | 2.709 | 2.016 | 1.792 | 1.774 |
| LIVBP | jaccard | 0.143 | 0.112 | 0.105 | 0.105 |
| LIVBP | descriptor | 8.234 | 7.419 | 7.048 | 7.065 |
| LIVBP | angle | 21.403 | 11.901 | 10.087 | 10.270 |
| LIVBP | z_pool | 3.619 | 2.067 | 1.775 | 1.761 |
| EF-Tu | flip | 0.638 | 0.542 | 0.540 | 0.538 |
| EF-Tu | latent | 4.754 | 4.108 | 4.029 | 3.980 |
| EF-Tu | codeword | 3.644 | 3.085 | 3.134 | 3.093 |
| EF-Tu | jaccard | 0.221 | 0.195 | 0.190 | 0.191 |
| EF-Tu | descriptor | 8.672 | 7.972 | 7.671 | 7.675 |
| EF-Tu | angle | 30.910 | 22.240 | 20.938 | 21.196 |
| EF-Tu | z_pool | 4.754 | 3.406 | 3.252 | 3.215 |
| PGK | flip | 0.588 | 0.452 | 0.424 | 0.434 |
| PGK | latent | 3.556 | 2.731 | 2.510 | 2.515 |
| PGK | codeword | 2.789 | 2.064 | 1.958 | 1.983 |
| PGK | jaccard | 0.144 | 0.114 | 0.102 | 0.103 |
| PGK | descriptor | 8.200 | 7.399 | 7.013 | 7.048 |
| PGK | angle | 22.968 | 12.838 | 11.316 | 11.225 |
| PGK | z_pool | 3.556 | 2.046 | 1.784 | 1.777 |

| protein | measure | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|---|
| AdK (Exp 05) | flip | 1.00 | 1.00 | 1.00 | 1.00 |
| AdK (Exp 05) | latent | 1.00 | 1.00 | 1.00 | 1.00 |
| AdK (Exp 05) | codeword | 1.00 | 1.00 | 1.00 | 1.00 |
| AdK (Exp 05) | jaccard | 1.00 | 1.00 | 1.00 | 1.00 |
| AdK (Exp 05) | descriptor | 0.96 | 1.00 | 1.00 | 1.00 |
| AdK (Exp 05) | angle | 0.93 | 1.00 | 1.00 | 1.00 |
| AdK (Exp 05) | z_pool | 1.00 | 1.00 | 1.00 | 1.00 |
| ARF6 (Exp 05) | flip | 1.00 | 1.00 | 1.00 | 1.00 |
| ARF6 (Exp 05) | latent | 1.00 | 1.00 | 1.00 | 1.00 |
| ARF6 (Exp 05) | codeword | 1.00 | 1.00 | 1.00 | 1.00 |
| ARF6 (Exp 05) | jaccard | 1.00 | 1.00 | 1.00 | 1.00 |
| ARF6 (Exp 05) | descriptor | 1.00 | 1.00 | 1.00 | 1.00 |
| ARF6 (Exp 05) | angle | 1.00 | 1.00 | 1.00 | 1.00 |
| ARF6 (Exp 05) | z_pool | 1.00 | 1.00 | 1.00 | 1.00 |
| LIVBP | flip | 0.74 | 1.00 | 1.00 | 1.00 |
| LIVBP | latent | 1.00 | 1.00 | 1.00 | 1.00 |
| LIVBP | codeword | 0.91 | 1.00 | 1.00 | 1.00 |
| LIVBP | jaccard | 0.94 | 1.00 | 1.00 | 1.00 |
| LIVBP | descriptor | 0.93 | 1.00 | 1.00 | 1.00 |
| LIVBP | angle | 0.78 | 1.00 | 1.00 | 1.00 |
| LIVBP | z_pool | 1.00 | 1.00 | 1.00 | 1.00 |
| EF-Tu | flip | 1.00 | 1.00 | 1.00 | 1.00 |
| EF-Tu | latent | 1.00 | 1.00 | 1.00 | 1.00 |
| EF-Tu | codeword | 1.00 | 1.00 | 1.00 | 1.00 |
| EF-Tu | jaccard | 1.00 | 1.00 | 1.00 | 1.00 |
| EF-Tu | descriptor | 1.00 | 1.00 | 1.00 | 1.00 |
| EF-Tu | angle | 1.00 | 1.00 | 1.00 | 1.00 |
| EF-Tu | z_pool | 1.00 | 1.00 | 1.00 | 1.00 |
| PGK | flip | 0.61 | 0.74 | 0.83 | 0.94 |
| PGK | latent | 0.85 | 0.96 | 0.98 | 1.00 |
| PGK | codeword | 0.72 | 0.80 | 0.89 | 0.98 |
| PGK | jaccard | 0.91 | 1.00 | 1.00 | 1.00 |
| PGK | descriptor | 0.63 | 0.89 | 0.93 | 0.96 |
| PGK | angle | 0.74 | 0.85 | 0.98 | 0.93 |
| PGK | z_pool | 0.85 | 0.96 | 1.00 | 1.00 |

| protein | measure | P=1 | P=5 | P=10 | P=10 fps |
|---|---|---|---|---|---|
| AdK (Exp 05) | flip | 0.539 | 0.584 | 0.584 | 0.604 |
| AdK (Exp 05) | latent | 0.601 | 0.682 | 0.690 | 0.706 |
| AdK (Exp 05) | codeword | 0.573 | 0.612 | 0.609 | 0.632 |
| AdK (Exp 05) | jaccard | 0.624 | 0.682 | 0.700 | 0.712 |
| AdK (Exp 05) | descriptor | 0.554 | 0.639 | 0.656 | 0.660 |
| AdK (Exp 05) | angle | 0.530 | 0.582 | 0.584 | 0.586 |
| AdK (Exp 05) | z_pool | 0.601 | 0.688 | 0.708 | 0.727 |
| ARF6 (Exp 05) | flip | 0.579 | 0.615 | 0.628 | 0.629 |
| ARF6 (Exp 05) | latent | 0.667 | 0.738 | 0.744 | 0.748 |
| ARF6 (Exp 05) | codeword | 0.618 | 0.651 | 0.659 | 0.662 |
| ARF6 (Exp 05) | jaccard | 0.724 | 0.776 | 0.781 | 0.773 |
| ARF6 (Exp 05) | descriptor | 0.629 | 0.703 | 0.710 | 0.703 |
| ARF6 (Exp 05) | angle | 0.549 | 0.588 | 0.625 | 0.626 |
| ARF6 (Exp 05) | z_pool | 0.667 | 0.744 | 0.755 | 0.755 |
| LIVBP | flip | 0.512 | 0.533 | 0.543 | 0.537 |
| LIVBP | latent | 0.557 | 0.594 | 0.612 | 0.611 |
| LIVBP | codeword | 0.518 | 0.539 | 0.550 | 0.544 |
| LIVBP | jaccard | 0.546 | 0.568 | 0.585 | 0.586 |
| LIVBP | descriptor | 0.537 | 0.550 | 0.558 | 0.561 |
| LIVBP | angle | 0.514 | 0.538 | 0.556 | 0.550 |
| LIVBP | z_pool | 0.557 | 0.602 | 0.622 | 0.625 |
| EF-Tu | flip | 0.555 | 0.594 | 0.603 | 0.607 |
| EF-Tu | latent | 0.621 | 0.701 | 0.719 | 0.714 |
| EF-Tu | codeword | 0.590 | 0.620 | 0.630 | 0.632 |
| EF-Tu | jaccard | 0.617 | 0.665 | 0.686 | 0.680 |
| EF-Tu | descriptor | 0.575 | 0.644 | 0.664 | 0.657 |
| EF-Tu | angle | 0.548 | 0.588 | 0.610 | 0.603 |
| EF-Tu | z_pool | 0.621 | 0.704 | 0.724 | 0.719 |
| PGK | flip | 0.504 | 0.517 | 0.525 | 0.530 |
| PGK | latent | 0.529 | 0.556 | 0.574 | 0.575 |
| PGK | codeword | 0.512 | 0.522 | 0.532 | 0.536 |
| PGK | jaccard | 0.532 | 0.554 | 0.566 | 0.563 |
| PGK | descriptor | 0.503 | 0.535 | 0.546 | 0.551 |
| PGK | angle | 0.494 | 0.517 | 0.543 | 0.542 |
| PGK | z_pool | 0.529 | 0.566 | 0.584 | 0.584 |
