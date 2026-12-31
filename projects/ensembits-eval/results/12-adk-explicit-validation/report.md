# Experiment 12: AdK in explicit solvent, 3 x 70 ns per state

Frames: not a platform ensemble (the frames came from a GPU instance on AWS, not from the platform's openmm.sample; their hashes are in data_frozen.json and results/12-adk-explicit-validation/extract_report.json). Tokenizer: `bioemu_cath_misato_lam10` at the pinned commit (`model` in `scores.result.json`). README frozen above SHA-256 `8b4de237b6c99df5...`; reproduction gate against experiment 09's stored AdK numbers: largest difference 0.0e+00 (limit 1e-06).

## Layer A: do the two states stay two states

The two crystals are 7.13 A apart over all 214 Calpha (G0 uses these) and 7.25 A apart over the 204 Calpha that C1, C2 and the drift labels use (five residues left out at each end, as in experiment 05; the paper's Table 10 has this one). The "crystal gap" of the C2 columns below is the second. Rg 19.46 (4AKE) and 16.37 A (1AKE).

**G0** (frame 0 of production nearer its own crystal and within 2.0 A):

| replica | RMSD to 4AKE (A) | RMSD to 1AKE (A) | Rg (A) | G0 |
|---|---|---|---|---|
| 4AKE_r1 | 0.66 | 7.15 | 19.41 | pass |
| 4AKE_r2 | 0.63 | 7.17 | 19.54 | pass |
| 4AKE_r3 | 0.71 | 7.15 | 19.51 | pass |
| 1AKE_r1 | 7.26 | 0.73 | 16.37 | pass |
| 1AKE_r2 | 7.17 | 0.61 | 16.40 | pass |
| 1AKE_r3 | 7.20 | 0.60 | 16.36 | pass |

**C1, C2 and the drift labels per horizon** (C1: every replica at least 90% of its frames nearer its own crystal; C2: between-state median RMSD at least 1.25 x within-state and at least half the crystal gap; labels: h = holds, c = crosses, m = mixed):

| horizon | C1 | C2 | between / within | between / crystal gap | 4AKE_r1 | 4AKE_r2 | 4AKE_r3 | 1AKE_r1 | 1AKE_r2 | 1AKE_r3 | states held |
|---|---|---|---|---|---|---|---|---|---|---|---|
| H0.2 | yes | yes | 5.040 | 1.018 | holds (1.00) | holds (1.00) | holds (1.00) | holds (1.00) | holds (1.00) | holds (1.00) | 4AKE held, 1AKE held |
| H10 | yes | yes | 3.335 | 1.093 | holds (1.00) | holds (1.00) | holds (1.00) | holds (1.00) | holds (1.00) | holds (1.00) | 4AKE held, 1AKE held |
| H25 | no | yes | 2.111 | 0.881 | holds (1.00) | holds (1.00) | holds (1.00) | mixed (0.64) | holds (1.00) | mixed (0.66) | 4AKE held, 1AKE NOT held |
| H70 | no | no | 1.247 | 0.603 | holds (1.00) | holds (0.96) | holds (1.00) | crosses (0.36) | mixed (0.65) | crosses (0.24) | 4AKE held, 1AKE NOT held |
| B1 | yes | yes | 3.335 | 1.093 | holds (1.00) | holds (1.00) | holds (1.00) | holds (1.00) | holds (1.00) | holds (1.00) | 4AKE held, 1AKE held |
| B2 | no | yes | 1.713 | 0.780 | holds (1.00) | holds (1.00) | holds (1.00) | mixed (0.38) | holds (1.00) | mixed (0.64) | 4AKE held, 1AKE NOT held |
| B3 | no | no | 1.184 | 0.623 | holds (1.00) | holds (1.00) | holds (1.00) | mixed (0.65) | holds (1.00) | crosses (0.01) | 4AKE held, 1AKE NOT held |
| B4 | no | no | 1.218 | 0.564 | holds (1.00) | holds (1.00) | holds (1.00) | mixed (0.50) | mixed (0.85) | crosses (0.00) | 4AKE held, 1AKE NOT held |
| B5 | no | no | 1.025 | 0.531 | holds (1.00) | mixed (0.75) | holds (1.00) | crosses (0.00) | mixed (0.43) | crosses (0.00) | 4AKE NOT held, 1AKE NOT held |
| B6 | no | no | 1.127 | 0.554 | holds (1.00) | holds (1.00) | holds (1.00) | crosses (0.00) | crosses (0.08) | crosses (0.00) | 4AKE held, 1AKE NOT held |
| B7 | no | no | 1.033 | 0.514 | holds (1.00) | holds (1.00) | holds (1.00) | crosses (0.00) | mixed (0.17) | crosses (0.00) | 4AKE held, 1AKE NOT held |

In brackets: the share of the window's frames nearer the replica's own crystal.

**R3** (completed, mean T within 310 +/- 2 K, nothing non-finite, mean box volume of 60-70 ns within 3% of 10-20 ns):

| replica | mean T (K) | volume change | R3 |
|---|---|---|---|
| 4AKE_r1 | 311.01 | +0.01% | pass |
| 4AKE_r2 | 311.04 | -0.02% | pass |
| 4AKE_r3 | 311.03 | +0.00% | pass |
| 1AKE_r1 | 310.97 | +0.02% | pass |
| 1AKE_r2 | 310.98 | -0.02% | pass |
| 1AKE_r3 | 311.07 | -0.03% | pass |

The six mean temperatures run from 310.97 to 311.07 K, on average +1.02 K from the 310 K target: inside the registered limit, and the same in both states, so it is a steady offset and not noise or drift. The cause is not established. The 2 fs against 4 fs check of the gate (`bench.json`, one 20 ps window of 20 samples for each step) does not account for it: 1AKE read 311.47 K at 2 fs and 311.46 K at 4 fs; 4AKE read 309.71 K at 2 fs and 310.93 K at 4 fs. A window of 20 samples cannot tell a difference of about 1 K from noise.


**Distance of the protein to its own periodic image** (`image_check.py`; *not registered, run after the scores*; protein heavy atoms; nonbonded cutoff 1.0 nm; closest approach in the window, then the share of the window's frames under 1.0 nm):

| replica | box edge (nm) | H0.2 | H10 | H25 | H70 | first frame under 1.0 nm (ns) | first frame nearer the other crystal (ns) | frames given at H0.2 / H10, P = 10 (closest, nm) |
|---|---|---|---|---|---|---|---|---|
| 4AKE_r1 | 8.09 | 2.23 (0%) | 1.36 (0%) | 1.36 (0%) | 1.36 (0%) | - | - | 2.23 / 1.53 |
| 4AKE_r2 | 8.09 | 2.43 (0%) | 1.58 (0%) | 1.23 (0%) | 1.23 (0%) | - | 47.43 | 2.43 / 1.67 |
| 4AKE_r3 | 8.09 | 2.16 (0%) | 1.57 (0%) | 1.47 (0%) | 1.45 (0%) | - | - | 2.18 / 1.86 |
| 1AKE_r1 | 6.55 | 1.24 (0%) | 0.72 (8%) | 0.55 (23%) | 0.25 (42%) | 4.97 | 8.91 | 1.24 / 0.98 |
| 1AKE_r2 | 6.54 | 1.28 (0%) | 1.05 (0%) | 0.81 (1%) | 0.63 (2%) | 15.13 | 35.97 | 1.28 / 1.28 |
| 1AKE_r3 | 6.55 | 1.30 (0%) | 1.15 (0%) | 0.40 (14%) | 0.26 (27%) | 13.37 | 15.30 | 1.39 / 1.26 |

The boxes were sized per structure, 1.0 nm of water around the start structure, and the closed state's box is smaller (Rg 16.37 A against 19.46 A). Once apo 1AKE opens (r1 and r3), it is within the cutoff of its own image for much of the run, and r1 is already there before it is nearer the open crystal. 4AKE never is. **This was not checked before the launch.** What it does and does not change: the frames of H0.2 are all farther than 1.0 nm from an image; at H10 one frame of the 60 that P = 10 gives (1AKE_r1, 0.98 nm) is not; the 1AKE windows H25 and H70 and blocks B2 to B7 are not clean, so the drift labels there describe this box and not only the protein, and whether the closed state would stay closed longer in a larger box is **not known**. No score above changes.


## Layer B: what Ensembits says

Level-0 `flip` and `latent`, same-state floor (three replica pairs per state), between-state distance, pair AUC, and the held-out score over the 36 triples with the verdict of `latent` against `flip`. `chance` is the chance level of a flip (matching at random at the ensembles' token usage). **A horizon at which a state is not held is labelled; its numbers are not read as the tokenizer's behaviour on two separate states.**

### P1 (even)

| horizon | states | flip floor open / closed / mean | flip between | flip pair AUC | latent floor mean | latent between | held-out latent / flip | latent vs flip | chance |
|---|---|---|---|---|---|---|---|---|---|
| *0.2 ns implicit (exp 05)* | both held (exp 05) | 0.593 / 0.653 / 0.623 | 0.701 | - | 3.973 | 4.706 | 0.620 / 0.539 | adds (+0.080) | - |
| H0.2 | both held | 0.525 / 0.562 / 0.544 | 0.664 | 1.00 | 3.260 | 4.651 | 0.728 / 0.560 | adds (+0.168) | 0.997 |
| H10 | both held | 0.598 / 0.651 / 0.625 | 0.706 | 1.00 | 3.991 | 4.739 | 0.613 / 0.541 | reflects (+0.072) | 0.997 |
| H25 | **4AKE held, 1AKE NOT held (mixed)** | 0.598 / 0.643 / 0.621 | 0.676 | 0.92 | 4.019 | 4.512 | 0.582 / 0.528 | reflects (+0.054) | 0.997 |
| H70 | **4AKE held, 1AKE NOT held (mixed)** | 0.656 / 0.604 / 0.630 | 0.620 | 0.46 | 4.144 | 4.083 | 0.486 / 0.495 | reflects (-0.009) | 0.997 |

### P5 (even)

| horizon | states | flip floor open / closed / mean | flip between | flip pair AUC | latent floor mean | latent between | held-out latent / flip | latent vs flip | chance |
|---|---|---|---|---|---|---|---|---|---|
| *0.2 ns implicit (exp 05)* | both held (exp 05) | 0.431 / 0.522 / 0.477 | 0.644 | - | 2.952 | 4.202 | 0.727 / 0.584 | adds (+0.143) | - |
| H0.2 | both held | 0.442 / 0.450 / 0.446 | 0.642 | 1.00 | 2.644 | 4.564 | 0.815 / 0.598 | adds (+0.217) | 0.997 |
| H10 | both held | 0.427 / 0.517 / 0.472 | 0.609 | 1.00 | 2.776 | 4.041 | 0.726 / 0.569 | adds (+0.157) | 0.997 |
| H25 | **4AKE held, 1AKE NOT held (mixed)** | 0.450 / 0.484 / 0.467 | 0.563 | 1.00 | 2.775 | 3.506 | 0.673 / 0.548 | adds (+0.125) | 0.996 |
| H70 | **4AKE held, 1AKE NOT held (mixed)** | 0.475 / 0.481 / 0.478 | 0.481 | 0.53 | 2.891 | 3.079 | 0.553 / 0.502 | reflects (+0.051) | 0.996 |

### P10 (even)

| horizon | states | flip floor open / closed / mean | flip between | flip pair AUC | latent floor mean | latent between | held-out latent / flip | latent vs flip | chance |
|---|---|---|---|---|---|---|---|---|---|
| *0.2 ns implicit (exp 05)* | both held (exp 05) | 0.445 / 0.497 / 0.471 | 0.640 | - | 2.814 | 4.182 | 0.753 / 0.584 | adds (+0.168) | - |
| H0.2 | both held | 0.402 / 0.439 / 0.421 | 0.636 | 1.00 | 2.510 | 4.590 | 0.820 / 0.607 | adds (+0.212) | 0.997 |
| H10 | both held | 0.386 / 0.470 / 0.428 | 0.589 | 1.00 | 2.689 | 4.019 | 0.729 / 0.580 | adds (+0.149) | 0.997 |
| H25 | **4AKE held, 1AKE NOT held (mixed)** | 0.400 / 0.488 / 0.444 | 0.564 | 0.94 | 2.609 | 3.480 | 0.704 / 0.560 | adds (+0.144) | 0.996 |
| H70 | **4AKE held, 1AKE NOT held (mixed)** | 0.455 / 0.483 / 0.469 | 0.471 | 0.51 | 2.747 | 2.944 | 0.552 / 0.501 | reflects (+0.051) | 0.996 |

### Every measure at P = 10 (even): same-state floor and held-out score, at H0.2 and H10 beside experiment 05's implicit-solvent run

Floor = mean over the six same-state replica pairs; held-out = the score over the 36 triples. Distances are in each measure's own units, so read across a row and not down a column. L0, L1, L2 are the three levels of the quantizer; `flip` is the share of residues whose code differs, `c0..c2` the distance between summed codewords.

| measure | floor, implicit | floor, H0.2 | floor, H10 | held-out, implicit | held-out, H0.2 | held-out, H10 |
|---|---|---|---|---|---|---|
| level-0 flip (L0) | 0.471 | 0.421 | 0.428 | 0.584 | 0.607 | 0.580 |
| flip, L0 + L1 | 0.815 | 0.758 | 0.770 | 0.535 | 0.564 | 0.545 |
| flip, L0 + L1 + L2 | 0.935 | 0.895 | 0.903 | 0.515 | 0.529 | 0.524 |
| c0 (level-0 codeword distance) | 2.153 | 1.893 | 1.998 | 0.631 | 0.656 | 0.612 |
| c0 + c1 | 2.925 | 2.656 | 2.764 | 0.661 | 0.695 | 0.648 |
| c0 + c1 + c2 | 3.066 | 2.795 | 2.948 | 0.680 | 0.730 | 0.668 |
| latent | 2.814 | 2.510 | 2.689 | 0.753 | 0.820 | 0.729 |
| z_pool (mean of single-frame latents) | 1.969 | 1.755 | 1.941 | 0.772 | 0.842 | 0.746 |
| 16-NN Jaccard | 0.121 | 0.084 | 0.107 | 0.782 | 0.852 | 0.744 |
| descriptor | 7.185 | 6.595 | 6.951 | 0.751 | 0.848 | 0.728 |
| torsion angle | 9.933 | 10.113 | 11.443 | 0.607 | 0.654 | 0.585 |

### The P = 1 floor in seven 10 ns blocks (single middle frame per replica; level-0 `flip`)

| block | 4AKE floor | 1AKE floor | labels (4AKE r1-3 / 1AKE r1-3) |
|---|---|---|---|
| B1 | 0.598 | 0.651 | hhh / hhh |
| B2 | 0.611 | 0.626 | hhh / mhm |
| B3 | 0.614 | 0.668 | hhh / mhc |
| B4 | 0.656 | 0.604 | hhh / mmc |
| B5 | 0.657 | 0.636 | hmh / cmc |
| B6 | 0.643 | 0.618 | hhh / ccc |
| B7 | 0.621 | 0.651 | hhh / cmc |

Each block value is the mean of three same-state pairs, so it is noisy; read it as a description. 4AKE's floor goes from 0.598 (B1) to 0.656 (B4) and stays between 0.621 and 0.657 after that; 1AKE's stays between 0.604 and 0.668 throughout. The rank correlation with the block number is +0.68 (4AKE) and -0.07 (1AKE), both under the limit of 0.786 for seven points, and neither is scored (prediction 8). 4AKE_r2 is mixed in B5, and from B2 on the 1AKE blocks have both the drift and the image contacts above.

## The predictions, scored (eight, prediction 3 in two parts, so nine rows)

| # | prediction (confidence) | observed |
|---|---|---|
| 1_G0_all_six | (90%) | **true** |
| 2_all_4AKE_hold_at_H70 | (80%) | **true** |
| 3a_all_1AKE_hold_at_H70 | (35%) | **false** |
| 3b_at_least_one_1AKE_crosses_at_H70 | (45%) | **true** |
| 4_H0.2_all_hold_and_C2 | (90%) | **true** |
| 5_flip_floor_H0.2_P10_below_0.471 | (70%) | **true** |
| 6_floor_H70_above_H0.2_for_states_holding_both | (75%) | **true** |
| 7_latent_adds_over_flip_at_H0.2_P10 | (75%) | **true** |
| 8_P1_floor_no_trend_over_B1_B7 | (60%) | **not evaluable: no state holds in every block** |

## How to read this (limits)

* **AdK is the calibration protein**, not an unseen one: nothing here enters the blind macro or its P = 10 reading.
* **The comparison with experiment 05 is across a settings change** (solvent, time step, thermostat, barostat, box) and is described, not subtracted into a verdict about the tokenizer. The frame spacing at H0.2 is **not** one of the differences that matters: the explicit window has 20 frames 10 ps apart (10 to 200 ps) and experiment 05's has 100 frames 2 ps apart, but the evenly spaced P = 10 spreads over the whole window in both (`backbone.choose_frames`, `np.linspace`), so it picks frames 10, 30, 50, 70, 90, 120, 140, 160, 180 and 200 ps here, about 21 ps apart, and 0, 22, 44 ... 198 ps there, 22 ps apart. (An earlier version of this line said about 10 ps apart here; that was wrong.)
* **H0.2 is the window that looks cleanest, and it is not a trend.** Its same-state floor is lower and its held-out scores higher than at H10 and than experiment 05's (level-0 flip floor at P = 1: 0.544 against 0.625 and 0.623; held-out latent at P = 10: 0.820 against 0.729 and 0.753), while H10 and experiment 05 are close to each other. So the step is between the first 0.2 ns and the rest, not between water models, and H0.2 against H10 is not the tokenizer getting worse with time. These frames are 10 to 200 ps after the restraint was released, of replicas that started from one structure and had little time to differ. That is a reading, not a test; it was not tested here.
* **The box of 1AKE is too small once the protein opens**, see the image table in Layer A. It was not checked before the launch. H0.2 and H10 (bar one frame) are clean; H25, H70 and B2 to B7 of 1AKE are not, and the reading that the apo closed state is **not held beyond about 10 ns in this model** is **withdrawn**: the box contact and the opening cannot be separated here (correction 2 below).
* **Mean kinetic temperature is 311.02 K in the six replicas** (310.97 to 311.07 K), +0.3% off the 310 K target and inside R3's registered 310 +/- 2 K (R3 table). The cause is **not isolated**; two candidates, neither of them tested here, are named in correction 3 below, and the 4 fs step alone is not blamed.
* **Where a state is not held** (1AKE from H25, the blocks B2 to B7), the Layer B numbers are labelled mixed; a between-state distance that falls to the same-state floor there is what two states that have merged would give, and is not read as a tokenizer failure.
* **One solvated start per state**, three replicas that differ by velocities and thermostat noise; 70 ns samples neither the whole open-closed transition nor an equilibrium; the closed state is **apo** (Ap5A, which holds 1AKE closed in the crystal, is not here); TIP3P and ff14SB.
* **Prediction 8 is not evaluable under the registered reading** (no state holds in every block, because 4AKE_r2 is mixed in B5); the Spearman correlations of the P = 1 floor with the block number are shown in `predictions.json` and do not score it.

## Corrections after the scores (dated 2026-12-27)

Six points were put right after the scores existed. README.md carries them dated and in full under "Changes after this was frozen" (the notes of 2026-12-27 evening and late); this section restates them with the numbers read back out of the result files, so that the report does not have to be read beside the README. **No score and no prediction changed**: `physical.result.json`, `scores.result.json`, `predictions.json`, `scores.csv`, `layer_a.csv`, `g0.csv`, `traces_1ns.csv`, `bench.json` and `image_check.result.json` are byte-identical before and after each of them (checked with `cmp`); this file and the two figures are the only outputs that changed.

1. **Frame spacing at H0.2.** The evenly spaced P = 10 of H0.2 is frames 0, 2, 4, 6, 8, 11, 13, 15, 17, 19 (`windows.H0.2.choices.P10.frames` in `scores.result.json`), that is 10, 30, 50, 70, 90, 120, 140, 160, 180, 200 ps of production: a mean gap of 21.1 ps over 190 ps. Experiment 05's 100 frames 2 ps apart give 0, 22 ... 198 ps under the same rule (`backbone.choose_frames`, `np.linspace` over the whole window), a gap of 22.0 ps over 198 ps.
   An earlier version of this report said the explicit frames were "about 10 ps apart" and named the spacing as a confound of prediction 5. The two spacings agree to within a picosecond, so there is no such confound; prediction 5 compares floors and is unaffected either way.
2. **Withdrawn: "the apo closed state is not held beyond about 10 ns in this model".** All three 1AKE replicas reach their own periodic image: closest approach 0.253 / 0.633 / 0.264 nm (r1 / r2 / r3) at 56.40 / 48.72 / 33.40 ns, first frame under the 1.0 nm nonbonded cutoff at 4.97 / 15.13 / 13.37 ns, and 42.2% / 1.8% / 27.3% of the 70 ns under it (`image_check.result.json`). r1 is under the cutoff at 4.97 ns, before it is nearer the open crystal at 8.91 ns, so an opening that shrinks the clearance and a contact that may push the opening cannot be separated in this box. The sentence stays in the README's results note of 2026-12-27 with a pointer beside it, and is not read as a finding about AdK.
   What stays: 4AKE never comes closer than 1.357 / 1.229 / 1.453 nm and is clean at every horizon; H0.2 is clean in all six replicas (closest 1.240 nm); of the 60 frames that P = 10 gives at H10, one is under the cutoff (0.976 nm, 1AKE_r1) and the next closest is 1.265 nm. What is confounded: 1AKE at H25, H70 and B2 to B7, the Layer B numbers at those windows (already labelled mixed), predictions 3a and 3b, which are kept in the table as registered but no longer test the model, and the `adds` to `reflects` change at H70.
3. **Temperature, with the cause left open.** The six mean kinetic temperatures are 311.02 K (310.97 to 311.07 K, `r3` in `physical.result.json`) against the 310 K target, +0.3%, inside R3's registered 310 +/- 2 K. Two candidates, **neither tested here**: OpenMM's `LangevinMiddleIntegrator` uses the LFMiddle discretization, which "returns half step (leapfrog) velocities" (its own documentation, read 2026-12-27; what that does to the kinetic temperature a reporter prints is not stated there), and the 4 fs step with hydrogen mass repartitioning.
   The gate's windows do not separate them: one 20 ps window per state and step gave 1AKE 311.47 K at 2 fs and 311.46 K at 4 fs, 4AKE 309.71 and 310.93 K (`bench.json`), so the 4 fs step alone is not blamed and the offset is not isolated.
4. **7.1307 A against 7.2498 A.** The first is the Calpha RMSD of the two crystals over all 214 Calpha (`crystal_ca_rmsd_A`), which G0 uses; the second is the same two structures over the 204 Calpha left after five residues are dropped at each end (`start_rmsd_A`), which C1, C2, the drift labels and experiment 05's Table 10 use. Both are in `physical.result.json`.
   Neither corrects the other: they differ by the trimming alone, and the "crystal gap" column of the C2 table above is the second.
5. **The H70 C2 ratios, unrounded.** between / within is 1.2470 against the registered 1.25 and between / crystal gap 0.6029 against 0.5: C2 fails at H70 on the first clause alone, and it fails narrowly.
   An earlier version of this report printed that ratio as 1.25 beside a "no"; the table above now prints three decimals and this line four.
6. **The heading over the prediction table** reads eight predictions and nine rows, because prediction 3 was registered in two parts and each part is scored on its own (3a, 3b).
   The README's results note of 2026-12-27 still heads the same nine rows "The eight predictions"; that note is below the freeze heading and the correction is dated under it rather than rewritten over it.
