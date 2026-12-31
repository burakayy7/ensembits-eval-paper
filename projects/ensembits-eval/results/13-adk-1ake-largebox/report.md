# Experiment 12b: apo AdK (1AKE) in a larger box, merged with experiment 12's 4AKE

Folder `13-adk-1ake-largebox`; everywhere in text this experiment is called **12b**. 4AKE_r1..r3 are experiment 12's frames (rhombic dodecahedron, 8.237 nm as built); 1AKE_r1..r3 are experiment 12b's, in a box sized for the OPEN state instead of the closed one (the edges actually measured are in `provenance`), with identical settings: amber14 ff14SB + TIP3P, 150 mM NaCl, 310 K LangevinMiddle 1/ps, PME, HBonds, 4 fs with hydrogen mass repartitioning, 160 ps restrained equilibration, 10 ps stride, 3 x 70 ns, OpenMM 8.6.1 CUDA mixed on one g6.xlarge.

Measured box edges: 1AKE built 9.0 nm, mean production lattice edge 1AKE_r1 8.898, 1AKE_r2 8.898, 1AKE_r3 8.898 nm (registered range 8.75 to 9.0 nm); 4AKE built 8.2373 nm, 8.09 nm in production.

Frames: not a platform ensemble (the frames came from a GPU instance on AWS, not from the platform's openmm.sample; their hashes are in data_frozen.json and data/13-adk-1ake-largebox/extract_report.json, and the 4AKE half's in experiment 12's data_frozen.json). Tokenizer: `bioemu_cath_misato_lam10` at the pinned commit (`model` in `scores.result.json`). Reproduction gate against experiment 09's stored AdK numbers: largest difference 0.0e+00 (limit 1e-06).

**AdK is the calibration protein.** It is reported on its own, apart from the four-protein blind macro, and nothing here enters that macro or its P = 10 reading. Where the two states merge, the Layer B numbers describe two ensembles that have become one; **that is physics of apo AdK in this force field and is not a tokenizer failure** (the 1AKE crystal is held closed by Ap5A, which is not in the system).

**Why this experiment exists.** Experiment 12 ran 1AKE in a 6.775 nm box (6.54 nm after NPT), and all three of its 1AKE replicas came within 0.25 to 0.63 nm of their own periodic image, under the 1.0 nm nonbonded cutoff from 4.97 to 15.13 ns on. Its reading "the apo closed state is not held beyond about 10 ns in this model" tested the box as much as the protein and **was withdrawn**. 1AKE is re-run here in a box sized for the open state, with every other setting of experiment 12's 4AKE runs unchanged; experiment 12's own 1AKE replicas are **not** part of this merge. The clearance rule below is registered this time, not post-hoc.

## Layer A: do the two states stay two states

The two crystals are 7.13 A apart over all 214 Calpha (G0 uses these) and 7.25 A apart over the 204 Calpha that C1, C2 and the drift labels use (five residues left out at each end, as in experiment 05). Rg 19.46 (4AKE) and 16.37 A (1AKE). Both halves of the merge use one and the same crystal reference (`load_arrays` refuses otherwise).

**G0** (frame 0 of production nearer its own crystal and within 2.0 A):

| replica | source | RMSD to 4AKE (A) | RMSD to 1AKE (A) | Rg (A) | G0 |
|---|---|---|---|---|---|
| 4AKE_r1 | exp12 | 0.66 | 7.15 | 19.41 | pass |
| 4AKE_r2 | exp12 | 0.63 | 7.17 | 19.54 | pass |
| 4AKE_r3 | exp12 | 0.71 | 7.15 | 19.51 | pass |
| 1AKE_r1 | 12b | 7.15 | 0.62 | 16.39 | pass |
| 1AKE_r2 | 12b | 7.21 | 0.56 | 16.41 | pass |
| 1AKE_r3 | 12b | 7.18 | 0.59 | 16.38 | pass |

**C1, C2, the drift labels and the clearance label, per horizon** (C1: every replica at least 90% of its frames nearer its own crystal; C2: between-state median RMSD at least 1.25 x within-state and at least half the crystal gap; labels: h = holds, c = crosses, m = mixed; the clearance label is the registered rule on the minimum over **all** saved frames of the window):

| horizon | C1 | C2 | between / within | between / crystal gap | 4AKE_r1 | 4AKE_r2 | 4AKE_r3 | 1AKE_r1 | 1AKE_r2 | 1AKE_r3 | states held | Layer B |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| H0.2 | yes | yes | 6.260 | 1.020 | h (1.00) | h (1.00) | h (1.00) | h (1.00) | h (1.00) | h (1.00) | 4AKE held, 1AKE held | clean |
| H10 | yes | yes | 2.654 | 0.978 | h (1.00) | h (1.00) | h (1.00) | h (1.00) | h (0.96) | h (1.00) | 4AKE held, 1AKE held | clean |
| H25 | no | yes | 1.918 | 0.823 | h (1.00) | h (1.00) | h (1.00) | m (0.57) | h (0.97) | h (1.00) | 4AKE held, 1AKE NOT held | clean |
| H70 | no | yes | 1.306 | 0.631 | h (1.00) | h (0.96) | h (1.00) | m (0.23) | c (0.49) | c (0.42) | 4AKE held, 1AKE NOT held | clean |
| B1 | yes | yes | 2.654 | 0.978 | h (1.00) | h (1.00) | h (1.00) | h (1.00) | h (0.96) | h (1.00) | 4AKE held, 1AKE held | clean |
| B2 | no | yes | 1.782 | 0.817 | h (1.00) | h (1.00) | h (1.00) | m (0.38) | h (1.00) | h (1.00) | 4AKE held, 1AKE NOT held | clean |
| B3 | no | yes | 1.442 | 0.649 | h (1.00) | h (1.00) | h (1.00) | c (0.10) | h (0.97) | m (0.81) | 4AKE held, 1AKE NOT held | clean |
| B4 | no | no | 1.189 | 0.530 | h (1.00) | h (1.00) | h (1.00) | c (0.00) | m (0.49) | c (0.09) | 4AKE held, 1AKE NOT held | clean |
| B5 | no | no | 1.119 | 0.518 | h (1.00) | m (0.75) | h (1.00) | c (0.00) | c (0.00) | c (0.02) | 4AKE NOT held, 1AKE NOT held | clean |
| B6 | no | yes | 1.276 | 0.530 | h (1.00) | h (1.00) | h (1.00) | c (0.03) | c (0.00) | c (0.00) | 4AKE held, 1AKE NOT held | clean |
| B7 | no | no | 1.222 | 0.583 | h (1.00) | h (1.00) | h (1.00) | m (0.12) | c (0.00) | c (0.00) | 4AKE held, 1AKE NOT held | clean |

In brackets: the share of the window's frames nearer the replica's own crystal. `!` = `contact_warning` (closest approach between 1.0 and 1.2 nm, scored and labelled), `X` = `incomplete` (a frame under the 1.0 nm cutoff, **not scored and not zero**), `?` = clearance not measured.

**R3** (completed, mean T within 310 +/- 2 K, nothing non-finite, mean box volume of 60-70 ns within 3% of 10-20 ns):

| replica | source | mean T (K) | volume change | R3 |
|---|---|---|---|---|
| 4AKE_r1 | exp12 | 311.01 | +0.01% | pass |
| 4AKE_r2 | exp12 | 311.04 | -0.02% | pass |
| 4AKE_r3 | exp12 | 311.03 | +0.00% | pass |
| 1AKE_r1 | 12b | 311.08 | -0.00% | pass |
| 1AKE_r2 | 12b | 311.04 | +0.04% | pass |
| 1AKE_r3 | 12b | 311.08 | +0.02% | pass |

The six mean temperatures run from 311.01 to 311.08 K, on average +1.05 K from the 310 K target. The cause is not isolated: both the half-step velocity reporting of `LangevinMiddleIntegrator` and the 4 fs step with hydrogen mass repartitioning are candidates, and experiment 12's 20 ps 2 fs check read the same offset, so the step alone does not account for it.


## Image clearance (registered)

Shortest distance between any protein heavy atom and any heavy atom of one of the 26 first-neighbour periodic images of the frame's own box, for **every** saved frame. Rule: at or above 1.2 nm `clean`; between 1.0 and 1.2 nm `contact_warning`, scored and labelled; below 1.0 nm (the nonbonded cutoff) the window is **`incomplete`** for Layer B. 4AKE's numbers are experiment 12's stored measurement of the same frames.

| replica | source | mean box edge (nm) | closest (nm) | at (ns) | first < 1.2 nm (ns) | first < 1.0 nm (ns) | share < 1.2 nm | share < 1.0 nm | H0.2 | H10 | H25 | H70 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4AKE_r1 | exp12 | 8.09 | 1.357 | 10.3 | - | - | 0% | 0% | 2.23 (clean) | 1.36 (clean) | 1.36 (clean) | 1.36 (clean) |
| 4AKE_r2 | exp12 | 8.09 | 1.229 | 19.67 | - | - | 0% | 0% | 2.43 (clean) | 1.58 (clean) | 1.23 (clean) | 1.23 (clean) |
| 4AKE_r3 | exp12 | 8.09 | 1.453 | 59.19 | - | - | 0% | 0% | 2.16 (clean) | 1.57 (clean) | 1.47 (clean) | 1.45 (clean) |
| 1AKE_r1 | 12b | 8.90 | 2.532 | 38.45 | - | - | 0% | 0% | 3.73 (clean) | 3.47 (clean) | 3.00 (clean) | 2.53 (clean) |
| 1AKE_r2 | 12b | 8.90 | 2.734 | 55.6 | - | - | 0% | 0% | 3.59 (clean) | 3.18 (clean) | 3.09 (clean) | 2.73 (clean) |
| 1AKE_r3 | 12b | 8.90 | 2.595 | 58.95 | - | - | 0% | 0% | 3.60 (clean) | 3.12 (clean) | 3.12 (clean) | 2.60 (clean) |

`-` means no frame of the run is below that distance. A share printed `incomplete` is one experiment 12's stored result does not hold; it is not a zero.


## Layer B at P = 10 (even): one table

Held-out score over the 36 triples, then the same-state floor (mean of the six same-state replica pairs, three per state), then the pair AUC. Distances are in each measure's own units, so read across a row and not down a column. `latent - flip` is the held-out difference with `multiframe.verdict` on the 36 per-triple gaps (`adds`: every gap above 0 and mean at least +0.05; `loses`: every gap below 0 and mean at most -0.05; otherwise `reflects`). A column headed `incomplete` is a window the clearance rule did not let through.

**held-out score (36 triples)**

| measure | exp 05 (0.2 ns implicit) | H0.2 | H10 | H25 | H70 |
|---|---|---|---|---|---|
| level-0 flip (L0) | 0.584 | 0.629 | 0.569 | 0.550 | 0.520 |
| latent | 0.753 | 0.822 | 0.723 | 0.684 | 0.611 |
| latent - flip (verdict) | adds (+0.168) | adds (+0.192) | reflects (+0.154) | reflects (+0.134) | reflects (+0.091) |
| z_pool | 0.772 | 0.846 | 0.744 | 0.707 | 0.638 |
| 16-NN Jaccard | 0.782 | 0.862 | 0.736 | 0.673 | 0.621 |
| descriptor | 0.751 | 0.872 | 0.728 | 0.667 | 0.617 |
| c0 | 0.631 | 0.674 | 0.598 | 0.567 | 0.530 |
| c0 + c1 + c2 | 0.680 | 0.746 | 0.639 | 0.620 | 0.571 |
| L0 + L1 + L2 flip | 0.515 | 0.538 | 0.525 | 0.520 | 0.513 |

**same-state floor**

| measure | exp 05 (0.2 ns implicit) | H0.2 | H10 | H25 | H70 |
|---|---|---|---|---|---|
| level-0 flip (L0) | 0.471 | 0.381 | 0.431 | 0.431 | 0.428 |
| latent | 2.814 | 2.382 | 2.632 | 2.671 | 2.585 |
| z_pool | 1.969 | 1.644 | 1.885 | 1.939 | 1.870 |
| 16-NN Jaccard | 0.121 | 0.077 | 0.110 | 0.115 | 0.111 |
| descriptor | 7.185 | 6.486 | 6.945 | 7.020 | 7.069 |
| c0 | 2.153 | 1.695 | 1.965 | 2.036 | 1.944 |
| c0 + c1 + c2 | 3.066 | 2.635 | 2.892 | 2.969 | 2.864 |
| L0 + L1 + L2 flip | 0.935 | 0.879 | 0.903 | 0.921 | 0.915 |

**pair AUC**

| measure | exp 05 (0.2 ns implicit) | H0.2 | H10 | H25 | H70 |
|---|---|---|---|---|---|
| level-0 flip (L0) | 1.00 | 1.00 | 0.98 | 0.96 | 0.81 |
| latent | 1.00 | 1.00 | 1.00 | 0.96 | 0.83 |
| z_pool | 1.00 | 1.00 | 1.00 | 1.00 | 0.93 |
| 16-NN Jaccard | 1.00 | 1.00 | 0.94 | 0.83 | 0.94 |
| descriptor | 1.00 | 1.00 | 0.96 | 0.83 | 0.83 |
| c0 | 1.00 | 1.00 | 1.00 | 0.93 | 0.70 |
| c0 + c1 + c2 | 1.00 | 1.00 | 1.00 | 0.93 | 0.83 |
| L0 + L1 + L2 flip | 0.94 | 1.00 | 0.96 | 0.80 | 0.83 |

Every cell of this table, and the same table at P = 1, is in `compact_p10.csv` (30 rows) at full precision.


## Appendix: P = 1 and P = 5, and the seven 10 ns blocks

### P1 (even)

| horizon | states | clearance | flip floor open / closed / mean | flip between | flip pair AUC | latent floor mean | held-out latent / flip | latent vs flip | chance |
|---|---|---|---|---|---|---|---|---|---|
| *exp 05 (0.2 ns implicit)* | both held (exp 05) | implicit, no box | 0.593 / 0.653 / 0.623 | 0.701 | - | 3.973 | 0.620 / 0.539 | adds (+0.080) | - |
| H0.2 | both held | clean | 0.525 / 0.520 / 0.523 | 0.675 | 1.00 | 3.199 | 0.735 / 0.576 | adds (+0.158) | 0.997 |
| H10 | both held | clean | 0.598 / 0.645 / 0.621 | 0.670 | 0.83 | 4.010 | 0.571 / 0.524 | reflects (+0.047) | 0.997 |
| H25 | **4AKE held, 1AKE NOT held (mixed)** | clean | 0.598 / 0.648 / 0.623 | 0.652 | 0.71 | 4.048 | 0.559 / 0.515 | reflects (+0.045) | 0.997 |
| H70 | **4AKE held, 1AKE NOT held (mixed)** | clean | 0.656 / 0.634 / 0.645 | 0.630 | 0.40 | 4.153 | 0.494 / 0.493 | reflects (+0.002) | 0.997 |

### P5 (even)

| horizon | states | clearance | flip floor open / closed / mean | flip between | flip pair AUC | latent floor mean | held-out latent / flip | latent vs flip | chance |
|---|---|---|---|---|---|---|---|---|---|
| *exp 05 (0.2 ns implicit)* | both held (exp 05) | implicit, no box | 0.431 / 0.522 / 0.477 | 0.644 | - | 2.952 | 0.727 / 0.584 | adds (+0.143) | - |
| H0.2 | both held | clean | 0.442 / 0.456 / 0.449 | 0.654 | 1.00 | 2.586 | 0.811 / 0.602 | adds (+0.209) | 0.997 |
| H10 | both held | clean | 0.427 / 0.514 / 0.470 | 0.586 | 1.00 | 2.771 | 0.699 / 0.558 | reflects (+0.141) | 0.997 |
| H25 | **4AKE held, 1AKE NOT held (mixed)** | clean | 0.450 / 0.495 / 0.473 | 0.538 | 0.94 | 2.861 | 0.642 / 0.533 | reflects (+0.109) | 0.996 |
| H70 | **4AKE held, 1AKE NOT held (mixed)** | clean | 0.475 / 0.445 / 0.460 | 0.500 | 0.75 | 2.716 | 0.595 / 0.520 | reflects (+0.075) | 0.996 |

### The P = 1 floor in seven 10 ns blocks (single middle frame per replica; level-0 `flip`)

| block | clearance | 4AKE floor | 1AKE floor | labels (4AKE r1-3 / 1AKE r1-3) |
|---|---|---|---|---|
| B1 | clean | 0.598 | 0.645 | hhh / hhh |
| B2 | clean | 0.611 | 0.631 | hhh / mhh |
| B3 | clean | 0.614 | 0.670 | hhh / chm |
| B4 | clean | 0.656 | 0.634 | hhh / cmc |
| B5 | clean | 0.657 | 0.625 | hmh / ccc |
| B6 | clean | 0.643 | 0.607 | hhh / ccc |
| B7 | clean | 0.621 | 0.615 | hhh / mcc |

Each block value is the mean of three same-state pairs, so it is noisy; read it as a description. 4AKE's seven values lie between 0.598 and 0.657, 1AKE's between 0.607 and 0.670. The rank correlation with the block number is +0.68 (4AKE) and -0.79 (1AKE), against a limit of 0.786 for seven points (prediction 8).


## The predictions, scored (nine rows; prediction 3 is in two parts)

Confidences and wording from `predictions_registered.json`. A row flagged `observed in experiment 12` was already settled by the 4AKE half, which is experiment 12's own frames; it is in the ledger for completeness and is not evidence from this run.

| # | prediction | confidence | known before this run | observed |
|---|---|---|---|---|
| 1_G0_all_six | G0 passes for all six replicas of the merged set: frame 0 of production is nearer its own crystal than the other and within 2.0 A of it. | 95% | no | **true** |
| 2_all_4AKE_hold_at_H70 | All three 4AKE replicas are labelled `holds` at H70. | not registered | **observed in experiment 12** | **true** |
| 3a_all_1AKE_hold_at_H70 | All three 1AKE replicas are labelled `holds` at H70 in the larger box. | 25% | no | **false** |
| 3b_at_least_one_1AKE_crosses_at_H70 | At least one 1AKE replica is labelled `crosses` at H70 in the larger box. | 50% | no | **true** |
| 4_H0.2_all_hold_and_C2 | At H0.2 all six replicas of the merged set are labelled `holds` and C2 passes. | 95% | no | **true** |
| 5_flip_floor_H0.2_P10_below_0.471 | The level-0 `flip` same-state floor at H0.2, P = 10 even, averaged over the two states, is lower than experiment 05's implicit-solvent value for AdK ( | 90% | no | **true** |
| 6_floor_H70_above_H0.2_for_states_holding_both | The same floor at H70 is higher than at H0.2 for each state that is held at both horizons (a state is held when all three of its replicas are labelled | 85% | no | **true** |
| 7_latent_adds_over_flip_at_H0.2_P10 | At H0.2, P = 10 even, the held-out verdict of `latent` against `flip` over the 36 triples is `adds` (`multiframe.verdict`: every per-triple gap above  | 85% | no | **true** |
| 8_P1_floor_no_trend | For a state whose three replicas are labelled `holds` in each of B1..B7, the seven block values of the level-0 `flip` same-state floor at P = 1 have a | 55% | no | **not evaluable: no state holds in every block** |

## How to read this (limits)

* **AdK is the calibration protein**, not an unseen one: nothing here enters the blind macro or its P = 10 reading, and it is reported apart from the four-protein macro.
* **The merged set is two runs.** 4AKE_r1-r3 are experiment 12's frames in its 8.24 nm box; 1AKE_r1-r3 are 12b's, in a box of 9.00 nm as built (about 8.90 nm in production). Every simulation setting other than the box is identical, and the box is the one thing this experiment changes, so the two halves are the same question. They are still two runs on two days, and a difference between the states carries that.
* **The comparison with experiment 05 is across a settings change** (solvent, time step, thermostat, barostat, box) and is described, not subtracted into a verdict about the tokenizer. The frame spacing at H0.2 is **not** one of the differences: `backbone.choose_frames(n, 10, "even")` spreads over the whole window, so it picks frames 0, 2, 4, 6, 8, 11, 13, 15, 17, 19 here (10 to 200 ps, mean gap 21.1 ps) and 0, 22, ... 198 ps in experiment 05 (22.0 ps).
* **Where a state is not held**, the Layer B numbers are labelled mixed: a between-state distance that falls to the same-state floor there is what two states that have merged would give. It is physics of apo AdK without Ap5A, **not a tokenizer failure**.
* **A window the clearance rule marks `incomplete` has no Layer B number at all** -- not a zero, not a pass. The rule is registered in README.md and applied by `run.py score` before anything is scored.
* **One solvated start per state**, three replicas that differ by velocities and thermostat noise; 70 ns samples neither the whole open-closed transition nor an equilibrium; the closed state is **apo** (Ap5A, which holds 1AKE closed in the crystal, is not here); TIP3P and ff14SB.
* **The 7.13 A against 7.25 A of the crystals**: 7.13 A is over all 214 Calpha (G0 uses it) and 7.25 A over the 204 left after five residues at each end are dropped, which is what C1, C2, the drift labels and experiment 05's Table 10 use.
