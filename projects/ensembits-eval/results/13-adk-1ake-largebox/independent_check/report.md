# Experiment 12b (`13-adk-1ake-largebox`): independent re-derivation of the physical statistics

Everything below was computed by code written for this audit (`lib13b.py`, `s01`..`s09`), from the raw per-segment DCDs and the input PDBs, and written to `mine.json` / `mine.md` **before** any stored result was opened. No molecular dynamics was run: numpy / scipy / mdtraj geometry only.

* my numbers: `mine.json`, `mine.md`, `frames_<replica>.npz` (per-frame arrays), `refs.json`
* row-by-row comparison: `comparison.json` (1419 comparisons, 18 outside tolerance)
* the diagnosis of the 4AKE clearance rows: `xtc_diagnosis.json`
* the data's own health: `sanity.json`

## Verdict

**No disagreement on any registered statistic.** Every boolean, every label, every count and every frame-choice set is identical, and every floating-point value registered by the pre-registration agrees inside the required tolerance (1e-3 A, 1e-3 nm, 1e-4 relative on ratios). 18 of the 1419 row-by-row comparisons fell outside tolerance; all of them are accounted for below and none changes a boolean, a label, a count or a verdict.

| class | rows | largest difference | diagnosis |
|---|---|---|---|
| 4AKE window clearance minima | 11 | 0.0011 nm | the stored 4AKE half is experiment 12's measurement on the **packaged XTC** (0.001 nm coordinate grid); mine is on the raw DCD. Measuring the XTC myself reproduces all 33 stored 4AKE replica-window figures exactly. A legitimate difference of source file, registered in the README. |
| R3 volume-window means | 6 | 0.0022 nm3 | window-end ambiguity in registered reading 4. Under `t > 10 ns` / `t > 60 ns` (frames 1000..1999, 6000..6999) my means equal the stored ones **exactly** (difference 0 to all printed digits, 36 of 36 rows). My first reading included the frame at exactly 10,000 / 60,000 ps. |
| `first_frame_nearer_other_crystal_ns`, 1AKE_r3 | 1 | 10 ps | that field is computed on all 214 Ca, not the trimmed 204. On all 214 I also get 25.85 ns. Not a registered statistic. |

## 1. Structure of the arrays

| replica | frames | residues | segments dcd / tsv | t first / last (ps) | t = (i+1)x10 ps | box in every frame | box constant inside a segment |
|---|---|---|---|---|---|---|---|
| 4AKE_r1 | 7000 | 214 | 70 / 70 | 10 / 70000 | True | True | [False] |
| 4AKE_r2 | 7000 | 214 | 70 / 70 | 10 / 70000 | True | True | [False] |
| 4AKE_r3 | 7000 | 214 | 70 / 70 | 10 / 70000 | True | True | [False] |
| 1AKE_r1 | 7000 | 214 | 70 / 70 | 10 / 70000 | True | True | [False] |
| 1AKE_r2 | 7000 | 214 | 70 / 70 | 10 / 70000 | True | True | [False] |
| 1AKE_r3 | 7000 | 214 | 70 / 70 | 10 / 70000 | True | True | [False] |

All six: 7,000 frames of 214 residues (3,341 atoms, 1,656 heavy, 214 CA), 70 segments of 100 frames concatenated in sorted name order, frame *i* at (*i*+1)x10 ps exactly, a triclinic box in every frame which changes frame to frame (NPT). The crystal references I built from `data/inputs/4ake.pdb` and `data/inputs/1ake.pdb` (chain A, ATOM records, MET1..GLY214, no insertion code, no missing backbone atom, AP5/HOH are HETATM and never read) match the stored `systems/references.npz` to 2.4e-6 A, and experiment 12's and 12b's `references.npz` are byte-identical.

| quantity | mine | stored | difference |
|---|---|---|---|
| crystal-crystal Ca RMSD, all 214 (A) | 7.130700153 | 7.130700223 | 7.0e-08 |
| crystal-crystal Ca RMSD, trimmed 204 (A) | 7.249823579 | 7.249823650 | 7.0e-08 |
| crystal Ca Rg 4AKE (A) | 19.456614826 | 19.456614870 | 4.5e-08 |
| crystal Ca Rg 1AKE (A) | 16.372704477 | 16.372704372 | 1.0e-07 |

## 2. G0 (frame0.pdb, all 214 Ca, limit 2.0 A)

| replica | to own crystal (A) mine / stored | to other (A) mine / stored | Rg (A) mine / stored | nearer own | within 2.0 A | G0 |
|---|---|---|---|---|---|---|
| 4AKE_r1 | 0.662714 / 0.662714 | 7.153188 / 7.153188 | 19.412756 / 19.412756 | True / True | True / True | True / True |
| 4AKE_r2 | 0.630036 / 0.630036 | 7.171597 / 7.171597 | 19.539130 / 19.539130 | True / True | True / True | True / True |
| 4AKE_r3 | 0.714147 / 0.714146 | 7.152234 / 7.152234 | 19.514806 / 19.514806 | True / True | True / True | True / True |
| 1AKE_r1 | 0.616967 / 0.616967 | 7.145474 / 7.145474 | 16.391448 / 16.391448 | True / True | True / True | True / True |
| 1AKE_r2 | 0.560962 / 0.560961 | 7.207714 / 7.207714 | 16.407530 / 16.407530 | True / True | True / True | True / True |
| 1AKE_r3 | 0.585761 / 0.585761 | 7.184030 / 7.184030 | 16.379509 / 16.379509 | True / True | True / True | True / True |

G0 passes for all six, mine and stored alike (worst difference 1.1e-7 A). `g0.csv`'s 3-decimal copies agree with mine at that precision.

## 3. The runner's `seg_*.tsv` against my own per-frame values

| replica | worst rmsd_4ake (A) | worst rmsd_1ake (A) | worst rg_ca (A) | worst volume (nm3, relative) |
|---|---|---|---|---|
| 4AKE_r1 | 5.015e-05 | 5.023e-05 | 5.033e-05 | 6.58e-04 (1.8e-06) |
| 4AKE_r2 | 5.011e-05 | 5.018e-05 | 5.037e-05 | 6.50e-04 (1.7e-06) |
| 4AKE_r3 | 5.003e-05 | 5.023e-05 | 5.036e-05 | 6.55e-04 (1.8e-06) |
| 1AKE_r1 | 5.020e-05 | 5.029e-05 | 5.041e-05 | 7.03e-04 (1.4e-06) |
| 1AKE_r2 | 5.006e-05 | 5.034e-05 | 5.068e-05 | 6.89e-04 (1.4e-06) |
| 1AKE_r3 | 5.029e-05 | 5.023e-05 | 5.065e-05 | 6.83e-04 (1.4e-06) |

Worst over all 42,000 frames: **5.07e-5 A**, which is exactly the half-unit of the TSV's four decimals, so the runner's table and my recomputation agree to the last digit the file carries. Atom set and alignment: all 214 Ca, one Kabsch superposition on those same 214 Ca (the README's "after superposition on all 214 Ca"); Rg is the unweighted Ca radius of gyration. The pipeline's own figure for the same check, `table_vs_backbones_worst_rmsd_difference_A` = 5.039885e-05, matches mine (5.034040e-05).

`traces_1ns.csv` (420 rows): every stored per-nanosecond mean equals the mean of my own 100 frames of that nanosecond to 5.6e-5 (its own 4-decimal rounding); T_K to 1.1e-13.

## 4. C1, C2 and the labels, per window: mine, then stored

| window | C1 | C2 | between (A) | within (A) | ratio | between/start | labels 4AKE_r1 4AKE_r2 4AKE_r3 1AKE_r1 1AKE_r2 1AKE_r3 |
|---|---|---|---|---|---|---|---|
| H0.2 | True / True | True / True | 7.393501 / 7.393501 | 1.181121 / 1.181121 | 6.259734 / 6.259734 | 1.019818 / 1.019818 | hol hol hol hol hol hol |
| H10 | True / True | True / True | 7.093187 / 7.093187 | 2.673065 / 2.673065 | 2.653578 / 2.653578 | 0.978394 / 0.978394 | hol hol hol hol hol hol |
| H25 | False / False | True / True | 5.968714 / 5.968714 | 3.112639 / 3.112639 | 1.917573 / 1.917573 | 0.823291 / 0.823291 | hol hol hol mix hol hol |
| H70 | False / False | True / True | 4.575253 / 4.575253 | 3.504370 / 3.504370 | 1.305585 / 1.305585 | 0.631085 / 0.631085 | hol hol hol mix cro cro |
| B1 | True / True | True / True | 7.093187 / 7.093187 | 2.673065 / 2.673065 | 2.653578 / 2.653578 | 0.978394 / 0.978394 | hol hol hol hol hol hol |
| B2 | False / False | True / True | 5.920037 / 5.920037 | 3.321714 / 3.321714 | 1.782224 / 1.782224 | 0.816577 / 0.816577 | hol hol hol mix hol hol |
| B3 | False / False | True / True | 4.704225 / 4.704225 | 3.261462 / 3.261462 | 1.442367 / 1.442367 | 0.648874 / 0.648874 | hol hol hol cro hol mix |
| B4 | False / False | False / False | 3.839322 / 3.839322 | 3.230350 / 3.230350 | 1.188516 / 1.188516 | 0.529575 / 0.529575 | hol hol hol cro mix cro |
| B5 | False / False | False / False | 3.758995 / 3.758995 | 3.360312 / 3.360312 | 1.118645 / 1.118645 | 0.518495 / 0.518495 | hol mix hol cro cro cro |
| B6 | False / False | True / True | 3.845092 / 3.845092 | 3.013184 / 3.013184 | 1.276089 / 1.276089 | 0.530370 / 0.530370 | hol hol hol cro cro cro |
| B7 | False / False | False / False | 4.223453 / 4.223453 | 3.455197 / 3.455197 | 1.222348 / 1.222348 | 0.582559 / 0.582559 | hol hol hol mix cro cro |

Every label is identical to the stored one in all 66 replica-windows, every `closer_to_own_start` and `tail_closer_to_other` to 1e-9, every median to 1e-3 A and every ratio to 1e-4 relative. The frames picked for C2 are the same in both (at H0.2: 0, 2, 4, 6, 8, 11, 13, 15, 17, 19, the README's reading 1).

Share of frames nearer its own crystal (trimmed 204 Ca), mine:

| window | 4AKE_r1 | 4AKE_r2 | 4AKE_r3 | 1AKE_r1 | 1AKE_r2 | 1AKE_r3 |
|---|---|---|---|---|---|---|
| H0.2 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| H10 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.9560 | 1.0000 |
| H25 | 1.0000 | 1.0000 | 1.0000 | 0.5668 | 0.9724 | 1.0000 |
| H70 | 1.0000 | 0.9637 | 1.0000 | 0.2324 | 0.4889 | 0.4186 |
| B1 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.9560 | 1.0000 |
| B2 | 1.0000 | 1.0000 | 1.0000 | 0.3790 | 1.0000 | 1.0000 |
| B3 | 1.0000 | 1.0000 | 1.0000 | 0.0980 | 0.9720 | 0.8140 |
| B4 | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 0.4940 | 0.0920 |
| B5 | 1.0000 | 0.7490 | 1.0000 | 0.0020 | 0.0000 | 0.0240 |
| B6 | 1.0000 | 0.9970 | 1.0000 | 0.0280 | 0.0000 | 0.0000 |
| B7 | 1.0000 | 1.0000 | 1.0000 | 0.1200 | 0.0000 | 0.0000 |

## 5. Image clearance, all 7,000 saved frames of all six replicas

Exact minimum heavy-atom distance between the protein and any periodic image of itself, from each frame's own box vectors, with a KD-tree over all 1,656 heavy atoms. Lattice: every non-zero n1 a + n2 b + n3 c with |ni| <= 2 (124 shifts, 62 after the +/- symmetry, which is exact because min over (i,j) of |ri - rj - L| is the same set of distances for L and -L). Shifts are taken shortest first and the search stops when |L| - D <= best is impossible, D being 2 x the largest distance from the centroid, an upper bound on the set's own diameter. In practice only the 6 shortest (|L| = d, the 12 nearest images) are ever needed: the next shell is at |L| = d sqrt(2) (12.58 nm here, 11.44 nm for 4AKE), so |L| - D stays above 2.5 nm everywhere. **Nothing outside |ni| <= 2 can matter either**: |L|^2 = d^2[(n1 + n3/2)^2 + (n2 + n3/2)^2 + n3^2/2], so any shift with some |ni| >= 3 has |L| >= 2d >= 16.1 nm, and |L| - D >= 7.3 nm. As a check the pruning was switched off on 200 frames per replica (1,200 frames, every 35th): **exactly identical, difference 0.0**.

| replica | min (nm) | frame | t (ns) | n < 1.2 nm | n < 1.0 nm | H0.2 | H10 | H25 | H70 | label | stored min |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 4AKE_r1 | **1.357265** | 1029 | 10.30 | 0 | 0 | 2.2254 | 1.3610 | 1.3573 | 1.3573 | clean | 1.357 |
| 4AKE_r2 | **1.229306** | 1966 | 19.67 | 0 | 0 | 2.4329 | 1.5771 | 1.2293 | 1.2293 | clean | 1.229 |
| 4AKE_r3 | **1.453599** | 5918 | 59.19 | 0 | 0 | 2.1569 | 1.5710 | 1.4686 | 1.4536 | clean | 1.453 |
| 1AKE_r1 | **2.531512** | 3844 | 38.45 | 0 | 0 | 3.7245 | 3.4695 | 2.9979 | 2.5315 | clean | 2.532 |
| 1AKE_r2 | **2.734061** | 5559 | 55.60 | 0 | 0 | 3.5904 | 3.1779 | 3.0913 | 2.7341 | clean | 2.734 |
| 1AKE_r3 | **2.594999** | 5894 | 58.95 | 0 | 0 | 3.5948 | 3.1214 | 3.1214 | 2.5950 | clean | 2.595 |

**Zero frames below 1.2 nm and zero below 1.0 nm in every window of every replica**, blocks B1..B7 included, so all 66 replica-windows are `clean` -- identical to the stored labels. The three 12b replicas clear the line by more than a nanometre (2.53, 2.73, 2.59 nm against 1.2 nm); experiment 12's small-box 1AKE replicas, which reached 0.25 nm, are not in this merge. **The 4AKE half is still clean**: 1.357 / 1.229 / 1.454 nm, never within 1.2 nm, the tightest being 4AKE_r2 at 19.67 ns with 0.029 nm to spare.

Per-window minima, mine (nm):

| replica | H0.2 | H10 | H25 | H70 | B1 | B2 | B3 | B4 | B5 | B6 | B7 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 4AKE_r1 | 2.2254 | 1.3610 | 1.3573 | 1.3573 | 1.3610 | 1.3573 | 1.6202 | 1.5603 | 1.6208 | 1.7566 | 1.8894 |
| 4AKE_r2 | 2.4329 | 1.5771 | 1.2293 | 1.2293 | 1.5771 | 1.2293 | 1.4758 | 1.4190 | 1.6449 | 1.3261 | 1.3974 |
| 4AKE_r3 | 2.1569 | 1.5710 | 1.4686 | 1.4536 | 1.5710 | 1.5797 | 1.4686 | 1.6840 | 1.6279 | 1.4536 | 1.5465 |
| 1AKE_r1 | 3.7245 | 3.4695 | 2.9979 | 2.5315 | 3.4695 | 3.0921 | 2.7983 | 2.5315 | 2.6357 | 3.0456 | 3.1750 |
| 1AKE_r2 | 3.5904 | 3.1779 | 3.0913 | 2.7341 | 3.1779 | 3.0913 | 3.4019 | 3.1718 | 2.8172 | 2.7341 | 2.8281 |
| 1AKE_r3 | 3.5948 | 3.1214 | 3.1214 | 2.5950 | 3.1214 | 3.1694 | 3.3717 | 2.9835 | 3.0754 | 2.5950 | 3.0400 |

### Why the 4AKE rows differ: that half was measured on a lossy file

12b takes the 4AKE clearance from experiment 12's stored `image_check.result.json`, as its README registers. That file says its atom set was "protein heavy atoms, **dataset XTC** (no solvent), whole molecules as written". The XTC format stores coordinates on a 0.001 nm grid (measured: the coordinate spacing in those files is 0.0009999871 nm). Re-measuring the same windows on `data/12-adk-explicit-validation/dataset/4AKE_r*.xtc` with my own code reproduces **every one of experiment 12's 4AKE figures exactly at three decimals**, while the raw DCD gives numbers 4e-5 to 1.1e-3 nm away:

| replica | windows checked | all match the stored value from the XTC | worst abs(DCD - XTC) (nm) |
|---|---|---|---|
| 4AKE_r1 | 9 | True | 0.000960 |
| 4AKE_r2 | 9 | True | 0.000698 |
| 4AKE_r3 | 9 | True | 0.001114 |

(B1 is the same frame range as H10 and the remaining blocks hold the same minimum as a window already in the table, so all 33 stored 4AKE replica-window figures are covered.) Neither measurement is wrong: the stored one is the registered source, mine is 1,000 times finer. It is worth writing down that the 4AKE half's clearance therefore carries +/-0.001 nm of file precision, which is 3% of 4AKE_r2's 0.029 nm margin over the clean line and changes no label. 12b's own `clearance.result.json` records `verified_against_124_shifts: false`; this audit has now done that check (1,200 frames, exact agreement).

The runner's live monitor is an independent third measurement of the 12b half: its 700 production samples per replica agree with my per-frame values to 5.1e-5 nm (its own 4 decimals), and its per-replica minima (2.7755 / 2.7341 / 2.8137 nm) are above mine, as they must be -- it looks at one frame in ten.

## 6. R3

| replica | frames | mean T (K) mine / stored | T ok | vol 10-20 ns | vol 60-70 ns | change | vol ok | finite | R3 |
|---|---|---|---|---|---|---|---|---|---|
| 4AKE_r1 | 7000 | 311.01140857143 / 311.01140857143 | True | 374.449219 | 374.480843 | 8.445e-05 | True | True | PASS |
| 4AKE_r2 | 7000 | 311.03976571429 / 311.03976571429 | True | 374.466147 | 374.403511 | -1.673e-04 | True | True | PASS |
| 4AKE_r3 | 7000 | 311.02565285714 / 311.02565285714 | True | 374.506655 | 374.518955 | 3.284e-05 | True | True | PASS |
| 1AKE_r1 | 7000 | 311.07925857143 / 311.07925857143 | True | 498.139792 | 498.125554 | -2.858e-05 | True | True | PASS |
| 1AKE_r2 | 7000 | 311.04204571429 / 311.04204571429 | True | 498.032885 | 498.207678 | 3.510e-04 | True | True | PASS |
| 1AKE_r3 | 7000 | 311.07826428571 / 311.07826428571 | True | 498.097671 | 498.213866 | 2.333e-04 | True | True | PASS |

Mean temperatures are identical to the last digit (311.011 to 311.079 K, +0.33% of 310 K, inside the registered 310 +/- 2 K and the offset the README discloses). Volume drift is 3e-5 to 3.5e-4, three orders under the 3% limit, and the volume columns agree **exactly** under the `t > 10 ns` / `t > 60 ns` reading of the window ends. `volume_full_range_over_mean_10_70ns` matches to 1e-6 (0.0154 to 0.0197). R3 passes for all six, mine and stored alike. Nothing non-finite anywhere in 42,000 frames.

Temperature from the extras' kinetic energy, T = 2 KE / (dof R) with dof = 100,345 and R = 0.00831446261815324 kJ/mol/K (12b only; experiment 12 saved no `extra_*.npz`):

| replica | mean T from KE (K) | mean T from tsv (K) | difference (K) | worst per frame (K) |
|---|---|---|---|---|
| 4AKE_r1 | no `extra_*.npz` (experiment 12) | | | |
| 4AKE_r2 | no `extra_*.npz` (experiment 12) | | | |
| 4AKE_r3 | no `extra_*.npz` (experiment 12) | | | |
| 1AKE_r1 | 311.079214 | 311.079259 | -0.000045 | 0.0050 |
| 1AKE_r2 | 311.042048 | 311.042046 | 0.000003 | 0.0050 |
| 1AKE_r3 | 311.078224 | 311.078264 | -0.000041 | 0.0050 |

The two routes differ by at most 0.005 K per frame -- the TSV's own two decimals -- and by 4e-5 K in the mean, so the reported temperature *is* 2 KE / (dof R) on the saved half-step kinetic energy with 100,345 degrees of freedom, and the +0.3% offset is not a reporting artefact of the TSV column.

## 7. Box

| replica | mean production edge (nm) mine / stored | min | max | inside (8.75, 9.00) |
|---|---|---|---|---|
| 4AKE_r1 | 8.090473455 / 8.09 | 8.064922 | 8.115626 | n/a (exp12) |
| 4AKE_r2 | 8.090791924 / 8.09 | 8.062918 | 8.116102 | n/a (exp12) |
| 4AKE_r3 | 8.090816795 / 8.09 | 8.066638 | 8.118837 | n/a (exp12) |
| 1AKE_r1 | 8.897948210 / 8.897948265075684 | 8.874845 | 8.921494 | True |
| 1AKE_r2 | 8.897856892 / 8.897856712341309 | 8.874827 | 8.922158 | True |
| 1AKE_r3 | 8.898089868 / 8.898089408874512 | 8.873178 | 8.923218 | True |

The three 12b replicas equilibrated to 8.8979 / 8.8979 / 8.8981 nm, inside the registered range (8.75, 9.00) nm and 0.0015 to 0.0018 nm (0.02%) above the 8.8963 nm the local equilibration predicted; the box gate's floor of 8.75 nm is 1.65% below what was measured. Per-frame NPT spread is 8.873 to 8.923 nm. The 4AKE half sits at 8.0905 nm, as experiment 12 recorded.

## 8. The data itself

| replica | consecutive Ca (nm) min / median / max | frames with a Ca step > 1 nm | non-finite | identical consecutive frames | RMSD step (A) median inside / at a segment join | max box step (nm) | T range (K) |
|---|---|---|---|---|---|---|---|
| 4AKE_r1 | 0.283 / 0.386 / 0.413 | 0 | 0 | 0 | 0.1045 / 0.0975 | 0.0380 | 305.17 - 316.43 |
| 4AKE_r2 | 0.281 / 0.386 / 0.413 | 0 | 0 | 0 | 0.1092 / 0.1109 | 0.0371 | 303.65 - 316.67 |
| 4AKE_r3 | 0.279 / 0.386 / 0.413 | 0 | 0 | 0 | 0.0936 / 0.0856 | 0.0391 | 305.59 - 316.89 |
| 1AKE_r1 | 0.282 / 0.386 / 0.414 | 0 | 0 | 0 | 0.1038 / 0.1162 | 0.0319 | 305.18 - 316.48 |
| 1AKE_r2 | 0.281 / 0.386 / 0.415 | 0 | 0 | 0 | 0.0999 / 0.0648 | 0.0323 | 306.22 - 315.86 |
| 1AKE_r3 | 0.281 / 0.386 / 0.415 | 0 | 0 | 0 | 0.0933 / 0.0961 | 0.0351 | 305.97 - 315.93 |

Nothing looks wrong. Consecutive Ca-Ca distances run 0.281 to 0.415 nm with a median of 0.386 nm (the trans value; the 0.28 nm tail is the cis-peptide residues), never above 1.0 nm, so no protein is split across a periodic boundary and the clearance is measured on whole molecules -- the condition the runner's own monitor refuses to measure without. No NaN or infinity in any array. The RMSD step across a segment join is the same size as inside a segment (medians 0.065-0.116 A against 0.093-0.109 A) and no two consecutive frames are identical (the smallest frame-to-frame change of any coordinate is 1.04 A), so the 70 segments concatenate into one continuous 70 ns trajectory with no repeated, missing or re-run frame. Box edges move by at most 0.039 nm between frames, 0.028 nm of that at a join, which is ordinary Monte-Carlo barostat noise and not a restart jump. Potential energies stay in a 5,000-7,000 kJ/mol band with no step larger than 5,800 kJ/mol (0.9% of the total), and per-frame temperatures stay inside 303.6 to 316.9 K.

## 9. Ambiguities in the registered definitions, and how they were settled

1. **R3's volume windows.** Reading 4 says "the mean volume of 60 to 70 ns within 3% of the mean volume of 10 to 20 ns" without saying whether the frame at exactly 10,000 / 60,000 ps belongs to the window. Both were computed. Including it moves the means by 1-2e-3 nm3; excluding it reproduces the stored numbers exactly. Either way the drift is 3e-5 to 3.5e-4 against a 3% limit, so `volume_ok` is true in both readings.
2. **How many frames C2 compares.** The README names STAY_OWN, STAY_GAP, STAY_START and STAY_TRIM but not `frames_between`. I used experiment 05's own default of 10 evenly spaced frames per replica (`multiframe.stay_apart`, which the README names as the rule), giving 900 cross and 600 within distances per window; that reproduces the stored medians to 1e-3 A, so the pipeline reads it the same way. A different `frames_between` would move both medians.
3. **`crosses` and `holds` cannot both be true**, so their order of evaluation does not matter: 90% of a window nearer its own crystal and 90% of its last 1,000 frames nearer the other are arithmetically incompatible at every window here. I checked rather than assumed.
4. **`first_frame_nearer_other_crystal_ns`** is not covered by reading 3 (which assigns the trimmed 204 Ca to C1, C2 and the drift labels). The stored field uses all 214 Ca; on the trimmed set 1AKE_r3's first crossing is one frame later (25.86 against 25.85 ns). It is a descriptive field, not a gate.

## 10. What this audit did not check

Layer B / Ensembits scores (not asked for and not computed), the freeze hashes, `extract_report.json`, the cost plan, anything on AWS, and the three 1AKE replicas of experiment 12 (not part of this merge). The velocities and forces in `extra_*.npz` were used only for the kinetic-energy temperature cross-check; `full_*.dcd` and `full_*.npz` were not opened.

