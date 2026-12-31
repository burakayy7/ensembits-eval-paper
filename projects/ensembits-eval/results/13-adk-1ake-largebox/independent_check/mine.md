# 12b, re-derived independently from the DCD segments (no stored result read yet)

Crystal references built by me from `data/inputs/4ake.pdb` and `data/inputs/1ake.pdb`,
chain A, ATOM records, residues 1-214 (MET1..GLY214), no insertion code, no missing
backbone atom. Crystal-crystal Ca RMSD all 214 = 7.130700 A; trimmed 204 = 7.249824 A.

## 1. Structure of the arrays

| replica | frames | residues | segments (dcd/tsv) | t first/last ps | t = (i+1)*10 ps | box every frame | max consecutive Ca nm |
|---|---|---|---|---|---|---|---|
| 4AKE_r1 | 7000 | 214 | 70/70 | 10 / 70000 | True | True | 0.4129 |
| 4AKE_r2 | 7000 | 214 | 70/70 | 10 / 70000 | True | True | 0.4131 |
| 4AKE_r3 | 7000 | 214 | 70/70 | 10 / 70000 | True | True | 0.4126 |
| 1AKE_r1 | 7000 | 214 | 70/70 | 10 / 70000 | True | True | 0.4143 |
| 1AKE_r2 | 7000 | 214 | 70/70 | 10 / 70000 | True | True | 0.4149 |
| 1AKE_r3 | 7000 | 214 | 70/70 | 10 / 70000 | True | True | 0.4155 |

## 2. G0 (frame0.pdb, all 214 Ca, limit 2.0 A)

| replica | to own crystal A | to other A | Rg Ca A | nearer own | within 2.0 A | G0 |
|---|---|---|---|---|---|---|
| 4AKE_r1 | 0.6627 | 7.1532 | 19.4128 | True | True | PASS |
| 4AKE_r2 | 0.6300 | 7.1716 | 19.5391 | True | True | PASS |
| 4AKE_r3 | 0.7141 | 7.1522 | 19.5148 | True | True | PASS |
| 1AKE_r1 | 0.6170 | 7.1455 | 16.3914 | True | True | PASS |
| 1AKE_r2 | 0.5610 | 7.2077 | 16.4075 | True | True | PASS |
| 1AKE_r3 | 0.5858 | 7.1840 | 16.3795 | True | True | PASS |

G0 all six pass: **True**

## 3. Runner's seg_*.tsv against my own per-frame values

Worst absolute difference over all 7,000 frames of each replica.

| replica | rmsd_4ake A | rmsd_1ake A | rg_ca A | volume nm3 (rel) |
|---|---|---|---|---|
| 4AKE_r1 | 5.01e-05 | 5.02e-05 | 5.03e-05 | 6.58e-04 (1.8e-06) |
| 4AKE_r2 | 5.01e-05 | 5.02e-05 | 5.04e-05 | 6.50e-04 (1.7e-06) |
| 4AKE_r3 | 5.00e-05 | 5.02e-05 | 5.04e-05 | 6.55e-04 (1.8e-06) |
| 1AKE_r1 | 5.02e-05 | 5.03e-05 | 5.04e-05 | 7.03e-04 (1.4e-06) |
| 1AKE_r2 | 5.01e-05 | 5.03e-05 | 5.07e-05 | 6.89e-04 (1.4e-06) |
| 1AKE_r3 | 5.03e-05 | 5.02e-05 | 5.07e-05 | 6.83e-04 (1.4e-06) |

The TSV carries 4 decimals, so 5.0e-5 A is its own rounding; every column agrees to it.

## 4. C1, C2 and the labels, per window

| window | C1 | C2 | between A | within A | ratio | between/start | 4AKE_r1 | 4AKE_r2 | 4AKE_r3 | 1AKE_r1 | 1AKE_r2 | 1AKE_r3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| B1 | True | True | 7.0932 | 2.6731 | 2.6536 | 0.9784 | hol | hol | hol | hol | hol | hol |
| B2 | False | True | 5.9200 | 3.3217 | 1.7822 | 0.8166 | hol | hol | hol | mix | hol | hol |
| B3 | False | True | 4.7042 | 3.2615 | 1.4424 | 0.6489 | hol | hol | hol | cro | hol | mix |
| B4 | False | False | 3.8393 | 3.2303 | 1.1885 | 0.5296 | hol | hol | hol | cro | mix | cro |
| B5 | False | False | 3.7590 | 3.3603 | 1.1186 | 0.5185 | hol | mix | hol | cro | cro | cro |
| B6 | False | True | 3.8451 | 3.0132 | 1.2761 | 0.5304 | hol | hol | hol | cro | cro | cro |
| B7 | False | False | 4.2235 | 3.4552 | 1.2223 | 0.5826 | hol | hol | hol | mix | cro | cro |
| H0.2 | True | True | 7.3935 | 1.1811 | 6.2597 | 1.0198 | hol | hol | hol | hol | hol | hol |
| H10 | True | True | 7.0932 | 2.6731 | 2.6536 | 0.9784 | hol | hol | hol | hol | hol | hol |
| H25 | False | True | 5.9687 | 3.1126 | 1.9176 | 0.8233 | hol | hol | hol | mix | hol | hol |
| H70 | False | True | 4.5753 | 3.5044 | 1.3056 | 0.6311 | hol | hol | hol | mix | cro | cro |

Share of frames nearer its own crystal (C1's own number, trimmed 204 Ca):

| window | 4AKE_r1 | 4AKE_r2 | 4AKE_r3 | 1AKE_r1 | 1AKE_r2 | 1AKE_r3 |
|---|---|---|---|---|---|---|
| B1 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.9560 | 1.0000 |
| B2 | 1.0000 | 1.0000 | 1.0000 | 0.3790 | 1.0000 | 1.0000 |
| B3 | 1.0000 | 1.0000 | 1.0000 | 0.0980 | 0.9720 | 0.8140 |
| B4 | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 0.4940 | 0.0920 |
| B5 | 1.0000 | 0.7490 | 1.0000 | 0.0020 | 0.0000 | 0.0240 |
| B6 | 1.0000 | 0.9970 | 1.0000 | 0.0280 | 0.0000 | 0.0000 |
| B7 | 1.0000 | 1.0000 | 1.0000 | 0.1200 | 0.0000 | 0.0000 |
| H0.2 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| H10 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.9560 | 1.0000 |
| H25 | 1.0000 | 1.0000 | 1.0000 | 0.5668 | 0.9724 | 1.0000 |
| H70 | 1.0000 | 0.9637 | 1.0000 | 0.2324 | 0.4889 | 0.4186 |

## 5. Image clearance (all 7,000 saved frames, exact, triclinic lattice)

| replica | min nm | frame | t ns | n < 1.2 | n < 1.0 | H0.2 min | H10 min | H25 min | H70 min | label |
|---|---|---|---|---|---|---|---|---|---|---|
| 4AKE_r1 | **1.3573** | 1029 | 10.30 | 0 | 0 | 2.2254 | 1.3610 | 1.3573 | 1.3573 | clean |
| 4AKE_r2 | **1.2293** | 1966 | 19.67 | 0 | 0 | 2.4329 | 1.5771 | 1.2293 | 1.2293 | clean |
| 4AKE_r3 | **1.4536** | 5918 | 59.19 | 0 | 0 | 2.1569 | 1.5710 | 1.4686 | 1.4536 | clean |
| 1AKE_r1 | **2.5315** | 3844 | 38.45 | 0 | 0 | 3.7245 | 3.4695 | 2.9979 | 2.5315 | clean |
| 1AKE_r2 | **2.7341** | 5559 | 55.60 | 0 | 0 | 3.5904 | 3.1779 | 3.0913 | 2.7341 | clean |
| 1AKE_r3 | **2.5950** | 5894 | 58.95 | 0 | 0 | 3.5948 | 3.1214 | 3.1214 | 2.5950 | clean |

Every window of every replica: 0 frames below 1.2 nm and 0 below 1.0 nm,
so every replica-window is `clean` (blocks B1..B7 included).

## 6. R3

| replica | frames | mean T K | T ok | vol 10-20 ns | vol 60-70 ns | drift | drift ok | finite | R3 |
|---|---|---|---|---|---|---|---|---|---|
| 4AKE_r1 | 7000 | 311.0114 | True | 374.4492 | 374.4795 | 0.000081 | True | True | PASS |
| 4AKE_r2 | 7000 | 311.0398 | True | 374.4649 | 374.4040 | 0.000163 | True | True | PASS |
| 4AKE_r3 | 7000 | 311.0257 | True | 374.5079 | 374.5199 | 0.000032 | True | True | PASS |
| 1AKE_r1 | 7000 | 311.0793 | True | 498.1376 | 498.1242 | 0.000027 | True | True | PASS |
| 1AKE_r2 | 7000 | 311.0420 | True | 498.0320 | 498.2068 | 0.000351 | True | True | PASS |
| 1AKE_r3 | 7000 | 311.0783 | True | 498.0976 | 498.2151 | 0.000236 | True | True | PASS |

R3 all six pass: **True**

Temperature from the extras' kinetic energy, T = 2 KE / (dof R), dof = 100,345:

| replica | mean T from KE | mean T from tsv | difference K | worst per-frame K |
|---|---|---|---|---|
| 4AKE_r1 | (no extra_*.npz: experiment 12) | | | |
| 4AKE_r2 | (no extra_*.npz: experiment 12) | | | |
| 4AKE_r3 | (no extra_*.npz: experiment 12) | | | |
| 1AKE_r1 | 311.07921 | 311.07926 | -0.00004 | 0.0050 |
| 1AKE_r2 | 311.04205 | 311.04205 | 0.00000 | 0.0050 |
| 1AKE_r3 | 311.07822 | 311.07826 | -0.00004 | 0.0050 |

## 7. Box

| replica | mean production edge nm | min | max | inside (8.75, 9.00) |
|---|---|---|---|---|
| 4AKE_r1 | 8.09047 | 8.06492 | 8.11563 | False |
| 4AKE_r2 | 8.09079 | 8.06292 | 8.11610 | False |
| 4AKE_r3 | 8.09082 | 8.06664 | 8.11884 | False |
| 1AKE_r1 | 8.89795 | 8.87484 | 8.92149 | True |
| 1AKE_r2 | 8.89786 | 8.87483 | 8.92216 | True |
| 1AKE_r3 | 8.89809 | 8.87318 | 8.92322 | True |
