# Experiment 14 results: Ensembits on StructTokenBench's sensitivity metric

Built by `report.py` from `results/14-structtokenbench-sensitivity/`. The question, the gates and the reading rules are in `README.md`: the part above its "Changes after this was frozen" heading is hash-frozen, and everything under that heading is dated. How much of what is reported was fixed before the Ensembits result was read, and how much after, is set out under *What was decided when*.

![rho per row and split](fig_sensitivity.png)

## In brief

* **The benchmark's metric was reproduced.** This experiment's scorer (equal to the authors' own scorer on the authors' own representations, gate G1(b)), run on the same 74 + 90 pairs, gives AminoAseed 0.759 / 0.548 and ESM3 0.623 / 0.510 (fold switching / apo-holo) against the published 0.759 / 0.549 and 0.622 / 0.510; the largest difference is 0.0005. All gates held; G4 held on its second run, after the S1 definition was pinned (see *The gates*).
* **On the raw metric Ensembits scores ρ = 0.523 (fold switching) and 0.402–0.405 (apo-holo)**, for the continuous latent, the level-0 token and RVQ depths 2 and 3 alike (they differ by at most 0.0026). ρ = 0 would be no relation. That is below the re-runs of AminoAseed and ESM3 in all 16 protocol-matched contrasts (paired bootstrap intervals exclude 0 and Holm over the 16 passes); those 16 are eight distinct comparisons (two splits, two reference models, discrete or continuous protocol): the four discrete ones are for the level-0 token, each of the four continuous ones is repeated for three near-identical Ensembits rows (latent, RVQ depths 2 and 3; ρ within 0.0006 of one another). Against the published table, which has no intervals, Ensembits is numerically the lowest on fold switching (0.523 against CHEAP's 0.525, a difference far inside its own bootstrap interval of about ±0.20, so read it as level with CHEAP) and level with CHEAP's 0.402 on apo-holo.
* **The raw score is almost entirely chain length for Ensembits.** Its alignment scores correlate at least 0.993 with the summed length of the two chains, and chain length alone gets ρ = 0.496 / 0.399; Ensembits' raw ρ (latent) is above that by +0.026 [+0.003, +0.052] (fold switching) and +0.003 [-0.002, +0.008] (apo-holo). Where it comes from is the substitution matrix: every sampled substitution score (`trunc(100 · cos)`, the integer the alignment uses) between residues of different chains is positive (share positive 1.00), averaging 93.8 (sd 3.1) on that scale against a gap penalty of −10, so the alignment scores by how many residues it can pair. Narrowness alone is not the cause: AminoAseed's tokens are wider (sd 7.0 against 3.1) and centred near 0.5, where matches and mismatches differ in sign.
* **Mean-centred (S1, a secondary row declared before the result, not the published metric) Ensembits rises by 0.08 to 0.10 to ρ = 0.619–0.627 and 0.481–0.486**, within 0.028 of ESM3's published values (0.622 / 0.510). Like for like, against this experiment's own centred re-runs, it is below in 16 of 16 protocol-matched contrasts and the interval excludes 0 in 9 of them (unadjusted, `paired_table.csv`). Centring uses a mean estimated on these same chains.
* **A few of these entries are in the training caches** (by PDB id only): 3 of 74 fold-switching and 15 of 90 apo-holo pairs have a chain in the BioEmu-CATH or MISATO folders. Leaving them out raises every row on apo-holo (the length baseline included) and does not separate Ensembits from the length baseline (*Training overlap*).
* **Post hoc, not part of the pre-registered reading:** the partial correlation given length, the spread of the substitution scores, the sensitivity of the partial correlation to how length is summarised, and the training-overlap check. The partial correlations are fragile for Ensembits' raw rows (*Post hoc*).

## What was run

* Inputs: the benchmark's two CSVs (`codnas.csv` 77 rows, `apo.csv` 90) and the RCSB mmCIF of 325 entries; the benchmark's own filters keep 74 and 90 pairs, the same sets as the authors' released splits. Every chain has a complete N/CA/C backbone and at least 23 residues, so Ensembits dropped and refused nothing.
* Ensembits: the pinned checkpoint, one frame per chain (P = 1), on the CPU. That is outside the setting it was trained for (sets of up to ten frames) and gives it no motion to summarise. `z` is the encoder's output as the model produces it; nothing was normalised or changed.
* The comparison rows (`AminoAseed`, `ESM3`) are this experiment's own re-runs of the authors' wrappers on the same chains, in both protocols, on the CPU (the authors' wrappers refuse the Mac GPU). The benchmark published only the discrete-token protocol for tokenizers that have a codebook, so a continuous-latent comparison has no published counterpart. In the continuous protocol the authors' own batched path pads sequences with a scalar id and applies no mask; the harness feeds ragged batches instead (`reference/REFERENCE.md`), which is the intended computation, not what that path does on padded batches. Eight of the 16 headline contrasts are continuous.
* Cosine is the benchmark's similarity. Ensembits' own quantizer assigns tokens by Euclidean distance to a codebook row (`c_l = argmin ||ρ − C_i||` in the vendored model), so cosine is not the geometry the model was trained with. S1 centres by a mean estimated on the evaluation chains themselves.
* Bootstrap: 10,000 resamples of pairs, seed 20261228, the same draws for every row of a split (so differences are paired); 95 % percentile intervals. Chance: ρ = 0 is no relation; the length-only row is the floor that needs no representation at all.

## The gates

| gate | what it holds | result |  |
|---|---|---|---|
| G1(a) | the authors' own pipeline reproduces Table 3 within 0.05 | largest difference 0.0005 | pass |
| G1(b) | `score.py` equals the authors' `ZeroshotProximityModel` on their representations, to 1e-6 | 0 of 656 scores differ | pass |
| G2 | discrete and vector paths agree on level-0 codewords (ρ within 0.01) | differences 0.0000, 0.0015 | pass |
| G3 | TM-score targets equal the authors' released ones | largest difference 1.4e-12 | pass |
| G4 | a re-derivation written without reading `score.py` gives the same alignment scores | 1640 scores in 10 sets: all equal | pass on the second run (below) |

**G4 did not pass as frozen.** The README did not say in what precision the S1 mean is subtracted. The first re-derivation matched exactly on seven of ten sets and differed by up to 8.1e-04 relative (322 of 1640 scores) on three S1 sets, over the gate's 1e-4. The README then pinned the definition as `score.centre` computes it, and those three sets were re-derived and match. Two things the "all equal" above does not say: it is seven sets from the first run and three from the second, and for those three the re-derivation implemented the pinned definition, so it checks that the definition is implemented as written, not that another reader would have chosen it. The first result is kept in `gates.json` and `data/.../g4/g4_first_run.json`. The three sets are secondary rows, and the definition the frozen text had left open moved no ρ by more than 1e-4.

## ρ per row, fold switching (n = 74)

| row | ρ [95 % interval], the benchmark's metric | ρ, mean-centred (S1, secondary) | ρ of the score with summed length |
|---|---|---|---|
| latent z (continuous) | 0.523 [0.301, 0.698] | 0.627 [0.415, 0.793] | 0.994 |
| level-0 token (discrete) | 0.523 [0.302, 0.698] | 0.619 [0.406, 0.788] | 0.994 |
| RVQ depth 2, c0+c1 (continuous) | 0.523 [0.302, 0.698] | 0.619 [0.406, 0.788] | 0.994 |
| RVQ depth 3, c0+c1+c2 (continuous) | 0.523 [0.302, 0.698] | 0.620 [0.407, 0.788] | 0.994 |
| level-0 codeword vectors (continuous; a check of the token path) | 0.523 [0.302, 0.698] | 0.619 [0.405, 0.788] | 0.994 |
| AminoAseed tokens (re-run) | 0.759 [0.609, 0.865] | 0.759 [0.609, 0.865] | 0.873 |
| ESM3 tokens (re-run) | 0.623 [0.416, 0.781] | 0.631 [0.427, 0.786] | 0.971 |
| AminoAseed continuous (re-run) | 0.634 [0.430, 0.790] | 0.634 [0.430, 0.790] | 0.968 |
| ESM3 continuous (re-run) | 0.624 [0.417, 0.782] | 0.635 [0.432, 0.790] | 0.970 |
| chain lengths alone | 0.496 [0.274, 0.674] |  |  |

## ρ per row, apo-holo (n = 90)

| row | ρ [95 % interval], the benchmark's metric | ρ, mean-centred (S1, secondary) | ρ of the score with summed length |
|---|---|---|---|
| latent z (continuous) | 0.402 [0.213, 0.566] | 0.486 [0.308, 0.635] | 1.000 |
| level-0 token (discrete) | 0.405 [0.215, 0.568] | 0.481 [0.303, 0.631] | 1.000 |
| RVQ depth 2, c0+c1 (continuous) | 0.402 [0.213, 0.566] | 0.483 [0.304, 0.634] | 1.000 |
| RVQ depth 3, c0+c1+c2 (continuous) | 0.403 [0.213, 0.566] | 0.483 [0.304, 0.633] | 1.000 |
| level-0 codeword vectors (continuous; a check of the token path) | 0.403 [0.214, 0.567] | 0.481 [0.303, 0.631] | 1.000 |
| AminoAseed tokens (re-run) | 0.548 [0.375, 0.689] | 0.548 [0.373, 0.689] | 0.910 |
| ESM3 tokens (re-run) | 0.510 [0.332, 0.655] | 0.514 [0.335, 0.660] | 0.968 |
| AminoAseed continuous (re-run) | 0.516 [0.337, 0.665] | 0.517 [0.338, 0.665] | 0.968 |
| ESM3 continuous (re-run) | 0.511 [0.333, 0.656] | 0.517 [0.339, 0.662] | 0.967 |
| chain lengths alone | 0.399 [0.210, 0.564] |  |  |

## Against the published table

Published values come with no interval, so nothing below is a test; it says where Ensembits' value falls among them. The centred rows are kept apart because they are not the published metric and their mean is estimated on these chains; no published number exists for any codebook tokenizer's continuous latent.

**Fold switching**, highest first: AminoAseed 0.759; AIDO.st 0.661; ProTokens 0.659; ESM3 0.622; VanillaVQ 0.615; MIF 0.593; FoldSeek 0.565; ProteinMPNN 0.559; CHEAP 0.525; **Ensembits RVQ depth 3, c0+c1+c2** 0.523; **Ensembits level-0 token** 0.523; **Ensembits latent z** 0.523.
Centred (S1, secondary): latent z 0.627; level-0 token 0.619; RVQ depth 3, c0+c1+c2 0.620; in that list they would fall between VanillaVQ 0.615 and ProTokens 0.659.

**Apo-holo**, highest first: AminoAseed 0.549; AIDO.st 0.542; ProTokens 0.540; ESM3 0.510; VanillaVQ 0.506; ProteinMPNN 0.452; MIF 0.435; FoldSeek 0.430; **Ensembits level-0 token** 0.405; **Ensembits RVQ depth 3, c0+c1+c2** 0.403; **Ensembits latent z** 0.402; CHEAP 0.402.
Centred (S1, secondary): latent z 0.486; level-0 token 0.481; RVQ depth 3, c0+c1+c2 0.483; in that list they would fall between ProteinMPNN 0.452 and VanillaVQ 0.506.

## The 16 protocol-matched contrasts (Ensembits row minus re-run row)

Paired bootstrap difference in ρ, its 95 % interval, the two-sided bootstrap p (floor 1e-4), and whether Holm over the 16 rejects at 0.05. All 16 are negative, their intervals exclude 0 and Holm rejects every one. They are eight distinct comparisons (two splits, two reference models, discrete or continuous protocol); each continuous one is repeated for three Ensembits rows (latent, RVQ depths 2 and 3) whose ρ differ by at most 0.0006, so the sixteen are not sixteen independent pieces of evidence.

| split | Ensembits row | re-run row | Δρ | 95 % interval | p | Holm |
|---|---|---|---|---|---|---|
| fold switching | E-latent | AminoAseed-continuous | -0.111 | [-0.165, -0.065] | 0.0001 | True |
| fold switching | E-latent | ESM3-continuous | -0.101 | [-0.156, -0.055] | 0.0001 | True |
| fold switching | E-L0 | AminoAseed-discrete | -0.236 | [-0.345, -0.142] | 0.0001 | True |
| fold switching | E-L0 | ESM3-discrete | -0.100 | [-0.155, -0.054] | 0.0001 | True |
| fold switching | E-RVQ2 | AminoAseed-continuous | -0.111 | [-0.165, -0.065] | 0.0001 | True |
| fold switching | E-RVQ2 | ESM3-continuous | -0.101 | [-0.155, -0.054] | 0.0001 | True |
| fold switching | E-RVQ3 | AminoAseed-continuous | -0.111 | [-0.165, -0.065] | 0.0001 | True |
| fold switching | E-RVQ3 | ESM3-continuous | -0.101 | [-0.155, -0.054] | 0.0001 | True |
| apo-holo | E-latent | AminoAseed-continuous | -0.114 | [-0.189, -0.056] | 0.0001 | True |
| apo-holo | E-latent | ESM3-continuous | -0.108 | [-0.183, -0.050] | 0.0001 | True |
| apo-holo | E-L0 | AminoAseed-discrete | -0.144 | [-0.241, -0.055] | 0.0012 | True |
| apo-holo | E-L0 | ESM3-discrete | -0.105 | [-0.179, -0.047] | 0.0001 | True |
| apo-holo | E-RVQ2 | AminoAseed-continuous | -0.114 | [-0.189, -0.056] | 0.0001 | True |
| apo-holo | E-RVQ2 | ESM3-continuous | -0.109 | [-0.184, -0.050] | 0.0001 | True |
| apo-holo | E-RVQ3 | AminoAseed-continuous | -0.114 | [-0.188, -0.056] | 0.0001 | True |
| apo-holo | E-RVQ3 | ESM3-continuous | -0.108 | [-0.182, -0.050] | 0.0001 | True |

### Against chain length alone

Ensembits' raw ρ minus the length-only ρ, same paired draws (unadjusted): fold switching, latent z: +0.0261 [+0.0034, +0.0525]; fold switching, level-0 token: +0.0263 [+0.0037, +0.0526]; apo-holo, latent z: +0.0029 [-0.0015, +0.0082]; apo-holo, level-0 token: +0.0052 [-0.0003, +0.0127]. An interval that excludes 0 is an unadjusted difference; the pre-registered reading (README) asks for the interval and Holm, and these are not among the 16.

## Post hoc: what is left once length is taken out

Written after the raw result was read, to explain it. The partial rank correlation of the alignment score with TM-score given the pair's summed length (`partial_table.csv`), with the same 95 % bootstrap draws.

| row | fold switching | apo-holo |
|---|---|---|
| Ensembits latent z | +0.31 [+0.07, +0.45] | +0.15 [-0.08, +0.29] |
| Ensembits level-0 token | +0.31 [+0.07, +0.44] | +0.23 [-0.01, +0.35] |
| Ensembits RVQ depth 3, c0+c1+c2 | +0.31 [+0.07, +0.45] | +0.16 [-0.06, +0.29] |
| Ensembits latent z, centred | +0.63 [+0.49, +0.73] | +0.46 [+0.26, +0.60] |
| Ensembits level-0 token, centred | +0.62 [+0.48, +0.72] | +0.46 [+0.26, +0.59] |
| Ensembits RVQ depth 3, c0+c1+c2, centred | +0.62 [+0.48, +0.72] | +0.46 [+0.26, +0.59] |
| AminoAseed tokens (re-run) | +0.77 [+0.64, +0.84] | +0.49 [+0.28, +0.64] |
| AminoAseed continuous (re-run) | +0.71 [+0.54, +0.79] | +0.57 [+0.40, +0.68] |
| ESM3 tokens (re-run) | +0.67 [+0.50, +0.77] | +0.53 [+0.34, +0.67] |
| ESM3 continuous (re-run) | +0.68 [+0.50, +0.77] | +0.53 [+0.34, +0.67] |

**These numbers cannot bear much weight for Ensembits' raw rows.** On apo-holo their score correlates 0.9998 with summed length, so the partial correlation divides by √(1 − r²) = 0.021: a spread of 0.0026 in ρ across the four raw rows becomes a spread of 0.15 to 0.23 in partial ρ, and the apo-holo intervals of all three Ensembits rows shown include 0. The partial correlation also depends on how the pair's length is summarised (next table), and it removes length through ranks only, not through the shape of the dependence.

### Partial ρ by length summary (point estimates)

Given len1 + len2 / given min(len1, len2) / given max(len1, len2) (`partial_by_length_summary.csv`). The Ensembits latent's fold-switching value moves from +0.31 to +0.20 with the summary; AminoAseed's moves from +0.77 to +0.75.

| row | fold switching | apo-holo |
|---|---|---|
| Ensembits latent z | +0.31 / +0.20 / +0.30 | +0.15 / +0.12 / +0.14 |
| Ensembits level-0 token | +0.31 / +0.21 / +0.30 | +0.23 / +0.21 / +0.21 |
| Ensembits latent z, centred | +0.63 / +0.58 / +0.65 | +0.46 / +0.46 / +0.46 |
| AminoAseed tokens (re-run) | +0.77 / +0.75 / +0.77 | +0.49 / +0.48 / +0.49 |
| AminoAseed continuous (re-run) | +0.71 / +0.68 / +0.70 | +0.57 / +0.56 / +0.57 |
| ESM3 tokens (re-run) | +0.67 / +0.62 / +0.67 | +0.53 / +0.53 / +0.54 |
| ESM3 continuous (re-run) | +0.68 / +0.62 / +0.67 | +0.53 / +0.53 / +0.54 |

### Partial-ρ contrasts (unadjusted)

`partial_paired_table.csv` holds the partial-ρ differences for the 16 matched contrasts on the raw rows (16 of 16 intervals exclude 0) and on the centred rows (9 of 16; 7 do not). The centred ones, where the question is whether anything is left after centring:

| split | Ensembits row | re-run row | Δ partial ρ | 95 % interval | p | excludes 0 |
|---|---|---|---|---|---|---|
| fold switching | E-L0+S1 | AminoAseed-discrete+S1 | -0.15 | [-0.26, -0.05] | 0.0038 | True |
| fold switching | E-L0+S1 | ESM3-discrete+S1 | -0.07 | [-0.12, +0.01] | 0.0908 | False |
| fold switching | E-latent+S1 | AminoAseed-continuous+S1 | -0.07 | [-0.12, -0.01] | 0.0186 | True |
| fold switching | E-latent+S1 | ESM3-continuous+S1 | -0.06 | [-0.11, +0.01] | 0.1016 | False |
| fold switching | E-RVQ2+S1 | AminoAseed-continuous+S1 | -0.09 | [-0.14, -0.02] | 0.0072 | True |
| fold switching | E-RVQ2+S1 | ESM3-continuous+S1 | -0.08 | [-0.13, -0.01] | 0.0324 | True |
| fold switching | E-RVQ3+S1 | AminoAseed-continuous+S1 | -0.09 | [-0.13, -0.02] | 0.0076 | True |
| fold switching | E-RVQ3+S1 | ESM3-continuous+S1 | -0.08 | [-0.13, -0.00] | 0.0462 | True |
| apo-holo | E-L0+S1 | AminoAseed-discrete+S1 | -0.02 | [-0.16, +0.10] | 0.6244 | False |
| apo-holo | E-L0+S1 | ESM3-discrete+S1 | -0.07 | [-0.17, +0.03] | 0.169 | False |
| apo-holo | E-latent+S1 | AminoAseed-continuous+S1 | -0.11 | [-0.22, -0.02] | 0.0116 | True |
| apo-holo | E-latent+S1 | ESM3-continuous+S1 | -0.07 | [-0.16, +0.02] | 0.123 | False |
| apo-holo | E-RVQ2+S1 | AminoAseed-continuous+S1 | -0.10 | [-0.20, -0.01] | 0.0318 | True |
| apo-holo | E-RVQ2+S1 | ESM3-continuous+S1 | -0.06 | [-0.16, +0.04] | 0.1986 | False |
| apo-holo | E-RVQ3+S1 | AminoAseed-continuous+S1 | -0.11 | [-0.22, -0.01] | 0.0268 | True |
| apo-holo | E-RVQ3+S1 | ESM3-continuous+S1 | -0.07 | [-0.18, +0.04] | 0.169 | False |

### The spread of the substitution scores

`trunc(100 · cos)` between random residues of different chains (20 000 draws per set, `substitution_scores.csv`; the sets that matter are shown). What separates Ensembits' raw rows is not the width of the spread (AminoAseed's tokens are wider: sd 7.0 against 3.1 for the latent) but where it sits relative to the gap penalty of −10: every sampled score is positive, so pairing more residues always pays.

| set | protocol | mean | sd | 5th pct | 95th pct | share positive |
|---|---|---|---|---|---|---|
| E-L0 | discrete | 94.3 | 3.2 | 88.0 | 98.0 | 1.00 |
| E-L0+S1 | discrete | 0.4 | 42.3 | -61.0 | 71.0 | 0.49 |
| E-latent | continuous | 93.8 | 3.1 | 88.0 | 98.0 | 1.00 |
| E-latent+S1 | continuous | 0.3 | 38.7 | -57.0 | 67.0 | 0.49 |
| E-RVQ3 | continuous | 94.0 | 3.2 | 88.0 | 98.0 | 1.00 |
| AminoAseed-discrete | discrete | 0.5 | 7.0 | -5.0 | 5.0 | 0.38 |
| AminoAseed-continuous | continuous | 0.6 | 38.8 | -53.0 | 72.0 | 0.46 |
| ESM3-discrete | discrete | 10.3 | 44.2 | -59.0 | 85.0 | 0.56 |
| ESM3-continuous | continuous | 10.7 | 43.7 | -58.0 | 84.0 | 0.57 |

## Training overlap and other experiments' panels (post hoc, by PDB entry id only)

Using the list of PDB ids in the BioEmu-CATH, MISATO and mdCATH cache folders that experiment 09 built from the authors' archive (`data/09-arxiv-closure/atlas/training_overlap_ids.json`). A match means the entry's id is in a folder; it does not mean that chain or those frames were trained on, and a homolog is not seen.

| split | pairs | a chain in the training caches | both chains | a chain in the mdCATH set | an entry in experiment 04's panel | entries / of them in the caches |
|---|---|---|---|---|---|---|
| fold switching | 74 | 3 | 0 | 3 | 0 | 140 / 3 |
| apo-holo | 90 | 15 | 1 | 6 | 5 | 180 / 16 |

ρ on the pairs that remain when those with a chain in the training caches are left out (95 % interval over the remaining pairs; same rule for every row):

| row | fold switching, all 74 → 71 | apo-holo, all 90 → 75 |
|---|---|---|
| Ensembits latent z | 0.523 → 0.504 [0.272, 0.681] | 0.402 → 0.517 [0.322, 0.669] |
| Ensembits level-0 token | 0.523 → 0.505 [0.272, 0.681] | 0.405 → 0.520 [0.325, 0.672] |
| Ensembits latent z, centred | 0.627 → 0.613 [0.389, 0.781] | 0.486 → 0.590 [0.402, 0.732] |
| AminoAseed tokens (re-run) | 0.759 → 0.748 [0.586, 0.858] | 0.548 → 0.650 [0.480, 0.774] |
| ESM3 tokens (re-run) | 0.623 → 0.609 [0.389, 0.771] | 0.510 → 0.608 [0.421, 0.746] |
| AminoAseed continuous (re-run) | 0.634 → 0.620 [0.405, 0.778] | 0.516 → 0.619 [0.433, 0.758] |
| ESM3 continuous (re-run) | 0.624 → 0.610 [0.391, 0.771] | 0.511 → 0.609 [0.423, 0.746] |
| chain lengths alone | 0.496 → 0.478 [0.246, 0.657] | 0.399 → 0.514 [0.319, 0.667] |

On apo-holo every row, the length baseline included, is higher without those pairs; Ensembits' raw rows stay within 0.026 of the length baseline on the pairs that remain, in both splits. So pairs that may have been seen in training do not explain the low raw ρ, and removing them does not bring Ensembits level with the re-runs. This is an id-level check for Ensembits only; AminoAseed's and ESM3's training sets (PDB) were not checked.

## What this does and does not show

* It shows where Ensembits' single-frame representation lands on this benchmark's raw metric, with the benchmark's own numbers reproduced on the same pairs, and that the landing is chain length: the cosine-and-alignment recipe does not turn Ensembits' latent into a useful similarity unless it is centred first.
* It does **not** show that Ensembits represents conformational change worse. The cause is a raw cosine on a latent whose vectors share a large common component, scored by a benchmark whose geometry differs from the quantizer's. Centring (a secondary row, not the published metric) is one fix, using one global mean; others, such as whitening, were not tried.
* It does not test what Ensembits is for. A single deposited frame per chain gives it no ensemble to summarise; an ensemble-level test of apo against holo (each state as an ensemble) is a different experiment and was not run.
* The raw score is partly a length effect for every tokenizer here (its correlation with summed length is 0.87 or more for the re-runs), so a published ρ from this benchmark is partly a length effect throughout; the partial correlations are the comparison that removes it and they are fragile for Ensembits.
* Overlap with training data is checked only for Ensembits and only by PDB id. FoldSeek and ProTokens are shown only as published values.
* The 16 headline contrasts are protocol-matched and corrected (Holm); every other difference in `paired_table.csv`, the centred contrasts included, is unadjusted and marked.

## What was decided when

* **Hash-frozen before any Ensembits representation existed** (README above its "Changes" heading, hash in `preregistered.json`): the question, the metric, the rows including S1 and S2, gates G1 to G4, and the reading rules.
* **Dated README entries written after the freeze and before `analyse` was run:** the published numbers and pair counts, the truncation correction, the per-row score-to-length correlation, the 16 headline contrasts and Holm, and the pinned S1 definition (written after G4's first run). These are not hash-frozen.
* **After the primary result was read, to explain it:** the partial correlations and the substitution spread. **After an independent review of this report:** partial ρ by length summary, the training-overlap check and the wording corrections this version carries. The README's last entries give the order.
* **What the record can and cannot show.** The experiment's directory was not under version control when this was written, so the order rests on the README's own dated entries and on file times (`preregistered.json` precedes the Ensembits representations and every score file). No copy of the first `analyse` output was kept, so the statement that nothing in the earlier steps changed after the result was read is the author's, not something the files show. The frozen README's two pointers to the order of events (this file's git history, and the published-table retrieval time) do not hold: there was no history, and the retrieval time precedes the freeze by under a minute. Its sentence that none of the 92 earlier hinge pairs is in these splits "as far as is known (not checked)" is wrong for one pair (apo-holo index 8, 1GQZ/2GKE, is experiment 04's `mov-xray-dapf-1gqz-2gke`; 5 apo-holo and 0 fold-switching pairs share an entry with that panel). Each is corrected in a dated README entry.

## Provenance

* Ensembits: checkpoint `bioemu_cath_misato_lam10` (`best.pt` SHA-256 beginning `f2023eb670c8d230`), authors' code at commit `99ce2047db`; the rest of `Tokenizer.describe()` is in `result.json`.
* Inputs by SHA-256 (`result.json`): chains, targets, Ensembits' representations, the reference scores and the published-table extraction.
* Who did what: the data fetch, the published-table extraction, the reference harness (`reference/`), the independent re-derivation (`g4/`) and the review of this report were done by Opus 5.0 agents; their reports were checked against files before use. `score.py`, the stages, the analysis and this report were written by the main session; `score.py` is held to the authors' scorer by G1(b) and to a second implementation by G4.
* Reproduce: `reference/build_chains.py`, `reference/run_reference.py aminoaseed|esm3`, `reference/reference_scores.py`, then `run.py represent`, `align`, `gate`, `analyse`, `diagnose`, `robustness` (interpreters in `run.py`'s docstring), `figure.py`, `report.py`. `python3 tools/check_all.py --project ensembits-eval` runs the checks.
