# Experiment 09 — the arXiv closure pass

Written 2026-12-25 from the files in this directory. Every number below is filled in from a result file by `report.py` (a number that is not in a file stops the build), and
the rules it was scored by are in `experiments/09-arxiv-closure/README.md`, frozen by hash (`13f2bae7…`) before any depth-2 or depth-3 score, any other tokenizer's token or any p-value was
computed. No new molecular dynamics was run. Gates: experiment 04's numbers for all 92 pairs, and experiments 05 and 08's scores for all five proteins at all 29 frame choices, were reproduced
to **0.0** (limit 1e-6) before anything new was read.

## The answer

1. **Does adding level 1 and level 2 close the `latent − token` gap? For the summed codeword distance, partly; for the exact-match token, no — it makes the gap wider.**
   * *Exact-match flip* (any of the first *k* codes differs): at P = 10 in the four blind proteins the latent's lead over the token is `adds` +0.143 at depth 1,
     +0.164 at depth 2 and +0.191 at depth 3: **not closed** (its share of the level-0 gap grows to 1.15 and 1.33). The flip saturates:
     its same-state floor at P = 10 is 0.32 to 0.47 at level 0, 0.69 to 0.82 with two levels and 0.86 to 0.94 with three, and only 0.07 to 0.15 of the residue decisions of the held-out test are not ties (level 0: 0.27 to 0.39).
     The deeper flips score *lower* than the level-0 flip on the held-out test (blind macro `flip2` − `flip` and `flip3` − `flip`: see the table of leads, both `reflects`, negative).
   * *Summed codeword distance*: the gap shrinks as levels are added but is not gone at P = 10: `latent` − c0 +0.111, − (c0+c1) +0.078, − (c0+c1+c2) +0.058
     (`adds`, share of the level-0 gap 0.52: by the pre-registered rule, **not closed**, by a hair — the rule asks for half). At P = 1 and P = 5 the label that survives a change of frames at depth 3 is `reflects`
     (closed at P = 1, closed at P = 5).
   * *Experiment 04* (92 pairs, one frame, X-ray): the AUC of c0+c1+c2 is 0.913 against the latent's 0.915 (difference +0.002, `reflects`); the level-0 codeword was already within
     +0.014 (`reflects`). The exact-match flips stay +0.047 behind at depth 3 (`reflects`, interval touching 0) with a same-state X-ray control floor of 0.751.
   * **The two primary readings do not agree**, and by the README's rule no summary sentence is made beyond this: in the MD proteins at ten frames the codeword gap is halved but still there; in experiment 04's single frames the codeword was never clearly behind the latent (c0 +0.014, `reflects`), and at depth 3 it is level with it.
     (The `closed` status means *the latent does not clearly lead*, never *equal*.)
   * **The flip-family "closed" in experiment 04 is the margin, not a change in size.** The latent's lead over the token is +0.051 at depth 1, +0.034 at depth 2 and +0.047 at depth 3; the label goes from `adds` to `reflects`
     because the first is just over the +0.05 line and the others just under it (the intervals overlap almost entirely). Read the numbers, not the status: adding levels did not shrink the token's deficit in experiment 04 either.
2. **A same-state flip is mostly a step to a neighbouring code, not a jump.** Over the flipped residues only: in the 35 X-ray same-state controls the median distance between the two level-0 codewords is 4.08
   (quartiles 3.45 to 4.92) against 3.58 for the nearest other code of a typical code and 7.31 for the midpoint rule; 0.626 of them land in the 10 nearest of the 2,047 other codes (chance 0.005) and 0.140 in the single nearest.
   cryo-EM controls: median 4.11, 0.516 in the ten nearest. In the five MD proteins at P = 10 the same-state median is 3.93 to 4.50 and 0.55 to 0.67 land in the ten nearest.
   By the README's convention every one of these groups is **neighbour-code flips** (5 of 5 proteins at P = 10). These are the "synonym" crossings the question asked about: more than half of same-state flips land in the ten nearest codes, against a chance of 0.5%.
   **But movers' flips go farther:** the median distance is 4.44 (X-ray movers) against 4.08, the AUC of the per-pair medians 0.842 [0.746, 0.922] (cryo-EM 0.936).
   In the MD proteins at P = 10 the flips between states at the hinge residues are farther than at unchanged residues in 4 of five proteins (median distance at the hinge: AdK 5.57, ARF6 6.74, LIVBP 3.86, EF-Tu 7.26, PGK 5.57; at unchanged residues 3.92 to 4.31 across the five; between replicas of one state 3.93 to 4.50),
   and the share of hinge flips that land in the ten nearest codes is AdK 0.49, ARF6 0.25, LIVBP 0.83, EF-Tu 0.24, PGK 0.22 (numbers of hinge flips: AdK 143, ARF6 319, LIVBP 30, EF-Tu 343, PGK 113). The protein whose hinge flips are not farther is LIVBP, and it has few of them.
   The README's convention still reads every group as neighbour-code flips, but for ARF6, EF-Tu the hinge median is within 10% of the convention's own cut-off (the midpoint, 7.31), so for those "minor" is the convention's word, not a finding.
   So a same-state flip is not evidence of a large change, a flip at a hinge is often larger, and a large share of the flips of a mover are the same small steps.
3. **Other tokenizers show the same floors and the same resolution dependence (Part 2).** Section 2 below: on the same 92 pairs, ESM3's structure tokenizer, AminoAseed and DPLM-2's structure tokenizer all have a non-zero same-state floor in X-ray
   controls and a floor that rises with worse resolution; the continuous vector is not worse than the token at separating movers from controls (for AminoAseed the gap is small: its token is already about as good as Ensembits' latent). Details, and what differs, in section 2.
4. **Explicit-solvent floors (Part 3): not done.** The ATLAS data host's `robots.txt` disallows the agent that was to fetch it, by name. Nothing was fetched by another route, no chain was chosen, no floor was computed, and no sentence here rests on it. The rule, the filter, the scripts and the scoring code are written, tested on synthetic data and frozen; a person can download the chains and the rest is local (section 3). The person running this said the restriction can be ignored; the file names Claude agents, so this agent did not fetch from the host (README, item 9).
5. **Statistics (Part 4).** Of the 15 headline contrasts, **5** survive Holm over the family (E-xray-jaccard, M1, M4, M6, M7). Experiment 04's `latent − flip` in X-ray (+0.051, raw p 0.0325) does **not**: adjusted 0.3249; `jaccard` beating `latent` in X-ray does (adjusted 0.0075).
   In the MD proteins `latent − flip` at P = 10 (M1, +0.143) and the extra gain of the latent over the flip from one to ten frames (M4, +0.060) survive. So do two differences too small to pass the +0.05 margin, in the **other** direction: `z_pool` is ahead of `latent` at P = 10 in every protein (M7, -0.014)
   and `descriptor` gains more from ten frames than `latent` does (M6, -0.043). Experiment 04 without the 8 overlapping pairs: `latent − flip` in X-ray goes from `adds` to `reflects` (the one label that changes); no AUC moves by more than 0.022.
6. **Labels and audit (Part 4).** The `codeword` label is corrected to c0 everywhere it is printed in the rebuilt tables; the missing ARF6 token audit is closed (and LIVBP, EF-Tu and PGK checked): 504 required fields agree to at most 1.7e-7 and 23,094 tokens match the authors' script with 0 mismatches.

## 1. The three levels of the quantizer (Part 1)

### 1.1 Does a deeper token close the gap to the latent?

Rules: README Part 1.1. The primary reading is the **blind macro at P = 10** (ARF6, LIVBP, EF-Tu, PGK), label that survives a change of frames; P = 1 and P = 5 and the macro over all five beside it.

*The flip: `latent` minus each depth, macro over the four blind proteins (ARF6, LIVBP, EF-Tu, PGK); label that survives a change of frames, macro gap, share of the level-0 gap, status*

| depth | P = 1 | P = 5 | P = 10 (primary) |
|:---|:---|:---|:---|
| L0 flip | `adds` +0.084 (1.00) **not closed** | `adds` +0.123 (1.00) **not closed** | `adds` +0.143 (1.00) **not closed** |
| L0+L1 flip | `adds` +0.109 (1.31) **not closed** | `adds` +0.150 (1.22) **not closed** | `adds` +0.164 (1.15) **not closed** |
| L0+L1+L2 flip | `adds` +0.120 (1.43) **not closed** | `adds` +0.170 (1.38) **not closed** | `adds` +0.191 (1.33) **not closed** |

*The codeword distance: `latent` minus each depth, macro over the four blind proteins (ARF6, LIVBP, EF-Tu, PGK); label that survives a change of frames, macro gap, share of the level-0 gap, status*

| depth | P = 1 | P = 5 | P = 10 (primary) |
|:---|:---|:---|:---|
| c0 | `reflects` +0.050 (1.00) **closed** | `adds` +0.090 (1.00) **not closed** | `adds` +0.111 (1.00) **not closed** |
| c0+c1 | `reflects` +0.033 (0.67) **closed** | `adds` +0.064 (0.71) **not closed** | `adds` +0.078 (0.70) **not closed** |
| c0+c1+c2 | `reflects` +0.027 (0.54) **closed** | `reflects` +0.050 (0.55) **closed** | `adds` +0.058 (0.52) **not closed** |


Over all five proteins (AdK included):

*The flip: `latent` minus each depth, macro over the five proteins; label that survives a change of frames, macro gap, share of the level-0 gap, status*

| depth | P = 1 | P = 5 | P = 10 (primary) |
|:---|:---|:---|:---|
| L0 flip | `adds` +0.083 (1.00) **not closed** | `adds` +0.127 (1.00) **not closed** | `adds` +0.148 (1.00) **not closed** |
| L0+L1 flip | `adds` +0.109 (1.32) **not closed** | `adds` +0.158 (1.25) **not closed** | `adds` +0.175 (1.18) **not closed** |
| L0+L1+L2 flip | `adds` +0.119 (1.43) **not closed** | `adds` +0.179 (1.41) **not closed** | `adds` +0.201 (1.35) **not closed** |

*The codeword distance: `latent` minus each depth, macro over the five proteins; label that survives a change of frames, macro gap, share of the level-0 gap, status*

| depth | P = 1 | P = 5 | P = 10 (primary) |
|:---|:---|:---|:---|
| c0 | `reflects` +0.047 (1.00) **closed** | `adds` +0.092 (1.00) **not closed** | `adds` +0.114 (1.00) **not closed** |
| c0+c1 | `reflects` +0.031 (0.67) **closed** | `adds` +0.064 (0.69) **not closed** | `adds` +0.081 (0.71) **not closed** |
| c0+c1+c2 | `reflects` +0.025 (0.55) **closed** | `reflects` +0.050 (0.55) **closed** | `adds` +0.061 (0.54) **not closed** |


The two primary readings side by side (experiment 04: X-ray whole-protein AUC, one frame):

| family | depth | five-MD-protein blind macro, P = 10 | experiment 04, X-ray, whole-protein AUC | the two readings |
|:---|:---|:---|:---|:---|
| flip | L0 flip | `adds` +0.143 → **not closed** | `adds` +0.051 → **not closed** | agree |
| flip | L0+L1 flip | `adds` +0.164 → **not closed** | `reflects` +0.034 → **closed** | **differ** |
| flip | L0+L1+L2 flip | `adds` +0.191 → **not closed** | `reflects` +0.047 → **closed** | **differ** |
| codeword | c0 | `adds` +0.111 → **not closed** | `reflects` +0.014 → **closed** | **differ** |
| codeword | c0+c1 | `adds` +0.078 → **not closed** | `reflects` +0.006 → **closed** | **differ** |
| codeword | c0+c1+c2 | `adds` +0.058 → **not closed** | `reflects` +0.002 → **closed** | **differ** |


Experiment 04, every depth, both methods (the label is experiment 04's: `adds` if the difference is at least +0.05 with an interval above 0):

*X-ray, 32 movers, 35 controls*

| measure | AUC [95% interval] | latent − measure [interval] | label | gap status | control floor (median) | chance flip |
|:---|---:|---:|:---|:---|---:|---:|
| latent | 0.915 [0.841, 0.972] | - | - | - | 1.670 | - |
| L0 flip | 0.864 [0.766, 0.941] | +0.051 [+0.004, +0.104] | `adds` | not closed | 0.257 | 0.999 |
| L0+L1 flip | 0.881 [0.790, 0.952] | +0.034 [-0.008, +0.083] | `reflects` | closed | 0.564 | 1.000 |
| L0+L1+L2 flip | 0.868 [0.776, 0.940] | +0.047 [-0.001, +0.101] | `reflects` | closed | 0.751 | 1.000 |
| c0 | 0.901 [0.816, 0.966] | +0.014 [-0.024, +0.055] | `reflects` | closed | 1.220 | - |
| c0+c1 | 0.909 [0.827, 0.969] | +0.006 [-0.025, +0.040] | `reflects` | closed | 1.858 | - |
| c0+c1+c2 | 0.913 [0.834, 0.971] | +0.002 [-0.030, +0.034] | `reflects` | closed | 2.162 | - |
| Jaccard | 0.982 [0.952, 1.000] | -0.067 [-0.122, -0.023] | `loses` | - | 0.040 | - |
| descriptor | 0.912 [0.839, 0.967] | +0.003 [-0.027, +0.032] | `reflects` | - | 4.924 | - |

*cryo-EM, 13 movers, 12 controls*

| measure | AUC [95% interval] | latent − measure [interval] | label | gap status | control floor (median) | chance flip |
|:---|---:|---:|:---|:---|---:|---:|
| latent | 0.936 [0.821, 1.000] | - | - | - | 2.495 | - |
| L0 flip | 0.865 [0.679, 1.000] | +0.071 [+0.000, +0.186] | `reflects` | closed | 0.482 | 0.998 |
| L0+L1 flip | 0.865 [0.686, 0.994] | +0.071 [+0.000, +0.192] | `reflects` | closed | 0.762 | 1.000 |
| L0+L1+L2 flip | 0.872 [0.692, 1.000] | +0.064 [-0.013, +0.186] | `reflects` | closed | 0.910 | 1.000 |
| c0 | 0.917 [0.782, 1.000] | +0.019 [+0.000, +0.071] | `reflects` | closed | 2.139 | - |
| c0+c1 | 0.923 [0.795, 1.000] | +0.013 [+0.000, +0.051] | `reflects` | closed | 2.722 | - |
| c0+c1+c2 | 0.929 [0.808, 1.000] | +0.006 [+0.000, +0.038] | `reflects` | closed | 2.891 | - |
| Jaccard | 0.981 [0.923, 1.000] | -0.045 [-0.122, +0.000] | `reflects` | - | 0.073 | - |
| descriptor | 0.891 [0.737, 0.994] | +0.045 [-0.013, +0.135] | `reflects` | - | 6.051 | - |


The **chance flip** is the probability that two residues drawn from the observed code usage differ; every floor is below it, so no flip is at chance, but the deeper flips' floors approach 1 (the chance of the three-level tuple in the MD proteins is 0.999 to 0.999).

The MD floors and held-out scores at each depth, and how many of the held-out decisions were not ties (a flip that is 0 for both candidates cannot decide):

| protein | frames | L0 flip | L0+L1 flip | L0+L1+L2 flip | c0 | c0+c1 | c0+c1+c2 | latent |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| AdK | P = 1 | 0.623 / 0.539 | 0.924 / 0.511 | 0.981 / 0.505 | 3.025 / 0.586 | 3.787 / 0.596 | 3.905 / 0.600 | 3.973 / 0.620 |
| AdK | P = 10 | 0.471 / 0.584 | 0.815 / 0.535 | 0.935 / 0.515 | 2.153 / 0.631 | 2.925 / 0.661 | 3.066 / 0.680 | 2.814 / 0.753 |
| ARF6 | P = 1 | 0.576 / 0.579 | 0.928 / 0.520 | 0.985 / 0.504 | 2.923 / 0.640 | 3.815 / 0.664 | 3.893 / 0.673 | 3.982 / 0.712 |
| ARF6 | P = 10 | 0.391 / 0.628 | 0.749 / 0.577 | 0.896 / 0.542 | 1.901 / 0.696 | 2.688 / 0.739 | 2.911 / 0.762 | 2.694 / 0.830 |
| LIVBP | P = 1 | 0.567 / 0.512 | 0.898 / 0.511 | 0.979 / 0.501 | 2.535 / 0.524 | 3.288 / 0.547 | 3.424 / 0.553 | 3.331 / 0.576 |
| LIVBP | P = 10 | 0.323 / 0.543 | 0.685 / 0.542 | 0.867 / 0.518 | 1.348 / 0.557 | 2.139 / 0.588 | 2.375 / 0.602 | 2.040 / 0.655 |
| EF-Tu | P = 1 | 0.527 / 0.555 | 0.897 / 0.518 | 0.977 / 0.502 | 2.576 / 0.605 | 3.469 / 0.625 | 3.619 / 0.632 | 3.679 / 0.658 |
| EF-Tu | P = 10 | 0.333 / 0.603 | 0.707 / 0.573 | 0.864 / 0.538 | 1.519 / 0.636 | 2.357 / 0.678 | 2.578 / 0.704 | 2.236 / 0.785 |
| PGK | P = 1 | 0.581 / 0.504 | 0.908 / 0.498 | 0.977 / 0.500 | 2.650 / 0.515 | 3.395 / 0.516 | 3.498 / 0.520 | 3.368 / 0.541 |
| PGK | P = 10 | 0.373 / 0.525 | 0.702 / 0.524 | 0.880 / 0.510 | 1.609 / 0.539 | 2.303 / 0.556 | 2.532 / 0.572 | 2.053 / 0.603 |

Each cell: same-state floor / held-out score. The floor of the flips is the mean share of residues whose code (tuple) differs between two replicas of one state; of the distances, their mean in codebook units. The held-out score is the share of triples in which the same-state replica is the closer one (chance 0.5).


| protein (P = 10) | L0 flip | L0+L1 flip | L0+L1+L2 flip | c0 | c0+c1 | c0+c1+c2 | latent |
|:---|---:|---:|---:|---:|---:|---:|---:|
| AdK | 0.34 | 0.18 | 0.07 | 0.64 | 0.89 | 0.96 | 1.00 |
| ARF6 | 0.39 | 0.25 | 0.12 | 0.65 | 0.90 | 0.98 | 1.00 |
| LIVBP | 0.28 | 0.28 | 0.15 | 0.41 | 0.77 | 0.90 | 1.00 |
| EF-Tu | 0.36 | 0.28 | 0.15 | 0.54 | 0.85 | 0.94 | 1.00 |
| PGK | 0.27 | 0.27 | 0.15 | 0.42 | 0.75 | 0.90 | 1.00 |

The share of residue-level decisions of the held-out test that were not ties: a flip that is 0 for both candidates cannot decide, and the deeper the flip the more often it is 1 for both.


Does a deeper level help *the token itself* (deeper against level 0, blind macro, P = 10, label that survives a change of frames)?

| deeper token | against | P | label that survives a change of frames | macro gap | per protein |
|:---|:---|:---|:---|---:|:---|
| L0+L1 flip | L0 flip | P10 | `reflects` | -0.021 | arf6 -0.050; livbp -0.001; eftu -0.030; pgk -0.002 |
| L0+L1+L2 flip | L0 flip | P10 | `reflects` | -0.048 | arf6 -0.085; livbp -0.025; eftu -0.066; pgk -0.015 |
| c0+c1 | c0 | P10 | `reflects` | +0.033 | arf6 +0.043; livbp +0.032; eftu +0.043; pgk +0.016 |
| c0+c1+c2 | c0 | P10 | `reflects` | +0.053 | arf6 +0.066; livbp +0.045; eftu +0.068; pgk +0.033 |


Localisation (does the measure rank hinge residues above backbone-unchanged ones; per-mover AUC, experiment 04):

| data | measure | median per-mover AUC, hinge vs unchanged residues | latent − measure, mean over movers [interval] |
|:---|:---|---:|:---|
| X-ray | latent | 0.847 | - |
| X-ray | L0 flip | 0.653 | +0.174 [+0.159, +0.188] `adds` |
| X-ray | L0+L1 flip | 0.590 | +0.243 [+0.226, +0.258] `adds` |
| X-ray | L0+L1+L2 flip | 0.540 | +0.290 [+0.268, +0.312] `adds` |
| X-ray | c0 | 0.748 | +0.092 [+0.072, +0.111] `adds` |
| X-ray | c0+c1 | 0.772 | +0.071 [+0.055, +0.088] `adds` |
| X-ray | c0+c1+c2 | 0.803 | +0.054 [+0.040, +0.069] `adds` |
| X-ray | Jaccard | 0.748 | +0.103 [+0.080, +0.134] `adds` |
| X-ray | descriptor | 0.824 | +0.010 [-0.005, +0.025] `reflects` |
| cryo-EM | latent | 0.708 | - |
| cryo-EM | L0 flip | 0.552 | +0.177 [+0.156, +0.196] `adds` |
| cryo-EM | L0+L1 flip | 0.529 | +0.193 [+0.169, +0.217] `adds` |
| cryo-EM | L0+L1+L2 flip | 0.513 | +0.207 [+0.177, +0.236] `adds` |
| cryo-EM | c0 | 0.654 | +0.063 [+0.046, +0.080] `adds` |
| cryo-EM | c0+c1 | 0.672 | +0.051 [+0.038, +0.063] `adds` |
| cryo-EM | c0+c1+c2 | 0.678 | +0.041 [+0.029, +0.053] `reflects` |
| cryo-EM | Jaccard | 0.633 | +0.081 [+0.058, +0.108] `adds` |
| cryo-EM | descriptor | 0.805 | -0.083 [-0.102, -0.063] `loses` |

Only movers with both classes are read (29 X-ray, 13 cryo-EM).


### 1.2 How far does a level-0 flip go?

Codebook scales, from the level-0 codebook alone: nearest 3.58, midpoint 7.31, median distance between two codes 14.95 (all in the units of the codebook vectors, norm of a typical code about 41.6).

| data | pairs | flipped residues | flip rate | distance of a flip: median [q1, q3] | median of the pairs' medians | rank ≤ 1 | rank ≤ 3 | rank ≤ 10 | reading |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|:---|
| X-ray | controls | 3,655 | 0.276 | 4.08 [3.45, 4.92] | 4.03 | 0.140 | 0.326 | 0.626 | neighbour-code flips |
| X-ray | movers | 6,399 | 0.447 | 4.44 [3.64, 5.71] | 4.32 | 0.111 | 0.259 | 0.514 | neighbour-code flips |
| cryo-EM | controls | 4,324 | 0.480 | 4.11 [3.40, 5.12] | 4.09 | 0.106 | 0.256 | 0.516 | neighbour-code flips |
| cryo-EM | movers | 6,891 | 0.664 | 4.62 [3.67, 6.09] | 4.69 | 0.081 | 0.194 | 0.406 | neighbour-code flips |

Codebook scales: nearest 3.58, midpoint 7.31, median distance between two codes 14.95. Chance of landing in the 1, 3, 10 nearest codes: 0.0005, 0.0015, 0.0049.

A mover's median flip distance exceeds a control's (AUC of the per-pair medians, pairs with at least 5 flips): X-ray: AUC 0.842 [0.746, 0.922]; cryo-EM: AUC 0.936 [0.788, 1.000].


The five MD proteins (flips between ensembles, pooled over the pairs; `reading` is the README's convention):

| protein | frames | pairs of ensembles | flips | flip rate | median distance | rank ≤ 3 | rank ≤ 10 | reading |
|:---|:---|:---|---:|---:|---:|---:|---:|:---|
| AdK | P = 1 | same state | 800 | 0.62 | 4.53 | 0.27 | 0.51 | neighbour-code flips |
| AdK | P = 1 | between states | 1,351 | 0.70 | 5.03 | 0.23 | 0.46 | neighbour-code flips |
| AdK | P = 1 | between, hinge residues | 144 | 0.67 | 5.68 | 0.20 | 0.40 | neighbour-code flips |
| AdK | P = 1 | between, unchanged residues | 499 | 0.69 | 4.66 | 0.24 | 0.45 | neighbour-code flips |
| AdK | P = 10 | same state | 605 | 0.47 | 4.23 | 0.32 | 0.58 | neighbour-code flips |
| AdK | P = 10 | between states | 1,232 | 0.64 | 4.70 | 0.28 | 0.50 | neighbour-code flips |
| AdK | P = 10 | between, hinge residues | 143 | 0.66 | 5.57 | 0.37 | 0.49 | neighbour-code flips |
| AdK | P = 10 | between, unchanged residues | 457 | 0.63 | 4.31 | 0.31 | 0.53 | neighbour-code flips |
| ARF6 | P = 1 | same state | 567 | 0.58 | 4.75 | 0.26 | 0.50 | neighbour-code flips |
| ARF6 | P = 1 | between states | 1,085 | 0.74 | 5.44 | 0.25 | 0.39 | neighbour-code flips |
| ARF6 | P = 1 | between, hinge residues | 325 | 0.90 | 6.93 | 0.12 | 0.21 | neighbour-code flips |
| ARF6 | P = 1 | between, unchanged residues | 311 | 0.61 | 4.16 | 0.30 | 0.54 | neighbour-code flips |
| ARF6 | P = 10 | same state | 385 | 0.39 | 4.50 | 0.25 | 0.55 | neighbour-code flips |
| ARF6 | P = 10 | between states | 954 | 0.65 | 5.27 | 0.25 | 0.41 | neighbour-code flips |
| ARF6 | P = 10 | between, hinge residues | 319 | 0.89 | 6.74 | 0.18 | 0.25 | neighbour-code flips |
| ARF6 | P = 10 | between, unchanged residues | 246 | 0.48 | 4.14 | 0.29 | 0.59 | neighbour-code flips |
| LIVBP | P = 1 | same state | 1,170 | 0.57 | 4.14 | 0.31 | 0.57 | neighbour-code flips |
| LIVBP | P = 1 | between states | 1,831 | 0.59 | 4.21 | 0.28 | 0.56 | neighbour-code flips |
| LIVBP | P = 1 | between, hinge residues | 38 | 0.70 | 4.04 | 0.39 | 0.68 | neighbour-code flips |
| LIVBP | P = 1 | between, unchanged residues | 1,365 | 0.58 | 4.08 | 0.28 | 0.55 | neighbour-code flips |
| LIVBP | P = 10 | same state | 666 | 0.32 | 3.93 | 0.35 | 0.67 | neighbour-code flips |
| LIVBP | P = 10 | between states | 1,268 | 0.41 | 4.05 | 0.25 | 0.58 | neighbour-code flips |
| LIVBP | P = 10 | between, hinge residues | 30 | 0.56 | 3.86 | 0.43 | 0.83 | neighbour-code flips |
| LIVBP | P = 10 | between, unchanged residues | 915 | 0.39 | 3.92 | 0.26 | 0.61 | neighbour-code flips |
| EF-Tu | P = 1 | same state | 1,177 | 0.53 | 4.52 | 0.29 | 0.56 | neighbour-code flips |
| EF-Tu | P = 1 | between states | 2,137 | 0.64 | 5.20 | 0.22 | 0.46 | neighbour-code flips |
| EF-Tu | P = 1 | between, hinge residues | 355 | 0.84 | 6.96 | 0.12 | 0.28 | neighbour-code flips |
| EF-Tu | P = 1 | between, unchanged residues | 1,021 | 0.59 | 4.50 | 0.24 | 0.51 | neighbour-code flips |
| EF-Tu | P = 10 | same state | 743 | 0.33 | 4.29 | 0.33 | 0.63 | neighbour-code flips |
| EF-Tu | P = 10 | between states | 1,807 | 0.54 | 5.18 | 0.24 | 0.47 | neighbour-code flips |
| EF-Tu | P = 10 | between, hinge residues | 343 | 0.81 | 7.26 | 0.13 | 0.24 | neighbour-code flips |
| EF-Tu | P = 10 | between, unchanged residues | 803 | 0.47 | 4.29 | 0.27 | 0.56 | neighbour-code flips |
| PGK | P = 1 | same state | 1,404 | 0.58 | 4.32 | 0.27 | 0.53 | neighbour-code flips |
| PGK | P = 1 | between states | 2,134 | 0.59 | 4.38 | 0.25 | 0.51 | neighbour-code flips |
| PGK | P = 1 | between, hinge residues | 125 | 0.77 | 5.57 | 0.11 | 0.22 | neighbour-code flips |
| PGK | P = 1 | between, unchanged residues | 1,660 | 0.60 | 4.29 | 0.25 | 0.53 | neighbour-code flips |
| PGK | P = 10 | same state | 903 | 0.37 | 4.08 | 0.31 | 0.61 | neighbour-code flips |
| PGK | P = 10 | between states | 1,537 | 0.42 | 4.20 | 0.28 | 0.54 | neighbour-code flips |
| PGK | P = 10 | between, hinge residues | 113 | 0.70 | 5.57 | 0.07 | 0.22 | neighbour-code flips |
| PGK | P = 10 | between, unchanged residues | 1,176 | 0.43 | 4.06 | 0.29 | 0.57 | neighbour-code flips |


What this says, and does not: a same-state flip lands on one of the ten nearest codes about 0.55 to 0.67 of the time in the MD proteins (chance 0.5%), at a median distance of 3.93 to 4.50, so most of the floor is boundary
crossing between neighbouring codes. This is consistent with adding levels helping the distance and not the exact match (an explanation, not a tested one): the codeword distance can register that a residue moved a little, so its held-out score rises with depth at P = 10
(c0 0.54 to 0.70, c0+c1+c2 0.57 to 0.76, over the five proteins), while an exact match can only fire more often as codes are added and its held-out score falls (L0 0.53 to 0.63, L0+L1+L2 0.51 to 0.54); the latent is at 0.60 to 0.83.
What it does not say is that neighbouring codes mean the same thing to a downstream use; the distance is in codebook units, not in angstroms or in decoded geometry.

## 2. Other public structure tokenizers on experiment 04's pairs (Part 2)

Three tokenizers, each in its own environment with its authors' code unchanged at a pinned commit and their released weights (hashes in `tokenizers/tokenizers.json`, notes in `tokenizers/*.md`): the **DPLM-2 structure tokenizer** (13-bit lookup-free quantizer, one level, 8192 codes, a 13-D continuous vector before it),
**AminoAseed** (StructTokenBench, 512 codes, 1,024-D vector), and **ESM3's structure encoder** (4096 codes, 128-D vector). Anonymous downloads, no licence accepted, weights loaded with `weights_only=True`. All 184 structures were tokenized by all three (0 failures). They are given the same aligned N, CA, C arrays as Ensembits,
one frame each; none uses Ensembits' three levels (each has one codebook), so the depth analysis of Part 1 has no counterpart. Vocabularies differ, so floors are not on one scale; the chance flip is in the table.

| tokenizer | data | distinct tokens used | chance flip | control floor, flip (median) | control floor, latent (median) | AUC flip | AUC latent | latent − flip |
|:---|:---|---:|---:|---:|---:|---:|---:|:---|
| dplm2 | X-ray | 7193 | 1.000 | 0.69 | 2.11 | 0.805 | 0.861 | +0.055 `adds` |
| dplm2 | cryo-EM | 7193 | 1.000 | 0.81 | 2.87 | 0.814 | 0.949 | +0.135 `adds` |
| aminoaseed | X-ray | 400 | 0.995 | 0.22 | 41.53 | 0.918 | 0.948 | +0.030 `reflects` |
| aminoaseed | cryo-EM | 400 | 0.995 | 0.44 | 64.85 | 0.955 | 0.962 | +0.006 `reflects` |
| esm3 | X-ray | 3808 | 1.000 | 0.63 | 6.77 | 0.845 | 0.924 | +0.079 `adds` |
| esm3 | cryo-EM | 3808 | 1.000 | 0.84 | 12.55 | 0.827 | 0.936 | +0.109 `adds` |


| tokenizer | X-ray control flip floor (median) | ρ of the controls' latent with resolution | latent − flip (X-ray) and the three statements |
|:---|---:|---:|:---|
| Ensembits (level 0, the pinned checkpoint) | 0.257 | +0.62 | `adds` |
| dplm2 | 0.69 | +0.65 | `adds` (+0.055) → floor yes; resolution yes; latent not behind flip yes |
| aminoaseed | 0.22 | +0.69 | `reflects` (+0.030) → floor yes; resolution yes; latent not behind flip yes |
| esm3 | 0.63 | +0.61 | `adds` (+0.079) → floor yes; resolution yes; latent not behind flip yes |


Per measure, with the resolution correlation and the rigid-domain and local movers (README Part 2):

| tokenizer | data | measure | control floor: median [q1, q3] | AUC movers vs controls [interval] | Spearman ρ with resolution, controls | ρ, movers | AUC, rigid-domain movers | AUC, local movers |
|:---|:---|:---|---:|---:|---:|---:|---:|---:|
| dplm2 | X-ray | flip | 0.688 [0.643, 0.787] | 0.805 [0.696, 0.897] | +0.58 (n 35) | +0.62 (n 32) | 0.851 (n 22) | 0.706 (n 10) |
| dplm2 | X-ray | latent | 2.115 [1.907, 2.678] | 0.861 [0.765, 0.936] | +0.65 (n 35) | +0.66 (n 32) | 0.887 (n 22) | 0.803 (n 10) |
| dplm2 | cryo-EM | flip | 0.807 [0.795, 0.894] | 0.814 [0.615, 0.962] | - | - | 0.740 (n 8) | 0.933 (n 5) |
| dplm2 | cryo-EM | latent | 2.865 [2.699, 3.535] | 0.949 [0.846, 1.000] | - | - | 0.958 (n 8) | 0.933 (n 5) |
| aminoaseed | X-ray | flip | 0.221 [0.152, 0.310] | 0.918 [0.845, 0.972] | +0.58 (n 35) | +0.63 (n 32) | 0.921 (n 22) | 0.911 (n 10) |
| aminoaseed | X-ray | latent | 41.534 [29.481, 51.762] | 0.948 [0.894, 0.988] | +0.69 (n 35) | +0.66 (n 32) | 0.953 (n 22) | 0.937 (n 10) |
| aminoaseed | cryo-EM | flip | 0.441 [0.406, 0.520] | 0.955 [0.859, 1.000] | - | - | 0.958 (n 8) | 0.950 (n 5) |
| aminoaseed | cryo-EM | latent | 64.850 [54.291, 72.922] | 0.962 [0.872, 1.000] | - | - | 0.969 (n 8) | 0.950 (n 5) |
| esm3 | X-ray | flip | 0.630 [0.514, 0.714] | 0.845 [0.743, 0.929] | +0.58 (n 35) | +0.63 (n 32) | 0.858 (n 22) | 0.814 (n 10) |
| esm3 | X-ray | latent | 6.767 [5.342, 8.489] | 0.924 [0.852, 0.978] | +0.61 (n 35) | +0.61 (n 32) | 0.923 (n 22) | 0.926 (n 10) |
| esm3 | cryo-EM | flip | 0.840 [0.779, 0.908] | 0.827 [0.635, 0.968] | - | - | 0.771 (n 8) | 0.917 (n 5) |
| esm3 | cryo-EM | latent | 12.546 [9.217, 15.223] | 0.936 [0.814, 1.000] | - | - | 0.927 (n 8) | 0.950 (n 5) |


Each tokenizer against Ensembits on the same pairs (differences of AUCs, same resamples; not a ranking):

| data | difference of AUCs (this tokenizer minus Ensembits, same pairs) | difference [interval] | label |
|:---|:---|---:|:---|
| X-ray | dplm2 flip − Ensembits flip | -0.059 [-0.139, +0.013] | `reflects` |
| X-ray | dplm2 flip − Ensembits latent | -0.110 [-0.187, -0.043] | `loses` |
| X-ray | dplm2 latent − Ensembits flip | -0.004 [-0.062, +0.051] | `reflects` |
| X-ray | dplm2 latent − Ensembits latent | -0.054 [-0.105, -0.013] | `loses` |
| cryo-EM | dplm2 flip − Ensembits flip | -0.051 [-0.154, +0.026] | `reflects` |
| cryo-EM | dplm2 flip − Ensembits latent | -0.122 [-0.276, -0.019] | `loses` |
| cryo-EM | dplm2 latent − Ensembits flip | +0.083 [-0.007, +0.218] | `reflects` |
| cryo-EM | dplm2 latent − Ensembits latent | +0.013 [-0.045, +0.083] | `reflects` |
| X-ray | aminoaseed flip − Ensembits flip | +0.054 [+0.005, +0.112] | `adds` |
| X-ray | aminoaseed flip − Ensembits latent | +0.003 [-0.043, +0.052] | `reflects` |
| X-ray | aminoaseed latent − Ensembits flip | +0.084 [+0.031, +0.147] | `adds` |
| X-ray | aminoaseed latent − Ensembits latent | +0.033 [-0.001, +0.079] | `reflects` |
| cryo-EM | aminoaseed flip − Ensembits flip | +0.090 [+0.000, +0.218] | `reflects` |
| cryo-EM | aminoaseed flip − Ensembits latent | +0.019 [-0.026, +0.077] | `reflects` |
| cryo-EM | aminoaseed latent − Ensembits flip | +0.096 [-0.006, +0.237] | `reflects` |
| cryo-EM | aminoaseed latent − Ensembits latent | +0.026 [-0.026, +0.090] | `reflects` |
| X-ray | esm3 flip − Ensembits flip | -0.020 [-0.079, +0.037] | `reflects` |
| X-ray | esm3 flip − Ensembits latent | -0.071 [-0.130, -0.019] | `loses` |
| X-ray | esm3 latent − Ensembits flip | +0.060 [+0.019, +0.112] | `adds` |
| X-ray | esm3 latent − Ensembits latent | +0.009 [-0.016, +0.035] | `reflects` |
| cryo-EM | esm3 flip − Ensembits flip | -0.038 [-0.115, +0.019] | `reflects` |
| cryo-EM | esm3 flip − Ensembits latent | -0.109 [-0.231, -0.019] | `loses` |
| cryo-EM | esm3 latent − Ensembits flip | +0.071 [+0.000, +0.179] | `reflects` |
| cryo-EM | esm3 latent − Ensembits latent | +0.000 [-0.045, +0.038] | `reflects` |


**Reading.** All three statements of "the same pattern as Ensembits" hold for all three tokenizers (X-ray; README Part 2):

* **A same-state floor that is not near zero.** The median X-ray control flips at 0.69 (DPLM-2), 0.63 (ESM3) and 0.22 (AminoAseed), against 0.257 for Ensembits' level 0. AminoAseed's is only just above the 0.20 line, and is the closest to Ensembits'.
  The floors are not on one scale — vocabularies are 8,192, 4,096 and 512 codes, Ensembits' level 0 has 2,048, and the chance flips are 0.9998, 0.9996 and 0.9953 — and the ordering means little beyond "none is near zero".
* **Worse structures move more.** The controls' whole-protein latent correlates with the worse of the two resolutions at +0.65 (DPLM-2), +0.61 (ESM3) and +0.69 (AminoAseed), against +0.62 for Ensembits (35 controls each, so the intervals are wide).
* **The continuous vector separates movers from controls at least as well as the token.** X-ray whole-protein AUC, `latent − flip`: DPLM-2 0.86 against 0.81 (+0.055, `adds`), ESM3 0.92 against 0.84 (+0.079, `adds`), AminoAseed 0.95 against 0.92 (+0.030, `reflects`);
  Ensembits 0.915 against 0.864 (`adds`). In cryo-EM (13 movers, 12 controls) the same difference is +0.135 (`adds`), +0.109 (`adds`) and +0.006 (`reflects`).
  **AminoAseed is the exception to "the token is clearly behind":** its token is already at 0.92, level with Ensembits' latent (+0.003, `reflects`) and ahead of Ensembits' own token (+0.054, `adds`), with the latent only +0.030 above it.
  So how far a token trails its own continuous vector depends on the tokenizer: for a 512-code vocabulary with a 1,024-D vector the difference is +0.030, under the +0.05 margin.

**Where it differs, and one thing against Ensembits.** In X-ray, DPLM-2's 13-D latent is behind Ensembits' latent on these pairs (-0.054, `loses`; its token -0.059, `reflects`), though not in cryo-EM (13 and 12 pairs; difference small, interval across 0); ESM3's latent is level with it (+0.009, `reflects`) and its token is behind Ensembits' latent (-0.071, `loses`).
By motion type, DPLM-2's and ESM3's tokens drop more than their latents when the motion is local rather than a rigid domain, and AminoAseed's do not (X-ray, rigid / local movers): DPLM-2 flip 0.85 / 0.71, latent 0.89 / 0.80; ESM3 flip 0.86 / 0.81, latent 0.92 / 0.93;
AminoAseed flip 0.92 / 0.91, latent 0.95 / 0.94 (10 local and 22 rigid X-ray movers: descriptive only).
These are single-frame comparisons on 92 pairs with 95% intervals that mostly overlap; none of this ranks tokenizers, and none of it says what any of them would do on molecular dynamics frames.

**Limits.** None of the three states a hold-out of the PDB entries behind these pairs, so the floors are floors on structures they may have trained on and say nothing about unseen proteins. Their adapters give no residue numbers or chain breaks, so a chain with a gap is read as continuous (Ensembits was given the same arrays). The latent of each is the vector before its own quantizer and
its scale is its own. DPLM-2's sign-bit quantizer flips a token whenever a latent coordinate crosses zero; the adapter's note counts about 0.3% of the residues it tried within 4e-4 of a boundary, a floor peculiar to that quantizer. **Licence.** The ESM3 encoder was run from the pinned `v3.1.3` code, whose release text designates the weights as non-commercial, strictly for non-commercial academic evaluation and with no weights redistributed; the project's current `main` branch and its model card state the MIT licence. No legal reading is chosen here (README, "Changes after this was frozen", item 8). AminoAseed is MIT and DPLM-2 is Apache-2.0, both as stated in their repositories.

**DPLM-2 as run.** Python 3.10 and torch 2.9 on CPU (the authors' environment is 3.9 and 2.2.0), the openfold CUDA kernel stubbed, and the ESM-IF1 file trimmed to its `args` and `model` entries (SHA-256 `3f8fb2a5…c31` against the upstream file's `be4ba36e…fd4`). The identity check is nine structures tokenized with both files: every token and every latent bitwise identical; the 92 pairs were tokenized with the trimmed file only. Full list in the README, item 7.

## 3. Explicit solvent (Part 3)

**Not done.** no ATLAS trajectories were in hand: the host's robots.txt disallows the agent that prepared this step, so nothing was fetched and no chain was chosen (atlas_prep/README.md section 1). No floor was computed; no sentence of the report rests on this part.


What exists, for whoever supplies the data (the tests are the helper's report; I did not re-run them): `atlas_prep/select_chains.py` (the rule, deterministic, tested on a 400-row synthetic list; byte-identical on two runs), `training_overlap_sets.py` (17,983 PDB ids of the MISATO and BioEmu-CATH caches to drop; the 2,275 mdCATH ids recorded and not filtered on),
`extract_frames.py` (trajectories to the N, CA, C of the frames `choose_frames` names and each replica's Cα RMSF over all frames; its RMSF agreed with mdtraj's to 2.4e-6 Å in a synthetic test), and `part3.py`. Two things the helper found that matter for the comparison: ATLAS builds every gap of up to ten residues before simulating, so its topologies are gapless and the gap filter
cannot separate chains with built loops (the same issue as experiment 08's EF-Tu and PGK); and the smallest package that holds ten frames at 10-ps spacing is estimated at about 350 MB a chain, 7 GB for 20 chains, so the 1,000-frame package (about 2 GB) is the likely choice and would be named on every number. The data's licence is unverified: the helper found "CC-BY-NC 4.0" only in a search result, not on the host's pages, which it did not fetch.
`atlas_frozen.json` does not exist because no frames do.

## 4. Statistics and table hygiene (Part 4)

### 4.1 Holm-Bonferroni over the 15 headline contrasts

| id | contrast | effect (difference of AUCs, or macro gap) | p | Holm-adjusted, 15 tests | Holm-adjusted, within its experiment | survives α = 0.05 over 15 |
|:---|:---|---:|---:|---:|---:|:---|
| E-xray-flip | AUC latent − AUC flip, X-ray | +0.051 | 0.0325 | 0.3249 | 0.2274 | no |
| E-xray-jaccard | AUC latent − AUC jaccard, X-ray | -0.067 | 0.0005 | 0.0075 | 0.0040 | **yes** |
| E-xray-descriptor | AUC latent − AUC descriptor, X-ray | +0.003 | 0.8543 | 1.0000 | 1.0000 | no |
| E-xray-codeword | AUC latent − AUC codeword, X-ray | +0.014 | 0.4939 | 1.0000 | 1.0000 | no |
| E-em-flip | AUC latent − AUC flip, cryo-EM | +0.071 | 0.0730 | 0.5839 | 0.4379 | no |
| E-em-jaccard | AUC latent − AUC jaccard, cryo-EM | -0.045 | 0.1545 | 1.0000 | 0.7723 | no |
| E-em-descriptor | AUC latent − AUC descriptor, cryo-EM | +0.045 | 0.2269 | 1.0000 | 0.9078 | no |
| E-em-codeword | AUC latent − AUC codeword, cryo-EM | +0.019 | 0.4789 | 1.0000 | 1.0000 | no |
| M1 | latent − flip, held-out, P10 (blind macro) | +0.143 | 0.00053 | 0.0075 | 0.0037 | **yes** |
| M2 | latent − jaccard, held-out, P10 (blind macro) | -0.007 | 0.21804 | 1.0000 | 0.4361 | no |
| M3 | latent − descriptor, held-out, P10 (blind macro) | +0.001 | 0.52801 | 1.0000 | 0.5280 | no |
| M4 | Δ(1→10) latent − Δ flip (blind macro) | +0.060 | 0.00126 | 0.0139 | 0.0051 | **yes** |
| M5 | Δ(1→10) latent − Δ jaccard (blind macro) | +0.002 | 0.04775 | 0.4297 | 0.1432 | no |
| M6 | Δ(1→10) latent − Δ descriptor (blind macro) | -0.043 | 0.00053 | 0.0075 | 0.0037 | **yes** |
| M7 | latent − z_pool, held-out, P10 (blind macro) | -0.014 | 0.00092 | 0.0110 | 0.0046 | **yes** |


The MD rows use the blind macro and Fisher's combination over the four proteins' exact sign-flip tests across their six reference replicas (see the README for what is the unit and the limits). The across-protein exact test, which treats proteins as the units, cannot reach 0.05 with four of them:

| id | contrast | mean gap per protein (all five) | across the 4 blind proteins: exact sign-flip p | across all 5 |
|:---|:---|:---|---:|---:|
| M1 | latent − flip, held-out, P10 | AdK +0.168; ARF6 +0.202; LIVBP +0.112; EF-Tu +0.182; PGK +0.078 | 0.125 | 0.0625 |
| M2 | latent − jaccard, held-out, P10 | AdK -0.029; ARF6 -0.016; LIVBP +0.006; EF-Tu -0.000; PGK -0.018 | 0.375 | 0.1875 |
| M3 | latent − descriptor, held-out, P10 | AdK +0.002; ARF6 -0.009; LIVBP +0.014; EF-Tu -0.004; PGK +0.002 | 0.875 | 0.7500 |
| M4 | Δ(1→10) latent − Δ flip | AdK +0.088; ARF6 +0.070; LIVBP +0.048; EF-Tu +0.080; PGK +0.041 | 0.125 | 0.0625 |
| M5 | Δ(1→10) latent − Δ jaccard | AdK +0.002; ARF6 +0.028; LIVBP -0.010; EF-Tu +0.004; PGK -0.013 | 0.875 | 0.8125 |
| M6 | Δ(1→10) latent − Δ descriptor | AdK -0.055; ARF6 -0.060; LIVBP -0.011; EF-Tu -0.066; PGK -0.033 | 0.125 | 0.0625 |
| M7 | latent − z_pool, held-out, P10 | AdK -0.020; ARF6 -0.016; LIVBP -0.015; EF-Tu -0.013; PGK -0.012 | 0.125 | 0.0625 |


How to read the survivors. The Holm check is a check on rules that already decided, not a replacement for them: the labels `adds`/`reflects`/`loses` stand. Three survivors are in the **opposite direction from a lead of the latent**: `jaccard` ahead of `latent` in X-ray (experiment 04, −0.067), `z_pool` ahead of `latent` at ten frames (M7, -0.014, every protein negative) and `descriptor`'s gain exceeding `latent`'s (M6, -0.043, every protein negative).
M7 and M6 are small (under the +0.05 margin, which is why their labels are `reflects`) but consistent in sign across all five proteins — what the sign-flip test is sensitive to — and their p-values are anti-conservative (replicas share held-out replicas). Experiment 04's `latent − flip` in X-ray, the lead the earlier reports called `adds`, is the contrast that does not survive: its raw p is 0.0325.

### 4.2 Experiment 04 without the pairs that share an entry with a training cache, and by motion type

| data | measure | pairs (movers / controls) | AUC, all | pairs without the 8 | AUC, without | change |
|:---|:---|---:|---:|---:|---:|---:|
| X-ray | latent | 32 / 35 | 0.915 | 28 / 31 | 0.921 | +0.005 |
| X-ray | L0 flip | 32 / 35 | 0.864 | 28 / 31 | 0.886 | +0.022 |
| X-ray | L0+L1 flip | 32 / 35 | 0.881 | 28 / 31 | 0.889 | +0.008 |
| X-ray | L0+L1+L2 flip | 32 / 35 | 0.868 | 28 / 31 | 0.885 | +0.017 |
| X-ray | c0 | 32 / 35 | 0.901 | 28 / 31 | 0.919 | +0.018 |
| X-ray | c0+c1 | 32 / 35 | 0.909 | 28 / 31 | 0.919 | +0.010 |
| X-ray | c0+c1+c2 | 32 / 35 | 0.913 | 28 / 31 | 0.924 | +0.011 |
| X-ray | Jaccard | 32 / 35 | 0.982 | 28 / 31 | 0.980 | -0.002 |
| X-ray | descriptor | 32 / 35 | 0.912 | 28 / 31 | 0.921 | +0.008 |

| data | contrast | all 92 pairs | without the 8 overlapping | label |
|:---|:---|:---|:---|:---|
| X-ray | latent − L0 flip | adds (+0.051) | reflects (+0.035) | **changed** |
| X-ray | latent − L0+L1 flip | reflects (+0.034) | reflects (+0.031) | same |
| X-ray | latent − L0+L1+L2 flip | reflects (+0.047) | reflects (+0.036) | same |
| X-ray | latent − c0 | reflects (+0.014) | reflects (+0.001) | same |
| X-ray | latent − c0+c1 | reflects (+0.006) | reflects (+0.001) | same |
| X-ray | latent − c0+c1+c2 | reflects (+0.002) | reflects (-0.003) | same |
| X-ray | latent − Jaccard | loses (-0.067) | loses (-0.060) | same |
| X-ray | latent − descriptor | reflects (+0.003) | reflects (+0.000) | same |
| cryo-EM | latent − L0 flip | reflects (+0.071) | reflects (+0.071) | same |
| cryo-EM | latent − L0+L1 flip | reflects (+0.071) | reflects (+0.071) | same |
| cryo-EM | latent − L0+L1+L2 flip | reflects (+0.064) | reflects (+0.064) | same |
| cryo-EM | latent − c0 | reflects (+0.019) | reflects (+0.019) | same |
| cryo-EM | latent − c0+c1 | reflects (+0.013) | reflects (+0.013) | same |
| cryo-EM | latent − c0+c1+c2 | reflects (+0.006) | reflects (+0.006) | same |
| cryo-EM | latent − Jaccard | reflects (-0.045) | reflects (-0.045) | same |
| cryo-EM | latent − descriptor | reflects (+0.045) | reflects (+0.045) | same |


Largest AUC change when the 8 pairs (4 movers, 4 controls, all X-ray) are dropped: **0.022** (cryo-EM: none of its pairs overlaps). Labels changed: X-ray — latent − flip: adds → reflects; cryo-EM — none.

By type of motion (the domain-fit of experiment 04, geometry only; descriptive, no labels):

| movers | data | movers / controls | latent | L0 flip | L0+L1+L2 flip | c0 | c0+c1+c2 | Jaccard | descriptor |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| rigid-domain movers | X-ray | 22 / 35 | 0.913 | 0.853 | 0.879 | 0.886 | 0.904 | 0.984 | 0.921 |
| rigid-domain movers | cryo-EM | 8 / 12 | 0.927 | 0.833 | 0.833 | 0.896 | 0.917 | 0.979 | 0.885 |
| local movers | X-ray | 10 / 35 | 0.920 | 0.889 | 0.843 | 0.934 | 0.934 | 0.977 | 0.894 |
| local movers | cryo-EM | 5 / 12 | 0.950 | 0.917 | 0.933 | 0.950 | 0.950 | 0.983 | 0.900 |

Each AUC is that group's movers against all the controls of the same method. The rigid-domain movers are those with a dynamic domain turning 20° or more, the local movers the rest.


### 4.3 Experiment 08's chain gap

| protein | chain | residues analysed | residues of the built loop (left out) | flip floor P = 10 | held-out flip P = 10 | held-out latent P = 10 | Q (latent − flip) | V2 gain gap |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| AdK | intact | 214 | 0 | 0.471 | 0.584 | 0.753 | +0.168 | +0.088 |
| ARF6 | intact | 164 | 0 | 0.391 | 0.628 | 0.830 | +0.202 | +0.070 |
| LIVBP | intact | 344 | 0 | 0.323 | 0.543 | 0.655 | +0.112 | +0.048 |
| EF-Tu | gapped (loop built from SEQRES, left out of the analysis) | 372 | 13 | 0.333 | 0.603 | 0.785 | +0.182 | +0.080 |
| PGK | gapped (loop built from SEQRES, left out of the analysis) | 403 | 10 | 0.373 | 0.525 | 0.603 | +0.078 | +0.041 |

* flip_floor_P10: intact 0.323 to 0.471; gapped 0.333 to 0.373
* Q_latent_minus_flip_P10: intact 0.112 to 0.202; gapped 0.078 to 0.182
* V2_delta_latent_minus_delta_flip: intact 0.048 to 0.088; gapped 0.041 to 0.080

three proteins against two: a table, not a test.


### 4.4 Labels, audit, tables

* The `codeword` label: `label_correction.md`.
* The independent recomputation, which closes the ARF6 token-level gap and checks experiment 08's neural outputs (a second author's code; the agent's report was read against its files):

```
COMPARISON: recomputed against stored, experiments 05 (ARF6) and 08 (LIVBP, EF-Tu, PGK)
Required fields: same_mean, between_mean, ratio, pair_auc, residue_auc, held_out.score
ALL PROTEINS: 504 required fields, largest |diff| 1.710e-07 on pgk P5 descriptor.residue_auc (stored 0.5347098648747572, mine 0.5347100359107083)
  required fields above 1e-6: 0;  above 1e-5: 0
Reported beside: 336 comparisons (pair_margin, per-triple means, per-pair means), largest |diff| 7.211e-08 on arf6 P5 descriptor (same_pair_means)
```

| protein | ensembles | tokens compared | mismatches with the authors' inference script |
|:---|---:|---:|---:|
| arf6 | 18 | 2952 | 0 |
| livbp | 18 | 6192 | 0 |
| eftu | 18 | 6696 | 0 |
| pgk | 18 | 7254 | 0 |


* `paper_tables.md` and figures 1-3, 2b, 3b, 4, 5 (`.png` 300 dpi, `.svg`, `.csv`) were rebuilt by `paper_tables.py` from the stored results of experiments 01-09, with every sealed ensemble, input hash, README hash and git state listed.

## 5. The predictions, scored

Written before any of these numbers (README, "Predictions"); each scored against the result.

| # | prediction | result |
|---|---|---|
| 1 | `cw3` is not `adds` against `latent` in the blind macro at P = 10, robust label (65%); `cw2` is not (50%) | **wrong**: `cw3` is `adds` (+0.058, share 0.52); `cw2` is `adds` (+0.078). Right at P = 1 and P = 5 for `cw3` |
| 2 | `flip2` and `flip3` are `adds` against at P = 10 (80%); `flip3`'s floor is above 0.8 in at least four of five proteins (75%); `flip3`'s held-out score is not above `flip`'s (70%) | **right** on all three: `adds` +0.164 / +0.191; floors 0.86 to 0.94 (all five above 0.8); level leads `reflects`, negative |
| 3 | Experiment 04, X-ray: `latent − cw3` not `adds` (70%); `latent − flip3` `adds` or the AUC of `flip3` at most 0.80 (65%) | first **right** (`reflects`, +0.002); second **wrong** (`reflects` and an AUC of 0.868) |
| 4 | median same-state flip is minor (X-ray controls 80%, cryo-EM 75%, MD proteins at least four of five 75%); movers' flips go farther in X-ray (55%) | **right** on all: 4.08, 4.11, 5 of 5 at P = 10 (median 3.93 to 4.50); movers' AUC 0.842 (above 0.5 with its interval) |
| 5 | at least two tokenizers finish (85%); X-ray control floor above 0.2 (70%); resolution correlation of the latent above +0.3 (65%); the latent separates at least as well as the token (60%) | see section 2: all three finished; floors above 0.2 in all three (AminoAseed barely: 0.22); resolution correlations above +0.3 in all three; the latent is not behind the token in any (`adds` for DPLM-2 and ESM3, `reflects` for AminoAseed). **Right** on every clause; the 0.2 clause for AminoAseed was close |
| 6 | ATLAS predictions | **not scored**: Part 3 not done |
| 7 | every across-protein test over four proteins at least 0.125 (certain); M1 survives (75%); neither M5 nor M6 survives (85%); at least five of the eight experiment-04 contrasts survive (60%) | first **right** (certain); M1 **right** (adjusted 0.0075); M5 does not survive but **M6 does** (adjusted 0.0075, in the direction of `descriptor`), so **wrong**; **wrong**: 1 of the eight survived, and it is `jaccard` beating `latent` |
| 8 | experiment 04 without the 8 pairs: no AUC moves by 0.02 or more (55%); no label changes (75%) | the largest AUC change is 0.022 (X-ray `flip`), so the first is **wrong**; one label changed (`latent − flip`, X-ray), so the second is **wrong** |

## 6. What this does not show

The MD proteins are the five whose two states stayed apart for 0.2 ns of implicit solvent without their ligands; nothing here is about hinge proteins in general. `flip3` is an exact match of a code tuple, a harder test than a single code's, and its floor of 0.86 to 0.94 says it cannot be passed, not that the tokenizer is noisy. The closing statuses (`closed`, `narrowed`, `not closed`) are conventions fixed beforehand; `closed` means the latent does not clearly lead,
not that it equals the codeword, and the half-gap threshold put `cw3` at P = 10 just on the wrong side (share 0.52). The conditional flip distances are in codebook units and say nothing about decoded geometry. The other tokenizers are run on the same N, CA, C arrays with the choices their adapters record; none states a hold-out; the comparison is across tokenizers with different vocabularies and does not rank them.
The ATLAS question is **open**. The Holm check treats six reference replicas as units that share held-out replicas, so its p-values are anti-conservative, and its family is the set of contrasts that were chosen to headline. Experiment 04's samples are small (X-ray 32 movers and 35 controls; cryo-EM 13 and 12).

## 7. How it was checked

* Gates G1 (experiment 04, 92 pairs) and G2 (experiments 05 and 08, five proteins × 29 frame choices × seven measures) at 1e-6: largest difference **0.0**; G3: `checks/check_rvq.py` (hand-worked tokens, codebook scales, ranks, `flip1` ≡ `flip`, `cw1` ≡ `codeword` bit for bit, `cw3` against `Encoded.q`, the extended analysis equals the default one on the seven measures), `checks/check_stats.py` (Holm textbook example, exact sign-flip by enumeration, Fisher closed form, bootstrap p).
* The independent recomputation (section 4.4), and a re-check by me of every hash and loading call the adapter agents reported (weights SHA-256, commits, `weights_only=True`).
* `python3 tools/check_all.py` on 2026-12-25 after the last change: **platform, every suite passed; projects, 12 passed, 0 skipped** (145 s). Its first run failed in `check_layout` (the chain-gap result had no `ensembles`) and its `check_project` skipped (the four adapter-only imports are not installed in the project's own interpreter); both were fixed, see the README's "Changes after this was frozen", items 4 and 6.
  The platform's own skips are as before and are skips, not passes: the engine suite's five cases that need `--slow` (three OpenMM trajectories) or PyRosetta (not installed on purpose). `--slow` was not run: nothing in `assay/` changed for this experiment.
* The frozen README hash is verified by every stage; the adapters' hashes by `tokenize` and `tokscore`.
