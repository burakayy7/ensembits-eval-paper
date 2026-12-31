# Ensembits against what the geometry already says: baselines, a strain ablation and a hinge panel

Experiment `03-baselines-and-hinge-panel` of `projects/ensembits-eval`. Model:
Ensembits commit `99ce204`, checkpoint `bioemu_cath_misato_lam10`, CPU, run on
21 December 2026. The tables are generated from `adk-crystal.result.json`,
`adk-md.result.json` and `panel.result.json` in this folder by
`run.py report`; the sentences are written by hand against them. The question,
the definitions, the predictions and the decision rules were written before the
numbers existed (`experiments/03-…/README.md`); what was added afterwards is
marked *post hoc* where it appears. `summary.csv` is the one-row-per-data-set
table; `part1_ablation.csv` is the strain ablation in long form.

**What was checked.**

- *Reproduction.* Before any baseline was scored, the new code reproduced
  experiment 02's held-out latent and decoder scores and its same- and
  between-state flip rates for the crystals and for both MD sets, to 2.2e-16 at
  most, and AdK's global Cα RMSD (7.13 Å). The baselines are scored on exactly
  the triples and the test that experiment 02 used.
- *An independent recomputation.* A separate Opus 5 agent was given only the
  definitions in the README and recomputed 14 of the headline numbers with its
  own code (neighbour sets, Jaccard, the held-out test on the crystals and on
  the MD frames, the residue classes, the RMSDs, the T4L mapping and chain
  distances) before it saw this project's results. Thirteen agreed to the digits compared. One did not: the MD P=10 Jaccard score, because this code summed float32
  neighbour fractions and rounding turned about 220 exact ties of 7,704 into
  decisions. Neighbour counts are now integers; that score moved from 0.780 to
  0.782 and its decided share from 97% to 94%, and no verdict changed. Its
  review also led to table 5, to the "by construction" marks in table 7, to the
  per-reference scores for T4L and to the T4L regrouping, all of which are
  labelled.

## In short

- **By the rule written beforehand, Ensembits' latent beats neither no-network
  baseline in any way that holds up.** Against the raw descriptor loss it is
  *reflects* in all three data sets (per-triple mean difference −0.009, +0.058,
  +0.002; each range crosses zero). Against 16-nearest-neighbour Jaccard it is
  *adds* once, on the crystals (+0.052; worst triple +0.002), and *reflects* on
  MD frames (−0.031 and −0.029). **That one "adds" comes from ties, not from
  seeing more:** where Jaccard commits (71% of crystal cells) it scores 0.94
  against the latent's 0.91; the latent is ahead only on the 29% of cells where
  Jaccard ties and is scored ½, and the raw descriptor is ahead of the latent
  there (0.82 against 0.77). "Reflects" means the per-triple differences did not
  clearly favour either measure, not that they were shown equal.
- **Inside Ensembits the signal is in the continuous latent z, not in what
  follows it.** The level-0 token, its codeword and the decoded set all score
  lower than z (tables 1 and 3), and lower than the no-network baselines in 13
  of 18 per-triple comparisons (table 4; the other 5 are *reflects*, all on MD).
  The quantizer and decoder discard separation that z had.
- **The crystal score of 0.87 is not carried by the hinge.** Without the 28
  hinge residues it is 0.87; on those 28 alone it is 0.86. The 28 *strictly
  rigid* residues (same 16 neighbours in every cross-state chain pair, no turn
  of 30° or more) still separate the two crystals: latent 0.78, lowest triple
  0.64; raw descriptor 0.85, lowest triple 0.79. The latent keeps less of the
  rigid-core signal than the descriptor does. Two chains of one crystal cannot
  tell *the state* from *the crystal form* (4AKE and 1AKE are separate
  crystals, refined separately at 2.2 and 2.0 Å), so this is evidence that the
  difference is subtle and spread out, not that it is the state.
- **Token flips locate change worse than z or the raw descriptor do.** Across
  the five proteins where it can be estimated, z moves more at residues whose
  neighbourhood or backbone turned than at rigid ones (AUC 0.69–0.76; mean
  shift ×1.4–1.8), about as the raw descriptor does (0.68–0.76). Token flips
  are enriched less (0.52–0.65), and for the designed hinge hardly at all (0.52).
  Ties cap a discrete measure's AUC, so part of that gap is resolution.
- **Two panel rows are not the clean two states their labels suggest.** The four
  150L chains of T4 lysozyme are not one state: B, C and D are within 0.7 Å of
  each other and A is 1.8–2.2 Å from them and 1.1 Å from 148L. Regrouped that
  way (*post hoc*), the latent separates the two groups modestly (0.65; all 18
  triples above 0.5). The 25 apo calmodulin NMR models differ from each other
  by up to 11.8 Å and are NMR set against X-ray.
- **The designed hinge pair is at the size of a floor measured on other
  proteins.** Token flips 0.34 (AdK crystal copies 0.31, T4L chains 0.35),
  mean latent shift 1.88 (1.95 and 2.45). That is a cross-protein hint, not a
  measurement: the pair has no copies, so it has no floor of its own.

## Part 1: baselines on adenylate kinase

AdK 4AKE (open) and 1AKE (closed), chains A and B of each as four crystal
copies (P=1; 8 triples), and the 0.2 ns MD of `run_0118_4ake_sample` and
`run_0119_1ake_sample` (3 replicas per state, chain A, a frame every 2 ps; 6
ensembles, 36 triples) at one frame and at ten evenly spaced frames.

**Table 1: the held-out test** (chance 0.5; a tie counts ½; `decided` is the
share of residue decisions that were not ties, so a measure that ties a lot is
scored near ½ for not committing, which is a different failure from being wrong).

| measure | crystals, P=1: score (range over triples) | decided | MD, P=1: score (range over triples) | decided | MD, P=10: score (range over triples) | decided |
|---|---|---|---|---|---|---|
| level-0 token (flip) | 0.66 (0.65–0.68) | 45% | 0.54 (0.51–0.58) | 28% | 0.58 (0.54–0.63) | 34% |
| latent z | 0.87 (0.83–0.89) | 100% | 0.62 (0.54–0.68) | 100% | 0.75 (0.66–0.86) | 100% |
| level-0 codeword | 0.70 (0.68–0.71) | 63% | 0.59 (0.53–0.65) | 70% | 0.63 (0.59–0.70) | 64% |
| decoded set (decoder) | 0.65 (0.53–0.72) | 100% | 0.54 (0.42–0.66) | 100% | 0.61 (0.44–0.77) | 100% |
| 16-NN Jaccard (no network) | 0.81 (0.81–0.82) | 71% | 0.65 (0.57–0.74) | 67% | 0.78 (0.67–0.90) | 94% |
| raw descriptor loss (no network) | 0.88 (0.85–0.89) | 100% | 0.56 (0.47–0.65) | 100% | 0.75 (0.61–0.88) | 100% |

**Table 2: same-state against between-state**, mean per residue. The ratio
depends on where a measure's zero is (the raw loss is 5.6 even between two
crystal copies), so measures are compared by AUC and by table 1, not by ratio.
Level-0 codeword distance is 0 wherever the token did not flip.

| measure (mean per residue) | crystals, P=1: same → between | MD, P=1: same → between | MD, P=10: same → between |
|---|---|---|---|
| level-0 token (flip) | 0.31 → 0.63 (×2.05, AUC 0.66) | 0.62 → 0.70 (×1.13, AUC 0.54) | 0.47 → 0.64 (×1.36, AUC 0.58) |
| latent z | 1.95 → 4.26 (×2.19, AUC 0.84) | 3.97 → 4.71 (×1.18, AUC 0.60) | 2.81 → 4.18 (×1.49, AUC 0.69) |
| level-0 codeword | 1.28 → 3.38 (×2.64, AUC 0.69) | 3.03 → 3.75 (×1.24, AUC 0.57) | 2.15 → 3.28 (×1.52, AUC 0.61) |
| 16-NN Jaccard (no network) | 0.04 → 0.17 (×4.21, AUC 0.80) | 0.17 → 0.23 (×1.36, AUC 0.62) | 0.12 → 0.20 (×1.66, AUC 0.70) |
| raw descriptor loss (no network) | 5.63 → 7.96 (×1.41, AUC 0.83) | 8.42 → 8.64 (×1.03, AUC 0.55) | 7.19 → 7.68 (×1.07, AUC 0.66) |

**Table 3: the rule for "adds / reflects / loses", on the per-triple paired
difference of latent z and another measure.** *adds* if the difference is above
0 in every triple and its mean is at least 0.05; *loses* if below 0 in every
triple and the mean is at most −0.05; *reflects* otherwise. The strictness of
"every triple" differs between data sets: 8 crystal triples on 4 chains, 36 MD
triples on 6 ensembles.

| latent z minus … | crystals, P=1 | MD, P=1 | MD, P=10 |
|---|---|---|---|
| level-0 token (flip) | +0.205 [+0.159, +0.238] **adds** | +0.080 [+0.002, +0.143] **adds** | +0.168 [+0.079, +0.257] **adds** |
| level-0 codeword | +0.171 [+0.126, +0.199] **adds** | +0.033 [-0.014, +0.079] **reflects** | +0.122 [+0.054, +0.208] **adds** |
| decoded set (decoder) | +0.219 [+0.131, +0.346] **adds** | +0.076 [-0.084, +0.220] **reflects** | +0.146 [-0.005, +0.318] **reflects** |
| 16-NN Jaccard (no network) | +0.052 [+0.002, +0.079] **adds** | -0.031 [-0.112, +0.056] **reflects** | -0.029 [-0.110, +0.026] **reflects** |
| raw descriptor loss (no network) | -0.009 [-0.056, +0.028] **reflects** | +0.058 [-0.047, +0.145] **reflects** | +0.002 [-0.065, +0.098] **reflects** |

**Table 4 (*post hoc*): the same rule for the quantized outputs against the
no-network baselines.** The rules written beforehand compare only the latent;
this was added after table 1 was seen, to give per-triple differences to the
sentence "the quantizer and decoder lose signal".

| minus … | crystals, P=1: 16-NN Jaccard | crystals, P=1: raw descriptor | MD, P=1: 16-NN Jaccard | MD, P=1: raw descriptor | MD, P=10: 16-NN Jaccard | MD, P=10: raw descriptor |
|---|---|---|---|---|---|---|
| level-0 token (flip) | -0.15 [-0.17, -0.13] **loses** | -0.21 [-0.23, -0.20] **loses** | -0.11 [-0.17, -0.03] **loses** | -0.02 [-0.09, +0.04] **reflects** | -0.20 [-0.29, -0.11] **loses** | -0.17 [-0.28, -0.06] **loses** |
| level-0 codeword | -0.12 [-0.14, -0.10] **loses** | -0.18 [-0.20, -0.16] **loses** | -0.06 [-0.14, +0.01] **reflects** | +0.02 [-0.08, +0.11] **reflects** | -0.15 [-0.24, -0.05] **loses** | -0.12 [-0.23, -0.01] **loses** |
| decoded set (decoder) | -0.17 [-0.29, -0.09] **loses** | -0.23 [-0.32, -0.14] **loses** | -0.11 [-0.20, -0.00] **loses** | -0.02 [-0.10, +0.07] **reflects** | -0.18 [-0.31, -0.07] **loses** | -0.14 [-0.30, +0.00] **reflects** |

**Table 5 (*post hoc, added after review*): where Jaccard commits and where it
ties.** Each score is over the (triple, residue) cells in that group. On the
tied cells Jaccard's score is ½ by definition.

| data set | cells where Jaccard commits | cells where it ties | score where it commits: Jaccard / latent / descriptor / token | score where it ties: Jaccard (½ by definition) / latent / descriptor / token |
|---|---|---|---|---|
| crystals, P=1 | 1213 | 499 | 0.94 / 0.91 / 0.90 / 0.70 | 0.50 / 0.77 / 0.82 / 0.58 |
| MD, P=1 | 5145 | 2559 | 0.73 / 0.66 / 0.59 / 0.55 | 0.50 / 0.53 / 0.51 / 0.51 |
| MD, P=10 | 7239 | 465 | 0.80 / 0.76 / 0.76 / 0.59 | 0.50 / 0.62 / 0.60 / 0.51 |

What this says, and does not:

- Raw descriptor loss, with no network, separates the states as well as the
  latent in every data set. The encoder has not made something that the
  descriptor, which is the encoder's input, lacked, for this question.
- Jaccard, the simplest measure here, is more often right than the latent on
  the cells where it commits, in all three data sets (0.94 against 0.91 on
  crystals, 0.73 against 0.66 and 0.80 against 0.76 on MD at one and ten
  frames); it commits on 71%, 67% and 94% of cells. The latent's edge over it
  on crystals is on cells where Jaccard has nothing to say.
- At one noisy MD frame the latent is nominally ahead of the raw descriptor
  (0.62 against 0.56; AUC 0.60 against 0.55). That is the one place a denoising
  effect would show. It does not clear the rule: the per-triple difference runs
  from −0.047 to +0.145, and Jaccard is ahead of both (0.65).
- Ten frames help every measure, and help the no-network ones as much as or
  more than the latent (P=1 to P=10: latent +0.13, Jaccard +0.13, raw
  descriptor +0.19). The encoder's design for pooling a set of frames does not
  show as an advantage here.
- These are one protein, one pair of states, six ensembles reused across
  triples, and 0.2 ns of implicit-solvent MD from one start per state. The
  ranges across triples are ranges, not confidence intervals.

## Part 1: the strain ablation (crystals)

Classes, made from the structures alone (never from Ensembits): **hinge** is a
median max(|Δφ|,|Δψ|) of at least 30° over the four cross-state chain pairs
(28 residues); **NN-changed** is a different 16-neighbour set in more than half
of those pairs (157); **NN-stable** is identical in all of them (30); the other
27 are mixed; **strictly rigid** is stable and not hinge (28). Two chains of
one state differ in φ/ψ by 30° or more at 7% (open) and 3% (closed) of
residues, and their 16-neighbour sets differ at 32% and 34% of residues, so 30°
sits at the edge of the same-state spread and "NN-changed" includes residues
whose 16th neighbour merely swapped. That is why the rigid class is the strict
one.

**Two things the classes do to the comparison.** The classes come from the same
four chains the held-out test scores, so every "only" row is selected on the
cross-state difference, for every measure alike. And on NN-stable residues the
neighbour set is identical to the other state by definition, so Jaccard is
exactly 0 there and cannot separate anything: its rows below are marked, and
its "adds" verdicts on those rows are guaranteed by the definition, not found.
On "NN-changed only" the selection favours Jaccard instead.

**Table 6: the held-out score on subsets of residues**, with what random
subsets of the same size give for the latent (200 draws, 2.5th to 97.5th
percentile).

| residues kept | n | latent z | raw descriptor | level-0 token | 16-NN Jaccard | latent z on random subsets of that size |
|---|---|---|---|---|---|---|
| all residues | 214 | 0.87 (0.83–0.89) | 0.88 (0.85–0.89) | 0.66 (0.65–0.68) | 0.81 (71% decided) | — |
| without hinge | 186 | 0.87 (0.82–0.90) | 0.87 (0.84–0.89) | 0.67 (0.65–0.69) | 0.81 (70% decided) | 0.87 (0.86–0.88) |
| without NN-changed | 57 | 0.74 (0.58–0.86) | 0.82 (0.72–0.89) | 0.56 (0.54–0.58) | 0.50 (24% decided) | 0.87 (0.82–0.91) |
| without hinge or NN-changed | 54 | 0.73 (0.57–0.85) | 0.81 (0.72–0.89) | 0.55 (0.53–0.57) | 0.50 (24% decided) | 0.87 (0.83–0.91) |
| strictly rigid only | 28 | 0.78 (0.64–0.89) | 0.85 (0.79–1.00) | 0.59 (0.54–0.64) | 0.50 (0% decided) | 0.87 (0.79–0.92) |
| hinge only | 28 | 0.86 (0.79–0.96) | 0.89 (0.82–0.93) | 0.61 (0.57–0.64) | 0.86 (73% decided) | 0.87 (0.81–0.93) |
| NN-changed only | 157 | 0.91 (0.90–0.92) | 0.90 (0.87–0.92) | 0.70 (0.68–0.72) | 0.93 (88% decided) | 0.87 (0.85–0.88) |
| hinge or NN-changed only | 160 | 0.91 (0.90–0.93) | 0.90 (0.88–0.92) | 0.70 (0.68–0.72) | 0.92 (87% decided) | 0.87 (0.85–0.88) |

**Table 7: latent z against the no-network measures on the same subsets.**

| residues kept | n | latent z minus raw descriptor | latent z minus 16-NN Jaccard |
|---|---|---|---|
| all residues | 214 | -0.009 [-0.056, +0.028] **reflects** | +0.052 [+0.002, +0.079] **adds** |
| without hinge | 186 | -0.005 [-0.059, +0.027] **reflects** | +0.059 [+0.005, +0.091] **adds** |
| without NN-changed | 57 | -0.081 [-0.246, +0.035] **reflects** | +0.237 [+0.070, +0.368] **adds** (by construction: Jaccard ties on NN-stable residues) |
| without hinge or NN-changed | 54 | -0.079 [-0.241, +0.037] **reflects** | +0.231 [+0.065, +0.361] **adds** (by construction: Jaccard ties on NN-stable residues) |
| strictly rigid only | 28 | -0.071 [-0.214, +0.107] **reflects** | +0.281 [+0.143, +0.393] **adds** (by construction: Jaccard ties on NN-stable residues) |
| hinge only | 28 | -0.031 [-0.107, +0.071] **reflects** | +0.004 [-0.089, +0.071] **reflects** |
| NN-changed only | 157 | +0.018 [-0.013, +0.051] **reflects** | -0.016 [-0.029, +0.010] **reflects** (selected on Jaccard's own change) |
| hinge or NN-changed only | 160 | +0.015 [-0.012, +0.050] **reflects** | -0.009 [-0.019, +0.016] **reflects** (selected on Jaccard's own change) |

**Table 8: the hinge threshold.**

| hinge threshold | hinge residues | strictly rigid: n | latent | descriptor | hinge only: n | latent | descriptor |
|---|---|---|---|---|---|---|---|
| 20° | 61 | 24 | 0.77 | 0.85 | 61 | 0.85 | 0.86 |
| 30° (primary) | 28 | 28 | 0.78 | 0.85 | 28 | 0.86 | 0.89 |
| 45° | 12 | 30 | 0.78 | 0.86 | 12 | 0.92 | 0.89 |

**Table 9: the same masks (from the crystals) on the MD frames.**

| residues kept (masks from the crystals) | n | P=1 latent | descriptor | Jaccard | P=10 latent | descriptor | Jaccard |
|---|---|---|---|---|---|---|---|
| all residues | 214 | 0.62 | 0.56 | 0.65 | 0.75 | 0.75 | 0.78 |
| strictly rigid only | 28 | 0.52 | 0.52 | 0.56 | 0.69 | 0.68 | 0.65 |
| hinge only | 28 | 0.65 | 0.54 | 0.63 | 0.80 | 0.78 | 0.84 |
| NN-changed only | 157 | 0.65 | 0.57 | 0.69 | 0.78 | 0.78 | 0.83 |

- The hinge does not carry the score: dropping it changes nothing, and it does
  not carry it alone either.
- The **rigid cores leak**, by the rule written beforehand: the strictly rigid
  score is above 0.5 in every one of the 8 triples (latent lowest 0.64, raw
  descriptor lowest 0.79). Where the geometry is the same by neighbours and turns,
  the two crystals still differ measurably: same-state raw-descriptor loss 5.4,
  between-state 7.3. The comparison that is not circular is latent against raw
  descriptor, and there the latent is lower on the strictly rigid residues
  (−0.07 on average) but not in every triple.
- The latent keeps less of it than a random subset would (0.78 against 0.79–0.92
  for 28 residues; 0.73 against 0.83–0.91 for 54). The raw descriptor is inside
  its range for 28 residues and just below it for 54.
- What the leak is cannot be told from these data: refinement and resolution of
  two separate crystals, lattice packing, and ligand-induced strain all differ
  between 4AKE and 1AKE, and so does the state. The threshold does not matter to
  this (20°, 30°, 45° give 0.77, 0.78, 0.78).
- In MD with these masks the rigid residues sit at chance for one frame (0.52)
  and at 0.69 for ten. All replicas start from the crystal of their state, so a
  signal that survives in them can be memory of the start and not the state.

## Part 2: the hinge panel

Crystal and NMR structures, one frame per structure (P=1). Residues are paired
by residue number across every structure of both states; what was left out is in
the mapping table. Where a state has two or more structures they give the
same-state floor, and the held-out test is run (**one-sided** when only one state
has copies: the references come from that state alone). Where neither has,
there is no floor and no held-out test, and the comparison is the enrichment of
each measure at hinge-or-NN-changed residues against strictly rigid ones.
**Jaccard's enrichment is ≈1 by construction** (the class is defined by it) and
is left out of the table; the raw descriptor's is partly so (the descriptor
contains φ/ψ and the neighbour frames) and is shown, to be read with that in
mind.

**Table 10: the comparison across proteins** (between = the two states; same =
copies of one state; "—" where there are none).

| data set | Cα RMSD, Å (all residues, one fit) | 16-NN set changed: between ; same-state | copies A / B | flip: between ; same | latent z: between ; same | Jaccard: between ; same | raw descriptor: between ; same | held-out score: latent / descriptor / Jaccard | enrichment AUC at hinge ∪ NN-changed vs rigid: latent / descriptor |
|---|---|---|---|---|---|---|---|---|---|
| AdK crystals (4AKE → 1AKE), P=1 | 7.01 | 0.79 ; A 0.32; B 0.34 | 2 / 2 | 0.63 ; 0.31 | 4.26 ; 1.95 | 0.17 ; 0.04 | 7.96 ; 5.63 | 0.87 / 0.88 / 0.81 (8 triples) | 0.75 (×1.6 shift) / 0.68 (160 vs 28 residues) |
| AdK MD, P=1 (3 replicas per state) | n/a | n/a | 3 / 3 | 0.70 ; 0.62 | 4.71 ; 3.97 | 0.23 ; 0.17 | 8.64 ; 8.42 | 0.62 / 0.56 / 0.65 (36 triples) | — |
| AdK MD, P=10 (3 replicas per state) | n/a | n/a | 3 / 3 | 0.64 ; 0.47 | 4.18 ; 2.81 | 0.20 ; 0.12 | 7.68 ; 7.19 | 0.75 / 0.75 / 0.78 (36 triples) | — |
| MBP (1OMP → 1ANF), P=1 | 3.77 | 0.53 ; — | 1 / 1 | 0.37 ; — | 2.50 ; — | 0.09 ; — | 6.52 ; — | no copies: not run | 0.76 (×1.7 shift) / 0.75 (202 vs 168 residues) |
| LAO (2LAO → 1LST), P=1 | 4.70 | 0.50 ; — | 1 / 1 | 0.30 ; — | 2.29 ; — | 0.09 ; — | 6.12 ; — | no copies: not run | 0.76 (×1.8 shift) / 0.73 (118 vs 120 residues) |
| calmodulin (1CFC NMR → 1CLL), P=1 | 10.87 | 0.97 ; A 0.52 | 25 / 1 | 0.78 ; 0.38 | 5.92 ; 2.13 | 0.27 ; 0.08 | 8.70 ; 5.22 | 0.95 / 0.91 / 0.89 (600 triples, one-sided) | not estimable |
| T4L (150L → 148L), P=1 | 2.34 | 0.65 ; A 0.52 | 4 / 1 | 0.40 ; 0.35 | 2.73 ; 2.45 | 0.11 ; 0.07 | 7.08 ; 6.77 | 0.58 / 0.57 / 0.60 (12 triples, one-sided) | 0.72 (×1.4 shift) / 0.71 (102 vs 27 residues) |
| T4L regrouped by RMSD (post hoc), P=1 | 2.37 | 0.63 ; A 0.45; B 0.57 | 3 / 2 | 0.42 ; 0.30 | 2.77 ; 2.26 | 0.11 ; 0.06 | 7.15 ; 6.51 | 0.65 / 0.64 / 0.62 (18 triples) | 0.73 (×1.4 shift) / 0.68 (96 vs 26 residues) |
| designed hinge (apo → Zn holo, predicted), P=1 | 2.23 | 0.39 ; — | 1 / 1 | 0.34 ; — | 1.88 ; — | 0.07 ; — | 4.92 ; — | no copies: not run | 0.69 (×1.5 shift) / 0.76 (58 vs 88 residues) |

**Table 11: what was read and what was left out.**

| protein | structures read | residues compared | sequence | left out and why |
|---|---|---|---|---|
| MBP | 1OMP.pdb chain A; 1ANF.pdb chain A | 1–370 (370) | 0 of 370 residues differ between the states | — |
| LAO | 2LAO.pdb chain A; 1LST.pdb chain A | 1–238 (238) | 0 of 238 residues differ between the states | 1LST.pdb: HETATM amino-acid residue [240, 'LYS'] (a bound ligand) left out |
| calmodulin | 1CFC.pdb chain A (25 models) [4 residues left out to match]; 1CLL.pdb chain A | 4–147 (144) | 0 of 144 residues differ between the states | — |
| T4L | 150L.pdb chain A [2 residues left out to match]; 150L.pdb chain B; 150L.pdb chain C; 150L.pdb chain D; 148L.pdb chain E | 1–162 (162) | 4 of 162 residues differ between the states (I6M, T26E, C54T, C97A) | 148L.pdb: residue 163 has no full backbone, left out |
| T4L-regrouped | 150L.pdb chain B; 150L.pdb chain C; 150L.pdb chain D; 150L.pdb chain A [2 residues left out to match]; 148L.pdb chain E | 1–162 (162) | 4 of 162 residues differ between the states (I6M, T26E, C54T, C97A) | 148L.pdb: residue 163 has no full backbone, left out |
| designed | hinge_resequenced_apo_full_atom.pdb chain A; fixed_hinge_C32_C36_H146_Zn_holo_prediction.pdb chain A | 1–146 (146) | 62 of 146 residues differ between the states | — |

Caveats, by protein:

- **AdK.** Chains A and B of a file share a lattice and a ligand state, so
  copies cannot separate state from crystal form. Ap5A (1AKE) is not part of the
  backbone given to the tokenizer.
- **MBP, LAO.** One chain per state: no floor, no held-out test. In 1LST the
  bound lysine is a HETATM residue called LYS (residue 240). The project's
  earlier mdtraj-based loader counts a residue by its name, so it treats the
  ligand as protein: on this file it refuses ("2 protein chains called 'A'"), and
  on a file with no TER record between ligand and chain it would add the lysine
  to the chain without a word (a check builds that case). The panel is read with
  the strict reader (`backbone.read_pdb`, ATOM records only), which leaves the
  lysine out and says so; a check holds the two readers equal where they should
  agree.
- **Calmodulin.** 1CFC is a solution-NMR ensemble of 25 models, 1CLL an X-ray
  structure with four Ca²⁺ and ethanol (not in the backbone); the method and the
  state are confounded, and NMR models are restrained, not measured, coordinates.
  The apo models differ from each other by 0.9–11.8 Å in global Cα RMSD (the
  inter-lobe orientation of apo calmodulin is poorly defined) and from 1CLL by
  6.5–14.0 Å. 141 of 144 residues have a different neighbour set in more than
  half of the 25 model-to-X-ray pairs, so only one residue is strictly rigid and
  the enrichment cannot be estimated. The held-out score (0.95) is one-sided, over
  25 reference models sharing one "other" structure, and its 600 triples are not
  independent. Only residues 4–147 are in both files.
- **T4 lysozyme.** As labelled (150L's four chains against 148L chain E), the
  held-out score is 0.58 and its triples run from 0.36 to 0.69, and
  between-state flips (0.40) are 1.16 times the within-150L rate (0.35). The
  reason is in the per-reference scores: with 150L chain A as the reference the
  latent scores 0.41, and with chains B, C or D 0.63–0.64. Chain A is 1.10 Å
  from 148L chain E but 1.8–2.2 Å from its own crystal mates, which are 0.4–0.7 Å
  from each other. So "150L open, 148L closed" is not a two-state pair; the
  structures fall into {B, C, D} and {A, E}. The *post hoc* row regroups them so
  (3 against 2 copies, 18 triples, two-sided): latent 0.65, all triples above
  0.5; the grouping was chosen from these structures' own RMSDs, which favours
  measures that read global geometry. 148L differs from 150L by four
  substitutions (I6M, T26E, C54T, C97A) and carries a covalently bound
  substrate fragment (not in the backbone); residue 163 of chain E has no
  backbone and chain A of 150L has two extra C-terminal residues, so 1–162 are
  compared.
- **Designed hinge.** The "apo" is a re-sequenced design and the "holo" a
  predicted structure with a Zn²⁺ (not in the backbone); the sequences differ at
  62 of 146 residues, and neither is experimental, so apo against holo is
  confounded with redesign and with prediction. No copies: no floor, no
  held-out test. Hinge class: 4 residues; NN-changed: 57; rigid: 88.

## Where Ensembits adds, reflects or loses

Using the rules above, on this protein and these data:

- **Adds** over a no-network baseline: nothing that survives. The one formal
  "adds" (latent over Jaccard on crystals, +0.05) is the scoring of ties; the
  rows in the ablation where Jaccard is beaten are beaten by definition.
- **Reflects**: the raw descriptor, everywhere: held-out score, enrichment at
  hinge/NN-changed residues (similar in three of the five estimable proteins;
  more in AdK, less in the designed pair), and the way ten frames help. The
  latent follows the neighbourhood and turn changes that the descriptor, its
  input, is made of. Jaccard too, where it commits.
- **Loses** signal: from z to the quantized outputs (token, codeword, decoded
  set), and from the raw measures to those outputs in 13 of 18 comparisons.
  On residues where neighbours and turns did not change, the latent is also
  lower than the raw descriptor on average (−0.07 on the strictly rigid ones),
  though not in every triple.
- **For designed hinges, practically:** read z, not the level-0 token, to say
  *where* something changed; and quote a same-state floor measured on that
  design, because the floors seen here (AdK copies 0.31 token flips, T4L chains
  0.35, MD 0.47–0.62) are as large as the designed pair's apo-to-holo change (0.34).

## Predictions, scored

Written before anything ran (`README.md`).

| prediction | outcome |
|---|---|
| at P=1 on crystals the raw descriptor loss separates at least as well as the latent | **held**: 0.875 against 0.866, difference −0.009 (*reflects*) |
| Jaccard is mostly ties on the crystals and scores near 0.5 with a low decided share | **wrong**: 0.815, 71% decided, right on 94% of those |
| on the strictly rigid residues the latent score falls but stays above 0.5 | **held**: 0.78, above 0.5 in all 8 triples |
| at P=10 the latent might add over the raw measures, because it pools frames | **not supported**: 0.753 against 0.751 (descriptor) and 0.782 (Jaccard) |

## Not done, and limits

- **No MD for the panel.** The task allowed short replicas only under about 15
  minutes. Scaling the measured AdK wall times (18.5 and 22.5 minutes for 214
  residues, 3 × 0.2 ns) by residue count gives roughly 13–15 minutes per state for
  146 or 144 residues and 21–39 for LAO and MBP; these are estimates, not
  measurements. The only two that could fit, the designed pair and calmodulin,
  each hold an ion (Zn²⁺, Ca²⁺) that `openmm.sample` drops unless `keep_hetero`
  is set, which needs force-field templates and has not been tried for Zn here;
  a simulation of the "holo" without its zinc would not be holo. The designed
  pair belongs in its own experiment, with its own floor.
- **P=1 only for the panel**, and one pair of states per protein.
- **The class thresholds sit near the noise.** The 30° hinge threshold is about
  the same-state 95th percentile in AdK; the 16-neighbour set differs between
  copies of one state at 32–34% of residues in AdK and 52% in T4L and
  calmodulin, so "NN-changed" is noisy, most of all for the proteins whose
  copies are not alike.
- **Ties favour the continuous measures.** Counting a tie as ½ penalises the
  discrete ones (Jaccard at P=1, flip, codeword) and caps their enrichment
  AUCs; table 5 separates the two effects for Jaccard.
- **The classes use the same geometry the descriptor is made of**, so the
  descriptor and Jaccard are favoured wherever enrichment is read.
- **Cα RMSD is one global fit** and says little about where a hinge is.
- The raw descriptor loss was measured to be symmetric in the reference and the
  target (no difference at P=1, at most 2e-6 at P=10), so the order of a pair
  does not matter.

## Reproduce

```sh
cd projects/ensembits-eval
# structures: public PDB ids into data/03-hinge-panel/ (git-ignored); the AdK and designed pair are in data/inputs/
../../.venvs/ensembits-eval/bin/python -I experiments/03-baselines-and-hinge-panel/run.py adk --open-run run_0118_4ake_sample --closed-run run_0119_1ake_sample
../../.venvs/ensembits-eval/bin/python -I experiments/03-baselines-and-hinge-panel/run.py panel
../../.venvs/ensembits-eval/bin/python -I experiments/03-baselines-and-hinge-panel/run.py report
```

The two MD results cite `run_0118_4ake_sample` (spec `71b4bb8f…`) and
`run_0119_1ake_sample` (spec `8ad6d523…`), code revision `4a25171+dirty`.
