# Experiment 04: a single-chain, one-frame hinge benchmark for Ensembits

Ensembits `bioemu_cath_misato_lam10` at commit `99ce2047dbee8f752b50439a29ea6095c93be320`, run on CPU on 2026-12-22. One frame per structure (P = 1): no molecular dynamics, no ensembles, no decoder. `README.md` in the experiment directory holds the pairing criteria, the metric definitions, the decision rule and six predictions, all written before any score was computed. This file reports what the run found against them. The frames are static PDB structures, so the result cites no ensemble (`ensembles: []`, with the reason in `scores.result.json`).

## What it found

1. **The P = 1 floor is not small.** Two separate X-ray entries of one protein in one state differ, per residue, by a median whole-protein-mean latent shift of **1.67** (IQR 1.29 to 2.00, range 0.67 to 3.02, 35 proteins) and flip a median of **26%** of level-0 tokens (IQR 18% to 33%, range 4% to 51%). Between cryo-EM entries it is higher: z **2.50**, flip **48%** (12 proteins; the five controls that do not share a paper with the movers have z 3.36 and flip 65%). The floor rises with the worse resolution of the two entries (Spearman +0.62 for z over the 35 X-ray controls).
2. **Movers separate from same-state controls, but not better than the cheap baselines.** AUC of the whole-protein mean, X-ray (32 movers / 35 controls): z **0.92** (0.84 to 0.97), Jaccard **0.98**, raw descriptor 0.91, codeword 0.90, token flip 0.86. Cryo-EM (13 / 12): z 0.94, Jaccard 0.98, descriptor 0.89, codeword 0.92, flip 0.87. Above the controls' 90th percentile of z (2.44), 20 of the 32 X-ray movers sit and 12 do not (for Jaccard, 32 of 32 sit above its own 90th percentile; descriptor 19, flip 15); above the largest control value, 3.02, only 9 do. The 12 below the 90th percentile include four of the six periplasmic-binding-protein-like pairs (GGBP, GluA2, LAO and LIVBP) and USHA, whose domains turn 89°.
3. **The size of the shift follows how many residues changed neighbourhood and the resolution, not how far the domains moved.** Across the 45 movers, z against the fraction of residues whose 16-neighbour set changed: Spearman **+0.97**; against global Cα RMSD **+0.22** (p 0.14); against domain rotation angle **+0.15** (p 0.39, 36 movers with a domain). Within X-ray alone these are +0.25 and +0.33 (p 0.09); within cryo-EM alone −0.10 and −0.63. Among the 32 X-ray movers z against resolution is +0.63.
4. **Where z beats the level-0 token.** Inside a protein, at hinge residues (a backbone turn of 30° or more) against unchanged ones, z has median AUC **0.85** against the flip's **0.65** (X-ray, 29 movers), a mean difference of +0.17 (+0.16 to +0.19): *adds*. Across proteins the gain is small: AUC +0.05 (+0.004 to +0.10) in X-ray, *adds* by a lower end of 0.004; in cryo-EM +0.07 (0.00 to +0.19), *reflects*. The codeword keeps most of z's whole-protein separation (*reflects*) and loses at localization (0.75).
5. **Against Jaccard and the raw descriptor.** Whole-protein separation: z *loses* to Jaccard (X-ray −0.067, −0.122 to −0.023; X-ray plus cryo-EM −0.069; the 17 proteins that have both a mover and a control −0.149) and *reflects* the descriptor (+0.003, −0.027 to +0.032). Localization of hinge residues: z *adds* over Jaccard (+0.10) and *reflects* the descriptor in X-ray (+0.010) but *loses* to it in cryo-EM (−0.083). Nowhere does z clearly add to the descriptor it was computed from. Both localization comparisons are partly built in (see Caveats).

"*reflects*" means the experiment could not tell, not that the two are equal.

The pairs, in short: 108 proposed, 92 pass every rule and were scored, none of them incomplete. 32 X-ray and 13 cryo-EM movers, one per protein family; 35 X-ray and 12 cryo-EM controls, each from two separate PDB entries.

## Predictions, against what happened

| # | prediction (written before scoring) | outcome |
|---|---|---|
| 1 | z, descriptor and Jaccard all have AUC above 0.8 and none is clearly ahead; flip and codeword are lower than z | **partly wrong.** All three are above 0.8, but Jaccard is clearly ahead of z (*loses*, X-ray). Flip is below z; the codeword is not clearly below |
| 2 | median same-state control flip rate above 0.2 | **held.** X-ray 0.26, cryo-EM 0.48 |
| 3 | hinge residues above unchanged ones, AUC 0.6 to 0.85 for z and the descriptor, flip lower | **held.** X-ray z 0.85, descriptor 0.82, flip 0.65; cryo-EM z 0.71, descriptor 0.80, flip 0.55 |
| 4 | strictly rigid cores of movers shift more than those of controls, AUC 0.55 to 0.8 | **held in direction, at the top of the range in size.** X-ray z 0.81 (0.69 to 0.90), descriptor 0.82; cryo-EM z 0.78. Resolution is a third explanation that this run does not separate |
| 5 | z and flip correlate positively with Cα RMSD (ρ above 0.5) and with the NN-changed fraction | **NN-changed fraction held** (z +0.97, flip +0.93 across the movers). **Cα RMSD held only when controls are included** (+0.77, +0.64), which mostly reflects the mover/control split; across the 45 movers alone it is +0.22 and +0.10 |
| 6 | none made for cryo-EM against X-ray or for closure against twist | see below |

## 1. What was scored

{{pairs}}

The 16 pairs that did not pass, each with its reason, are in `pairs_manifest.csv` (`included`, `exclusion_reason`). By rule: four movers under 1.5 Å Cα RMSD (P450 BM3 1.35, PMM/PGM 1.26, rat PEPCK 1.09 and, in cryo-EM, NPC1 1.46); controls over 2.5 Å or with a dynamic domain of 10° or more (myosin II, serum albumin, two cryo-EM controls); two controls and one mover refused by the strict reader (insertion codes in trypsin 1C5P and TEM-1 1XPB, no residue with N, CA and C in EPSPS 1EPS); a sequence that is 96.3% identical (TGAK control); one control in the same 30% family as another with better resolution; and three decisions recorded in the README before any score (the AdK stand-in, the G-protein-bound μ-opioid pair and the nucleic-acid-dependent Cas9 pair).

Adenylate kinase enters through a named exception: the PDB's assembly 1 for 4AKE is a two-chain asymmetric unit and the protein is a monomer in solution; the brief names AdK and experiments 02 and 03 use this pair.

## 2. The same-state floor and the separation of movers

The floor and the AUCs are in tables A2 and A3. In words:

- **X-ray, 35 controls.** Whole-protein mean per measure, median (IQR): z 1.67 (1.29 to 2.00), flip 0.26 (0.18 to 0.33), codeword 1.22 (0.75 to 1.45), Jaccard 0.04 (0.03 to 0.05), descriptor 4.92 (4.06 to 5.55); Cα RMSD 0.45 Å (0.33 to 0.74). **X-ray movers:** z 2.62 (2.29 to 3.26), flip 0.41 (0.37 to 0.49), Jaccard 0.09 (0.08 to 0.13), Cα RMSD 4.1 Å (2.7 to 6.6).
- **Cryo-EM, 12 controls and 13 movers.** Controls: z 2.50 (2.05 to 2.98), flip 0.48 (0.41 to 0.57), Cα RMSD 0.82 Å. Movers: z 4.11 (3.81 to 4.33), flip 0.67 (0.63 to 0.72), Cα RMSD 5.3 Å. For seven of the twelve controls the two entries come from the same paper, and may share a starting model: their median z is 2.06 (1.73 to 2.76), against 3.36 for the five that do not. The cryo-EM floor is therefore probably nearer 3.4 than 2.5; with five controls the separation interval is wide (z 0.85, 0.60 to 1.00).
- **The median and the 90th percentile of the flip carry nothing.** Per protein the flip is 0 or 1 at every residue, so its median per protein is 0 or 1 and its 90th percentile is 1 for nearly every protein: the AUC of the flip's median is 0.61 and of its 90th percentile 0.53. Use its mean.
- **Cα RMSD is not evidence.** Movers were required to have Cα RMSD of at least 1.5 Å and controls at most 2.5 Å, so its AUC of 0.99 to 1.00 only says the rule worked. It is shown as a yardstick.
- **Pooling X-ray with cryo-EM lowers every AUC** (z 0.88) because cryo-EM controls sit near X-ray movers. Report them apart.

**Checks made after seeing the tables (post hoc, descriptive, nothing decided on them).** X-ray movers are of worse resolution than X-ray controls (table A10), and the floor rises with resolution (also A10), so some of the separation could be resolution. Restricting to pairs with both entries at 2.2 Å or better leaves z at 0.97 (0.92 to 1.00) and Jaccard at 1.00 (18 movers / 29 controls). Giving each mover the nearest-resolution control within 0.3 Å (23 pairs) lowers z to 0.85 (0.72 to 0.95), Jaccard 0.96 (0.91 to 1.00), flip 0.79, descriptor 0.84; z is above its own control in 22 of 23 pairs. The separation survives; its size depends on how resolution is handled, and the ordering Jaccard above z does not change.

## 3. Which hinge types Ensembits tracks

Table A7 gives each category's median, range and n for the whole-protein z, the flip, Jaccard, the descriptor and Cα RMSD, with the macro-average (one vote per family, and with the fold groups as one vote) in A8.

- **By rotation angle**, X-ray (5 movers below 20°, 10 between 20° and 45°, 12 above 45°, 5 with no domain found): z median 2.33, 2.56, 2.79 and 4.14. The medians rise with the angle and the ranges overlap (medium 1.80 to 4.70, large 2.03 to 4.24); Spearman z against angle is +0.33 (p 0.09, 27 movers), against Jaccard's +0.49 (p 0.009) and the descriptor's +0.40 (p 0.04). Cryo-EM (1, 4, 4 and 4 movers): 4.24, 4.14, 3.82 and 4.41, with ρ −0.63 (p 0.07, 9 movers): a handful of large membrane proteins, not a finding. Pooled, as pre-registered, ρ is +0.15 (p 0.39). The per-method correlations were added after the pooled ones were seen. The nine with no domain found are not hinges: P-gp, NTCP, SERT and ferroportin in cryo-EM, and ARF6 (a switch), PAI-1 (a serpin latency transition), rhodopsin, and the lipases CRL and RML. As a group they score highest and have the highest NN-changed fractions (0.35 to 0.96; CRL, at 0.35, is the exception and scores 2.20).
- **Closure or twist**: X-ray closure-dominated 23 movers, z median 2.50 (1.80 to 4.70), twist-dominated 4, z 2.74 (2.47 to 3.71); cryo-EM closure-dominated 8, z 4.06, twist-dominated 1. No difference is visible and four is too few to say. The closure share is this project's own measure, not DynDom's (DynDom is not on PyPI; see README).
- **By NN-changed fraction**: no mover has a fraction below 0.30. The 23 high ones have z 4.11 (2.75 to 5.19), the 22 mid ones 2.38 (1.80 to 2.91): the biggest split in the table, and the NN-changed fraction is what Jaccard is made of.
- **Tracked least well.** The textbook closure pairs. GGBP (31°, z 1.80), USHA (89°, 9.5 Å, z 2.03), LIVBP (58°, z 2.04), GluA2 (21°, z 2.18), LAO (52°, z 2.29), MBP (36°, z 2.50) and lactoferrin (37°, z 2.62) all sit inside the range of the same-state X-ray controls (up to 3.02), and GGBP, USHA, LIVBP, GluA2 and LAO are at or below the controls' 90th percentile of 2.44 (MBP at 2.50 and lactoferrin at 2.62 are just above it). A likely reason, not tested here: their domains turn as rigid bodies, so most residues keep their 16 neighbours (NN-changed 0.34 to 0.53), and a local descriptor sees the hinge and the contact interface and little else. Jaccard does no better on three of them: GGBP (0.061), GluA2 (0.064) and LIVBP (0.072) are below its control maximum of 0.086.
- **Tracked best, in absolute terms.** The high-NN-changed movers: TGAK (z 4.70, 85% changed), ARF6 (4.74), NTCP (5.19), rhodopsin (4.29), AdK (4.24; 54° closure, 79% changed), SERCA (3.92).
- **Cryo-EM against X-ray** is confounded with membrane against soluble (all 13 cryo-EM movers are membrane proteins), with resolution (median worse entry 3.5 Å against 2.2 Å) and with size (median 1000 against 392 residues). Its z, flip and Jaccard are all higher for movers and for controls. Not a statement about cryo-EM as such.

## 4. Where z beats the level-0 token

- **Across proteins** (AUC of the whole-protein mean, z minus flip): X-ray +0.051 (+0.004 to +0.104), *adds* by a lower end of 0.004; cryo-EM +0.071 (0.000 to +0.186), *reflects*; X-ray plus cryo-EM +0.075, *adds*; cryo-EM controls from other papers only +0.169, *adds*. z minus codeword: *reflects* in every group (point estimates +0.01 to +0.05).
- **Within a protein**, hinge against unchanged residues (A4): z AUC 0.85 against flip 0.65 and codeword 0.75 in X-ray; 0.71 against 0.55 and 0.65 in cryo-EM. Fold-enrichment is 2.3 for z, 1.8 for flip and 2.6 for the codeword in X-ray.
- **In the rigid cores** (A6), z minus flip is +0.046 (−0.024 to +0.119): *reflects* (pooled with cryo-EM it is +0.050 (+0.002 to +0.101), which the rule calls *adds*, by a hair: one control more or less moved it across).

The token flip discards the size of a shift and keeps only whether it crossed a codebook boundary. The cost shows within a protein, much less across them.

## 5. Where Ensembits adds, reflects or loses against Jaccard and the raw descriptor

| question | z against Jaccard | z against the descriptor |
|---|---|---|
| separate movers from controls, X-ray | **loses** (−0.067) | reflects (+0.003) |
| separate movers from controls, cryo-EM | reflects (−0.045, upper end 0.000) | reflects (+0.045) |
| separate them, the 17 families with both | **loses** (−0.149) | reflects (+0.014) |
| localize hinge residues, X-ray | **adds** (+0.103) | reflects (+0.010) |
| localize hinge residues, cryo-EM | **adds** (+0.081) | **loses** (−0.083) |
| shift in strictly rigid cores | Jaccard is 0 there by construction, not decided | reflects (−0.019) |

All differences are in AUC. Where a cell says *adds* or *loses* it is by the rule in the README.

Read plainly: at P = 1 the latent keeps most of what its input descriptor can say, and never says clearly more. Counting how many of a residue's 16 nearest Cα atoms changed, with no network, separates two conformations from two repeats of one at least as well as z does. What z does that Jaccard cannot is point at residues whose backbone torsions changed, which a neighbour count does not see.

## Caveats

- **Both localization comparisons are partly built in.** The hinge class is defined by a change of backbone torsion of 30° or more. The descriptor contains a torsion term and the encoder reads torsions, so the class favours z and the descriptor over Jaccard, which has no torsion in it. The README said the class "does not use the neighbour sets", which is true, but it does not make the comparison neutral. The whole-protein comparison is built in the other way: labels came from Cα RMSD, and Jaccard follows the same Cα geometry. Neither direction is a clean test.
- **Resolution** (post hoc): see section 2. The movers' structures are of worse resolution than the controls', the floor rises with it, and z, the NN-changed fraction and Jaccard all rise with it among movers (ρ +0.52 to +0.63) while Cα RMSD does not (+0.19). The 16-neighbour set changes with small coordinate differences when a neighbour sits at the boundary, so some of "the number of residues that changed neighbourhood" is probably noise, not motion: the same-state X-ray controls change the neighbour set of 11% to 53% of their residues. The rigid-core result (A6) cannot tell strain from resolution.
- **Movers and controls share structures.** For 20 mover/control pairs (14 X-ray, 6 cryo-EM) one entry is in both, for example MBP's 1ANF in the mover 1OMP/1ANF and the control 1ANF/7MQ7. The bootstrap resamples movers and controls separately and does not know this, so the intervals are probably a little too narrow where the families are matched.
- **The controls are same-state by their entries' records, not by measurement.** Six of the twelve cryo-EM controls differ in a bound ligand (PepT1 with and without the dipeptide Ala-Phe, OCT1 apo against thiamine, Pdr5 with and without rhodamine 6G, CFTR with and without lumacaftor, P-gp with taxol against vincristine, ferroportin with hepcidin against minihepcidin); the README's same-ligand rule was written for X-ray controls only. The highest X-ray control, rhodopsin 1U19/3C9L (z 3.02, Cα RMSD 2.36 Å), sits just inside the 2.5 Å limit and is the reason the largest control value is not a stable line (see the correction below). The noisiest cryo-EM control (GAT1, 7Y7Z against 7SK2, NN-changed 0.82) may differ in more than noise; it stays, because removing it after seeing the score would be selecting on the outcome. X-ray controls from one lab or one crystal form (MurA, MurD, LAO, lactoferrin, PEPCK, DapF) may understate the floor.
- **Not all 45 movers are hinges.** The nine with no domain found are listed above. They were kept because they passed rules written before any score; they are marked in every table.
- **The hinge geometry is a stand-in for DynDom** (not installable). Its angle and closure share were checked against MBP (36°, 98% closure) and AdK (54°, 38°, 16°) and MBP's 36° is close to the DynDom database's value of about 35°, which is from memory and was not looked up. "Domain found" fires at small angles in controls (up to 9.5°), so it is not a detector.
- **Cryo-EM state labels come from entry titles**; five targets are over 1300 residues; 15 of 16 proposed movers were membrane proteins.
- **Residues:** those beside a numbering or bond break are masked from every summary and still go to the model; modified residues (MSE, SEP, KCX, PTR and others) and HETATM amino acids (one lysine in 1LST, for instance) are dropped by the strict reader; the first ~120 residues of MRP1 are `UNK` and are treated as wildcards. Chains other than A: 1FTJ:B, 1N0V:C, 3MDJ:B, 3Q02:B, 6W4S:F and others.
- **Statistics.** Intervals are percentile bootstrap over proteins, seed 0, 4000 draws, no correction for the number of verdicts in the tables (57, counting those marked by construction). One "adds" (z over the flip, X-ray) has a lower end of 0.004 and would not survive any sensible correction; the pooled rigid-core comparison above shows how near the margin a verdict can sit. A comparison over fewer than eight proteins is not decided, and an AUC needs four proteins in each group.
- **Nothing here is about function.** No affinity, no mechanism. The numbers say how much a tokenizer's per-residue description changed between two deposited structures.

## What was checked

- **Reproduction of experiment 03.** Before any scoring `run.py score` scores MBP and LAO from experiment 03's files with this experiment's code and requires its five between-state means to match experiment 03's `panel.result.json` to 1e-6: the largest difference was 1.1e-7 (MBP) and 2.3e-7 (LAO).
- **Unit checks.** `check_domains` (domain-fit on synthetic hinges), `check_hingebench` (alignment, masking, the AUC and bootstrap by hand, the verdict rule, the island rule), `check_layout` (16 rules) and the project's eight checks pass.
- **`verify_pairs.py`, by the author, on three real pairs** (the P-gp cryo-EM mover and control, and the ERAP1 X-ray mover): the loaded coordinates equal an independent ATOM-only parse; no HETATM residue is loaded; the 16 nearest neighbours equal a brute-force search; neighbour counts are integers and Jaccard equals the exact fraction to 1e-15; the five measures change by less than 1e-3 when one structure is moved rigidly. Its limit on the displacement of an aligned residue (35 Å) was too loose to catch the alignment fault below.
- **An independent check by a separate Opus agent**, run on the first scoring's outputs, given them and the README and told to write its own parser, aligner and neighbour search. Using three pairs of its choice (argK, PGK, ferroportin) it reproduced residue counts, aligned counts, Cα RMSD, the NN-changed fraction and the mean Jaccard; found no exact tie at the 16th neighbour in any of 182 structures; recomputed the AUCs and the control floors from `per_protein_results.csv` by brute force and matched that report's; and checked method, resolution and assembly of ten entries against RCSB. It also found three faults, all in the alignment, described next. It was not run again on the corrected outputs; instead the figures it gave for the faulty pairs without the misaligned residues (ferroportin: Cα RMSD 1.660 Å, NN-changed 0.6063, Jaccard 0.1038; VMAT2: 383 aligned, 3.482 Å) agree with the corrected run, and the author recomputed every AUC of the corrected table with a naive double loop and matched it.
- **Correction after the first scoring.** The agent found that the aligner paired a few residues across a gap in the numbering when the sequence let it: ferroportin 6W4S A237 and G238 with 8BZY 289 and 290 (27 and 19 Å apart after the global fit), VMAT2 123 to 125 with 51 to 53, and ERAP1 557 with 552. The author's own scan then found a fourth (MRP1, residue 104). The fix is `hingebench.drop_islands`: an aligned run shorter than five residues at a numbering offset other than the chain's usual one is dropped. Applied to every pair: four pairs changed (by at most 0.13 in any whole-protein mean), and one control, rhodopsin 1U19/3C9L, which the faulty alignment had put at 2.52 Å, is under the 2.5 Å limit at 2.36 Å and is included. The manifest was re-frozen (old SHA-256 `bae14f3e…`, new `4e428666…`) and everything was rescored; every number in this report is from the corrected run. The first run's numbers are not kept except that its headline AUCs moved by 0.00 to 0.02 and the X-ray control maximum moved from 2.60 to 3.02. The correction is also recorded in the experiment README, section "Corrected after the first scoring".
- **Two columns had one name.** `ca_rmsd_A` meant the RMSD over all aligned residues in the manifest (the pairing rules use it) and over the unmasked residues in the results (every analysis uses it); they differ by up to 0.7 Å. They are now `ca_rmsd_aligned_A` and `ca_rmsd_unmasked_A`.
- **One near-tie.** In the cryo-EM P5A-ATPase pair the Jaccard differs from an exact integer computation in the fifth decimal (0.14149 against 0.14140) because two neighbours of one residue are 3e-6 Å apart and the tokenizer's float32 coordinates order them the other way. No exact tie exists in any structure.

## Reproduce

```sh
cd projects/ensembits-eval
.venvs/ensembits-eval/bin/python -I experiments/04-single-chain-hinge-benchmark/curate.py   # network: RCSB records and files
.venvs/ensembits-eval/bin/python -I experiments/04-single-chain-hinge-benchmark/run.py geometry   # rules that need coordinates
.venvs/ensembits-eval/bin/python -I experiments/04-single-chain-hinge-benchmark/run.py freeze     # SHA-256 of the manifest
.venvs/ensembits-eval/bin/python -I experiments/04-single-chain-hinge-benchmark/run.py score      # the five measures (CPU, ~30 s)
.venvs/ensembits-eval/bin/python -I experiments/04-single-chain-hinge-benchmark/run.py report     # this file and the CSVs
```

---

# Tables

## A1. Every pair

One row per proposed pair, with its entries, chains, method, resolution, length, sequence differences, ligand state, source, geometry and the reason for any exclusion: `results/04-single-chain-hinge-benchmark/pairs_manifest.csv`. One row per scored pair with all five measures and the geometry: `per_protein_results.csv`. Medians, means and ranges by category and by group, controls included: `summary_by_type.csv`. Every AUC, difference and verdict: `evaluations.csv`.

## A2. Whole-protein floors and movers: median (IQR) and range of each measure's mean over residues

{{floors}}

## A3. AUC that a random mover scores above a random control (mean, median, 90th percentile of the per-residue shift)

{{auc}}

## A3b. z against each other measure, on the AUC of the mean

{{verdicts}}

## A4. Localization: hinge residues against backbone-unchanged residues (median AUC and fold-enrichment over movers)

{{loc_b}}

{{loc_b_verdicts}}

## A5. Localization: moving residues (hinge or neighbour set changed) against strictly rigid ones

Jaccard and the descriptor are defined from the same neighbour sets as the class, so their numbers are by construction and not decided.

{{loc_a}}

{{loc_a_verdicts}}

## A6. Whole-protein shift inside the strictly rigid core, movers against controls

{{rigid}}

{{rigid_verdicts}}

## A7. Movers by type

{{types}}

## A8. Macro-average, one vote per family and one per fold group

{{macro}}

## A9. Correlations across proteins (Spearman)

{{correlations}}

## A10. Checks made after the first look (post hoc, descriptive)

Resolution of the worse of the two entries:

{{posthoc_resolution}}

Rank correlations with resolution:

{{posthoc_spearman}}

AUC by resolution stratum:

{{posthoc_strata}}

Movers above the largest control value and above the controls' 90th percentile:

{{posthoc_detection}}

## A11. Every protein

{{proteins}}
