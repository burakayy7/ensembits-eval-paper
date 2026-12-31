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

| role | subgroup | proposed | pass every rule | scored |
|---|---|---|---|---|
| mover | cryo-EM | 16 | 13 | 13 |
| mover | X-ray | 37 | 32 | 32 |
| control | cryo-EM | 14 | 12 | 12 |
| control | X-ray | 41 | 35 | 35 |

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

| group | pairs | n | measure (whole-protein mean) | median (IQR) | range |
|---|---|---|---|---|---|
| X-ray | same-state controls | 35 | L0 token flip | 0.26 (0.18–0.33) | 0.04–0.51 |
| X-ray | same-state controls | 35 | latent z | 1.67 (1.29–2.00) | 0.67–3.02 |
| X-ray | same-state controls | 35 | L0 codeword | 1.22 (0.75–1.45) | 0.15–2.69 |
| X-ray | same-state controls | 35 | 16-NN Jaccard | 0.04 (0.03–0.05) | 0.01–0.09 |
| X-ray | same-state controls | 35 | raw descriptor | 4.92 (4.06–5.55) | 2.07–6.55 |
| X-ray | same-state controls | 35 | global Cα RMSD | 0.45 (0.33–0.74) | 0.09–2.36 |
| cryo-EM | same-state controls | 12 | L0 token flip | 0.48 (0.41–0.57) | 0.36–0.72 |
| cryo-EM | same-state controls | 12 | latent z | 2.50 (2.05–2.98) | 1.73–4.08 |
| cryo-EM | same-state controls | 12 | L0 codeword | 2.14 (1.72–2.58) | 1.44–3.66 |
| cryo-EM | same-state controls | 12 | 16-NN Jaccard | 0.07 (0.06–0.09) | 0.05–0.14 |
| cryo-EM | same-state controls | 12 | raw descriptor | 6.05 (5.59–6.57) | 4.71–7.70 |
| cryo-EM | same-state controls | 12 | global Cα RMSD | 0.82 (0.51–1.33) | 0.32–2.33 |
| X-ray + cryo-EM | same-state controls | 47 | L0 token flip | 0.32 (0.22–0.42) | 0.04–0.72 |
| X-ray + cryo-EM | same-state controls | 47 | latent z | 1.81 (1.44–2.40) | 0.67–4.08 |
| X-ray + cryo-EM | same-state controls | 47 | L0 codeword | 1.44 (0.92–1.75) | 0.15–3.66 |
| X-ray + cryo-EM | same-state controls | 47 | 16-NN Jaccard | 0.05 (0.03–0.06) | 0.01–0.14 |
| X-ray + cryo-EM | same-state controls | 47 | raw descriptor | 5.24 (4.52–5.97) | 2.07–7.70 |
| X-ray + cryo-EM | same-state controls | 47 | global Cα RMSD | 0.54 (0.38–0.85) | 0.09–2.36 |
| X-ray, only proteins that have both a mover and a control | same-state controls | 17 | L0 token flip | 0.33 (0.25–0.37) | 0.18–0.51 |
| X-ray, only proteins that have both a mover and a control | same-state controls | 17 | latent z | 1.96 (1.59–2.37) | 1.33–3.02 |
| X-ray, only proteins that have both a mover and a control | same-state controls | 17 | L0 codeword | 1.41 (1.12–1.62) | 0.74–2.69 |
| X-ray, only proteins that have both a mover and a control | same-state controls | 17 | 16-NN Jaccard | 0.05 (0.04–0.06) | 0.03–0.09 |
| X-ray, only proteins that have both a mover and a control | same-state controls | 17 | raw descriptor | 5.51 (4.76–6.10) | 3.82–6.55 |
| X-ray, only proteins that have both a mover and a control | same-state controls | 17 | global Cα RMSD | 0.73 (0.48–1.00) | 0.28–2.36 |
| X-ray, controls from different papers only | same-state controls | 33 | L0 token flip | 0.26 (0.18–0.34) | 0.04–0.51 |
| X-ray, controls from different papers only | same-state controls | 33 | latent z | 1.74 (1.24–2.05) | 0.67–3.02 |
| X-ray, controls from different papers only | same-state controls | 33 | L0 codeword | 1.23 (0.75–1.46) | 0.15–2.69 |
| X-ray, controls from different papers only | same-state controls | 33 | 16-NN Jaccard | 0.04 (0.03–0.05) | 0.01–0.09 |
| X-ray, controls from different papers only | same-state controls | 33 | raw descriptor | 5.02 (3.97–5.59) | 2.07–6.55 |
| X-ray, controls from different papers only | same-state controls | 33 | global Cα RMSD | 0.48 (0.32–0.75) | 0.09–2.36 |
| cryo-EM, controls from different papers only | same-state controls | 5 | L0 token flip | 0.65 (0.54–0.66) | 0.48–0.72 |
| cryo-EM, controls from different papers only | same-state controls | 5 | latent z | 3.36 (2.85–3.51) | 2.55–4.08 |
| cryo-EM, controls from different papers only | same-state controls | 5 | L0 codeword | 3.04 (2.43–3.12) | 2.24–3.66 |
| cryo-EM, controls from different papers only | same-state controls | 5 | 16-NN Jaccard | 0.09 (0.08–0.10) | 0.07–0.14 |
| cryo-EM, controls from different papers only | same-state controls | 5 | raw descriptor | 6.87 (6.43–7.04) | 5.75–7.70 |
| cryo-EM, controls from different papers only | same-state controls | 5 | global Cα RMSD | 1.14 (0.82–1.33) | 0.81–1.33 |
| X-ray | movers | 32 | L0 token flip | 0.41 (0.37–0.49) | 0.23–0.76 |
| X-ray | movers | 32 | latent z | 2.62 (2.29–3.26) | 1.80–4.74 |
| X-ray | movers | 32 | L0 codeword | 2.02 (1.71–2.49) | 1.00–4.07 |
| X-ray | movers | 32 | 16-NN Jaccard | 0.09 (0.08–0.13) | 0.06–0.24 |
| X-ray | movers | 32 | raw descriptor | 6.67 (6.00–6.90) | 5.17–8.72 |
| X-ray | movers | 32 | global Cα RMSD | 4.13 (2.73–6.62) | 1.59–22.86 |
| cryo-EM | movers | 13 | L0 token flip | 0.67 (0.63–0.72) | 0.56–0.87 |
| cryo-EM | movers | 13 | latent z | 4.11 (3.81–4.33) | 3.22–5.19 |
| cryo-EM | movers | 13 | L0 codeword | 3.60 (3.25–3.79) | 2.68–4.83 |
| cryo-EM | movers | 13 | 16-NN Jaccard | 0.17 (0.15–0.19) | 0.10–0.25 |
| cryo-EM | movers | 13 | raw descriptor | 7.48 (6.97–7.83) | 6.33–8.23 |
| cryo-EM | movers | 13 | global Cα RMSD | 5.25 (4.14–6.86) | 1.66–11.24 |
| X-ray + cryo-EM | movers | 45 | L0 token flip | 0.49 (0.39–0.63) | 0.23–0.87 |
| X-ray + cryo-EM | movers | 45 | latent z | 2.91 (2.43–4.11) | 1.80–5.19 |
| X-ray + cryo-EM | movers | 45 | L0 codeword | 2.39 (1.77–3.42) | 1.00–4.83 |
| X-ray + cryo-EM | movers | 45 | 16-NN Jaccard | 0.11 (0.09–0.17) | 0.06–0.25 |
| X-ray + cryo-EM | movers | 45 | raw descriptor | 6.85 (6.23–7.50) | 5.17–8.72 |
| X-ray + cryo-EM | movers | 45 | global Cα RMSD | 4.28 (3.04–6.86) | 1.59–22.86 |
| X-ray, only proteins that have both a mover and a control | movers | 17 | L0 token flip | 0.39 (0.34–0.55) | 0.23–0.70 |
| X-ray, only proteins that have both a mover and a control | movers | 17 | latent z | 2.47 (2.29–3.13) | 1.80–4.29 |
| X-ray, only proteins that have both a mover and a control | movers | 17 | L0 codeword | 1.79 (1.65–2.65) | 1.00–3.87 |
| X-ray, only proteins that have both a mover and a control | movers | 17 | 16-NN Jaccard | 0.09 (0.08–0.11) | 0.06–0.19 |
| X-ray, only proteins that have both a mover and a control | movers | 17 | raw descriptor | 6.30 (6.00–6.90) | 5.17–7.88 |
| X-ray, only proteins that have both a mover and a control | movers | 17 | global Cα RMSD | 3.73 (2.50–4.70) | 1.76–14.12 |
| X-ray, controls from different papers only | movers | 32 | L0 token flip | 0.41 (0.37–0.49) | 0.23–0.76 |
| X-ray, controls from different papers only | movers | 32 | latent z | 2.62 (2.29–3.26) | 1.80–4.74 |
| X-ray, controls from different papers only | movers | 32 | L0 codeword | 2.02 (1.71–2.49) | 1.00–4.07 |
| X-ray, controls from different papers only | movers | 32 | 16-NN Jaccard | 0.09 (0.08–0.13) | 0.06–0.24 |
| X-ray, controls from different papers only | movers | 32 | raw descriptor | 6.67 (6.00–6.90) | 5.17–8.72 |
| X-ray, controls from different papers only | movers | 32 | global Cα RMSD | 4.13 (2.73–6.62) | 1.59–22.86 |
| cryo-EM, controls from different papers only | movers | 13 | L0 token flip | 0.67 (0.63–0.72) | 0.56–0.87 |
| cryo-EM, controls from different papers only | movers | 13 | latent z | 4.11 (3.81–4.33) | 3.22–5.19 |
| cryo-EM, controls from different papers only | movers | 13 | L0 codeword | 3.60 (3.25–3.79) | 2.68–4.83 |
| cryo-EM, controls from different papers only | movers | 13 | 16-NN Jaccard | 0.17 (0.15–0.19) | 0.10–0.25 |
| cryo-EM, controls from different papers only | movers | 13 | raw descriptor | 7.48 (6.97–7.83) | 6.33–8.23 |
| cryo-EM, controls from different papers only | movers | 13 | global Cα RMSD | 5.25 (4.14–6.86) | 1.66–11.24 |

## A3. AUC that a random mover scores above a random control (mean, median, 90th percentile of the per-residue shift)

| group | movers / controls | measure | AUC of the mean | AUC of the median | AUC of the 90th pct |
|---|---|---|---|---|---|
| X-ray | 32 / 35 | global Cα RMSD | 0.99 (0.98–1.00) | – | – |
| X-ray | 32 / 35 | latent z | 0.92 (0.84–0.97) | 0.90 (0.82–0.96) | 0.94 (0.87–0.98) |
| X-ray | 32 / 35 | L0 token flip | 0.86 (0.77–0.94) | 0.61 (0.53–0.69) | 0.53 (0.50–0.57) |
| X-ray | 32 / 35 | L0 codeword | 0.90 (0.82–0.97) | 0.61 (0.54–0.69) | 0.93 (0.86–0.98) |
| X-ray | 32 / 35 | 16-NN Jaccard | 0.98 (0.95–1.00) | 0.80 (0.71–0.89) | 0.95 (0.90–0.99) |
| X-ray | 32 / 35 | raw descriptor | 0.91 (0.84–0.97) | 0.91 (0.83–0.96) | 0.96 (0.91–0.99) |
| cryo-EM | 13 / 12 | global Cα RMSD | 0.99 (0.94–1.00) | – | – |
| cryo-EM | 13 / 12 | latent z | 0.94 (0.82–1.00) | 0.92 (0.79–1.00) | 0.94 (0.84–1.00) |
| cryo-EM | 13 / 12 | L0 token flip | 0.87 (0.68–1.00) | 0.79 (0.67–0.92) | 0.50 (0.50–0.50) |
| cryo-EM | 13 / 12 | L0 codeword | 0.92 (0.78–1.00) | 0.92 (0.78–1.00) | 0.94 (0.83–1.00) |
| cryo-EM | 13 / 12 | 16-NN Jaccard | 0.98 (0.92–1.00) | 0.73 (0.58–0.86) | 0.98 (0.93–1.00) |
| cryo-EM | 13 / 12 | raw descriptor | 0.89 (0.74–0.99) | 0.92 (0.77–1.00) | 0.93 (0.81–1.00) |
| X-ray + cryo-EM | 45 / 47 | global Cα RMSD | 0.99 (0.98–1.00) | – | – |
| X-ray + cryo-EM | 45 / 47 | latent z | 0.88 (0.80–0.94) | 0.85 (0.77–0.92) | 0.90 (0.83–0.95) |
| X-ray + cryo-EM | 45 / 47 | L0 token flip | 0.80 (0.71–0.89) | 0.67 (0.58–0.76) | 0.52 (0.50–0.55) |
| X-ray + cryo-EM | 45 / 47 | L0 codeword | 0.84 (0.76–0.92) | 0.69 (0.60–0.77) | 0.89 (0.82–0.95) |
| X-ray + cryo-EM | 45 / 47 | 16-NN Jaccard | 0.94 (0.90–0.98) | 0.78 (0.70–0.86) | 0.93 (0.89–0.97) |
| X-ray + cryo-EM | 45 / 47 | raw descriptor | 0.88 (0.81–0.94) | 0.88 (0.80–0.94) | 0.95 (0.90–0.98) |
| X-ray, only proteins that have both a mover and a control | 17 / 17 | global Cα RMSD | 0.99 (0.96–1.00) | – | – |
| X-ray, only proteins that have both a mover and a control | 17 / 17 | latent z | 0.82 (0.67–0.94) | 0.80 (0.63–0.93) | 0.88 (0.76–0.98) |
| X-ray, only proteins that have both a mover and a control | 17 / 17 | L0 token flip | 0.75 (0.57–0.89) | 0.62 (0.50–0.74) | 0.50 (0.50–0.50) |
| X-ray, only proteins that have both a mover and a control | 17 / 17 | L0 codeword | 0.78 (0.61–0.92) | 0.63 (0.51–0.75) | 0.85 (0.71–0.97) |
| X-ray, only proteins that have both a mover and a control | 17 / 17 | 16-NN Jaccard | 0.97 (0.90–1.00) | 0.74 (0.59–0.88) | 0.93 (0.84–1.00) |
| X-ray, only proteins that have both a mover and a control | 17 / 17 | raw descriptor | 0.80 (0.65–0.93) | 0.79 (0.63–0.92) | 0.91 (0.81–0.98) |
| X-ray, controls from different papers only | 32 / 33 | global Cα RMSD | 0.99 (0.98–1.00) | – | – |
| X-ray, controls from different papers only | 32 / 33 | latent z | 0.91 (0.83–0.97) | 0.89 (0.81–0.96) | 0.93 (0.87–0.98) |
| X-ray, controls from different papers only | 32 / 33 | L0 token flip | 0.86 (0.76–0.94) | 0.61 (0.53–0.69) | 0.53 (0.50–0.58) |
| X-ray, controls from different papers only | 32 / 33 | L0 codeword | 0.90 (0.81–0.96) | 0.61 (0.53–0.70) | 0.93 (0.85–0.98) |
| X-ray, controls from different papers only | 32 / 33 | 16-NN Jaccard | 0.98 (0.95–1.00) | 0.80 (0.70–0.89) | 0.95 (0.89–0.99) |
| X-ray, controls from different papers only | 32 / 33 | raw descriptor | 0.91 (0.83–0.96) | 0.90 (0.82–0.96) | 0.95 (0.90–0.99) |
| cryo-EM, controls from different papers only | 13 / 5 | global Cα RMSD | 1.00 (1.00–1.00) | – | – |
| cryo-EM, controls from different papers only | 13 / 5 | latent z | 0.85 (0.60–1.00) | 0.82 (0.54–1.00) | 0.86 (0.63–1.00) |
| cryo-EM, controls from different papers only | 13 / 5 | L0 token flip | 0.68 (0.35–0.94) | 0.60 (0.50–0.80) | 0.50 (0.50–0.50) |
| cryo-EM, controls from different papers only | 13 / 5 | L0 codeword | 0.80 (0.54–0.98) | 0.80 (0.52–0.98) | 0.86 (0.63–1.00) |
| cryo-EM, controls from different papers only | 13 / 5 | 16-NN Jaccard | 0.95 (0.82–1.00) | 0.63 (0.50–0.82) | 0.96 (0.88–1.00) |
| cryo-EM, controls from different papers only | 13 / 5 | raw descriptor | 0.75 (0.48–0.97) | 0.82 (0.52–1.00) | 0.86 (0.66–1.00) |

## A3b. z against each other measure, on the AUC of the mean

| group | latent z against | AUC z | AUC other | difference (95% bootstrap) | verdict |
|---|---|---|---|---|---|
| X-ray | L0 token flip | 0.92 | 0.86 | +0.051 (+0.004 to +0.104) | adds |
| X-ray | L0 codeword | 0.92 | 0.90 | +0.014 (-0.024 to +0.055) | reflects |
| X-ray | 16-NN Jaccard | 0.92 | 0.98 | -0.067 (-0.122 to -0.023) | loses |
| X-ray | raw descriptor | 0.92 | 0.91 | +0.003 (-0.027 to +0.032) | reflects |
| cryo-EM | L0 token flip | 0.94 | 0.87 | +0.071 (+0.000 to +0.186) | reflects |
| cryo-EM | L0 codeword | 0.94 | 0.92 | +0.019 (+0.000 to +0.071) | reflects |
| cryo-EM | 16-NN Jaccard | 0.94 | 0.98 | -0.045 (-0.122 to +0.000) | reflects |
| cryo-EM | raw descriptor | 0.94 | 0.89 | +0.045 (-0.013 to +0.135) | reflects |
| X-ray + cryo-EM | L0 token flip | 0.88 | 0.80 | +0.075 (+0.037 to +0.117) | adds |
| X-ray + cryo-EM | L0 codeword | 0.88 | 0.84 | +0.032 (+0.005 to +0.062) | reflects |
| X-ray + cryo-EM | 16-NN Jaccard | 0.88 | 0.94 | -0.069 (-0.110 to -0.035) | loses |
| X-ray + cryo-EM | raw descriptor | 0.88 | 0.88 | -0.005 (-0.035 to +0.022) | reflects |
| X-ray, only proteins that have both a mover and a control | L0 token flip | 0.82 | 0.75 | +0.069 (-0.028 to +0.187) | reflects |
| X-ray, only proteins that have both a mover and a control | L0 codeword | 0.82 | 0.78 | +0.038 (-0.045 to +0.138) | reflects |
| X-ray, only proteins that have both a mover and a control | 16-NN Jaccard | 0.82 | 0.97 | -0.149 (-0.270 to -0.048) | loses |
| X-ray, only proteins that have both a mover and a control | raw descriptor | 0.82 | 0.80 | +0.014 (-0.038 to +0.076) | reflects |
| X-ray, controls from different papers only | L0 token flip | 0.91 | 0.86 | +0.052 (+0.002 to +0.107) | adds |
| X-ray, controls from different papers only | L0 codeword | 0.91 | 0.90 | +0.013 (-0.027 to +0.056) | reflects |
| X-ray, controls from different papers only | 16-NN Jaccard | 0.91 | 0.98 | -0.071 (-0.126 to -0.026) | loses |
| X-ray, controls from different papers only | raw descriptor | 0.91 | 0.91 | +0.003 (-0.029 to +0.034) | reflects |
| cryo-EM, controls from different papers only | L0 token flip | 0.85 | 0.68 | +0.169 (+0.031 to +0.369) | adds |
| cryo-EM, controls from different papers only | L0 codeword | 0.85 | 0.80 | +0.046 (+0.000 to +0.154) | reflects |
| cryo-EM, controls from different papers only | 16-NN Jaccard | 0.85 | 0.95 | -0.108 (-0.262 to +0.000) | reflects |
| cryo-EM, controls from different papers only | raw descriptor | 0.85 | 0.75 | +0.092 (-0.046 to +0.277) | reflects |

## A4. Localization: hinge residues against backbone-unchanged residues (median AUC and fold-enrichment over movers)

| movers | measure | movers estimable | median AUC | IQR | median fold-enrichment |
|---|---|---|---|---|---|
| X-ray | latent z | 29 | 0.85 | 0.78–0.90 | 2.3 |
| X-ray | L0 token flip | 29 | 0.65 | 0.61–0.71 | 1.8 |
| X-ray | L0 codeword | 29 | 0.75 | 0.70–0.80 | 2.6 |
| X-ray | 16-NN Jaccard | 29 | 0.75 | 0.64–0.80 | 2.4 |
| X-ray | raw descriptor | 29 | 0.82 | 0.76–0.90 | 1.3 |
| cryo-EM | latent z | 13 | 0.71 | 0.67–0.77 | 1.6 |
| cryo-EM | L0 token flip | 13 | 0.55 | 0.51–0.57 | 1.1 |
| cryo-EM | L0 codeword | 13 | 0.65 | 0.64–0.69 | 1.5 |
| cryo-EM | 16-NN Jaccard | 13 | 0.63 | 0.59–0.65 | 1.4 |
| cryo-EM | raw descriptor | 13 | 0.80 | 0.76–0.83 | 1.3 |
| X-ray + cryo-EM | latent z | 42 | 0.79 | 0.74–0.89 | 1.9 |
| X-ray + cryo-EM | L0 token flip | 42 | 0.63 | 0.56–0.69 | 1.5 |
| X-ray + cryo-EM | L0 codeword | 42 | 0.71 | 0.65–0.77 | 2.2 |
| X-ray + cryo-EM | 16-NN Jaccard | 42 | 0.69 | 0.63–0.77 | 2.0 |
| X-ray + cryo-EM | raw descriptor | 42 | 0.82 | 0.76–0.86 | 1.3 |

| movers | latent z against | n | mean difference of AUC (95% bootstrap) | verdict |
|---|---|---|---|---|
| X-ray | L0 token flip | 29 | +0.174 (+0.159 to +0.188) | adds |
| X-ray | L0 codeword | 29 | +0.092 (+0.072 to +0.111) | adds |
| X-ray | 16-NN Jaccard | 29 | +0.103 (+0.080 to +0.134) | adds |
| X-ray | raw descriptor | 29 | +0.010 (-0.005 to +0.025) | reflects |
| cryo-EM | L0 token flip | 13 | +0.177 (+0.156 to +0.196) | adds |
| cryo-EM | L0 codeword | 13 | +0.063 (+0.046 to +0.080) | adds |
| cryo-EM | 16-NN Jaccard | 13 | +0.081 (+0.058 to +0.108) | adds |
| cryo-EM | raw descriptor | 13 | -0.083 (-0.102 to -0.063) | loses |
| X-ray + cryo-EM | L0 token flip | 42 | +0.175 (+0.163 to +0.187) | adds |
| X-ray + cryo-EM | L0 codeword | 42 | +0.083 (+0.068 to +0.099) | adds |
| X-ray + cryo-EM | 16-NN Jaccard | 42 | +0.097 (+0.078 to +0.119) | adds |
| X-ray + cryo-EM | raw descriptor | 42 | -0.019 (-0.037 to -0.001) | reflects |

## A5. Localization: moving residues (hinge or neighbour set changed) against strictly rigid ones

Jaccard and the descriptor are defined from the same neighbour sets as the class, so their numbers are by construction and not decided.

| movers | measure | movers estimable | median AUC | IQR | median fold-enrichment |
|---|---|---|---|---|---|
| X-ray | latent z | 32 | 0.75 | 0.72–0.78 | 1.7 |
| X-ray | L0 token flip | 32 | 0.60 | 0.58–0.62 | 1.6 |
| X-ray | L0 codeword | 32 | 0.62 | 0.60–0.65 | 2.0 |
| X-ray | 16-NN Jaccard (by construction) | 32 | 0.99 | 0.98–0.99 | – |
| X-ray | raw descriptor (by construction) | 32 | 0.73 | 0.70–0.76 | 1.3 |
| cryo-EM | latent z | 13 | 0.73 | 0.71–0.76 | 1.6 |
| cryo-EM | L0 token flip | 13 | 0.59 | 0.58–0.61 | 1.3 |
| cryo-EM | L0 codeword | 13 | 0.64 | 0.63–0.66 | 1.7 |
| cryo-EM | 16-NN Jaccard (by construction) | 13 | 0.99 | 0.98–0.99 | – |
| cryo-EM | raw descriptor (by construction) | 13 | 0.73 | 0.70–0.74 | 1.2 |
| X-ray + cryo-EM | latent z | 45 | 0.75 | 0.72–0.76 | 1.7 |
| X-ray + cryo-EM | L0 token flip | 45 | 0.59 | 0.58–0.62 | 1.5 |
| X-ray + cryo-EM | L0 codeword | 45 | 0.63 | 0.60–0.65 | 1.8 |
| X-ray + cryo-EM | 16-NN Jaccard (by construction) | 45 | 0.99 | 0.98–0.99 | – |
| X-ray + cryo-EM | raw descriptor (by construction) | 45 | 0.73 | 0.70–0.76 | 1.3 |

| movers | latent z against | n | mean difference of AUC (95% bootstrap) | verdict |
|---|---|---|---|---|
| X-ray | L0 token flip | 32 | +0.152 (+0.142 to +0.162) | adds |
| X-ray | L0 codeword | 32 | +0.129 (+0.118 to +0.140) | adds |
| X-ray | 16-NN Jaccard | 32 | -0.237 (-0.250 to -0.224) | by construction, not decided |
| X-ray | raw descriptor | 32 | +0.022 (+0.013 to +0.032) | by construction, not decided |
| cryo-EM | L0 token flip | 13 | +0.140 (+0.118 to +0.160) | adds |
| cryo-EM | L0 codeword | 13 | +0.077 (+0.049 to +0.098) | adds |
| cryo-EM | 16-NN Jaccard | 13 | -0.253 (-0.277 to -0.232) | by construction, not decided |
| cryo-EM | raw descriptor | 13 | +0.016 (-0.002 to +0.036) | by construction, not decided |
| X-ray + cryo-EM | L0 token flip | 45 | +0.149 (+0.139 to +0.158) | adds |
| X-ray + cryo-EM | L0 codeword | 45 | +0.114 (+0.100 to +0.126) | adds |
| X-ray + cryo-EM | 16-NN Jaccard | 45 | -0.242 (-0.253 to -0.230) | by construction, not decided |
| X-ray + cryo-EM | raw descriptor | 45 | +0.021 (+0.012 to +0.029) | by construction, not decided |

## A6. Whole-protein shift inside the strictly rigid core, movers against controls

| group | movers / controls | measure | median over movers' cores | median over controls' cores | AUC mover vs control |
|---|---|---|---|---|---|
| X-ray | 32 / 35 | latent z | 1.926 | 1.434 | 0.81 (0.69–0.90) |
| X-ray | 32 / 35 | L0 token flip | 0.329 | 0.214 | 0.76 (0.64–0.87) |
| X-ray | 32 / 35 | L0 codeword | 1.433 | 0.902 | 0.76 (0.64–0.86) |
| X-ray | 32 / 35 | raw descriptor | 5.616 | 4.368 | 0.82 (0.72–0.91) |
| X-ray | 32 / 35 | 16-NN Jaccard (0 by construction) | 0.000 | 0.000 | 0.50 (0.50–0.50) |
| cryo-EM | 13 / 12 | latent z | 2.634 | 2.022 | 0.78 (0.56–0.96) |
| cryo-EM | 13 / 12 | L0 token flip | 0.527 | 0.377 | 0.71 (0.48–0.92) |
| cryo-EM | 13 / 12 | L0 codeword | 2.151 | 1.568 | 0.76 (0.53–0.94) |
| cryo-EM | 13 / 12 | raw descriptor | 6.395 | 5.410 | 0.78 (0.56–0.95) |
| cryo-EM | 13 / 12 | 16-NN Jaccard (0 by construction) | 0.000 | 0.000 | 0.50 (0.50–0.50) |
| X-ray + cryo-EM | 45 / 47 | latent z | 2.038 | 1.532 | 0.77 (0.67–0.86) |
| X-ray + cryo-EM | 45 / 47 | L0 token flip | 0.376 | 0.279 | 0.72 (0.61–0.82) |
| X-ray + cryo-EM | 45 / 47 | L0 codeword | 1.610 | 1.197 | 0.72 (0.62–0.83) |
| X-ray + cryo-EM | 45 / 47 | raw descriptor | 5.825 | 4.831 | 0.80 (0.70–0.89) |
| X-ray + cryo-EM | 45 / 47 | 16-NN Jaccard (0 by construction) | 0.000 | 0.000 | 0.50 (0.50–0.50) |

| group | latent z against | difference in AUC (95% bootstrap) | verdict |
|---|---|---|---|
| X-ray | L0 token flip | +0.046 (-0.024 to +0.119) | reflects |
| X-ray | L0 codeword | +0.048 (-0.019 to +0.121) | reflects |
| X-ray | raw descriptor | -0.019 (-0.059 to +0.015) | reflects |
| cryo-EM | L0 token flip | +0.071 (-0.013 to +0.179) | reflects |
| cryo-EM | L0 codeword | +0.019 (-0.051 to +0.103) | reflects |
| cryo-EM | raw descriptor | +0.006 (-0.096 to +0.109) | reflects |
| X-ray + cryo-EM | L0 token flip | +0.050 (+0.002 to +0.101) | adds |
| X-ray + cryo-EM | L0 codeword | +0.044 (+0.000 to +0.092) | reflects |
| X-ray + cryo-EM | raw descriptor | -0.033 (-0.075 to +0.003) | reflects |

## A7. Movers by type

| grouping | category | movers | n | latent z: median (range) | L0 flip: median (range) | Jaccard median | descriptor median | Cα RMSD median |
|---|---|---|---|---|---|---|---|---|
| rotation angle | large (>45°) | both | 16 | 3.23 (2.03–4.24) | 0.48 (0.29–0.67) | 0.126 | 6.87 | 9.41 |
| rotation angle | large (>45°) | X-ray | 12 | 2.79 (2.03–4.24) | 0.43 (0.29–0.62) | 0.101 | 6.76 | 9.41 |
| rotation angle | large (>45°) | cryo-EM | 4 | 3.82 (3.54–4.00) | 0.64 (0.61–0.67) | 0.159 | 7.47 | 8.96 |
| rotation angle | medium (20–45°) | both | 14 | 2.79 (1.80–4.70) | 0.47 (0.23–0.76) | 0.104 | 6.79 | 3.75 |
| rotation angle | medium (20–45°) | X-ray | 10 | 2.56 (1.80–4.70) | 0.39 (0.23–0.76) | 0.089 | 6.61 | 3.65 |
| rotation angle | medium (20–45°) | cryo-EM | 4 | 4.14 (3.22–4.42) | 0.68 (0.56–0.74) | 0.180 | 6.96 | 5.52 |
| rotation angle | none found | both | 9 | 4.29 (2.20–5.19) | 0.63 (0.32–0.87) | 0.186 | 7.58 | 4.14 |
| rotation angle | none found | X-ray | 5 | 4.14 (2.20–4.74) | 0.59 (0.32–0.70) | 0.166 | 7.51 | 3.62 |
| rotation angle | none found | cryo-EM | 4 | 4.41 (3.26–5.19) | 0.70 (0.63–0.87) | 0.191 | 7.86 | 4.22 |
| rotation angle | small (<20°) | both | 6 | 2.38 (2.24–4.24) | 0.40 (0.33–0.70) | 0.083 | 6.11 | 2.03 |
| rotation angle | small (<20°) | X-ray | 5 | 2.33 (2.24–2.83) | 0.39 (0.33–0.49) | 0.082 | 6.00 | 1.89 |
| rotation angle | small (<20°) | cryo-EM | 1 | 4.24 (4.24–4.24) | 0.70 (0.70–0.70) | 0.163 | 7.48 | 3.37 |
| closure or twist | closure-dominated | both | 31 | 2.83 (1.80–4.70) | 0.47 (0.23–0.76) | 0.102 | 6.72 | 4.28 |
| closure or twist | closure-dominated | X-ray | 23 | 2.50 (1.80–4.70) | 0.40 (0.23–0.76) | 0.089 | 6.52 | 3.77 |
| closure or twist | closure-dominated | cryo-EM | 8 | 4.06 (3.22–4.42) | 0.66 (0.56–0.74) | 0.167 | 7.46 | 6.00 |
| closure or twist | none found | both | 9 | 4.29 (2.20–5.19) | 0.63 (0.32–0.87) | 0.186 | 7.58 | 4.14 |
| closure or twist | none found | X-ray | 5 | 4.14 (2.20–4.74) | 0.59 (0.32–0.70) | 0.166 | 7.51 | 3.62 |
| closure or twist | none found | cryo-EM | 4 | 4.41 (3.26–5.19) | 0.70 (0.63–0.87) | 0.191 | 7.86 | 4.22 |
| closure or twist | twist-dominated | both | 5 | 2.89 (2.47–3.83) | 0.43 (0.37–0.63) | 0.104 | 6.76 | 11.24 |
| closure or twist | twist-dominated | X-ray | 4 | 2.74 (2.47–3.71) | 0.41 (0.37–0.46) | 0.101 | 6.76 | 10.16 |
| closure or twist | twist-dominated | cryo-EM | 1 | 3.83 (3.83–3.83) | 0.63 (0.63–0.63) | 0.165 | 7.44 | 11.24 |
| NN-changed fraction | high (≥0.60) | both | 23 | 4.11 (2.75–5.19) | 0.63 (0.37–0.87) | 0.171 | 7.50 | 4.30 |
| NN-changed fraction | high (≥0.60) | X-ray | 10 | 4.03 (2.75–4.74) | 0.60 (0.37–0.76) | 0.169 | 7.55 | 4.20 |
| NN-changed fraction | high (≥0.60) | cryo-EM | 13 | 4.11 (3.22–5.19) | 0.67 (0.56–0.87) | 0.171 | 7.48 | 5.25 |
| NN-changed fraction | mid (0.30–0.60) | both | 22 | 2.38 (1.80–2.91) | 0.39 (0.23–0.51) | 0.088 | 6.22 | 3.75 |
| NN-changed fraction | mid (0.30–0.60) | X-ray | 22 | 2.38 (1.80–2.91) | 0.39 (0.23–0.51) | 0.088 | 6.22 | 3.75 |

## A8. Macro-average, one vote per family and one per fold group

| movers | measure | families | macro-average, one vote per family | fold groups | with fold groups as one vote |
|---|---|---|---|---|---|
| X-ray | latent z | 32 | 2.892 | 24 | 3.058 |
| X-ray | L0 token flip | 32 | 0.444 | 24 | 0.472 |
| X-ray | L0 codeword | 32 | 2.242 | 24 | 2.419 |
| X-ray | 16-NN Jaccard | 32 | 0.111 | 24 | 0.119 |
| X-ray | raw descriptor | 32 | 6.592 | 24 | 6.733 |
| cryo-EM | latent z | 13 | 4.047 | 6 | 4.131 |
| cryo-EM | L0 token flip | 13 | 0.679 | 6 | 0.700 |
| cryo-EM | L0 codeword | 13 | 3.535 | 6 | 3.651 |
| cryo-EM | 16-NN Jaccard | 13 | 0.171 | 6 | 0.174 |
| cryo-EM | raw descriptor | 13 | 7.435 | 6 | 7.432 |
| X-ray + cryo-EM | latent z | 45 | 3.225 | 29 | 3.253 |
| X-ray + cryo-EM | L0 token flip | 45 | 0.512 | 29 | 0.514 |
| X-ray + cryo-EM | L0 codeword | 45 | 2.616 | 29 | 2.647 |
| X-ray + cryo-EM | 16-NN Jaccard | 45 | 0.128 | 29 | 0.128 |
| X-ray + cryo-EM | raw descriptor | 45 | 6.835 | 29 | 6.849 |

## A9. Correlations across proteins (Spearman)

| against | over | n | latent z | L0 flip | L0 codeword | Jaccard | descriptor |
|---|---|---|---|---|---|---|---|
| global Cα RMSD | movers | 45 | +0.22 (p 0.142) | +0.10 (p 0.493) | +0.18 (p 0.245) | +0.37 (p 0.013) | +0.30 (p 0.042) |
| global Cα RMSD | X-ray movers | 32 | +0.25 (p 0.168) | +0.09 (p 0.622) | +0.21 (p 0.252) | +0.40 (p 0.024) | +0.27 (p 0.135) |
| global Cα RMSD | cryo-EM movers | 13 | -0.10 (p 0.748) | -0.19 (p 0.529) | -0.18 (p 0.566) | +0.07 (p 0.831) | +0.29 (p 0.344) |
| global Cα RMSD | movers + controls | 92 | +0.77 (p 0.000) | +0.64 (p 0.000) | +0.71 (p 0.000) | +0.85 (p 0.000) | +0.78 (p 0.000) |
| rotation angle | movers | 36 | +0.15 (p 0.391) | +0.03 (p 0.856) | +0.12 (p 0.480) | +0.31 (p 0.069) | +0.26 (p 0.125) |
| rotation angle | X-ray movers | 27 | +0.33 (p 0.088) | +0.14 (p 0.489) | +0.32 (p 0.105) | +0.49 (p 0.009) | +0.40 (p 0.038) |
| rotation angle | cryo-EM movers | 9 | -0.63 (p 0.067) | -0.42 (p 0.265) | -0.60 (p 0.088) | -0.35 (p 0.356) | +0.18 (p 0.637) |
| NN-changed fraction | movers | 45 | +0.97 (p 0.000) | +0.93 (p 0.000) | +0.96 (p 0.000) | +0.95 (p 0.000) | +0.95 (p 0.000) |
| NN-changed fraction | X-ray movers | 32 | +0.95 (p 0.000) | +0.88 (p 0.000) | +0.93 (p 0.000) | +0.93 (p 0.000) | +0.94 (p 0.000) |
| NN-changed fraction | cryo-EM movers | 13 | +0.95 (p 0.000) | +0.88 (p 0.000) | +0.90 (p 0.000) | +0.87 (p 0.000) | +0.83 (p 0.000) |
| NN-changed fraction | movers + controls | 92 | +0.97 (p 0.000) | +0.94 (p 0.000) | +0.96 (p 0.000) | +0.97 (p 0.000) | +0.96 (p 0.000) |

## A10. Checks made after the first look (post hoc, descriptive)

Resolution of the worse of the two entries:

| pairs | n | resolution of the worse of the two entries, median (range) Å |
|---|---|---|
| xray control | 35 | 1.77 (1.27 to 2.72) |
| xray mover | 32 | 2.15 (1.50 to 2.95) |
| em control | 12 | 3.28 (2.70 to 3.90) |
| em mover | 13 | 3.47 (2.90 to 3.90) |

Rank correlations with resolution:

| set | n | Spearman ρ (p) |
|---|---|---|
| X-ray controls: latent z against resolution | 35 | +0.62 (p 0.000) |
| X-ray controls: L0 token flip against resolution | 35 | +0.53 (p 0.001) |
| X-ray controls: 16-NN Jaccard against resolution | 35 | +0.61 (p 0.000) |
| X-ray controls: raw descriptor against resolution | 35 | +0.61 (p 0.000) |
| X-ray movers: latent z against resolution | 32 | +0.63 (p 0.000) |
| X-ray movers: L0 token flip against resolution | 32 | +0.62 (p 0.000) |
| X-ray movers: 16-NN Jaccard against resolution | 32 | +0.55 (p 0.001) |
| X-ray movers: raw descriptor against resolution | 32 | +0.61 (p 0.000) |
| X-ray movers: Cα RMSD against resolution | 32 | +0.19 (p 0.303) |
| X-ray movers: NN-changed fraction against resolution | 32 | +0.52 (p 0.002) |
| X-ray movers: NN-changed fraction against Cα RMSD | 32 | +0.22 (p 0.237) |
| X-ray movers: latent z against Cα RMSD | 32 | +0.25 (p 0.168) |

AUC by resolution stratum:

| set | movers / controls | latent z | L0 token flip | L0 codeword | 16-NN Jaccard | raw descriptor | global Cα RMSD |
|---|---|---|---|---|---|---|---|
| X-ray, all | 32 / 35 | 0.92 (0.84–0.97) | 0.86 (0.77–0.94) | 0.90 (0.82–0.97) | 0.98 (0.95–1.00) | 0.91 (0.84–0.97) | 0.99 (0.98–1.00) |
| X-ray, both entries at 2.2 Å or better | 18 / 29 | 0.97 (0.92–1.00) | 0.87 (0.76–0.96) | 0.93 (0.84–0.99) | 1.00 (1.00–1.00) | 0.95 (0.88–0.99) | 1.00 (1.00–1.00) |
| X-ray, both entries at 2.0 Å or better | 14 / 25 | 0.97 (0.91–1.00) | 0.87 (0.75–0.97) | 0.91 (0.81–0.99) | 1.00 (1.00–1.00) | 0.94 (0.86–0.99) | 1.00 (1.00–1.00) |
| X-ray, each mover with the control nearest in resolution (within 0.3 Å, one control used once) | 23 / 23 | 0.85 (0.72–0.95) | 0.79 (0.65–0.91) | 0.84 (0.71–0.94) | 0.96 (0.91–1.00) | 0.84 (0.71–0.93) | 0.99 (0.97–1.00) |

Movers above the largest control value and above the controls' 90th percentile:

| set | measure | movers | above the largest control value | above the controls' 90th percentile |
|---|---|---|---|---|
| X-ray | L0 token flip | 32 | 8 (> 0.509) | 15 (> 0.431) |
| X-ray | latent z | 32 | 9 (> 3.02) | 20 (> 2.44) |
| X-ray | L0 codeword | 32 | 7 (> 2.69) | 20 (> 1.77) |
| X-ray | 16-NN Jaccard | 32 | 22 (> 0.0861) | 32 (> 0.0598) |
| X-ray | raw descriptor | 32 | 18 (> 6.55) | 19 (> 6.31) |
| X-ray | global Cα RMSD | 32 | 26 (> 2.36) | 32 (> 1.16) |
| cryo-EM | L0 token flip | 13 | 3 (> 0.721) | 7 (> 0.656) |
| cryo-EM | latent z | 13 | 7 (> 4.08) | 11 (> 3.51) |
| cryo-EM | L0 codeword | 13 | 6 (> 3.66) | 10 (> 3.12) |
| cryo-EM | 16-NN Jaccard | 13 | 10 (> 0.142) | 13 (> 0.0984) |
| cryo-EM | raw descriptor | 13 | 4 (> 7.7) | 9 (> 7.04) |
| cryo-EM | global Cα RMSD | 13 | 12 (> 2.33) | 12 (> 1.92) |

## A11. Every protein

| role |  | family | entries | residues | RMSD Å | angle° | NN-changed | z | flip | codeword | Jaccard | descriptor |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| mov | EM | ABC exporter, ABCB (P-gp) | 7A69/6C0V | 1150 | 6.8 | none | 0.83 | 4.33 | 0.68 | 3.70 | 0.194 | 7.83 |
| mov | EM | ABC, ABCC1 (MRP1) | 5UJ9/6BHU | 1271 | 11.1 | 60 | 0.79 | 4.00 | 0.67 | 3.44 | 0.175 | 7.50 |
| mov | EM | ABC, ABCC7 (CFTR) | 5UAK/6MSM | 1122 | 7.5 | 23 | 0.86 | 4.42 | 0.74 | 3.84 | 0.189 | 8.07 |
| mov | EM | ABC, ABCG full transporter | 7P03/7P06 | 1297 | 5.3 | 68 | 0.76 | 3.81 | 0.65 | 3.29 | 0.154 | 7.65 |
| mov | EM | MFS (Spns2) | 8EX4/8EX5 | 410 | 4.3 | 30 | 0.78 | 4.16 | 0.72 | 3.79 | 0.171 | 6.97 |
| mov | EM | P2A-ATPase (SERCA2b) | 6LLE/6LLY | 1000 | 11.2 | 97 | 0.75 | 3.83 | 0.63 | 3.25 | 0.165 | 7.44 |
| mov | EM | P5A-ATPase (Spf1) | 6XMP/6XMT | 1074 | 6.8 | 42 | 0.68 | 3.22 | 0.56 | 2.68 | 0.141 | 6.95 |
| mov | EM | P5B-ATPase (ATP13A2) | 7M5V/7M5X | 978 | 6.9 | 55 | 0.71 | 3.54 | 0.61 | 2.97 | 0.133 | 7.45 |
| mov | EM | SLC10 (NTCP) | 7PQG/7PQQ | 298 | 4.1 | none | 0.96 | 5.19 | 0.87 | 4.83 | 0.250 | 8.23 |
| mov | EM | SLC18 (VMAT2) | 8T69/8T6A | 381 | 3.4 | 22 | 0.78 | 4.11 | 0.64 | 3.60 | 0.191 | 6.86 |
| mov | EM | SLC22 (OCT1) | 8SC1/8JTZ | 444 | 3.4 | 6 | 0.81 | 4.24 | 0.70 | 3.73 | 0.163 | 7.48 |
| mov | EM | SLC40 (ferroportin) | 6W4S/8BZY | 414 | 1.7 | none | 0.61 | 3.26 | 0.63 | 2.85 | 0.104 | 6.33 |
| mov | EM | SLC6/LeuT fold (SERT) | 7LIA/7LI8 | 539 | 4.3 | none | 0.82 | 4.50 | 0.73 | 3.98 | 0.188 | 7.88 |
| mov | X | adk_classic | 4AKE/1AKE | 214 | 7.1 | 54 | 0.79 | 4.24 | 0.62 | 3.35 | 0.174 | 7.88 |
| mov | X | arf6 | 1E0S/2J5X | 164 | 4.2 | none | 0.82 | 4.74 | 0.61 | 3.80 | 0.240 | 8.18 |
| mov | X | argk | 3M10/1M15 | 345 | 3.0 | 36 | 0.66 | 2.75 | 0.47 | 2.14 | 0.107 | 6.90 |
| mov | X | bgt | 1JEJ/1J39 | 340 | 1.7 | 10 | 0.58 | 2.83 | 0.49 | 2.38 | 0.091 | 6.66 |
| mov | X | crl | 1CRL/1TRH | 534 | 3.6 | none | 0.35 | 2.20 | 0.32 | 1.70 | 0.077 | 5.43 |
| mov | X | dapf | 1GQZ/2GKE | 274 | 2.5 | 18 | 0.46 | 2.33 | 0.33 | 1.65 | 0.082 | 5.82 |
| mov | X | dpp3 | 3FVY/5EGY | 716 | 9.3 | 58 | 0.60 | 2.91 | 0.51 | 2.39 | 0.119 | 6.90 |
| mov | X | eef2 | 1N0V/1N0U | 815 | 13.6 | 72 | 0.52 | 2.68 | 0.42 | 2.03 | 0.093 | 6.62 |
| mov | X | eftu | 6EZE/2BVN | 370 | 11.2 | 93 | 0.65 | 3.65 | 0.49 | 2.92 | 0.156 | 6.85 |
| mov | X | erap1 | 3MDJ/2YD0 | 803 | 5.6 | 34 | 0.58 | 2.83 | 0.47 | 2.17 | 0.102 | 6.72 |
| mov | X | fluc | 1LCI/4G36 | 515 | 6.2 | 75 | 0.60 | 2.60 | 0.43 | 2.02 | 0.089 | 6.76 |
| mov | X | fpgs | 1FGS/1JBW | 377 | 1.9 | 6 | 0.45 | 2.28 | 0.40 | 1.77 | 0.062 | 6.22 |
| mov | X | ggbp | 2FW0/2FVY | 305 | 3.6 | 31 | 0.41 | 1.80 | 0.31 | 1.29 | 0.061 | 5.17 |
| mov | X | glua2 | 1FTO/1FTJ | 257 | 2.4 | 21 | 0.39 | 2.18 | 0.23 | 1.00 | 0.064 | 6.00 |
| mov | X | hsa | 3JRY/8RCP | 575 | 4.1 | 24 | 0.62 | 3.13 | 0.55 | 2.65 | 0.110 | 6.69 |
| mov | X | lactoferrin | 1CB6/1LFG | 691 | 6.4 | 37 | 0.53 | 2.62 | 0.38 | 1.79 | 0.088 | 6.85 |
| mov | X | lao | 2LAO/1LST | 238 | 4.7 | 52 | 0.50 | 2.29 | 0.30 | 1.42 | 0.089 | 6.12 |
| mov | X | livbp | 1Z15/1Z16 | 344 | 6.4 | 58 | 0.43 | 2.04 | 0.39 | 1.71 | 0.072 | 5.67 |
| mov | X | mbp | 1OMP/1ANF | 370 | 3.8 | 36 | 0.53 | 2.50 | 0.37 | 1.74 | 0.090 | 6.52 |
| mov | X | mura | 1EJC/3LTH | 416 | 2.2 | 5 | 0.47 | 2.24 | 0.35 | 1.65 | 0.084 | 5.44 |
| mov | X | murd | 1EEH/2UAG | 419 | 14.1 | 107 | 0.53 | 2.47 | 0.39 | 1.83 | 0.104 | 6.23 |
| mov | X | myosin2 | 1FMV/1VOM | 707 | 5.4 | 73 | 0.57 | 2.89 | 0.46 | 2.33 | 0.097 | 6.75 |
| mov | X | p450cam | 3L61/3L63 | 392 | 1.8 | 17 | 0.53 | 2.43 | 0.39 | 1.86 | 0.079 | 6.00 |
| mov | X | pai1 | 3Q02/1LJ5 | 360 | 4.2 | none | 0.77 | 4.14 | 0.59 | 3.42 | 0.186 | 7.51 |
| mov | X | pepck_ec | 6V2N/1AYL | 514 | 2.5 | 26 | 0.54 | 2.30 | 0.40 | 1.77 | 0.089 | 6.30 |
| mov | X | pgk | 2XE6/2WZB | 401 | 3.7 | 29 | 0.49 | 2.22 | 0.34 | 1.62 | 0.081 | 5.64 |
| mov | X | rhodopsin | 1U19/5TE3 | 326 | 2.8 | none | 0.78 | 4.29 | 0.70 | 3.87 | 0.166 | 7.58 |
| mov | X | rml | 3TGL/4TGL | 265 | 1.6 | none | 0.54 | 2.61 | 0.45 | 2.20 | 0.093 | 6.75 |
| mov | X | serca | 1SU4/3N5K | 994 | 13.6 | 115 | 0.77 | 3.92 | 0.61 | 3.28 | 0.193 | 7.65 |
| mov | X | src | 2SRC/1Y57 | 447 | 22.9 | 131 | 0.66 | 3.71 | 0.37 | 2.44 | 0.171 | 7.05 |
| mov | X | tgak | 1LIO/1LII | 324 | 3.0 | 30 | 0.85 | 4.70 | 0.76 | 4.07 | 0.164 | 8.72 |
| mov | X | usha | 1USH/1HPU | 513 | 9.5 | 89 | 0.34 | 2.03 | 0.29 | 1.49 | 0.068 | 5.35 |
| con | EM | ABC exporter, ABCB (P-gp) | 6QEX/7A69 | 1160 | 0.8 | none | 0.49 | 2.55 | 0.48 | 2.24 | 0.072 | 5.75 |
| con | EM | ABC, ABCC7 (CFTR) | 6MSM/7SVD | 1165 | 0.8 | none | 0.56 | 2.85 | 0.54 | 2.43 | 0.078 | 6.87 |
| con | EM | ABC, ABCG full transporter | 7P04/7P05 | 1343 | 0.4 | none | 0.42 | 1.98 | 0.36 | 1.53 | 0.054 | 5.47 |
| con | EM | MFS (Spns2) | 8EX4/8EX6 | 412 | 0.4 | none | 0.51 | 2.43 | 0.48 | 2.04 | 0.066 | 5.63 |
| con | EM | P2A-ATPase (SERCA2b) | 6LLE/6LN5 | 1005 | 1.9 | 8 | 0.51 | 2.44 | 0.43 | 1.92 | 0.074 | 6.17 |
| con | EM | RND/SSD (NPC1) | 6W5S/6W5R | 1190 | 0.8 | none | 0.50 | 2.06 | 0.40 | 1.72 | 0.067 | 5.94 |
| con | EM | SLC10 (NTCP) | 8HRX/8HRY | 302 | 0.3 | none | 0.39 | 1.73 | 0.36 | 1.44 | 0.051 | 4.71 |
| con | EM | SLC15 (PepT1) | 7PMX/7PN1 | 651 | 2.3 | 10 | 0.61 | 2.76 | 0.51 | 2.43 | 0.092 | 6.47 |
| con | EM | SLC18 (VMAT2) | 8T69/8JTA | 381 | 1.1 | none | 0.67 | 3.51 | 0.65 | 3.12 | 0.098 | 7.04 |
| con | EM | SLC22 (OCT1) | 8SC1/8SC6 | 444 | 0.5 | none | 0.42 | 2.03 | 0.41 | 1.71 | 0.053 | 5.16 |
| con | EM | SLC40 (ferroportin) | 6WBV/8DL7 | 425 | 1.3 | none | 0.60 | 3.36 | 0.66 | 3.04 | 0.089 | 6.43 |
| con | EM | SLC6 (GAT1) | 7Y7Z/7SK2 | 530 | 1.3 | none | 0.82 | 4.08 | 0.72 | 3.66 | 0.142 | 7.70 |
| con | X | adk | 1AKE/3HPQ | 214 | 0.4 | 3 | 0.37 | 1.96 | 0.35 | 1.41 | 0.046 | 5.59 |
| con | X | aldose_reductase | 1ADS/3Q65 | 315 | 0.7 | none | 0.35 | 1.81 | 0.34 | 1.44 | 0.045 | 5.29 |
| con | X | aminopeptidase_n | 2DQ6/2HPO | 865 | 0.1 | none | 0.13 | 0.86 | 0.16 | 0.63 | 0.015 | 2.83 |
| con | X | argk | 1M15/5J99 | 356 | 0.4 | none | 0.38 | 1.45 | 0.25 | 1.00 | 0.046 | 4.75 |
| con | X | brd4_bd1 | 2OSS/4IOR | 126 | 0.4 | none | 0.21 | 1.24 | 0.13 | 0.55 | 0.025 | 3.58 |
| con | X | carbonic_anhydrase | 2CBA/3MWO | 255 | 0.3 | 1 | 0.27 | 1.09 | 0.04 | 0.15 | 0.032 | 4.15 |
| con | X | carboxypeptidase_a | 1M4L/1YME | 307 | 0.2 | none | 0.17 | 1.07 | 0.18 | 0.75 | 0.020 | 3.40 |
| con | X | cholesterol_oxidase | 1B4V/4XWR | 498 | 0.2 | none | 0.13 | 1.09 | 0.16 | 0.72 | 0.015 | 3.21 |
| con | X | cypa | 2CPL/1W8V | 164 | 0.3 | 3 | 0.27 | 1.55 | 0.23 | 0.96 | 0.034 | 4.92 |
| con | X | dapf | 1GQZ/1BWZ | 274 | 0.5 | 5 | 0.40 | 2.44 | 0.38 | 1.77 | 0.056 | 6.45 |
| con | X | endothiapepsin | 4Y5L/7IFY | 330 | 0.1 | none | 0.11 | 0.67 | 0.06 | 0.26 | 0.013 | 2.07 |
| con | X | ggbp | 2FVY/2HPH | 304 | 1.0 | 9 | 0.31 | 1.59 | 0.26 | 1.01 | 0.040 | 4.76 |
| con | X | glua2 | 1FTJ/2I3V | 259 | 1.0 | 3 | 0.38 | 2.37 | 0.25 | 1.23 | 0.051 | 6.10 |
| con | X | golgi_mannosidase_ii | 6RPC/6RRH | 989 | 0.5 | none | 0.28 | 1.43 | 0.26 | 1.09 | 0.034 | 4.51 |
| con | X | hewl | 193L/1WTM | 129 | 0.4 | 1 | 0.32 | 1.78 | 0.27 | 1.34 | 0.037 | 5.16 |
| con | X | hsa | 1AO6/1E78 | 578 | 0.9 | 7 | 0.52 | 2.60 | 0.49 | 2.11 | 0.070 | 6.54 |
| con | X | lactoferrin | 1LFG/1SQY | 691 | 0.6 | none | 0.39 | 2.09 | 0.33 | 1.47 | 0.050 | 6.00 |
| con | X | lao | 1LAF/6MLE | 238 | 0.3 | none | 0.26 | 1.48 | 0.18 | 0.74 | 0.031 | 4.74 |
| con | X | mbp | 1ANF/7MQ7 | 370 | 0.8 | none | 0.39 | 2.07 | 0.32 | 1.44 | 0.057 | 5.73 |
| con | X | mmp12 | 2OXU/4IJO | 158 | 0.3 | 1 | 0.37 | 1.43 | 0.18 | 0.79 | 0.046 | 4.69 |
| con | X | mura | 1EJC/4EII | 416 | 0.5 | none | 0.22 | 1.33 | 0.22 | 0.89 | 0.026 | 3.82 |
| con | X | murd | 2UAG/3UAG | 422 | 0.5 | none | 0.26 | 1.44 | 0.25 | 1.12 | 0.034 | 4.40 |
| con | X | myoglobin | 1MBD/1U7S | 153 | 0.7 | 2 | 0.46 | 2.27 | 0.43 | 1.66 | 0.060 | 5.88 |
| con | X | p450cam | 3L63/2CPP | 405 | 0.5 | none | 0.36 | 1.88 | 0.33 | 1.44 | 0.043 | 5.43 |
| con | X | pai1 | 1LJ5/1DVN | 379 | 0.7 | 2 | 0.37 | 2.05 | 0.37 | 1.62 | 0.051 | 5.41 |
| con | X | pepck_ec | 1AQ2/1OS1 | 532 | 1.5 | none | 0.35 | 1.84 | 0.28 | 1.25 | 0.059 | 5.02 |
| con | X | pgk | 2XE6/3C39 | 389 | 1.2 | 9 | 0.34 | 1.80 | 0.34 | 1.37 | 0.042 | 5.51 |
| con | X | prolyl_oligopeptidase | 1H2W/1QFM | 695 | 0.2 | none | 0.17 | 1.01 | 0.18 | 0.75 | 0.021 | 3.21 |
| con | X | proteinase_k | 2PRK/5AVJ | 279 | 0.2 | 1 | 0.21 | 1.15 | 0.17 | 0.74 | 0.025 | 3.93 |
| con | X | rhodopsin | 1U19/3C9L | 326 | 2.4 | none | 0.51 | 3.02 | 0.51 | 2.69 | 0.086 | 6.31 |
| con | X | rnase_a | 7RSA/1FS3 | 124 | 0.4 | 2 | 0.30 | 1.74 | 0.32 | 1.46 | 0.037 | 5.13 |
| con | X | serca | 3N5K/2ZBG | 994 | 1.7 | none | 0.53 | 2.59 | 0.44 | 2.00 | 0.077 | 6.55 |
| con | X | thaumatin | 1PP3/2WBZ | 206 | 0.6 | 4 | 0.33 | 1.77 | 0.26 | 1.22 | 0.040 | 5.24 |
| con | X | thermolysin | 5UUE/4D91 | 316 | 0.6 | 4 | 0.27 | 1.18 | 0.16 | 0.67 | 0.033 | 3.97 |
| con | X | xylanase_gh11 | 1XNB/3VZK | 185 | 0.4 | 1 | 0.27 | 1.67 | 0.30 | 1.48 | 0.035 | 4.53 |
