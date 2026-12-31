# Supplementary tables S1--S24

Supplementary tables for *Evaluating the Ensembits Tokenizer on Protein Hinges*. Each `S<n>.tex` holds one table; `supplement.tex` numbers them S1--S24 and inputs them in order.

| Table | File | Content | Cited in |
|---|---|---|---|
| S1 | `S1.tex` | Same-state floors and hinge-pair values of each measure, one frame per structure, X-ray and cryo-EM, with the Spearman correlation with resolution | Results, same-state noise floors |
| S2 | `S2.tex` | Calibration protein (AdK) on crystal copies and on 0.2 ns implicit-solvent frames, P = 1 and P = 10 | Results, same-state noise floors |
| S3 | `S3.tex` | Whole-protein AUC of X-ray movers against controls with resolution handled four ways | Results, same-state noise floors |
| S4 | `S4.tex` | Single-frame contrasts with all 92 pairs and with the 8 training-overlap pairs dropped | Results, same-state noise floors |
| S5 | `S5.tex` | The three other tokenizers: levels, codebook sizes, latent dimension, commit and checkpoint hash prefixes, pairs scored | Appendix, additional tokenizers |
| S6 | `S6.tex` | Each other tokenizer's token and latent against Ensembits' token and latent (differences of AUCs) | Appendix, additional tokenizers |
| S7 | `S7.tex` | The other tokenizers measure by measure: control floor, AUC, resolution correlation, AUC by type of motion | Appendix, additional tokenizers |
| S8 | `S8.tex` | At P = 10 frames: same-state floor and pair-level AUC of each measure for the five proteins | Multi-frame MD and RVQ depth |
| S9 | `S9.tex` | Multi-frame contrasts as the macro over the four blind proteins and over all five | Multi-frame MD and RVQ depth |
| S10 | `S10.tex` | Same-state floor and held-out score at each RVQ depth, per protein | Multi-frame MD and RVQ depth |
| S11 | `S11.tex` | Which of four quantities depend on the SFTD weight lambda | SFTD weight sweep |
| S12 | `S12.tex` | The sixteen protocol-matched contrasts on StructTokenBench | StructTokenBench |
| S13 | `S13.tex` | Partial rank correlation of the alignment score with TM-score given pair length | StructTokenBench |
| S14 | `S14.tex` | Rank correlation on all pairs and with training-overlap pairs removed | StructTokenBench |
| S15 | `S15.tex` | Start and run checks for the six explicit-solvent AdK replicas, with box sizes | Explicit-solvent AdK and ATLAS PGK1 |
| S16 | `S16.tex` | Whether the two AdK states stay two states, by window and 10 ns block | Explicit-solvent AdK and ATLAS PGK1 |
| S17 | `S17.tex` | Periodic-image clearance of every replica | Explicit-solvent AdK and ATLAS PGK1 |
| S18 | `S18.tex` | Explicit-solvent AdK at P = 1 and P = 5, beside the implicit-solvent run | Explicit-solvent AdK and ATLAS PGK1 |
| S19 | `S19.tex` | Level-0 flip floor at P = 1 in the seven 10 ns blocks | Explicit-solvent AdK and ATLAS PGK1 |
| S20 | `S20.tex` | ATLAS PGK1 chain against implicit-solvent replicas of the same protein, ten frames | Explicit-solvent AdK and ATLAS PGK1 |
| S21 | `S21.tex` | All fifteen ATLAS cells (P = 1, 5, 10) against the implicit-solvent open and closed replicas | Explicit-solvent AdK and ATLAS PGK1 |
| S22 | `S22.tex` | ATLAS same-state floor at one frame in each tenth of the 100 ns | Explicit-solvent AdK and ATLAS PGK1 |
| S23 | `S23.tex` | Latent lead at each RVQ depth in the blind macro and on single-frame X-ray pairs | RVQ depth |
| S24 | `S24.tex` | Explicit-solvent AdK at ten frames: held-out score, same-state floor and pair AUC for all measures | Explicit-solvent AdK and ATLAS PGK1 |

Build `supplement.pdf` with `tectonic supplement.tex`.
