# Ensembits evaluation: tables for the paper

Made by `experiments/06-paper-closure/paper_tables.py` from the result files of experiments 01-06. Nothing in this file was typed in by hand except the prose between the tables; every number is read from the file named under its table. A `-` is a number that is not in the file, not a zero. Where an experiment's files are not committed, the git column says so.

Figures: `fig1_exp04_whole_protein_auc`, `fig2_exp05_p_sweep`, `fig3_exp06_lambda_sweep` (each `.png` at 300 dpi, `.svg`, and the numbers plotted in `.csv`).

## 0. What produced these numbers

| item | value |
|:---|:---|
| tokenizer repository | https://github.com/OliverLaboratory/Ensembits.git (arXiv 2605.13789) |
| pinned commit | `99ce2047dbee8f752b50439a29ea6095c93be320` |
| pinned checkpoint | `bioemu_cath_misato_lam10` (λ = 10), best.pt SHA-256 `f2023eb670c8d230350a1365aeec62d4d712dce91338442399087178a61d39b4` |
| authors' archive of all checkpoints | DOI 10.5281/zenodo.23936269, 25,517,306,185 bytes, zip MD5 `2a7ab380fb37fe004999a24fd18095ed` |
| archive SHA-256 as published by the authors | `844dcd53671c6204a6fb7bc6eaf2ff1b5399770afeda69c96fc40bee8aea787c` |
| how experiment 06 read the archive | HTTP range requests against the zip; the zip's CRC-32 of each member is checked on read; the archive as a whole was not downloaded and its hash not verified here |
| gate 1: archive λ = 10 equals the pinned checkpoint | best.pt byte-identical: **True**; stats.npz equal: True |
| this repository at the time of writing | HEAD `ea749d0` on `projects-layer` |
| environment | `.venvs/ensembits-eval` (env/requirements.txt: numpy 2.4.6, mdtraj 1.11.1.post2, torch 2.16.0, scipy 1.17.1, matplotlib 3.11.2 for figures only) |

### Experiment directories: README hashes, frozen hashes, git state

| experiment | README.md SHA-256 (file as it is now) | pre-registration | git (last commit touching it) |
|:---|:---|:---|:---|
| `01-smoke-crambin` | `13b72c9aef93a4e39643ca197cfbc3f1913c42599e2cb1155fa0aa6a1d0a442a` | - | 4a25171 2026-12-21 / results: 4a25171 2026-12-21 |
| `02-adenylate-kinase-calibration` | `64e30577d1959a772b7f5558544c62f5ede82a20e221275b3daefb523220caf2` | - | ad253ff 2026-12-21 / results: ad253ff 2026-12-21 |
| `03-baselines-and-hinge-panel` | `738a647db337c04e0f120e26510f4632d1a692a0b23ab609fe9c34f0eeea8501` | - | 45793ce 2026-12-21 / results: 45793ce 2026-12-21 |
| `04-single-chain-hinge-benchmark` | `a9bb6128dc2150b6a084c9571627141b0f078da74364360b83ff1cdf7c7ac9d6` | pair manifest `4e428666b42750b7…` frozen 2026-12-22; file now matches | a651bc9 2026-12-22 / results: a651bc9 2026-12-22 |
| `05-multiframe-hinge-benchmark` | `8480375f8b9fc8a48eadfa743d4fdd32821bf5ec5b7f5a3a8fad35ec6a015113` | text above the changes heading `eb009fc8f970ac07…` frozen 2026-12-23T00:09:59Z; intact | ea749d0 2026-12-23 / results: ea749d0 2026-12-23 |
| `06-paper-closure` | `9c8f274c552b244c9de316abdc1d7481fb0689dc82b0fb4733b2988f34ac3a94` | text above the changes heading `caafff4c63911925…` frozen 2026-12-23T06:22:01Z; intact | ea749d0 2026-12-23 + uncommitted changes / results: ea749d0 2026-12-23 + uncommitted changes |

Experiments 01-03 were run before this project froze READMEs by hash; they have no frozen hash. Where git says `not committed`, that experiment's files are in the working tree and nothing in this table can be checked against a commit yet.

### Frames: every sealed ensemble the results cite

| label | run | spec hash | code rev | frames | members | cited by experiments |
|:---|:---|:---|:---|---:|---:|:---|
| 1crn | run_0023_1crn_sample | `ccf89e89220f5c3fc7041fe4126eedb52691cedafa1f3eb9a9772ed2bd9c0e16` | 82ea41c+dirty | 200 | 2 | 01 |
| 4ake | run_0118_4ake_sample | `71b4bb8fdbc783b3dd9e011a82c2d1851852c8367b4661b9fbd15cf4ff0ae7ee` | 4a25171+dirty | 300 | 3 | 02, 03, 05, 06 |
| 1ake | run_0119_1ake_sample | `8ad6d5239a1a49371f376ae33d66e9d8cb80395e466d5440450e365bd70671cd` | 4a25171+dirty | 300 | 3 | 02, 03, 05, 06 |
| lao_open | run_0122_lao_open_sample | `2f8a864c0cd46c03da6c5e1dc3e2e74194e65bd9332a40f980595b019fe4958d` | a651bc9+dirty | 300 | 3 | 05, 06 |
| lao_closed | run_0123_lao_closed_sample | `20ef670aa7dc9bc46cbfe902e332c681a3f7bb3f01c625f93dc08ca4e5b6dfa2` | a651bc9+dirty | 300 | 3 | 05, 06 |
| mbp_open | run_0124_mbp_open_sample | `13d51dd4ad764aed140606253bbccb3b70b259fd38185091ac0ddaae7ee0a118` | a651bc9+dirty | 300 | 3 | 05, 06 |
| mbp_closed | run_0125_mbp_closed_sample | `b992a98555313fb27f97af0c8f1c4eedba9bf211a925fc1dbb93854249557156` | a651bc9+dirty | 300 | 3 | 05, 06 |
| arf6_open | run_0120_arf6_open_sample | `91bfc080aaedfc7662f0ecbaf850b9c73cd1e18c2aad1de0e151c92e362c749e` | a651bc9+dirty | 300 | 3 | 05, 06 |
| arf6_closed | run_0121_arf6_closed_sample | `6034407dbc75c53b2a08bfe325bfab34a751cf9a2ebe3f34936ecdbe8554175f` | a651bc9+dirty | 300 | 3 | 05, 06 |

`+dirty` in a code revision means the platform's working tree had uncommitted changes when the run was made; the spec hash, not the revision, is what makes two runs comparable.

### Input structures

| protein | state | entry | file | SHA-256 |
|:---|:---|:---|:---|:---|
| adk | open | 4AKE | data/inputs/4ake.pdb | `ff798ee8791878eb58bac1c6bed32042f51b455512ac93b50bda8fa0ff0e7f78` |
| adk | closed | 1AKE | data/inputs/1ake.pdb | `651e952f55f1317f50f4e82b7f0e99053397032cd8da5b2896f79d0af9f619a9` |
| lao | open | 2LAO | data/inputs/ensembits-eval-05/lao_open.pdb | `3d0b100aeaeef6314e24aee7176a730d273d5996b2f3dd75b850cf2470507272` |
| lao | closed | 1LST | data/inputs/ensembits-eval-05/lao_closed.pdb | `8915d821d8f84262a36d9f8b33307eda5468faca5b34f411aabefe2383b54125` |
| mbp | open | 1OMP | data/inputs/ensembits-eval-05/mbp_open.pdb | `b09ff2a6695b12fea9b9b506b394879d21f426ff379af24fda16f36c40dfa0a9` |
| mbp | closed | 1ANF | data/inputs/ensembits-eval-05/mbp_closed.pdb | `19317a1ee79d5cecd63f0419e778f9e1d79245b28c44cc81ff866566f53ad179` |
| arf6 | open | 1E0S | data/inputs/ensembits-eval-05/arf6_open.pdb | `339fd9644138a41f226ae0d7afda6b98a978a6c0c4beee82d520430be2bdf66c` |
| arf6 | closed | 2J5X | data/inputs/ensembits-eval-05/arf6_closed.pdb | `f42292f7d1ad73b77ec9cb69d7a7e464eb6af0866a792244a982e3d6721ae733` |

Experiment 04's 92 pairs (184 files) carry `sha256_a` and `sha256_b` in `results/04-single-chain-hinge-benchmark/pairs_manifest.csv`; the file itself is pinned above.

## 1. Experiment 02: adenylate kinase calibration (P = 10 unless said)

| frames | flip rate, same state | flip rate, between | latent distance, same (median) | latent distance, between (median) | held-out latent | held-out decoder | triples |
|:---|---:|---:|---:|---:|---:|---:|---:|
| crystals (4AKE, 1AKE), P = 1 copy each | 0.306 | 0.629 | 1.833 | 3.612 | 0.866 | 0.647 | 8 |
| MD, P = 10 even | 0.471 | 0.640 | 2.471 | 3.706 | 0.753 | 0.606 | 36 |
| MD, P = 10 farthest-point | 0.456 | 0.664 | 2.397 | 3.649 | 0.767 | 0.612 | 36 |
| MD, P = 1 (frame 50) | 0.623 | 0.701 | 3.721 | 4.316 | 0.620 | 0.543 | 36 |

Held-out = the fraction of triples where the replica from the same state is the closer one; chance 0.5. Source: `results/02-adenylate-kinase-calibration/*.result.json`, path `measured.….by_tier.all`.

## 2. Experiment 03: baselines on the adenylate kinase frames and the hinge panel

| dataset | residues | triples | flip (token) | latent | codeword | Jaccard | descriptor | decoder | latent vs Jaccard | latent vs flip |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---|:---|
| AdK crystals P=1 | 214 | 8 | 0.661 | 0.866 | 0.696 | 0.815 | 0.875 | 0.647 | adds | adds |
| AdK MD P=1 | 214 | 36 | 0.539 | 0.620 | 0.586 | 0.651 | 0.562 | 0.543 | reflects | adds |
| AdK MD P=10 | 214 | 36 | 0.584 | 0.753 | 0.631 | 0.782 | 0.750 | 0.606 | reflects | adds |
| MBP P=1 | 370 | 0 | - | - | - | - | - | - |  |  |
| LAO P=1 | 238 | 0 | - | - | - | - | - | - |  |  |
| calmodulin P=1 | 144 | 600 | 0.700 | 0.947 | 0.793 | 0.885 | 0.914 | 0.645 | reflects | adds |
| T4L P=1 | 162 | 12 | 0.527 | 0.579 | 0.548 | 0.604 | 0.568 | 0.504 | reflects | reflects |
| T4L-regrouped P=1 | 162 | 18 | 0.556 | 0.645 | 0.566 | 0.618 | 0.638 | 0.542 | reflects | adds |
| designed P=1 | 146 | 0 | - | - | - | - | - | - |  |  |

Held-out scores, chance 0.5. A row with 0 triples has one structure per state and so no replica triple to score; its cells are `-` here as in the file. Source: `results/03-baselines-and-hinge-panel/summary.csv`. Exp 03's panel proteins are single-frame crystal pairs or short runs and were never pooled with the AdK result.

## 3. Experiment 04: 92 single-chain pairs at P = 1 (frozen manifest)

| measure | whole-protein AUC, X-ray (32 movers / 35 controls) | whole-protein AUC, cryo-EM (13 / 12) | hinge vs unchanged residues, X-ray, median over 29 movers (IQR) | rigid-core mover vs control AUC, X-ray |
|:---|:---|:---|:---|:---|
| flip (level-0 token) | 0.864 [0.766, 0.941] | 0.865 [0.679, 1.000] | 0.653 [0.610, 0.708] | 0.761 [0.638, 0.866] |
| latent | 0.915 [0.841, 0.972] | 0.936 [0.821, 1.000] | 0.847 [0.781, 0.896] | 0.806 [0.693, 0.901] |
| codeword (sum of codes) | 0.901 [0.816, 0.966] | 0.917 [0.782, 1.000] | 0.748 [0.698, 0.800] | 0.758 [0.637, 0.863] |
| descriptor (geometry) | 0.912 [0.839, 0.967] | 0.891 [0.737, 0.994] | 0.824 [0.759, 0.902] | 0.825 [0.718, 0.912] |
| Jaccard (neighbour sets) | 0.982 [0.952, 1.000] | 0.981 [0.923, 1.000] | 0.748 [0.639, 0.796] | 0.500 [0.500, 0.500] |
| Cα RMSD | 0.994 [0.979, 1.000] | 0.987 [0.942, 1.000] | - | - |

Whole-protein AUC: chance 0.5; brackets are the 95% interval over proteins (bootstrap, as stored). Source: `results/04-single-chain-hinge-benchmark/evaluations.csv`. The Jaccard rigid-core value of exactly 0.5 is a construction (a rigid core is defined as the residues whose neighbour set did not change), not a result.

### How much of Experiment 04 shares a PDB entry with the tokenizer's training data (post hoc, descriptive; nothing is scored by it)

| pairs | n | either entry id in a training cache | both entries in a training cache |
|:---|---:|---:|---:|
| all | 92 | 8 | 2 |
| movers | 45 | 4 | 0 |
| controls | 47 | 4 | 2 |
| xray | 67 | 8 | 2 |
| cryoem | 25 | 0 | 0 |

Matched by PDB id against the file names of the MISATO and BioEmu-CATH backbone caches in the authors' archive (`authors_archive_cache_names.json.gz`; `training_overlap.py`). A match means the entry's id is in a training folder, not that the exact chain or frames were fitted, and a non-match can still be seen through a homolog. Per pair: `exp04_training_overlap.csv`.

### Is the latent better than another measure at telling movers from controls? (X-ray, difference in AUC)

| contrast | difference | 95% interval | verdict (margin 0.05) |
|:---|---:|---:|:---|
| latent − flip (level-0 token) | +0.051 | [+0.004, +0.104] | adds |
| latent − codeword (sum of codes) | +0.014 | [-0.024, +0.055] | reflects |
| latent − Jaccard (neighbour sets) | -0.067 | [-0.122, -0.023] | loses |
| latent − descriptor (geometry) | +0.003 | [-0.027, +0.032] | reflects |

## 4. Experiment 05: P = 1, 5, 10 on new implicit-solvent MD (4 proteins, 2 stayed apart)

| protein | residues | atoms | ligand handling | between median Å | within median Å | start RMSD Å | C1 own side | C2 gap kept | C3 platform | status |
|:---|---:|---:|:---|---:|---:|---:|:---|:---|:---|:---|
| adk | 214 | 3341 | open: none in 4AKE; closed: Ap5A (1AKE) not simulated; waters dropped | 8.61 | 2.44 | 7.25 | True | True | True | stayed apart |
| lao | 238 | 3649 | open: none in 2LAO; closed: lysine (HETATM LYS 240 in 1LST) not simulated | 3.56 | 1.60 | 4.68 | False | True | True | incomplete — did not stay apart |
| mbp | 370 | 5737 | open: none in 1OMP; closed: maltose (GLC B1, B2 in 1ANF) not simulated | 1.73 | 1.70 | 3.74 | False | False | True | incomplete — did not stay apart |
| arf6 | 164 | 2675 | open: GDP, BME (covalent on Cys155), NH4 not simulated; residues 2-10 left out to match 2J5X; closed: GSP and Mg2+ not simulated | 4.91 | 1.34 | 4.27 | True | True | True | stayed apart |

C1, C2, C3 are the stay-apart rules fixed before any frame was read (README of experiment 05). A protein that does not stay apart is `incomplete — did not stay apart` and is not pooled or scored. **Only AdK and ARF6 are scored; LAO and MBP are not.** Source: `results/05-multiframe-hinge-benchmark/manifest.csv`.

### Held-out score by measure and P (even frames; chance 0.5; min-max over the 36 triples in brackets)

**Adenylate kinase**

| measure | P = 1 | P = 5 | P = 10 | same-state mean at P = 10 (the floor; each measure in its own unit) |
|:---|---:|---:|---:|---:|
| flip (level-0 token) | 0.539 [0.507, 0.577] | 0.584 [0.535, 0.624] | 0.584 [0.540, 0.629] | 0.471 |
| latent | 0.620 [0.542, 0.678] | 0.727 [0.621, 0.832] | 0.753 [0.664, 0.864] | 2.814 |
| z_pool (mean of latents) | 0.620 [0.542, 0.678] | 0.742 [0.640, 0.869] | 0.772 [0.664, 0.879] | 1.969 |
| codeword (sum of codes) | 0.586 [0.533, 0.652] | 0.627 [0.563, 0.685] | 0.631 [0.591, 0.703] | 2.153 |
| Jaccard (neighbour sets) | 0.651 [0.565, 0.741] | 0.749 [0.636, 0.850] | 0.782 [0.671, 0.900] | 0.121 |
| descriptor (geometry) | 0.562 [0.472, 0.650] | 0.707 [0.551, 0.841] | 0.751 [0.612, 0.883] | 7.185 |
| angle (backbone torsions) | 0.531 [0.439, 0.617] | 0.596 [0.509, 0.673] | 0.607 [0.537, 0.701] | 9.933 |

**ARF6**

| measure | P = 1 | P = 5 | P = 10 | same-state mean at P = 10 (the floor; each measure in its own unit) |
|:---|---:|---:|---:|---:|
| flip (level-0 token) | 0.579 [0.530, 0.619] | 0.615 [0.564, 0.677] | 0.628 [0.595, 0.665] | 0.391 |
| latent | 0.712 [0.622, 0.829] | 0.797 [0.732, 0.848] | 0.830 [0.787, 0.902] | 2.694 |
| z_pool (mean of latents) | 0.712 [0.622, 0.829] | 0.813 [0.744, 0.860] | 0.846 [0.780, 0.902] | 1.938 |
| codeword (sum of codes) | 0.640 [0.585, 0.713] | 0.679 [0.619, 0.732] | 0.696 [0.668, 0.744] | 1.901 |
| Jaccard (neighbour sets) | 0.756 [0.704, 0.799] | 0.817 [0.759, 0.899] | 0.846 [0.790, 0.918] | 0.099 |
| descriptor (geometry) | 0.661 [0.579, 0.738] | 0.794 [0.720, 0.884] | 0.839 [0.744, 0.945] | 7.183 |
| angle (backbone torsions) | 0.552 [0.482, 0.659] | 0.597 [0.512, 0.665] | 0.661 [0.598, 0.726] | 13.426 |

### What each measure adds to another (macro verdicts over the 2 proteins; margin 0.05)

| contrast | P = 1 | P = 5 | P = 10 |
|:---|:---|:---|:---|
| latent vs flip | adds (+0.106; adk +0.080; arf6 +0.132) | adds (+0.162; adk +0.143; arf6 +0.182) | adds (+0.185; adk +0.168; arf6 +0.202) |
| latent vs jaccard | reflects (-0.038; adk -0.031; arf6 -0.045) | reflects (-0.021; adk -0.022; arf6 -0.020) | reflects (-0.023; adk -0.029; arf6 -0.016) |
| latent vs descriptor | adds (+0.054; adk +0.058; arf6 +0.051) | reflects (+0.012; adk +0.020; arf6 +0.003) | reflects (-0.004; adk +0.002; arf6 -0.009) |
| latent vs z_pool | reflects (+0.000; adk +0.000; arf6 +0.000) | reflects (-0.016; adk -0.015; arf6 -0.016) | reflects (-0.018; adk -0.020; arf6 -0.016) |
| latent vs codeword | adds (+0.053; adk +0.033; arf6 +0.072) | adds (+0.109; adk +0.100; arf6 +0.118) | adds (+0.128; adk +0.122; arf6 +0.134) |
| latent vs angle | adds (+0.124; adk +0.089; arf6 +0.160) | adds (+0.165; adk +0.131; arf6 +0.200) | adds (+0.157; adk +0.145; arf6 +0.169) |
| latent vs jaccard (gain from P=1 to 10) | reflects (+0.015; adk +0.002; arf6 +0.028) |  |  |
| latent vs z_pool (gain from P=1 to 10) | reflects (-0.018; adk -0.020; arf6 -0.016) |  |  |

`adds` = every per-triple gap above 0 and the mean at least +0.05; `loses` is the mirror; otherwise `reflects`. With two proteins the macro is a mean of two, not a population estimate. Source: `results/05-multiframe-hinge-benchmark/verdicts_macro.csv`.

## 5. Experiment 06, Part B: the tokenizer trained with other SFTD weights

Gate 2: with λ = 10 this code reproduces experiment 05's scores to a largest difference of 0.0e+00 over 210 numbers. The three measures that do not use the model (Jaccard, descriptor, angle) are bit-identical across all checkpoints. Frames: AdK and ARF6 from experiment 05, 6 ensembles each.

| checkpoint | λ | best.pt SHA-256 | AdK Q | AdK W | AdK F | AdK G | ARF6 Q | ARF6 W | ARF6 F | ARF6 G |
|:---|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| lam0 | 0 | `ace62e360d21…` | +0.154 adds | +0.009 reflects | 0.576 | +0.143 | +0.181 adds | +0.012 reflects | 0.492 | +0.159 |
| lam0p05 | 0.05 | `c64cf1065ad6…` | +0.145 adds | +0.020 reflects | 0.582 | +0.137 | +0.182 adds | +0.015 reflects | 0.517 | +0.160 |
| e0 | 0.1 | `8b7711a9c32e…` | +0.156 adds | +0.013 reflects | 0.570 | +0.135 | +0.190 adds | +0.022 reflects | 0.542 | +0.149 |
| lam0p25 | 0.25 | `387a64ceba31…` | +0.156 adds | +0.025 reflects | 0.578 | +0.135 | +0.200 adds | +0.019 reflects | 0.510 | +0.143 |
| lam0p5 | 0.5 | `a9e87c2687ad…` | +0.152 adds | +0.025 reflects | 0.526 | +0.138 | +0.201 adds | +0.018 reflects | 0.490 | +0.157 |
| lam1 | 1 | `f1de91503fe4…` | +0.150 adds | +0.032 reflects | 0.539 | +0.130 | +0.200 adds | +0.017 reflects | 0.463 | +0.148 |
| lam5 | 5 | `ef86b3789994…` | +0.170 adds | +0.026 reflects | 0.484 | +0.126 | +0.219 adds | +0.014 reflects | 0.418 | +0.132 |
| lam10 | 10 | `f2023eb670c8…` | +0.168 adds | +0.020 reflects | 0.471 | +0.133 | +0.202 adds | +0.016 reflects | 0.391 | +0.118 |
| lam50 | 50 | `f704ca183ec9…` | +0.143 adds | +0.006 reflects | 0.386 | +0.114 | +0.178 adds | -0.001 reflects | 0.345 | +0.113 |
| lam100 | 100 | `775ec27ca56c…` | +0.150 adds | +0.003 reflects | 0.292 | +0.124 | +0.185 adds | -0.002 reflects | 0.310 | +0.117 |
| lam500 | 500 | `2b03cd080e96…` | +0.068 adds | +0.030 reflects | 0.000 | +0.036 | +0.107 adds | +0.010 reflects | 0.000 | +0.068 |
| nosftd | none (no SFTD) | `22d3d3c568df…` | +0.147 adds | -0.051 reflects | 0.568 | +0.167 | +0.214 adds | -0.049 reflects | 0.529 | +0.208 |

Q = held-out latent − held-out flip at P = 10 (does the continuous latent hold information the level-0 token drops?). W = held-out z_pool − held-out latent at P = 10 (does pooling ten per-frame latents beat the model's own Set Encoder output?). F = the flip rate between replicas of the same state at P = 10 (the floor: lower is a steadier token). G = held-out latent at P = 10 minus P = 1. Labels use the pre-registered margin 0.05. Full SHA-256s of all 36 files are in `results/06-paper-closure/checkpoints.json`. λ = 500 collapses to a single token (flip floor 0.000), so it is a degenerate model and is shown for completeness.

### Pre-registered verdicts

| contrast | verdict | low-λ checkpoints different from λ = 10 in both proteins | Spearman ρ with log λ (λ > 0) | no-SFTD model different from λ = 10 |
|:---|:---|---:|:---|:---|
| quantization gap Q | does not depend on lambda | 0 of 7 | adk -0.28, arf6 -0.24 | adk no, arf6 no |
| pooling advantage W | does not depend on lambda | 0 of 7 | adk -0.07, arf6 -0.76 | adk no, arf6 no |
| flip same-state floor F | depends on lambda | 6 of 7 | adk -0.98, arf6 -0.99 | adk yes, arf6 yes |
| latent gain G (P = 1 → 10) | mixed | 0 of 7 | adk -0.88, arf6 -0.93 | adk no, arf6 yes |

The rule (README of experiment 06, frozen before any score): *depends on λ* = at least 4 of the 7 low-λ checkpoints (0, 0.05, 0.1, 0.25, 0.5, 1, 5) differ from λ = 10 in both proteins; *does not depend* = none of the other ten differs in either protein; else *mixed*. Two proteins, so these are statements about AdK and ARF6, not about hinge proteins in general.

### The same checkpoints on Experiment 04's pairs (subset of ten = the 5 matched X-ray proteins with the fewest aligned residues, each mover with its control)

| checkpoint | subset flip | subset latent | subset Jaccard | all-pairs flip | all-pairs latent | all-pairs Jaccard |
|:---|---:|---:|---:|---:|---:|---:|
| lam0 | 0.640 | 0.640 | 1.000 | 0.787 | 0.856 | 0.945 |
| lam0p05 | 0.520 | 0.600 | 1.000 | 0.776 | 0.861 | 0.945 |
| e0 | 0.640 | 0.600 | 1.000 | 0.771 | 0.836 | 0.945 |
| lam0p25 | 0.640 | 0.600 | 1.000 | 0.786 | 0.870 | 0.945 |
| lam0p5 | 0.560 | 0.640 | 1.000 | 0.781 | 0.869 | 0.945 |
| lam1 | 0.600 | 0.640 | 1.000 | 0.788 | 0.873 | 0.945 |
| lam5 | 0.680 | 0.640 | 1.000 | 0.797 | 0.872 | 0.945 |
| lam10 | 0.600 | 0.640 | 1.000 | 0.801 | 0.876 | 0.945 |
| lam50 | 0.640 | 0.680 | 1.000 | 0.834 | 0.880 | 0.945 |
| lam100 | 0.800 | 0.720 | 1.000 | 0.893 | 0.877 | 0.945 |
| lam500 | 0.500 | 0.640 | 1.000 | 0.500 | 0.826 | 0.945 |
| nosftd | 0.560 | 0.520 | 1.000 | 0.761 | 0.771 | 0.945 |

Whole-protein mover-vs-control AUC (chance 0.5). The subset has 5 movers and 5 controls, so a single pair moves an AUC by 0.04 or more; the all-pairs columns have 45 movers and 47 controls (the 92 scored pairs). At λ = 10 both reproduce experiment 04 exactly (gate 3, 1,380 numbers, largest difference 0). Source: `results/06-paper-closure/exp04_by_lambda.csv`.

## 6. Experiment 06, Part C2: does the residue's own slot 0 matter for the Jaccard baseline and the rigid cores?

The model's 16-residue neighbour list has the residue itself in slot 0, so Jaccard on those lists shares one element by construction. Two ways of leaving it out: the 15 others (what the model's descriptor sees; **pre-registered**) and 16 others (the 17 nearest with the residue removed; **post hoc**, added after the first had been scored and reported as such in the README of experiment 06).

Gate 4 (slot 0 included reproduces experiment 05): largest difference 0.0e+00; gate 4b (experiment 04): 0.0e+00.

| protein | contrast | slot 0 included | 15 others (pre-reg.) | 16 others (post hoc) |
|:---|:---|:---|:---|:---|
| adk | latent − Jaccard at P=10 | reflects (-0.029) | reflects (-0.029) | reflects (-0.044) |
| adk | latent gain − Jaccard gain (P=1→10) | reflects (+0.002) | reflects (+0.002) | reflects (+0.000) |
| lao | latent − Jaccard at P=10 | reflects (-0.022) | reflects (-0.022) | reflects (-0.014) |
| lao | latent gain − Jaccard gain (P=1→10) | reflects (-0.015) | reflects (-0.015) | reflects (-0.003) |
| mbp | latent − Jaccard at P=10 | reflects (+0.009) | reflects (+0.009) | reflects (+0.007) |
| mbp | latent gain − Jaccard gain (P=1→10) | reflects (-0.012) | reflects (-0.012) | reflects (-0.018) |
| arf6 | latent − Jaccard at P=10 | reflects (-0.016) | reflects (-0.016) | reflects (-0.023) |
| arf6 | latent gain − Jaccard gain (P=1→10) | reflects (+0.028) | reflects (+0.028) | reflects (+0.035) |

Every label is the same under all three readings. LAO and MBP are in this table because the question is about the residue's own slot, not about whether their states stayed apart; they are not used for any claim about hinge motions.

| protein | residue class (5 terminal residues trimmed) | slot 0 included | 15 others | 16 others |
|:---|:---|---:|---:|---:|
| adk | rigid | 39 | 39 | 25 |
| adk | hinge | 24 | 24 | 24 |
| adk | unchanged | 80 | 80 | 80 |
| adk | nn_changed | 164 | 164 | 176 |
| lao | rigid | 116 | 116 | 114 |
| lao | hinge | 2 | 2 | 2 |
| lao | unchanged | 163 | 163 | 163 |
| lao | nn_changed | 112 | 112 | 114 |
| mbp | rigid | 163 | 163 | 158 |
| mbp | hinge | 11 | 11 | 11 |
| mbp | unchanged | 217 | 217 | 217 |
| mbp | nn_changed | 189 | 189 | 193 |
| arf6 | rigid | 22 | 22 | 30 |
| arf6 | hinge | 40 | 40 | 40 |
| arf6 | unchanged | 57 | 57 | 57 |
| arf6 | nn_changed | 126 | 126 | 120 |

Under the 15-others reading no class changes size: a class is built from one frame per start structure, where the residue is slot 0 of both sets, so equality of the two sets does not depend on it. This is why the pre-registered prediction that the classes would shift was wrong. Under the 16-others reading the rigid class changes (AdK 39 → 25, ARF6 22 → 30), which moves every rigid-core number.

- **15 others (pre-registered)**: 575 quantities compared, 0 flagged (score moved ≥ 0.02, class count moved ≥ 10%, or a label changed).

- **16 others (post hoc)**: 575 quantities compared, 70 flagged (score moved ≥ 0.02, class count moved ≥ 10%, or a label changed).


Flagged quantities by kind (16 others, post hoc):

| experiment | quantity | flagged | largest absolute change |
|:---|:---|---:|---:|
| 04 | mean moving_vs_rigid AUC | 4 | 0.054 |
| 05 | class size (residues) | 4 | 15.000 |
| 05 | localisation excess AUC | 4 | 0.085 |
| 05 | pair AUC | 3 | 0.037 |
| 05 | rigid-core auc | 16 | 0.057 |
| 05 | rigid-core ratio | 39 | 0.149 |

All 1,150 comparisons: `results/06-paper-closure/slot0_sensitivity.csv`; the flagged ones: `slot0_flagged.csv`. None of the labels in the first table changes. What does change under the post hoc reading is listed in the table above: the size of the rigid class (and so the rigid-core numbers), the localisation excess AUCs of two proteins, and a few pair-level AUCs, all by the amounts shown.

## 7. Experiment 06, Part C1: independent recomputation of the neural outputs

Written by a Sonnet agent from the authors' own library (not this project's `model.py`/`multiframe.py`) for LAO, MBP and ARF6 at P = 1, 5, 10, without the pipeline's pair or AUC code; its scripts are in `experiments/06-paper-closure/c1_recompute/`. Result, unedited:

```
numeric comparisons: 3000 (705 scalars + 2295 list elements); integer counts: 270; flags/None: 150; extra (inferred meaning of `decided`): 45; total rows 3465
largest numeric abs diff overall: 6.88e-07 at lao descriptor P10 rigid.auc
max abs diff per measure (all proteins, all P):
  flip       n= 600 max 0  (lao P1 floors.same_mean)
  latent     n= 600 max 1.63e-07  (lao P1 floors.residue_auc)
  codeword   n= 600 max 2.55e-08  (arf6 P10 floors.between_pair_means[2])
  descriptor n= 600 max 6.88e-07  (lao P10 rigid.auc)
  z_pool     n= 600 max 1.63e-07  (lao P5 floors.residue_auc)
numeric differences > 1e-09: 673
numeric differences > 1e-07: 26
numeric differences > 1e-06: 0
numeric differences > 1e-05: 0
numeric differences > 0.0001: 0
```

The 26 differences between 1e-7 and 1e-6 are float32 against float64 effects (descriptor pair means; residue-level AUC ties of 0.5 / 3,058,776). `flip` matches exactly on all 600 numbers. **Two different coverages.** The 3,000-number comparison above spans LAO, MBP and ARF6. The direct token-by-token check is narrower: the agent's run log (`c1_neural_run_log.txt`, kept as received, 200 lines) records its own float64 nearest-code search against the authors' tokens in 2 blocks, for LAO and MBP: 10,944 residue tokens, 0 mismatches; rounding the descriptors to float16 changed 0 of them. **ARF6: unchecked at the token level**, because the kept log has no block for it (whether the agent ran one and it was not kept, I cannot tell); no token agreement is claimed for it; its 204 `flip` numbers (which are computed from the tokens) match exactly, which is indirect evidence, not a token check. Row-level comparison: `comparison06b.json.gz` (SHA-256 of the gzip `168d3fa964551e09def771361df37f18b34e424d1ccdbb33b1a8b1cca81be7bd`; the uncompressed JSON hashes to `5598db3b171404877c7b166f655efc38241b4a8e17cbdd5d31879e5cad7c97e2`). Not covered: AdK, the other frame choices (fps, P1 draws), the derived verdicts and CSVs, the DCD → N/CA/C step, and whether the authors' model reproduces the paper. **The agent's comparison was read before the preregistration was frozen**, so it is a check, not a prediction.

## 8. Experiment 06, Part A: more stay-apart movers for P = 10

**Not done.** P = 10 is still scored on two proteins (AdK, ARF6). Two things were tried or checked:

1. *Public multi-frame explicit-solvent MD or BioEmu/MD ensembles of open/closed single-chain hinges*: surveyed (see `public_md_survey.md`). Nothing public gives a two-state pair under a comparable protocol for any panel protein without overlapping the tokenizer's training data. The nearest, MDposit's MBP (1EZ9 and 1ANF, 500 frames each), is in MISATO, which the tokenizer was trained on; bringing it in would also need a platform change.
2. *Two new short OpenMM movers*: **not run.** The screening step that chooses them was not completed in this session; no new simulation was started and no frame was scored. By the user's decision (2026-12-23) it is not pursued: the paper states that P = 10 rests on two stay-apart proteins (AdK, ARF6), with LAO and MBP reported as incomplete and not pooled.

## 9. Scope and not tested

What these experiments do **not** show. Each item is something the paper should not claim from this work.

1. **Cross-protein vocabulary tasks.** Nothing here tests whether a token or codeword means the same thing in two different proteins (a shared vocabulary, retrieval across proteins, transfer between families). Every comparison is within one protein, between its own states or replicas.
2. **P = 1 RMSF (flexibility from a single frame).** Not tested. P = 1 appears here only as the lowest frame count in a sweep, and as one structure per state in experiments 03-04; no per-residue fluctuation was derived from a single frame.
3. **Function.** No claim about enzymatic activity, binding, affinity, EC or GO terms, or any biological effect. A change in token or latent is a change in the backbone's local geometry as the model sees it.
4. **Open-to-closed motion as a trajectory.** Frames are 0.2 ns of implicit-solvent MD from each crystal state. They are samples around two starting points, not a transition; neither state ever left its own side in the two scored proteins (C1-C3), and the stay-apart rule being met means the runs stayed near their starts, not that they moved between states.
5. **Explicit solvent and long sampling.** All MD is GBn2 implicit solvent, amber14, 310 K, 3 replicas × 0.2 ns per state (a frame every 2 ps). Results at other force fields, with waters, or at microseconds may differ; Experiment 05 dropped waters and organic ligands the force field has no template for (the "ligand handling" column of §4 says what was left out of each structure).
6. **How many proteins.** P = 10 conclusions rest on **two** stay-apart proteins (AdK, ARF6); LAO and MBP did not stay apart and are `incomplete`, never pooled. Experiment 04's 92 pairs are single-frame crystal or cryo-EM pairs and say nothing about frame sampling. A third and fourth P = 10 mover (Part A) were not added.
7. **Training overlap.** The checkpoint was trained on BioEmu-CATH and MISATO. By PDB id, the authors' MISATO backbone caches include 1LST, 1ANF (the closed LAO and MBP structures used in experiment 05) and 1EZ9, 4MBP, 3MBP, 4KAX, 1FTJ, 2QW1, but not 2LAO, 1OMP, 4AKE, 1AKE, 1E0S or 2J5X, and no BioEmu-CATH cache name matches any of the experiment 05 or experiment 04-subset entries. In experiment 04, 8 of 92 pairs share an entry id with a training cache (4 of 45 movers, 4 of 47 controls, none of the cryo-EM pairs), all of them through MISATO; no result was split by this. Whether any of these proteins was seen in training through another route (a homolog, a different entry) was not tested.
8. **Which model the paper's numbers come from (the 192-D checkpoint).** The public 25.5 GB archive (DOI 10.5281/zenodo.23936269) holds thirteen Ensembits checkpoints (`archive_members.json`); every one has a 256-D descriptor (`input_dim` 256: 16 neighbours × [12 frame numbers + 4 dihedral numbers]) and none has `combined` in its name. Twelve were swept here: λ = 0, 0.05, 0.1 (`e0`), 0.25, 0.5, 1, 5, 10, 50, 100, 500, and one trained without SFTD; the thirteenth, `vq2048`, is a one-level 2048-code quantiser and was not used. The authors' own code at the pinned commit names a **192-D** model: a comment in `downstream/_compile_rebuttal_results.py` equates `combined_esm3` with the "ENSEMBITS 192-D (paper)" row, whose run name in that file is `combined_mdcath_misato_P10_esm3desc_K16_rvq_2048_128_128_varP_consMSE01_distillMax_P10_realbb` (which I read as a combined mdCATH + MISATO model, RVQ 2048-128-128, λ = 0.1; that reading of `consMSE01` is mine, not stated there), and the authors' descriptor code says the 192-D variant is the 16 × 12 frame part only. That model's weights are **not in the public archive**; the Zenodo record named for it (DOI 10.5281/zenodo.20160175, "Ensembits — reproduction data bundle", 2026-05-13) is marked `restricted`: its file list returned 403, so whether it ships `ckpt/combined_esm3/` could **not be checked here**, and no 192-D checkpoint was loaded or scored. Running it would also need a 192-D descriptor path in `model.py` (it accepts 256-D only), which is a change to how the tokenizer is called, not a quick rerun. The closest public stand-in is `e0` (same λ and quantiser, but 256-D and trained on BioEmu-CATH + MISATO): AdK / ARF6 at P = 10: latent minus flip +0.156 / +0.190 (`adds` / `adds`), z_pool minus latent +0.013 / +0.022 (`reflects` / `reflects`), flip floor 0.57 / 0.54, against 0.47 / 0.39 at λ = 10; it says nothing about the 192-D model. The pinned checkpoint is λ = 10 (byte-identical to the public archive's `ensembits_bm_lam10_rv/best.pt`); that is the model every number in experiments 02-06 comes from.
9. **Two proteins for the λ sweep.** The statements about which effects depend on λ are statements about AdK and ARF6 at P = 10, even frames. The same-state flip floor depends strongly on λ (it is 0.58 (AdK) and 0.49 (ARF6) at λ = 0, 0.47 and 0.39 at λ = 10, 0.29 and 0.31 at λ = 100); the gap between latent and flip, and the pooling advantage, did not.
10. **Slot 0.** The pre-registered 15-others reading changed nothing; the post hoc 16-others reading changes the size of the rigid class and hence the rigid-core numbers, not any label.
11. **What `z_pool` is.** Experiment 05's `z_pool` is the mean of the per-frame (P = 1) latents; it is a baseline defined by this project, not a quantity the authors define.
12. **The C1 recomputation** covers the neural outputs only. Its 3,000-number comparison is for LAO, MBP and ARF6 (not AdK); its direct token-by-token check against the authors' tokens (10,944 tokens, 0 mismatches, 0 changed by float16) is in the kept log for **LAO and MBP only**, and ARF6's token check is **unchecked** (see §7).

## Appendix: SHA-256 of every result file (experiments 01-06)

| file | bytes | SHA-256 |
|:---|---:|:---|
| `01-smoke-crambin/result.json` | 3,287 | `ccb9df3c05d99ff42de149977e490ba53d8c89d26748b1f7fd668725eee6562e` |
| `02-adenylate-kinase-calibration/crystal.result.json` | 12,797 | `30f78ad2fa639561f7f20275132c4ac78fb447387940135c441fa29587bc3e9d` |
| `02-adenylate-kinase-calibration/md.p1-even.result.json` | 15,943 | `284b96582e2927efb0190d62dd04de816f4845b078eb5ba326a0a08375fa26de` |
| `02-adenylate-kinase-calibration/md.p10-fps.result.json` | 16,385 | `7669a1c764c23dd1529f6d9e6c37f7eb4c20d3898129922962653d4c28096a1d` |
| `02-adenylate-kinase-calibration/md.result.json` | 16,404 | `53f2077980af6631b0d97743f747f23558789e85fb3f0015aff4b02f8f9eb7af` |
| `03-baselines-and-hinge-panel/adk-crystal.result.json` | 51,168 | `cbc4c033ce9a9f0e85ccad4a83721c9f98edd9e73377af698544dac2ac0531fe` |
| `03-baselines-and-hinge-panel/adk-md.result.json` | 70,449 | `b938e4e34f75269eb21b82dd20f806b2c3cbe36b875897ec35da10c6b93db414` |
| `03-baselines-and-hinge-panel/panel.result.json` | 61,201 | `38eeb7e8b658d7bf7e871dd5555714532dbe32ce3105e016859c6afaac8c0f46` |
| `03-baselines-and-hinge-panel/part1_ablation.csv` | 14,292 | `6f27cb890594154bf23a3ab7df7513e71e6572f0db9406a5692950451fc67ee2` |
| `03-baselines-and-hinge-panel/report.md` | 30,126 | `db04f5e41c21ebdcd8b17e4d70b21258e4618c7637b2349022d9e6d0b1d65a2a` |
| `03-baselines-and-hinge-panel/summary.csv` | 6,307 | `7e8e884da28ce90b7295ce47c53bdb25b3cb34fcc90234f449ce0bd47e684653` |
| `04-single-chain-hinge-benchmark/evaluations.csv` | 26,024 | `e7210a559218919ff01d4d61238a2c8a810123d1781ebd91026b3a487c39554c` |
| `04-single-chain-hinge-benchmark/evaluations.result.json` | 173,112 | `42f538e4a3cb10dc0c73930beb516aab065396f33095214eb17766afb25e36f0` |
| `04-single-chain-hinge-benchmark/pairs_manifest.csv` | 88,930 | `4e428666b42750b724efcef6b5527309bd2c1b83cc1ab32b8b248b9192b05de3` |
| `04-single-chain-hinge-benchmark/per_protein_results.csv` | 36,606 | `e7748717ec57f5edaebe8e0c28e633888bfad66384661b5dc7f5c8853cf39afc` |
| `04-single-chain-hinge-benchmark/report.md` | 62,991 | `5733eb89e9382d31befbd73ccf368dfe56b78dcabe09f8f53fab26df5d4a60ca` |
| `04-single-chain-hinge-benchmark/scores.result.json` | 396,534 | `1a18595fad2f6fc8ad7f535eb6b413ea8624c13acc9aa8e27baf3b022aa79f76` |
| `04-single-chain-hinge-benchmark/summary_by_type.csv` | 20,788 | `c7dc6f683fdb2fadb0ac46e27b0709b6d344880715fca1070be1f3363312d2a6` |
| `04-single-chain-hinge-benchmark/verification.result.json` | 7,236 | `43166a2964fa09841bd2181d7f1c687ac4cd8652a3d1c330672221c743bcf598` |
| `05-multiframe-hinge-benchmark/even_vs_fps.csv` | 624 | `d8f768f554ff11d48adc85e5baf1626a8c1de36e8dbad844c71b745e8acff7d5` |
| `05-multiframe-hinge-benchmark/macro_summary.csv` | 15,438 | `80f4bca61a20b81b21f3141bd76a338cba45f742c3cf8ae4715bc46039cd3a3c` |
| `05-multiframe-hinge-benchmark/manifest.csv` | 4,042 | `b42bf368fe39176eeebf8986f3eacc5f5f8ffe69d3f9287649258adb36bd803c` |
| `05-multiframe-hinge-benchmark/per_protein_frame_robustness.csv` | 63,709 | `32ff95ffef07adada2d37ef38a440918eaf27020dbb6144e6158fa7d7a158849` |
| `05-multiframe-hinge-benchmark/per_protein_p_sweep.csv` | 26,562 | `586b01cceb1c1da9afdc1b13ac6550dbb02d7e9e65e942476eb0fce9a5a92ab8` |
| `05-multiframe-hinge-benchmark/recipes/design_review_summary.md` | 2,645 | `fc0e34264364eb20b2bd4ef7eb764aad25a5ca34c7f7a4c56567113fca182dc0` |
| `05-multiframe-hinge-benchmark/recipes/expected_atoms.py.txt` | 1,622 | `f67fffbf934547b8a29c45acb155abd9eab35695bf8256ae9b14196ffefee846` |
| `05-multiframe-hinge-benchmark/recipes/input_check_extra.py.txt` | 2,756 | `d49e857c44d943202cf3ceca4e9110193c09223d4f4679efa2b92135d6b84dbe` |
| `05-multiframe-hinge-benchmark/recipes/input_check_output.txt` | 23,326 | `f0d7a8c5d195eff33c0410692da1c5a3b0d96b2237874263b6fc8db23254da7c` |
| `05-multiframe-hinge-benchmark/recipes/input_check_verify.py.txt` | 26,126 | `4044c7b6f127ba16d6e1a7c7967367a96ff7e152c593a77c4e175de457df6b16` |
| `05-multiframe-hinge-benchmark/report.md` | 54,544 | `69b6a050baa2aea060439cb159ae4cfd2a641f28879577afd78776aa36a581aa` |
| `05-multiframe-hinge-benchmark/rescue.csv` | 4,057 | `87e11eb3842e7a93a8512308588281754827748a9513182fcb0716f93ac26bc3` |
| `05-multiframe-hinge-benchmark/scores.result.json` | 2,100,230 | `a04d09daeafda0752aefb23f311b948220bf9839b659584fc47afdfe30e1d988` |
| `05-multiframe-hinge-benchmark/separation.result.json` | 12,912 | `db6163901bae85f5036754609713d79a446b95e7e5753990f976eb982c218dd1` |
| `05-multiframe-hinge-benchmark/verdicts.csv` | 118,919 | `439646ab120936d90fbd1032039d293442b231e63a12a54e77be8db0efed7c03` |
| `05-multiframe-hinge-benchmark/verdicts_macro.csv` | 47,376 | `0f6a3d1abc16e82a0a8d3e81f4084c89910c94c228523d5a69d47c7595e7d688` |
| `06-paper-closure/archive_members.json` | 7,216 | `b2e2293f61502bef35448d1e04b280b9b223afdeb975cac31af1a1ad51ccc23a` |
| `06-paper-closure/authors_archive_cache_names.json.gz` | 59,832 | `ac0ad0e9936d8ffd9d11de4df2e3899a4fd2f40f978df083689660ec275f315e` |
| `06-paper-closure/c1_neural_run_log.txt` | 6,086 | `bb6dd2485bd5da4ac2d3e1a6f4f9acdcf920e864633341e0562f80b5657fd641` |
| `06-paper-closure/checkpoints.json` | 12,775 | `2ede90e7e0faf2efc934e9c74280475b59b808996289d0bd22aa9164746b37c1` |
| `06-paper-closure/comparison06b.json.gz` | 51,589 | `168d3fa964551e09def771361df37f18b34e424d1ccdbb33b1a8b1cca81be7bd` |
| `06-paper-closure/comparison06b_maxdiff.json` | 5,531 | `1582d2fe1daa3bd028e32591ec3646d62f18e9af4edd19840798694f7f68e5f5` |
| `06-paper-closure/comparison06b_summary.txt` | 3,944 | `356cf137468ebd3825d550a3ce3b946b40f04d6cd7d65b68a9abb2f03997e6c3` |
| `06-paper-closure/contrasts.result.json` | 15,506 | `f6d5f8b3854bfe287ecccd24603227706d67be051896c8000c4782384ea226af` |
| `06-paper-closure/exp04.result.json` | 2,524,118 | `7949adce5c08c1c067847002f3707cf67569814e5262b5ae94a428d2ab397341` |
| `06-paper-closure/exp04_by_lambda.csv` | 15,677 | `d1f00c6aa08e5f1988a6e3950cd64a05b61b859d8e42cdbd5f7ec4057478bc4e` |
| `06-paper-closure/exp04_training_overlap.csv` | 9,261 | `add771ef6321fa325609702d3852c90c4a04ffb1673d45e308366b3729909938` |
| `06-paper-closure/exp04_training_overlap.json` | 673 | `8dfc3b52076af20d18ad1184a49a4840b86d6fdcc7b519b6485bcdee646be9ea` |
| `06-paper-closure/fig1_exp04_whole_protein_auc.csv` | 570 | `b39dfcc34cb3323e245193ac7f8ae75b6eca671a0cc2e34036467ef0a26c5878` |
| `06-paper-closure/fig1_exp04_whole_protein_auc.png` | 100,587 | `9d201ac3804ff9af9ca9154f9910c57bcf1058e080b6278b1b3c3aaf45b62407` |
| `06-paper-closure/fig1_exp04_whole_protein_auc.svg` | 66,875 | `d051e9cd9aa5049902609e47af798ef6d210fef077d261b4f3400667b166a771` |
| `06-paper-closure/fig2_exp05_p_sweep.csv` | 1,140 | `0034688bef0863db47ff16af78e46c1e7d284d53f0ecd1e410a90a77ce824709` |
| `06-paper-closure/fig2_exp05_p_sweep.png` | 238,641 | `ee695f65a513f39abe6b0a451148203e4cfb6758c691fd5d8a395de7e35ffc50` |
| `06-paper-closure/fig2_exp05_p_sweep.svg` | 92,701 | `de4ffa19f005235e09ac7a6bacc5e33d69670e20a5c351d9540974be68e3e8d2` |
| `06-paper-closure/fig3_exp06_lambda_sweep.csv` | 5,374 | `86165e5eac131dc57dc453e09bd9ff203a96be1e01d1dfae99f333e8b3c97dfe` |
| `06-paper-closure/fig3_exp06_lambda_sweep.png` | 214,530 | `cacb55f03ffe42ab78b528e9a8097127cf5a9a40a2b91ebf3d999019a2ce2146` |
| `06-paper-closure/fig3_exp06_lambda_sweep.svg` | 107,800 | `9f84f1e25b91b834629502f6d1eed8ebdfc37e6655aa6df0a9d65342800a6b77` |
| `06-paper-closure/lambda_contrasts.csv` | 3,727 | `19c361ebcde01c246fb6304bdb15006e7ca92c06e752d81e81b15423d4792f04` |
| `06-paper-closure/lambda_sweep.csv` | 53,773 | `217205f9b291d9192321045b8d239e180abcf4743f28e2152f288393111782ed` |
| `06-paper-closure/public_md_survey.md` | 3,363 | `6d1586e780d7d04d098012358d8e327f9ef1010ef71abed236af1f79087614dc` |
| `06-paper-closure/slot0.result.json` | 729,049 | `df5c362acbe96eff5263ee547ad7bc085a21a6852e235ee469e0b34d45e48194` |
| `06-paper-closure/slot0_flagged.csv` | 8,857 | `224114684eddb0e8a238de49ee4364ecb026c0aa06661594d9a685eb3f2ebb4e` |
| `06-paper-closure/slot0_sensitivity.csv` | 131,126 | `712899ec963251b1a8a22e72340741595ddfd2b6a2eb7ba4952b2e9b7440e85f` |
| `06-paper-closure/slot0b.result.json` | 727,636 | `f7b74516a5e731d3742b3291b5ba3cb4c0b9876ba49aae06f236525724ff2995` |
| `06-paper-closure/sweep.result.json` | 626,101 | `98af297cebebbd0b86c8d0fb6b550aa899db44a135ca5b068b670122ee1af72f` |

This file (`paper_tables.md`) is not in the list because it contains the list. The figures and their CSVs are in it: they are written before the hashes are taken.
