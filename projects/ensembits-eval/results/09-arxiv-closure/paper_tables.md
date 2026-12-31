# Ensembits evaluation: tables for the paper (experiments 01-09)

Made by `experiments/09-arxiv-closure/paper_tables.py` (which reuses experiment 06's builder with three changes: the `codeword` label, the audit and scope sections, and new sections for experiments 07-09) from the result files of experiments 01-09. Nothing in this file was typed in by hand except the prose between the tables; every number is read from the file named under its table. A `-` is a number that is not in the file, not a zero. Where an experiment's files are not committed, the git column says so.

Figures: `fig1_exp04_whole_protein_auc`, `fig2_exp05_p_sweep`, `fig3_exp06_lambda_sweep` (as in experiment 06, redrawn with the corrected label), `fig2b_five_protein_p_sweep`, `fig3b_five_protein_lambda_sweep`, `fig4_exp09_depth`, `fig5_exp09_tokenizers` (each `.png` at 300 dpi, `.svg`, and the numbers plotted in `.csv`).

## Label correction (experiment 09)

Experiment 06's `paper_tables.py` printed `codeword` as **"codeword (sum of codes)"**. It is the distance between the two **level-0** codebook vectors (`ensembits_eval/baselines.py`: `book0[tokens0]`), never a sum over the three levels; the sum is `cw3`, scored for the first time in experiment 09. The number in every table was right and its name was wrong. Everywhere this file says c0 it means the old `codeword`. `results/09-arxiv-closure/label_correction.md` lists the lines that carried the old name.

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
| this repository at the time of writing | HEAD `a91be75` on `projects-layer` |
| environment | `.venvs/ensembits-eval` (env/requirements.txt: numpy 2.4.6, mdtraj 1.11.1.post2, torch 2.16.0, scipy 1.17.1, matplotlib 3.11.2 for figures only) |

### Experiment directories: README hashes, frozen hashes, git state

| experiment | README.md SHA-256 (file as it is now) | pre-registration | git (last commit touching it) |
|:---|:---|:---|:---|
| `01-smoke-crambin` | `13b72c9aef93a4e39643ca197cfbc3f1913c42599e2cb1155fa0aa6a1d0a442a` | - | 4a25171 2026-12-21 / results: 4a25171 2026-12-21 |
| `02-adenylate-kinase-calibration` | `64e30577d1959a772b7f5558544c62f5ede82a20e221275b3daefb523220caf2` | - | ad253ff 2026-12-21 / results: ad253ff 2026-12-21 |
| `03-baselines-and-hinge-panel` | `738a647db337c04e0f120e26510f4632d1a692a0b23ab609fe9c34f0eeea8501` | - | 45793ce 2026-12-21 / results: 45793ce 2026-12-21 |
| `04-single-chain-hinge-benchmark` | `a9bb6128dc2150b6a084c9571627141b0f078da74364360b83ff1cdf7c7ac9d6` | pair manifest `4e428666b42750b7…` frozen 2026-12-22; file now matches | a651bc9 2026-12-22 / results: a651bc9 2026-12-22 |
| `05-multiframe-hinge-benchmark` | `8480375f8b9fc8a48eadfa743d4fdd32821bf5ec5b7f5a3a8fad35ec6a015113` | text above the changes heading `eb009fc8f970ac07…` frozen 2026-12-23T00:09:59Z; intact | ea749d0 2026-12-23 / results: ea749d0 2026-12-23 |
| `06-paper-closure` | `1400a875193e83f2a25ed53110f5cf31f5cf98d6813bbcc5ef7344e44f241ac5` | text above the changes heading `caafff4c63911925…` frozen 2026-12-23T06:22:01Z; intact | a91be75 2026-12-23 + uncommitted changes / results: a91be75 2026-12-23 |
| `07-liganded-hinges` | `0123d70c3f08546f39cdb93d0b75a1f5db1d02cbbd6b24e839fca49558caf83f` | text above the changes heading `08f6e870a875dad1…` frozen 2026-12-24T20:00:15Z; intact | not committed / results: not committed |
| `08-more-movers` | `2005a49e60929a135820412a679cfb54dcd97d996a91f4d8e21e4d1cbae9fb8b` | text above the changes heading `6c504a8b44feed9c…` frozen 2026-12-25T03:15:37Z; intact | not committed / results: not committed |
| `09-arxiv-closure` | `7e2d2901dad3a7a1e2f429d15ca71c3f2b88703366f9485353864752949a675c` | text above the changes heading `13f2bae7cae6f4f0…` frozen 2026-12-25T21:05:17Z; intact | not committed / results: not committed |

Experiments 01-03 were run before this project froze READMEs by hash; they have no frozen hash. Where git says `not committed`, that experiment's files are in the working tree and nothing in this table can be checked against a commit yet.

### Frames: every sealed ensemble the results cite

| label | run | spec hash | code rev | frames | members | cited by experiments |
|:---|:---|:---|:---|---:|---:|:---|
| 1crn | run_0023_1crn_sample | `ccf89e89220f5c3fc7041fe4126eedb52691cedafa1f3eb9a9772ed2bd9c0e16` | 82ea41c+dirty | 200 | 2 | 01 |
| 4ake | run_0118_4ake_sample | `71b4bb8fdbc783b3dd9e011a82c2d1851852c8367b4661b9fbd15cf4ff0ae7ee` | 4a25171+dirty | 300 | 3 | 02, 03, 05, 06, 08, 09 |
| 1ake | run_0119_1ake_sample | `8ad6d5239a1a49371f376ae33d66e9d8cb80395e466d5440450e365bd70671cd` | 4a25171+dirty | 300 | 3 | 02, 03, 05, 06, 08, 09 |
| lao_open | run_0122_lao_open_sample | `2f8a864c0cd46c03da6c5e1dc3e2e74194e65bd9332a40f980595b019fe4958d` | a651bc9+dirty | 300 | 3 | 05, 06 |
| lao_closed | run_0123_lao_closed_sample | `20ef670aa7dc9bc46cbfe902e332c681a3f7bb3f01c625f93dc08ca4e5b6dfa2` | a651bc9+dirty | 300 | 3 | 05, 06 |
| mbp_open | run_0124_mbp_open_sample | `13d51dd4ad764aed140606253bbccb3b70b259fd38185091ac0ddaae7ee0a118` | a651bc9+dirty | 300 | 3 | 05, 06 |
| mbp_closed | run_0125_mbp_closed_sample | `b992a98555313fb27f97af0c8f1c4eedba9bf211a925fc1dbb93854249557156` | a651bc9+dirty | 300 | 3 | 05, 06 |
| arf6_open | run_0120_arf6_open_sample | `91bfc080aaedfc7662f0ecbaf850b9c73cd1e18c2aad1de0e151c92e362c749e` | a651bc9+dirty | 300 | 3 | 05, 06, 08, 09 |
| arf6_closed | run_0121_arf6_closed_sample | `6034407dbc75c53b2a08bfe325bfab34a751cf9a2ebe3f34936ecdbe8554175f` | a651bc9+dirty | 300 | 3 | 05, 06, 08, 09 |
| mbp_open_b | run_0126_mbp_open_b_sample | `9cc8b771e79ddd3c7390f7ac8cca273efe3e92949ecc7e61436144ae89b22515` | a91be75+dirty | 300 | 3 | 07 |
| mbp_closed_maltose | run_0127_mbp_closed_maltose_sample | `08620ab09006fad9c143ecd9e61a580e3caf7cc17bd6fbfb540fb372c791a8e3` | a91be75+dirty | 300 | 3 | 07 |
| livbp_open | run_0128_livbp_open_sample | `7f6ba2474735cdb3e770fb9f8128c20122c97d8ce4b21864b9c8da71583da367` | a91be75+dirty | 300 | 3 | 08, 09 |
| livbp_closed | run_0129_livbp_closed_sample | `5aa2c3a02772771af53a96ab5c4d22f2cff84232309fc9d6265ea47de25fab73` | a91be75+dirty | 300 | 3 | 08, 09 |
| eftu_open | run_0130_eftu_open_sample | `73675219d22db88869f8e8d13f39f5c5d0bc0b85220a07ad6ba6a96198863780` | a91be75+dirty | 300 | 3 | 08, 09 |
| eftu_closed | run_0131_eftu_closed_sample | `87922dc2759e19c636d2aea1d8a0d35557bb43665c48341069b62999e58d93e1` | a91be75+dirty | 300 | 3 | 08, 09 |
| pgk_open | run_0134_pgk_open_sample | `d3f90c718ae8e8d3c08de611dea309142266c70dbd0c74325d483ed8aee31a25` | a91be75+dirty | 300 | 3 | 08, 09 |
| pgk_closed | run_0135_pgk_closed_sample | `af7f91620c828c4401723f54916ee4bad8a80f86db5ce4cb0c50f8ee5c97e59d` | a91be75+dirty | 300 | 3 | 08, 09 |
| argk_open | run_0132_argk_open_sample | `49d00ececde609561f2bf3fcf438591eb1e47e6941d9e499bd9055d9d8224560` | a91be75+dirty | 300 | 3 | 08 |
| argk_closed | run_0133_argk_closed_sample | `6fa92f8b4a8a3539dcba21f85caf32a9c84384aeb7eeb63b43a037fae84609d4` | a91be75+dirty | 300 | 3 | 08 |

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

### Input structures of experiments 07 and 08

| protein | state | entry | file | SHA-256 |
|:---|:---|:---|:---|:---|
| mbp | open | 1OMP | data/inputs/ensembits-eval-07/mbp_open_b.pdb | `b09ff2a6695b12fea9b9b506b394879d21f426ff379af24fda16f36c40dfa0a9` |
| mbp | closed | 1ANF | data/inputs/ensembits-eval-07/mbp_closed_maltose.pdb | `0d3e1994a58b7bb93c2e5c132fd8ee3d3f8fc9e2180e5988fb47e08b1bc0e7bf` |
| livbp | open | 1Z15 | data/inputs/ensembits-eval-05/livbp_open.pdb | `dd3818d588a1be4012422728beabfe9c52f40b8c24c1cb6d28d048dcbc94885c` |
| livbp | closed | 1Z16 | data/inputs/ensembits-eval-05/livbp_closed.pdb | `b89d1d7960006045c56165b184b516f53201b53b8a48ef5406e0520248bc088b` |
| eftu | open | 6EZE | data/inputs/ensembits-eval-08/eftu_open.pdb | `4be355ccf9cdbaa9fa774fd4d2d4b21761117d6e867b81768fb929c0ae1807ce` |
| eftu | closed | 2BVN | data/inputs/ensembits-eval-08/eftu_closed.pdb | `275eabc08fde2a3ce544d33ab45b623186a667897fd4722cd882cfc26d37b4b5` |
| argk | open | 3M10 | data/inputs/ensembits-eval-08/argk_open.pdb | `0ea943102d18952eb439f47fef5b9fc9ed4fa6c4509a2addf0288e482d06c47d` |
| argk | closed | 1M15 | data/inputs/ensembits-eval-08/argk_closed.pdb | `ea6873a43402106ba820d585495797e7beece0b46db1f33e5811e158659a0706` |
| pgk | open | 2XE6 | data/inputs/ensembits-eval-08/pgk_open.pdb | `69101bb5baabec1d97a6ba064d1812d9e32f896e2dc564dce6ccc548e9782fd7` |
| pgk | closed | 2WZB | data/inputs/ensembits-eval-08/pgk_closed.pdb | `a81fc2877d3b3ec1e74280f7c5ab5e0d8f8d104ede9ed090efcccc727c8a57c4` |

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
| c0 (level-0 codeword distance) | 0.901 [0.816, 0.966] | 0.917 [0.782, 1.000] | 0.748 [0.698, 0.800] | 0.758 [0.637, 0.863] |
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
| latent − c0 (level-0 codeword distance) | +0.014 | [-0.024, +0.055] | reflects |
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
| c0 (level-0 codeword distance) | 0.586 [0.533, 0.652] | 0.627 [0.563, 0.685] | 0.631 [0.591, 0.703] | 2.153 |
| Jaccard (neighbour sets) | 0.651 [0.565, 0.741] | 0.749 [0.636, 0.850] | 0.782 [0.671, 0.900] | 0.121 |
| descriptor (geometry) | 0.562 [0.472, 0.650] | 0.707 [0.551, 0.841] | 0.751 [0.612, 0.883] | 7.185 |
| angle (backbone torsions) | 0.531 [0.439, 0.617] | 0.596 [0.509, 0.673] | 0.607 [0.537, 0.701] | 9.933 |

**ARF6**

| measure | P = 1 | P = 5 | P = 10 | same-state mean at P = 10 (the floor; each measure in its own unit) |
|:---|---:|---:|---:|---:|
| flip (level-0 token) | 0.579 [0.530, 0.619] | 0.615 [0.564, 0.677] | 0.628 [0.595, 0.665] | 0.391 |
| latent | 0.712 [0.622, 0.829] | 0.797 [0.732, 0.848] | 0.830 [0.787, 0.902] | 2.694 |
| z_pool (mean of latents) | 0.712 [0.622, 0.829] | 0.813 [0.744, 0.860] | 0.846 [0.780, 0.902] | 1.938 |
| c0 (level-0 codeword distance) | 0.640 [0.585, 0.713] | 0.679 [0.619, 0.732] | 0.696 [0.668, 0.744] | 1.901 |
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

## 7. Independent recomputation of the neural outputs (experiment 06, C1; experiment 09, 4.4b)

Experiment 06 recomputed the seven measures for LAO, MBP and ARF6 with a second author's code and checked every token against the authors' inference script for **LAO and MBP only** (10,944 tokens, 0 mismatches); ARF6's token check was not kept, and experiment 08's proteins were never recomputed. Experiment 09 closes both: a second author (an Opus 5.0 agent, own code, the authors' library, `results/09-arxiv-closure/audit/recompute.py.txt`) recomputed ARF6, LIVBP, EF-Tu and PGK at P = 1, 5, 10 against the stored scores of experiments 05 and 08, and ran the authors' own `inference/quantize_ensemble.py` on every ensemble of those four proteins. Its summary, as left in `comparison_summary.txt` (read, not taken on trust; the figures below are copied from that file):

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

The agent also found one residue (PGK, closed replica 1, P = 10, residue 126, 0-based) whose best and second-best level-0 codewords differ by 6.4e-5 in distance: a float32 search and an exact float64 search disagree on its token (814 against 1343). Both the stored pipeline and the recomputation, and the authors' script, run in float32 and agree on 814, so no compared field moves; it is one residue in 23,094.
**What this does not cover:** localisation and rigid-core numbers, the P10 farthest-point, ten-draw and random frame choices, AdK, LAO, MBP, the decoder, and the step that wrote the arrays the agent read (`dump_inputs.py audit`; only shape, dtype, finiteness, length and peptide-break count were checked).

## 8. Experiment 07: maltose-bound MBP, to make LAO and MBP stay apart

Source: `results/07-liganded-hinges/separation.result.json`, `manifest.csv`, `report.md`.

The ligand-bound MBP pair (1OMP open, 1ANF closed, maltose kept) did **not** stay two states in 0.2 ns of implicit solvent: C1 (every replica at least 90% of its frames nearer its own start) was **False**, C2 (between-state RMSD at least 1.25 × within and 0.5 × the start RMSD) **True** (between 2.76 Å, within 1.61 Å, start 3.74 Å, ratio to start 0.74). Its status is `incomplete — did not stay apart`; it is shown and **never pooled**. What this does not show: that a state that stayed apart for 0.2 ns would for longer; anything about the open-closed transition; that the maltose pose or its binding is right.

## 9. Experiment 08: more movers, five stay-apart proteins

Source: `results/08-more-movers/` (`manifest.csv`, `per_protein_p_sweep.csv`, `verdicts_macro.csv`, `macro_summary.csv`, `lambda_contrasts.csv`, `report.md`).

### Which proteins stayed two states (experiments 07 and 08, one rule)

| experiment | protein | open / closed entries | residues | status | between (median Å) | within (median Å) | start RMSD (Å) | C1 own side | C2 gap kept |
|:---|:---|:---|---:|:---|---:|---:|---:|:---|:---|
| 07 | MBP | 1OMP / 1ANF | 370 | incomplete — did not stay apart | 2.76 | 1.61 | 3.74 | no | yes |
| 08 | LIVBP | 1Z15 / 1Z16 | 344 | stayed apart | 6.21 | 1.66 | 6.44 | yes | yes |
| 08 | EF-Tu | 6EZE / 2BVN | 385 | stayed apart | 11.49 | 1.94 | 11.26 | yes | yes |
| 08 | ArgK | 3M10 / 1M15 | 356 | incomplete — did not stay apart | 2.23 | 1.52 | 3.02 | no | yes |
| 08 | PGK | 2XE6 / 2WZB | 413 | stayed apart | 4.44 | 1.56 | 3.78 | yes | yes |

MurD was not run (the rule written beforehand: only if fewer than three of the four new proteins stayed apart; three did). ArgK and MBP + maltose are shown and not pooled.

### Held-out score by P, the seven measures, even frames

| protein | measure | held-out, P = 1 | P = 5 | P = 10 | same-state floor, P = 10 | pair-level AUC, P = 10 |
|:---|:---|---:|---:|---:|---:|---:|
| AdK | flip (level-0 token) | 0.539 | 0.584 | 0.584 | 0.471 | 1.00 |
| AdK | latent | 0.620 | 0.727 | 0.753 | 2.814 | 1.00 |
| AdK | z_pool (mean of latents) | 0.620 | 0.742 | 0.772 | 1.969 | 1.00 |
| AdK | c0 (level-0 codeword distance) | 0.586 | 0.627 | 0.631 | 2.153 | 1.00 |
| AdK | Jaccard (neighbour sets) | 0.651 | 0.749 | 0.782 | 0.121 | 1.00 |
| AdK | descriptor (geometry) | 0.562 | 0.707 | 0.751 | 7.185 | 1.00 |
| AdK | angle (backbone torsions) | 0.531 | 0.596 | 0.607 | 9.933 | 1.00 |
| ARF6 | flip (level-0 token) | 0.579 | 0.615 | 0.628 | 0.391 | 1.00 |
| ARF6 | latent | 0.712 | 0.797 | 0.830 | 2.694 | 1.00 |
| ARF6 | z_pool (mean of latents) | 0.712 | 0.813 | 0.846 | 1.938 | 1.00 |
| ARF6 | c0 (level-0 codeword distance) | 0.640 | 0.679 | 0.696 | 1.901 | 1.00 |
| ARF6 | Jaccard (neighbour sets) | 0.756 | 0.817 | 0.846 | 0.099 | 1.00 |
| ARF6 | descriptor (geometry) | 0.661 | 0.794 | 0.839 | 7.183 | 1.00 |
| ARF6 | angle (backbone torsions) | 0.552 | 0.597 | 0.661 | 13.426 | 1.00 |
| LIVBP | flip (level-0 token) | 0.512 | 0.533 | 0.543 | 0.323 | 1.00 |
| LIVBP | latent | 0.576 | 0.628 | 0.655 | 2.040 | 1.00 |
| LIVBP | z_pool (mean of latents) | 0.576 | 0.641 | 0.670 | 1.389 | 1.00 |
| LIVBP | c0 (level-0 codeword distance) | 0.524 | 0.548 | 0.557 | 1.348 | 1.00 |
| LIVBP | Jaccard (neighbour sets) | 0.559 | 0.612 | 0.649 | 0.078 | 1.00 |
| LIVBP | descriptor (geometry) | 0.550 | 0.602 | 0.641 | 6.827 | 1.00 |
| LIVBP | angle (backbone torsions) | 0.518 | 0.548 | 0.576 | 7.961 | 1.00 |
| EF-Tu | flip (level-0 token) | 0.555 | 0.594 | 0.603 | 0.333 | 1.00 |
| EF-Tu | latent | 0.658 | 0.753 | 0.785 | 2.236 | 1.00 |
| EF-Tu | z_pool (mean of latents) | 0.658 | 0.765 | 0.798 | 1.633 | 1.00 |
| EF-Tu | c0 (level-0 codeword distance) | 0.605 | 0.636 | 0.636 | 1.519 | 1.00 |
| EF-Tu | Jaccard (neighbour sets) | 0.662 | 0.746 | 0.786 | 0.094 | 1.00 |
| EF-Tu | descriptor (geometry) | 0.596 | 0.733 | 0.789 | 6.979 | 1.00 |
| EF-Tu | angle (backbone torsions) | 0.554 | 0.614 | 0.645 | 10.192 | 1.00 |
| PGK | flip (level-0 token) | 0.504 | 0.517 | 0.525 | 0.373 | 0.83 |
| PGK | latent | 0.541 | 0.573 | 0.603 | 2.053 | 0.98 |
| PGK | z_pool (mean of latents) | 0.541 | 0.593 | 0.616 | 1.388 | 1.00 |
| PGK | c0 (level-0 codeword distance) | 0.515 | 0.526 | 0.539 | 1.609 | 0.89 |
| PGK | Jaccard (neighbour sets) | 0.545 | 0.598 | 0.621 | 0.077 | 1.00 |
| PGK | descriptor (geometry) | 0.505 | 0.569 | 0.601 | 6.843 | 0.93 |
| PGK | angle (backbone torsions) | 0.493 | 0.524 | 0.555 | 8.743 | 0.98 |

### The pre-registered contrasts, blind macro (ARF6, LIVBP, EF-Tu, PGK) and the macro over all five

| macro over | contrast | quantity | label (even frames) | macro gap | per protein |
|:---|:---|:---|:---|---:|:---|
| all | latent − flip | held-out at P = 10 | `adds` | +0.148 | adk +0.168; arf6 +0.202; livbp +0.112; eftu +0.182; pgk +0.078 |
| all | latent − flip | gain from 1 to 10 frames | `adds` | +0.066 | adk +0.088; arf6 +0.070; livbp +0.048; eftu +0.080; pgk +0.041 |
| all | latent − jaccard | held-out at P = 10 | `reflects` | -0.011 | adk -0.029; arf6 -0.016; livbp +0.006; eftu -0.000; pgk -0.018 |
| all | latent − jaccard | gain from 1 to 10 frames | `reflects` | +0.002 | adk +0.002; arf6 +0.028; livbp -0.010; eftu +0.004; pgk -0.013 |
| all | latent − descriptor | held-out at P = 10 | `reflects` | +0.001 | adk +0.002; arf6 -0.009; livbp +0.014; eftu -0.004; pgk +0.002 |
| all | latent − descriptor | gain from 1 to 10 frames | `reflects` | -0.045 | adk -0.055; arf6 -0.060; livbp -0.011; eftu -0.066; pgk -0.033 |
| all | latent − z_pool | held-out at P = 10 | `reflects` | -0.015 | adk -0.020; arf6 -0.016; livbp -0.015; eftu -0.013; pgk -0.012 |
| all | latent − z_pool | gain from 1 to 10 frames | `reflects` | -0.015 | adk -0.020; arf6 -0.016; livbp -0.015; eftu -0.013; pgk -0.012 |
| all | latent − codeword | held-out at P = 10 | `adds` | +0.114 | adk +0.122; arf6 +0.134; livbp +0.098; eftu +0.149; pgk +0.064 |
| all | latent − codeword | gain from 1 to 10 frames | `adds` | +0.067 | adk +0.089; arf6 +0.062; livbp +0.047; eftu +0.097; pgk +0.039 |
| blind | latent − flip | held-out at P = 10 | `adds` | +0.143 | arf6 +0.202; livbp +0.112; eftu +0.182; pgk +0.078 |
| blind | latent − flip | gain from 1 to 10 frames | `adds` | +0.060 | arf6 +0.070; livbp +0.048; eftu +0.080; pgk +0.041 |
| blind | latent − jaccard | held-out at P = 10 | `reflects` | -0.007 | arf6 -0.016; livbp +0.006; eftu -0.000; pgk -0.018 |
| blind | latent − jaccard | gain from 1 to 10 frames | `reflects` | +0.002 | arf6 +0.028; livbp -0.010; eftu +0.004; pgk -0.013 |
| blind | latent − descriptor | held-out at P = 10 | `reflects` | +0.001 | arf6 -0.009; livbp +0.014; eftu -0.004; pgk +0.002 |
| blind | latent − descriptor | gain from 1 to 10 frames | `reflects` | -0.043 | arf6 -0.060; livbp -0.011; eftu -0.066; pgk -0.033 |
| blind | latent − z_pool | held-out at P = 10 | `reflects` | -0.014 | arf6 -0.016; livbp -0.015; eftu -0.013; pgk -0.012 |
| blind | latent − z_pool | gain from 1 to 10 frames | `reflects` | -0.014 | arf6 -0.016; livbp -0.015; eftu -0.013; pgk -0.012 |
| blind | latent − codeword | held-out at P = 10 | `adds` | +0.111 | arf6 +0.134; livbp +0.098; eftu +0.149; pgk +0.064 |
| blind | latent − codeword | gain from 1 to 10 frames | `adds` | +0.061 | arf6 +0.062; livbp +0.047; eftu +0.097; pgk +0.039 |

Whether a label survives a change of frames (the farthest-point set and the random sets) is in `verdicts_macro.csv` (`downgraded`, `other_bases`) and in section 3 of experiment 08's report.

### The λ sweep over five proteins: Q (latent − flip, held-out, P = 10) and F (flip floor)

| checkpoint | Q AdK | Q ARF6 | Q LIVBP | Q EF-Tu | Q PGK | F AdK | F ARF6 | F LIVBP | F EF-Tu | F PGK |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| lam0 | +0.154 | +0.181 | +0.092 | +0.158 | +0.066 | 0.576 | 0.492 | 0.459 | 0.469 | 0.455 |
| lam0p05 | +0.145 | +0.182 | +0.084 | +0.150 | +0.058 | 0.582 | 0.517 | 0.477 | 0.452 | 0.481 |
| e0 | +0.156 | +0.190 | +0.082 | +0.164 | +0.057 | 0.570 | 0.542 | 0.453 | 0.462 | 0.489 |
| lam0p25 | +0.156 | +0.200 | +0.086 | +0.162 | +0.062 | 0.578 | 0.510 | 0.440 | 0.451 | 0.457 |
| lam0p5 | +0.152 | +0.201 | +0.093 | +0.175 | +0.066 | 0.526 | 0.490 | 0.445 | 0.437 | 0.427 |
| lam1 | +0.150 | +0.200 | +0.085 | +0.172 | +0.078 | 0.539 | 0.463 | 0.417 | 0.414 | 0.406 |
| lam5 | +0.170 | +0.219 | +0.119 | +0.194 | +0.093 | 0.484 | 0.418 | 0.365 | 0.392 | 0.394 |
| lam10 | +0.168 | +0.202 | +0.112 | +0.182 | +0.078 | 0.471 | 0.391 | 0.323 | 0.333 | 0.373 |
| lam50 | +0.143 | +0.178 | +0.104 | +0.181 | +0.076 | 0.386 | 0.345 | 0.311 | 0.333 | 0.307 |
| lam100 | +0.150 | +0.185 | +0.110 | +0.163 | +0.079 | 0.292 | 0.310 | 0.223 | 0.280 | 0.234 |
| lam500 | +0.068 | +0.107 | +0.036 | +0.074 | +0.033 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| nosftd | +0.147 | +0.214 | +0.086 | +0.166 | +0.072 | 0.568 | 0.529 | 0.501 | 0.470 | 0.485 |

## 10. Experiment 09: the three levels, other tokenizers, the statistics

Source: `results/09-arxiv-closure/` (`report.md` is the full report; the tables below are the ones a paper would quote). Rules frozen before scoring: `experiments/09-arxiv-closure/preregistered.json`, README hash `13f2bae7cae6f4f082877fad75f33a4203463b937cb3e42ed4999d3474e65830`.

### 10.1 Does a deeper token close the gap to the latent? (blind macro over ARF6, LIVBP, EF-Tu, PGK; label that survives a change of frames)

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

### 10.2 The two primary readings side by side

| family | depth | five-MD-protein blind macro, P = 10 | experiment 04, X-ray, whole-protein AUC | the two readings |
|:---|:---|:---|:---|:---|
| flip | L0 flip | `adds` +0.143 → **not closed** | `adds` +0.051 → **not closed** | agree |
| flip | L0+L1 flip | `adds` +0.164 → **not closed** | `reflects` +0.034 → **closed** | **differ** |
| flip | L0+L1+L2 flip | `adds` +0.191 → **not closed** | `reflects` +0.047 → **closed** | **differ** |
| codeword | c0 | `adds` +0.111 → **not closed** | `reflects` +0.014 → **closed** | **differ** |
| codeword | c0+c1 | `adds` +0.078 → **not closed** | `reflects` +0.006 → **closed** | **differ** |
| codeword | c0+c1+c2 | `adds` +0.058 → **not closed** | `reflects` +0.002 → **closed** | **differ** |

### 10.3 Experiment 04 at every depth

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

### 10.4 How far a level-0 flip goes

| data | pairs | flipped residues | flip rate | distance of a flip: median [q1, q3] | median of the pairs' medians | rank ≤ 1 | rank ≤ 3 | rank ≤ 10 | reading |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|:---|
| X-ray | controls | 3,655 | 0.276 | 4.08 [3.45, 4.92] | 4.03 | 0.140 | 0.326 | 0.626 | neighbour-code flips |
| X-ray | movers | 6,399 | 0.447 | 4.44 [3.64, 5.71] | 4.32 | 0.111 | 0.259 | 0.514 | neighbour-code flips |
| cryo-EM | controls | 4,324 | 0.480 | 4.11 [3.40, 5.12] | 4.09 | 0.106 | 0.256 | 0.516 | neighbour-code flips |
| cryo-EM | movers | 6,891 | 0.664 | 4.62 [3.67, 6.09] | 4.69 | 0.081 | 0.194 | 0.406 | neighbour-code flips |

Codebook scales: nearest 3.58, midpoint 7.31, median distance between two codes 14.95. Chance of landing in the 1, 3, 10 nearest codes: 0.0005, 0.0015, 0.0049.

A mover's median flip distance exceeds a control's (AUC of the per-pair medians, pairs with at least 5 flips): X-ray: AUC 0.842 [0.746, 0.922]; cryo-EM: AUC 0.936 [0.788, 1.000].

### 10.5 Other public structure tokenizers on the 92 pairs

| tokenizer | data | distinct tokens used | chance flip | control floor, flip (median) | control floor, latent (median) | AUC flip | AUC latent | latent − flip |
|:---|:---|---:|---:|---:|---:|---:|---:|:---|
| dplm2 | X-ray | 7193 | 1.000 | 0.69 | 2.11 | 0.805 | 0.861 | +0.055 `adds` |
| dplm2 | cryo-EM | 7193 | 1.000 | 0.81 | 2.87 | 0.814 | 0.949 | +0.135 `adds` |
| aminoaseed | X-ray | 400 | 0.995 | 0.22 | 41.53 | 0.918 | 0.948 | +0.030 `reflects` |
| aminoaseed | cryo-EM | 400 | 0.995 | 0.44 | 64.85 | 0.955 | 0.962 | +0.006 `reflects` |
| esm3 | X-ray | 3808 | 1.000 | 0.63 | 6.77 | 0.845 | 0.924 | +0.079 `adds` |
| esm3 | cryo-EM | 3808 | 1.000 | 0.84 | 12.55 | 0.827 | 0.936 | +0.109 `adds` |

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

### 10.6 Holm-Bonferroni over the 15 headline contrasts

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

| id | contrast | mean gap per protein (all five) | across the 4 blind proteins: exact sign-flip p | across all 5 |
|:---|:---|:---|---:|---:|
| M1 | latent − flip, held-out, P10 | AdK +0.168; ARF6 +0.202; LIVBP +0.112; EF-Tu +0.182; PGK +0.078 | 0.125 | 0.0625 |
| M2 | latent − jaccard, held-out, P10 | AdK -0.029; ARF6 -0.016; LIVBP +0.006; EF-Tu -0.000; PGK -0.018 | 0.375 | 0.1875 |
| M3 | latent − descriptor, held-out, P10 | AdK +0.002; ARF6 -0.009; LIVBP +0.014; EF-Tu -0.004; PGK +0.002 | 0.875 | 0.7500 |
| M4 | Δ(1→10) latent − Δ flip | AdK +0.088; ARF6 +0.070; LIVBP +0.048; EF-Tu +0.080; PGK +0.041 | 0.125 | 0.0625 |
| M5 | Δ(1→10) latent − Δ jaccard | AdK +0.002; ARF6 +0.028; LIVBP -0.010; EF-Tu +0.004; PGK -0.013 | 0.875 | 0.8125 |
| M6 | Δ(1→10) latent − Δ descriptor | AdK -0.055; ARF6 -0.060; LIVBP -0.011; EF-Tu -0.066; PGK -0.033 | 0.125 | 0.0625 |
| M7 | latent − z_pool, held-out, P10 | AdK -0.020; ARF6 -0.016; LIVBP -0.015; EF-Tu -0.013; PGK -0.012 | 0.125 | 0.0625 |

### 10.7 Experiment 04 without the 8 pairs that share an entry with a training cache, and by type of motion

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

| movers | data | movers / controls | latent | L0 flip | L0+L1+L2 flip | c0 | c0+c1+c2 | Jaccard | descriptor |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| rigid-domain movers | X-ray | 22 / 35 | 0.913 | 0.853 | 0.879 | 0.886 | 0.904 | 0.984 | 0.921 |
| rigid-domain movers | cryo-EM | 8 / 12 | 0.927 | 0.833 | 0.833 | 0.896 | 0.917 | 0.979 | 0.885 |
| local movers | X-ray | 10 / 35 | 0.920 | 0.889 | 0.843 | 0.934 | 0.934 | 0.977 | 0.894 |
| local movers | cryo-EM | 5 / 12 | 0.950 | 0.917 | 0.933 | 0.950 | 0.950 | 0.983 | 0.900 |

Each AUC is that group's movers against all the controls of the same method. The rigid-domain movers are those with a dynamic domain turning 20° or more, the local movers the rest.

### 10.8 Experiment 08's chain gap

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

### 10.9 Explicit-solvent floors (ATLAS)

**Not done.** no ATLAS trajectories were in hand: the host's robots.txt disallows the agent that prepared this step, so nothing was fetched and no chain was chosen (atlas_prep/README.md section 1). No floor was computed; no sentence of the report rests on this part.

## 11. Scope and not tested

What these experiments do **not** show. Each item is something the paper should not claim from this work.

1. **Cross-protein vocabulary tasks.** Nothing here tests whether a token or codeword means the same thing in two different proteins (a shared vocabulary, retrieval across proteins, transfer between families). Every comparison is within one protein, between its own states or replicas.
2. **P = 1 RMSF (flexibility from a single frame).** Not tested. P = 1 appears here only as the lowest frame count in a sweep, and as one structure per state in experiments 03-04; no per-residue fluctuation was derived from a single frame.
3. **Function.** No claim about enzymatic activity, binding, affinity, EC or GO terms, or any biological effect. A change in token or latent is a change in the backbone's local geometry as the model sees it.
4. **Open-to-closed motion as a trajectory.** Frames are 0.2 ns of implicit-solvent MD from each crystal state. They are samples around two starting points, not a transition; neither state ever left its own side in the two scored proteins (C1-C3), and the stay-apart rule being met means the runs stayed near their starts, not that they moved between states.
5. **Explicit solvent and long sampling.** All MD is GBn2 implicit solvent, amber14, 310 K, 3 replicas × 0.2 ns per state (a frame every 2 ps). The planned check against explicit-solvent replicas of 100 ns (ATLAS, experiment 09 Part 3) was **not done**: the data host's `robots.txt` disallows the agent that was to download it, so nothing was fetched and no floor was scored (`atlas_prep/README.md`). Whether the same-state floor survives explicit solvent is therefore **untested**. Experiment 05 dropped waters and organic ligands the force field has no template for (the "ligand handling" column of §4 says what was left out of each structure); experiment 07's maltose was kept and did not stay apart.
6. **How many proteins.** P = 10 conclusions now rest on **five** proteins whose two states stayed apart (AdK, ARF6, LIVBP, EF-Tu and PGK; experiments 05 and 08), the macro that answers a question blind being the four without AdK. Three have an intact chain; EF-Tu and PGK have a gap built from SEQRES that was simulated and left out of the analysis (§9 and `exp08_chain_gap_note.csv`). LAO, MBP (with and without maltose) and ArgK did not stay apart and are `incomplete`, never pooled; MurD was not run. Experiment 04's 92 pairs are single-frame and say nothing about frame sampling.
7. **Training overlap.** The checkpoint was trained on BioEmu-CATH and MISATO. By PDB id, the authors' MISATO backbone caches include 1LST, 1ANF (the closed LAO and MBP structures used in experiment 05) and 1EZ9, 4MBP, 3MBP, 4KAX, 1FTJ, 2QW1, but not 2LAO, 1OMP, 4AKE, 1AKE, 1E0S or 2J5X, and no BioEmu-CATH cache name matches any of the experiment 05 or experiment 04-subset entries. In experiment 04, 8 of 92 pairs share an entry id with a training cache (4 of 45 movers, 4 of 47 controls, none of the cryo-EM pairs), all of them through MISATO; no result was split by this. Whether any of these proteins was seen in training through another route (a homolog, a different entry) was not tested.
8. **Which model the paper's numbers come from (the 192-D checkpoint).** The public 25.5 GB archive (DOI 10.5281/zenodo.23936269) holds thirteen Ensembits checkpoints (`archive_members.json`); every one has a 256-D descriptor (`input_dim` 256: 16 neighbours × [12 frame numbers + 4 dihedral numbers]) and none has `combined` in its name. Twelve were swept here: λ = 0, 0.05, 0.1 (`e0`), 0.25, 0.5, 1, 5, 10, 50, 100, 500, and one trained without SFTD; the thirteenth, `vq2048`, is a one-level 2048-code quantiser and was not used. The authors' own code at the pinned commit names a **192-D** model: a comment in `downstream/_compile_rebuttal_results.py` equates `combined_esm3` with the "ENSEMBITS 192-D (paper)" row, whose run name in that file is `combined_mdcath_misato_P10_esm3desc_K16_rvq_2048_128_128_varP_consMSE01_distillMax_P10_realbb` (which I read as a combined mdCATH + MISATO model, RVQ 2048-128-128, λ = 0.1; that reading of `consMSE01` is mine, not stated there), and the authors' descriptor code says the 192-D variant is the 16 × 12 frame part only. That model's weights are **not in the public archive**; the Zenodo record named for it (DOI 10.5281/zenodo.20160175, "Ensembits — reproduction data bundle", 2026-05-13) is marked `restricted`: its file list returned 403, so whether it ships `ckpt/combined_esm3/` could **not be checked here**, and no 192-D checkpoint was loaded or scored. Running it would also need a 192-D descriptor path in `model.py` (it accepts 256-D only), which is a change to how the tokenizer is called, not a quick rerun. The closest public stand-in is `e0` (same λ and quantiser, but 256-D and trained on BioEmu-CATH + MISATO): AdK / ARF6 at P = 10: latent minus flip +0.156 / +0.190 (`adds` / `adds`), z_pool minus latent +0.013 / +0.022 (`reflects` / `reflects`), flip floor 0.57 / 0.54, against 0.47 / 0.39 at λ = 10; it says nothing about the 192-D model. The pinned checkpoint is λ = 10 (byte-identical to the public archive's `ensembits_bm_lam10_rv/best.pt`); that is the model every number in experiments 02-06 comes from.
9. **Proteins for the λ sweep.** The statements about which effects depend on λ are statements about the five proteins at P = 10, even frames (experiment 08, Part C). The same-state flip floor depends strongly on λ; Q (latent − flip) moved from `does not depend on λ` to `mixed` when three proteins were added; W (z_pool − latent) does not depend on λ.
10. **Slot 0.** The pre-registered 15-others reading changed nothing; the post hoc 16-others reading changes the size of the rigid class and hence the rigid-core numbers, not any label.
11. **What `z_pool` is.** Experiment 05's `z_pool` is the mean of the per-frame (P = 1) latents; it is a baseline defined by this project, not a quantity the authors define.
12. **The neural-output audits** cover the seven measures, at P = 1, 5, 10 and even frames, for LAO, MBP and ARF6 (experiment 06) and for ARF6, LIVBP, EF-Tu and PGK (experiment 09, §7). Token-by-token agreement with the authors' inference script was checked for LAO and MBP (10,944 tokens) and ARF6, LIVBP, EF-Tu and PGK (23,094 tokens): no mismatch. AdK's recomputation and the localisation / rigid-core numbers were not independently recomputed.
13. **The three levels.** Experiments 02-08 scored only the level-0 token, so `flip` and `codeword` (now c0) are level-0 measures. Experiment 09 scored the deeper levels (§10): whether a deeper token closes the gap to the latent depends on which data are asked (see §10.2), and a deeper exact-match flip is saturated (its same-state floor is 0.86 to 0.94 at P = 10) and cannot lead.
14. **Other tokenizers.** DPLM-2's structure tokenizer, AminoAseed and ESM3's structure encoder were run, with the authors' code unchanged, on the 92 pairs' backbones at one frame (§10.5). Their floors are floors on structures they may have been trained on (none states a hold-out); vocabularies differ, so floors are not on one scale. The ESM3 encoder was run from the pinned v3.1.3 code, whose release text designates the weights as non-commercial, strictly for non-commercial academic evaluation with no weights redistributed; the project's current main branch and model card state MIT, and no legal reading is chosen here. DPLM-2 ran on Python 3.10 with a trimmed ESM-IF1 file (nine structures bitwise identical with the full file; README of experiment 09, item 7). It does not rank tokenizers and says nothing about MD frames.
15. **Multiplicity.** The Holm check (§10.6) is over 15 contrasts that were chosen as the headline ones; its p-values are approximations (a bootstrap tail for experiment 04; a sign-flip over reference replicas that share held-out replicas, combined by Fisher's method, for the MD contrasts) and an across-protein exact test over four proteins cannot go below p = 0.125.

## Appendix: SHA-256 of every result file (experiments 01-09)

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
| `07-liganded-hinges/manifest.csv` | 1,058 | `bd03be1c6d7b9eedae3774a5720e988ee3b8dc4f32dc15cfa9ba156281b9a425` |
| `07-liganded-hinges/recipes/independent_recompute.py.txt` | 11,129 | `3738218fececfeae29cc42a6877f12288c552a65d8e278bca2f95875eaf6a8a1` |
| `07-liganded-hinges/recipes/independent_recompute_output.txt` | 5,405 | `75bb07fde595a4d935a0b68cd68f4cebe25c35bcb67db399ad02eab2ab59e3a5` |
| `07-liganded-hinges/recipes/input_check_summary.txt` | 512 | `03e0da59cf0814bf9a1c9bdf703123d07f7e7c2f22fda86fe23252daba6fa42a` |
| `07-liganded-hinges/report.md` | 9,246 | `e7ee9aff771c414aee63db7f8f684680877a7ba8ec7da125a8fb5439ceb49b44` |
| `07-liganded-hinges/separation.result.json` | 4,580 | `8f92dd38c8fcaf9eca8998348b95122d55279ef225497d61b737846f06ea4a7c` |
| `08-more-movers/contrasts.result.json` | 36,516 | `3114fb56d78a4091debdfe6a489b949e7ef8d48a5b0f16fda7ada8db1673c8fa` |
| `08-more-movers/lambda_contrasts.csv` | 4,629 | `b82da00d75c2689dd1fc0a46abb370a2072d57364c29ef3071d189cdda136f51` |
| `08-more-movers/lambda_sweep.csv` | 91,504 | `315ba096f28dadcc4f5ecb34fa8b707a25affe3ab61a8a3f543a6d820ec24dc3` |
| `08-more-movers/macro_summary.csv` | 16,201 | `98222e19393c77b7704187f11a2da9a982c99648a09ab6cd28ba8a743dd06baf` |
| `08-more-movers/manifest.csv` | 2,625 | `c9879df6c38e56b4fcb4b824e22955bee2c0839c7965cbf5ee720049d89637b8` |
| `08-more-movers/per_protein_p_sweep.csv` | 31,713 | `23a60df3bffa54944ffdb559dbe927a27228738ba83904c86a63d2c07916d1a6` |
| `08-more-movers/recipes/expected_build.py.txt` | 2,910 | `00d129126c7f90ce35a0b8387070a0162a73f14a223c9eb2711b220317829b86` |
| `08-more-movers/recipes/input_check_eftu_argk_pgk_bonds.py.txt` | 1,316 | `e401bf9e64177a118f766ed01918e6a88b5303b590f1c0d9fedcb22f6d9e4dbc` |
| `08-more-movers/recipes/input_check_eftu_argk_pgk_check.py.txt` | 22,123 | `fdfa814dac220bc31494ebafdea80a38ce917c8d2ce326a3a94963e3891fbb8b` |
| `08-more-movers/recipes/input_check_eftu_argk_pgk_extra.py.txt` | 7,552 | `61be20bb0feea931b41ef91c2a6b8ff178b14d45ba35a0baaf67b4eb2dd50521` |
| `08-more-movers/recipes/input_check_eftu_argk_pgk_report.txt` | 21,709 | `27ef0fbff2247fa33880ebd60ae2e5897ebc027fc29003860eb50ddc06ddcdbf` |
| `08-more-movers/recipes/input_check_murd_check.py.txt` | 19,817 | `a93fc3a4fd7db72df7604bd3d8117962cbfea35649b7128344b2beb4b00a6c32` |
| `08-more-movers/recipes/input_check_murd_extra.py.txt` | 1,238 | `8790d8fa26b8bab6cc14737075dc4f86dbac7d0357b290db92b4abb5745906ec` |
| `08-more-movers/recipes/input_check_murd_output.txt` | 11,162 | `7ed24b773edcca29bae33cefdc99c53918ae93ff0fd484ea39bcb2a2817bd9ab` |
| `08-more-movers/recipes/input_check_opus_check.py.txt` | 4,824 | `b91ca2b2d7f22b87ee0bec34024d9c8dea93fbba8f9beb812cacb256287b2530` |
| `08-more-movers/recipes/input_check_opus_check2.py.txt` | 6,655 | `39179670ab0bff755ff114ad31e75c3f727968988dbd60c6f5e8177aadcf1d42` |
| `08-more-movers/recipes/input_check_opus_check3.py.txt` | 7,947 | `1ad2d1158bb67ed5da0ecf56306e482247e89d4ace10613c6ba17266a6bec66c` |
| `08-more-movers/recipes/input_check_opus_check4.py.txt` | 3,319 | `83c00494bd3ccbbba756d82f048b403ef3a5ea275a9144f9cba2241411e81e50` |
| `08-more-movers/recipes/input_check_opus_check5.py.txt` | 2,286 | `d0a4956410102d77c89fe0f7d1c7284763888aa5f20d7e8cec6ff407c514f24e` |
| `08-more-movers/recipes/input_check_opus_output.txt` | 7,819 | `3958de5471d0b12f6d691eef47efede2d3a91104236bbc368bb1e73138207119` |
| `08-more-movers/recipes/input_check_opus_pdblib.py.txt` | 3,989 | `855f4231c6c3345e6760d1aec88724593b72982841c31938ed578c9b86935c92` |
| `08-more-movers/recipes/queue_gate.sh.txt` | 1,620 | `e0dc33d69477ee63888196c670c444a0a0536a992ac867c7876f4b28b511ed5c` |
| `08-more-movers/recipes/queue_gate_decision.txt` | 106 | `1d515cc0617579719671c2e42d0e1d3a4608d701892b04707d05efb9f223b8b6` |
| `08-more-movers/recipes/recompute_stay_apart_crosscheck.py.txt` | 3,641 | `d8d400d3b0cd0e63af2d2758cee07ab7f974bfec12d81031df63f26166422ea3` |
| `08-more-movers/recipes/recompute_stay_apart_medians.py.txt` | 2,498 | `696c06c5f7adf5d50c77cdaeb738c7493f4c2e148b36b6e0199e75ee1f4c9466` |
| `08-more-movers/recipes/recompute_stay_apart_numbers.json` | 2,150 | `d30d203f5e9bc66b1632fff7cd2d525d8b60b35ba4423c6319c6ee09b4655477` |
| `08-more-movers/recipes/recompute_stay_apart_pgk.py.txt` | 10,257 | `0ecf91a44d22bf4ad03ed8463b78985fa3b335e63890738ccc4726faaf48d6fb` |
| `08-more-movers/recipes/recompute_stay_apart_pgk_log.txt` | 2,674 | `818922b0020e821fadc216b4d122f192e959e9f31ebd7dec8533cf0bb09c3f3c` |
| `08-more-movers/recipes/recompute_stay_apart_pgk_numbers.json` | 412 | `8c89bf3786a186db7ab29b0472738f9b71f276a9af93db1e635489c2c8c1daca` |
| `08-more-movers/recipes/recompute_stay_apart_recompute.py.txt` | 9,741 | `edf15305e6a5040d50b5fe9aaf16503b71ecce2f012de4836b60fc05be0a02dd` |
| `08-more-movers/report.md` | 72,332 | `fee930f2dcf87ff691761d0bd7182c23990db9bc7f2713b75c8ca80574a00d4f` |
| `08-more-movers/rescue.csv` | 4,513 | `d7abf080dd21d19d27a8f18a625999d6f961b333d22094f5cf41a4f795052316` |
| `08-more-movers/scores.result.json` | 1,582,178 | `4963a4bdd5a9f43aeca889cc4fa8502eefb9d04279169185643939e0658c9384` |
| `08-more-movers/separation.result.json` | 12,034 | `d7175c5c28b501e2e498ba1a3eedecc3b5ed06464291ae3f94afab09eda602f6` |
| `08-more-movers/sweep.result.json` | 1,567,573 | `b462d1bb8dc078c3beecf876a4efcc34cd219573d974c69e45d1a957e80496fa` |
| `08-more-movers/verdicts.csv` | 136,522 | `aeaf61331e5087bbdba4e03caa016a4dfa8bcc877555915b0236f1210423c555` |
| `08-more-movers/verdicts_macro.csv` | 65,455 | `a036be86e0076078da602aaf88cfdcc48172f34e7268617fdd31563a8916dc88` |
| `09-arxiv-closure/atlas_floors.result.json` | 496 | `d839ee809872c4f8e55469877a4d1e556449bb42b75c7bcd9683f3d8b0089569` |
| `09-arxiv-closure/audit/comparison_summary.txt` | 12,478 | `f6e0107fb64ff1daf4fcae57e5239af0131a71c333357b3a3d2072f8532c30fd` |
| `09-arxiv-closure/audit/recompute.py.txt` | 35,153 | `4abf97d08caafc4072885585fcc979b3a61783d3606089e05e6becc1afb16134` |
| `09-arxiv-closure/audit/run_log.txt` | 25,861 | `f03247c2e66fccf2ac34d41fd7c7eb6f46725b3de607ab0dd46219698f03390c` |
| `09-arxiv-closure/exp04_splits.result.json` | 792 | `2a963dc6155394e6dc6cf4b002f3d98a24bb602ff12ac746245eac80812fef53` |
| `09-arxiv-closure/exp04_splits_auc.csv` | 8,754 | `12e915c9b8c90dd1badec22104434a0190e44c80ebd84668b4b67e377cf71554` |
| `09-arxiv-closure/exp04_splits_labels.csv` | 7,881 | `c71abc5343e6cc77c97a70638224e6c0cc102af6366f162d622f4f34df81f464` |
| `09-arxiv-closure/exp08_chain_gap_note.csv` | 999 | `95c2ced7aa9922006381086e6523fcd8086c9c584a3bd26276381ef805e07e01` |
| `09-arxiv-closure/exp08_chain_gap_note.result.json` | 7,410 | `15e7ef01dd9a10122db274fb2608ba113016d4a00f384b7e2fcea003ff32b2c5` |
| `09-arxiv-closure/fig1_exp04_whole_protein_auc.csv` | 570 | `b39dfcc34cb3323e245193ac7f8ae75b6eca671a0cc2e34036467ef0a26c5878` |
| `09-arxiv-closure/fig1_exp04_whole_protein_auc.png` | 104,118 | `a35287015c9484e3d57b7289422aca3fedfcdcd3c28177f20e74a5cd024824f6` |
| `09-arxiv-closure/fig1_exp04_whole_protein_auc.svg` | 67,042 | `91cb67ad7c0e57bbed79360adbd9f23eba79499f7252198fd48fd9c8aba41a4f` |
| `09-arxiv-closure/fig2_exp05_p_sweep.csv` | 1,140 | `0034688bef0863db47ff16af78e46c1e7d284d53f0ecd1e410a90a77ce824709` |
| `09-arxiv-closure/fig2_exp05_p_sweep.png` | 241,075 | `61267964b6dd60b39f54d178c4d41e02588d7715f905b3dc2123020e73a97a87` |
| `09-arxiv-closure/fig2_exp05_p_sweep.svg` | 93,206 | `1fd3cbafc92b9c186299474836f09137adfad47bc675168449fccccdeb31f461` |
| `09-arxiv-closure/fig2b_five_protein_p_sweep.csv` | 2,827 | `5393cc9fd70f4e0ab1ba31d85598cea7cbec1c3aeed26ffaed4caba8e50b1b8a` |
| `09-arxiv-closure/fig2b_five_protein_p_sweep.png` | 335,637 | `275737238692ce264546cb3dddb6c4c0db532e39b86cbda4f12337c4bd3fe0c9` |
| `09-arxiv-closure/fig2b_five_protein_p_sweep.svg` | 118,436 | `cda6c38dd2d734e9f15a39b2746d4d587da8693d294f628af3b6f0533902bf0b` |
| `09-arxiv-closure/fig3_exp06_lambda_sweep.csv` | 5,374 | `86165e5eac131dc57dc453e09bd9ff203a96be1e01d1dfae99f333e8b3c97dfe` |
| `09-arxiv-closure/fig3_exp06_lambda_sweep.png` | 214,530 | `cacb55f03ffe42ab78b528e9a8097127cf5a9a40a2b91ebf3d999019a2ce2146` |
| `09-arxiv-closure/fig3_exp06_lambda_sweep.svg` | 107,800 | `03d35b5550ef0a59ff729d6da98a2e6b4285da1267351ac380bb7fbd06ca5dbc` |
| `09-arxiv-closure/fig3b_five_protein_lambda_sweep.csv` | 11,464 | `f8a864f418147804c50333d13dac4883d705b2ed85cd45f4cca2fe49f0e0d475` |
| `09-arxiv-closure/fig3b_five_protein_lambda_sweep.png` | 328,127 | `c174b8c5a9eff083edcee49423af133d3d1d83a391de126f57adbeaaae3a5829` |
| `09-arxiv-closure/fig3b_five_protein_lambda_sweep.svg` | 145,805 | `11ebbc6f747093feeb42c650b17e5fe23d1319538e2e3a6c12cd32b5e5f09d3c` |
| `09-arxiv-closure/fig4_exp09_depth.csv` | 2,978 | `81e8e233d3048218f54d65864ce5a34bed52c67cd53163c951c65bd07911817f` |
| `09-arxiv-closure/fig4_exp09_depth.png` | 129,231 | `2782e5023be79e300df00eeacd59f5cd57de920b891bb350ab6be9f0b5932fd6` |
| `09-arxiv-closure/fig4_exp09_depth.svg` | 90,222 | `9a09541a0e3da9d3b37a7df54bfd803c7652e03d47bd112b9b93e10d0c982ec8` |
| `09-arxiv-closure/fig5_exp09_tokenizers.csv` | 1,023 | `5e763f7681c881abde615f2d2d3b7f4186efce577803e6d4bea27e2401dc28ea` |
| `09-arxiv-closure/fig5_exp09_tokenizers.png` | 109,437 | `94b59d69ef61e4f87c4125bb65b8e71e7cfd9ca2cd8b9867c270784e35a85e61` |
| `09-arxiv-closure/fig5_exp09_tokenizers.svg` | 74,887 | `42284c1a5de8075ac249157c01b3eec377cc106a44a6a233b734e6aa33428b68` |
| `09-arxiv-closure/holm.csv` | 1,525 | `41be8d02eda85621283ac69a928a3b78499584b747490e3548214f4c7fe32c11` |
| `09-arxiv-closure/holm.result.json` | 24,659 | `5916fc7787d3565c8150700b4cd2b15784ce63309914f5c556a59bdb886b57d2` |
| `09-arxiv-closure/label_correction.md` | 2,402 | `618e85379fe029b4ae2b72dbf9b8be2b57d21d42c47ccc230ab59f554821d648` |
| `09-arxiv-closure/report.md` | 51,162 | `2e055d4651e342b9964f73699f4714426436da3ceb1442f36bc62083d1538277` |
| `09-arxiv-closure/rvq04_analysis_all.result.json` | 34,154 | `589cf6842e6f921fd2bdd58a468f64bbc877d6747bfff0312311e4c2d58fa275` |
| `09-arxiv-closure/rvq04_analysis_local_movers.result.json` | 32,355 | `78c975d9b2aa6ed202df496906e3e3c9954655d6e7cca86751a4ba9879a39665` |
| `09-arxiv-closure/rvq04_analysis_rigid_domain_movers.result.json` | 33,881 | `85584675d66b0570adab61404c01ecc2a10dafd2a818384e9b11acb6946476c7` |
| `09-arxiv-closure/rvq04_analysis_without_overlap.result.json` | 34,415 | `d046af7fe7b2f253d5db6a66b5301eeeeb85283b7dc5bbf29f6a68a1d1ebdd3a` |
| `09-arxiv-closure/rvq04_flip_distances.npz` | 154,912 | `c627a798aeff2d1460276198c3ca38a96d26089a74800dd9915a0527340a6dc5` |
| `09-arxiv-closure/rvq04_scores.result.json` | 497,594 | `0971f01f27542e44f73127f15040efca5e1dd44f70f03e0cd2b793391fa38bef` |
| `09-arxiv-closure/rvq_chance.result.json` | 6,565 | `7bb91f31f643835ca1b459fa302b60eac3a355c2a799e70903fbe881e09980f1` |
| `09-arxiv-closure/rvq_md_contrasts.result.json` | 17,332 | `cef50bd4ef0b8c649cdebbf46acde30c48026a00a4157e9332ba119c64f55f82` |
| `09-arxiv-closure/rvq_md_macro_summary.csv` | 25,175 | `54bee4f8a72e0c01ed5ed23a791658421eebf04f8f8d4a4deacbd96a78221ea7` |
| `09-arxiv-closure/rvq_md_p_sweep.csv` | 46,469 | `c1406a0a4c42f2bdea0448c6eb4557eddcc46400efd0db681bd45d4306298710` |
| `09-arxiv-closure/rvq_md_scores.result.json` | 3,646,866 | `43db6a341c4efd1413506c6f90f986354240ed28c344deade1ae07ee038027d5` |
| `09-arxiv-closure/rvq_md_verdicts.csv` | 124,411 | `0ded8bea61f7e5f27df113aff4ca8201882dd51acba20b733e80d6a84f5f4629` |
| `09-arxiv-closure/rvq_md_verdicts_macro.csv` | 78,777 | `cd904b4956cfa22dc18947c0cec0e50186dfab4b879897f4432720f50c05cba0` |
| `09-arxiv-closure/rvq_md_verdicts_robust.csv` | 36,100 | `1886bf9ef9635c5371139eca8ee1b29e0ee11cd13f69564c71d97b5960836366` |
| `09-arxiv-closure/tokenizers/aminoaseed_adapter_log.txt` | 12,006 | `cea4ad72a322004a54c8330af06c05606992a344309f1a25a8b014a378f476ac` |
| `09-arxiv-closure/tokenizers/aminoaseed_pairs.csv` | 10,493 | `7d6e9a6bbf8ec0e85078e4a0ffb4c7e84733a0b49502a0658e69be7e24ba2066` |
| `09-arxiv-closure/tokenizers/dplm2_adapter_log.txt` | 779 | `671dddfde80a7e340f4b35f44d1833313328d7c17349634052967e6e3a48cb45` |
| `09-arxiv-closure/tokenizers/dplm2_pairs.csv` | 10,491 | `895ac780eed411cc0d39060717dceb198f5131007bd7d642560ac2d0af496c15` |
| `09-arxiv-closure/tokenizers/esm3_adapter_log.txt` | 9,836 | `2764174fed53c7c3cb8d6e1fef448cc5b659ec7fef7064e370080a79c701a5c5` |
| `09-arxiv-closure/tokenizers/esm3_pairs.csv` | 10,484 | `61e054a6c201092b98b1ad5042e3906b486e02250f5e52c32f646071b3fbbdaa` |
| `09-arxiv-closure/tokenizers.result.json` | 30,646 | `816e46a2f4efb396ac4c7ace57c15a26805d21f28e24eb250818ce3589d7e8e7` |

This file (`paper_tables.md`) is not in the list because it contains the list. The figures and their CSVs are in it: they are written before the hashes are taken.
