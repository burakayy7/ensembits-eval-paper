# Where the paper's results are kept

*Evaluating the Ensembits Tokenizer on Protein Hinges* (Burak Ayyorgun, December 2026) ends its text with: "Code, pair manifests,
and supplementary tables are available at" this repository. This page says where each of those is, where each result in the
paper was computed and stored, and where each setting the paper states is recorded. It was written on 2026-12-31 from the paper's
LaTeX as submitted to arXiv. The manuscript itself is not in this repository.

Paths below are relative to `projects/ensembits-eval/` unless they start with `supplementary/`.

## What the paper says is here

| the paper says | where |
|---|---|
| code | `ensembits_eval/` (the library), `checks/`, and the scripts of each experiment under `experiments/` (every experiment folder has a `README.md` that says what it asked, written before its numbers, and what changed after) |
| pair manifests, the 92 single-frame pairs | `results/04-single-chain-hinge-benchmark/pairs_manifest.csv`: 108 candidate rows, 92 with `included` true (X-ray 32 movers and 35 controls, cryo-EM 13 and 12), and the reason for each of the other 16 in `exclusion_reason`. The coordinates of every included pair are in `data/09-arxiv-closure/pairs/`; its `index.json` lists the 92 and carries the SHA-256 of the manifest, which matches the file here |
| how the 108 candidates were made | `experiments/04-single-chain-hinge-benchmark/` (`candidates.csv`, `proposals/`, `merge_candidates.py`, `curate.py`, `verify_pairs.py`) and `data/04-single-chain-hinge/curated.json`. Of the 108, 107 were proposed by agents (55 + 22 + 30) and one was added by hand (README, "Who proposed the pairs") |
| pair manifest, StructTokenBench | `data/14-structtokenbench-sensitivity/pairs_manifest.json`: 74 fold-switching pairs (after the length filter, identical to the authors' released split) and 90 apo–holo pairs |
| training-cache overlap | `data/09-arxiv-closure/atlas/training_overlap_ids.json` (the PDB ids in the BioEmu-CATH and MISATO caches); the 8 of 92 pairs affected are in `results/09-arxiv-closure/report.md` |
| supplementary tables S1–S24 | `supplementary/` (`S<n>.tex`, `supplement.tex`, `supplement.pdf`, and an index in its `README.md`) |

## Where each result was computed and stored

| paper | experiment (code and notes) | stored results | supplementary tables |
|---|---|---|---|
| same-state floors, the 92 single-frame pairs, resolution, the AdK calibration | `04-single-chain-hinge-benchmark`, `03-baselines-and-hinge-panel`, `02-adenylate-kinase-calibration`, `09-arxiv-closure` (sensitivity checks) | `results/04-…`, `results/09-…` | S1–S4 |
| the three other tokenizers | `09-arxiv-closure/tokenizers/` (notes and adapters for DPLM-2, AminoAseed and ESM3) | `results/09-…/tokenizers/` | S5–S7 |
| multi-frame MD, P = 1, 5, 10, and the state-separation table | `05-multiframe-hinge-benchmark`, `08-more-movers`, `09-arxiv-closure` | `results/05-…`, `results/08-…`, `results/09-…` | S8, S9 |
| RVQ depth | `09-arxiv-closure` (the `flip1`–`flip3` and `cw1`–`cw3` measures) | `results/09-…` (`rvq_md_p_sweep.csv`, `rvq_md_verdicts.csv`) | S10, S23 |
| the SFTD weight λ | `06-paper-closure` (AdK, ARF6), `08-more-movers` (all five proteins) | `results/06-…` and `results/08-…` (`lambda_sweep.csv`, `lambda_contrasts.csv`), `results/09-…/fig3b_five_protein_lambda_sweep.csv`; the checkpoint download records are in `data/06-paper-closure/ckpt/` | S11 |
| the fifteen headline contrasts and Holm's correction | `09-arxiv-closure` (`run.py`, `part4.py`) | `results/09-…/report.md` | |
| StructTokenBench | `14-structtokenbench-sensitivity` | `results/14-…` | S12–S14 |
| explicit solvent: ATLAS PGK1 chain `2wzb_A` | `10-atlas-pgk-pilot` | `results/10-…`; `data/10-…`, `data/09-arxiv-closure/atlas/` | S20–S22 |
| explicit solvent: adenylate kinase | `12-adk-explicit-validation` (4AKE; its 1AKE half is superseded, see `DATA.md`) and `13-adk-1ake-largebox` (experiment 12b, 1AKE in the 9.00 nm box) | `results/12-…`, `results/13-…`; `data/12-…`, `data/13-…` | S15–S19, S24 |
| codebook magnitude of level-0 flips (appendix) | `09-arxiv-closure` | `results/09-…/report.md` | |

Experiment 11 (an apo 2WZB explicit-solvent pilot) is a draft pre-registration that was never run, and it is not in the paper.
`plans/hinge-murd.toml` is a plan for MurD, which was prepared and not run (`results/08-more-movers/report.md`); MurD is not one of
the paper's nine simulated runs.

## Settings the paper states, and where each is recorded

| setting | in the paper | recorded in |
|---|---|---|
| implicit-solvent MD | GBn2, 310 K, three replicas of 0.2 ns per state, a frame every 2 ps | `plans/hinge-*.toml` and `plans/adk.toml`, which also record a 50 ps backbone-restrained warm-up and 50 ps of free equilibration before the 0.2 ns |
| implicit solvent: salt, force field, engine | 0.15 M salt, amber14 (ff14SB), OpenMM 8.6.1 | **not in this repository**: the salt and force field are the platform catalogue's defaults and the version is the engine's. In the original checkout's run records (135 runs), every OpenMM version string reads 8.6.1 and the settings read 0.15 M salt, amber14 and 310 K (checked 2026-12-31) |
| frames given to the tokenizer | P = 1: frame 50; P = 5: frames 0, 25, 50, 74, 99; P = 10: frames 0, 11, 22, …, 99 | `experiments/06-paper-closure/README.md`; `ensembits_eval/backbone.py` (`choose_frames`) |
| bootstrap | 4,000 resamples, seed 0 (pair AUCs); 10,000 resamples (StructTokenBench) | `ensembits_eval/hingebench.py` (`BOOTSTRAPS`, `SEED`); `experiments/14-structtokenbench-sensitivity/analyse.py` |
| explicit-solvent MD | amber14 and TIP3P, 150 mM NaCl, 310 K, 4 fs with hydrogen mass repartitioning, 160 ps equilibration, 10 ps stride, rhombic dodecahedra of 8.237 nm (4AKE) and 9.00 nm (1AKE), OpenMM 8.6.1 | `results/13-…` (`physical.result.json`, `run_records/`, `physics_parity.txt`), `experiments/12-…` and `experiments/13-…` (`md/run_explicit.py`), `env/requirements-md.txt` |
| tokens against the authors' inference script | 23,094 tokens, none different, on ARF6, LIVBP, EF-Tu and PGK | `experiments/09-arxiv-closure/README.md` |
| ESM3 weights | `esm3-sm-open-v1`, for non-commercial academic evaluation | `experiments/09-arxiv-closure/tokenizers/esm3.md`, `THIRD_PARTY.md` |
| third-party code | Ensembits, ESM3, AminoAseed, DPLM-2 at pinned commits | `THIRD_PARTY.md` |

## What is not here

- The manuscript (text, bibliography, figures) and the scripts that drew its figures and wrote its tables. The numbers that the
  figures plot are in `results/`.
- Trajectories, the arrays computed from them, and model weights (sizes and SHA-256 in `DATA.md`).
- The implicit-solvent frames and the simulation platform that made them; only the platform's frame reader (`assay/ensembles.py`)
  is here, because the project's code imports it.
