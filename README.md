# ensembits-eval-paper

The code, protocols, stored results and supplementary tables behind a paper that evaluates the Ensembits protein-structure
tokenizer on protein hinges: does a token say something stable about how a protein moves, or only about the run it was given?

The paper is *Evaluating the Ensembits Tokenizer on Protein Hinges* (Burak Ayyorgun, December 2026), submitted to arXiv; its
identifier will be added here once it exists. The paper says that the code, the pair manifests and the supplementary tables are
available in this repository, and they are: `PAPER_MAP.md` says where each of them, each result and each setting the paper states
is kept. The manuscript itself (text, bibliography and figures) is not in this repository.

## Where to look

Files sit at the path they had in the working checkout (see `PROVENANCE.md`), so the project is under `projects/ensembits-eval/`.

| you want | go to |
|---|---|
| where each result, pair manifest and setting in the paper is kept | `PAPER_MAP.md` |
| Supplementary Tables S1–S24 | `supplementary/` (`S<n>.tex`, `supplement.tex`, `supplement.pdf`, and an index of the tables in `README.md`) |
| what an experiment asked, written before its numbers, and its notes | `projects/ensembits-eval/experiments/<nn>-<name>/README.md` |
| the numbers an experiment produced, as stored files | `projects/ensembits-eval/results/<nn>-<name>/` |
| the structure pairs that were scored (the manifests) | `projects/ensembits-eval/results/04-single-chain-hinge-benchmark/pairs_manifest.csv` (92 pairs included, of 108 candidates), their coordinates in `projects/ensembits-eval/data/09-arxiv-closure/pairs/`, and `projects/ensembits-eval/data/14-structtokenbench-sensitivity/pairs_manifest.json` (74 fold-switching and 90 apo–holo pairs) |
| the evaluation library | `projects/ensembits-eval/ensembits_eval/` |
| the project's own account of itself | `projects/ensembits-eval/README.md` |
| what is *not* here, with sizes and SHA-256 | `DATA.md`, `DATA_MANIFEST.tsv` |
| the third-party code and weights, and the commits used | `THIRD_PARTY.md` |
| how this copy was made, what was left out, what was checked | `PROVENANCE.md` |

The experiments, by folder name: `01-smoke-crambin`, `02-adenylate-kinase-calibration`, `03-baselines-and-hinge-panel`,
`04-single-chain-hinge-benchmark`, `05-multiframe-hinge-benchmark`, `06-paper-closure`, `07-liganded-hinges`, `08-more-movers`,
`09-arxiv-closure`, `10-atlas-pgk-pilot`, `11-apo-2wzb-explicit-pilot`, `12-adk-explicit-validation`,
`13-adk-1ake-largebox` (experiment 12b) and `14-structtokenbench-sensitivity`. Experiment 11 is a draft pre-registration that
was never run.

## What is not in this repository

The trajectories, the arrays computed from them, and the third-party weights. They are too large for Git; `DATA.md` lists each
with its size and SHA-256. The explicit-solvent trajectories are prepared for a Hugging Face dataset repository that this
repository does not record as existing yet.

The implicit-solvent frames of experiments 02, 05, 07 and 08 were made by a separate simulation platform that is not part of
this repository. What it ran is recorded in `plans/`, and each stored result names the run, its spec hash and its code revision.
Only the platform's frame reader (`assay/ensembles.py`) is here, because the project's code imports it.

## What has been run from this copy

On 2026-12-30, from `projects/ensembits-eval/`: three of the project's thirteen checks passed (`check_stats`, `check_backbone`,
`check_domains`) and one skipped because it needs the tokenizer clone. The other nine were not run here. Nothing was
re-simulated and no tokenizer was re-run; the stored results are as the original checkout produced them. Details are in
`PROVENANCE.md`.

## Environment

Python 3.11. `projects/ensembits-eval/env/requirements.txt` pins what the project's own code imports;
`requirements-tokenizers.txt` and `requirements-md.txt` pin the other tokenizers' environments and the GPU runs. They were pinned
as installed on one Apple M4 on 2026-12-19 and have not been tested elsewhere (the file says so). The Ensembits code is fetched
at its pinned commit the first time it is needed (`ensembits_eval/vendor.py`).

```sh
cd projects/ensembits-eval
python -B checks/check_stats.py      # with an interpreter that has env/requirements.txt installed
```

## Licence

The code and text written for this project are under the MIT licence (`LICENSE`). Third-party code and weights keep their own;
see `THIRD_PARTY.md`. The input structures under `data/inputs/` and `projects/ensembits-eval/data/03-hinge-panel/` are Protein Data Bank entries or built from them.
