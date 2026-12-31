# Provenance

This repository is a copy. Apart from the few documents listed under "Written for this repository", every file in it was
copied byte for byte from a working checkout named `simulations` (a private repository of the same author, with a simulation
platform and, under `projects/ensembits-eval/`, the project this paper is about). Nothing was edited on the way in, and each
copy was compared with its source by SHA-256 straight after copying (0 differences in 827 files). On 2026-12-31 the paper's own
files (118 of those 827, the LaTeX source and everything that builds it, see below) were removed again, so 709 copied files remain.
`MANIFEST.sha256` has the hash of every file here except itself, in the format `sha256sum -c` reads.

| | |
|---|---|
| source checkout | `simulations`, branch `projects-layer` |
| its HEAD at copy time | `c18791d84175451a84b903f162af1e8ffbec94f5` |
| copied on | 2026-12-30 |
| files copied | 827 (86.0 MiB) |
| paper removed on | 2026-12-31 (118 copied files and 1 written file) |
| copied files now | 709 (85.1 MiB) |

The source working tree was **not clean** when it was copied, and the copies are of the working tree, not of the commit. Two
parts of it were uncommitted: the final paper source (untracked) and the older manuscript build (mid-reorganisation). Both were in
the paper tree that was removed afterwards. The one uncommitted item that remains is
`projects/ensembits-eval/data/11-apo-2wzb-explicit-pilot/benchmark.py`, which is untracked in the source (its `.gitignore` ignores
`data/`) and is copied.

Everything else was committed.

## The layout is the source's layout

Files keep the path they had in the checkout: the project under `projects/ensembits-eval/`, the platform's frame reader under
`assay/`, the structures the runs started from under `data/inputs/` and `data/samples/`. That is deliberate. The project's code
and checks find `assay/` and `data/` by their position relative to the project, and a flat copy broke one check
(`check_backbone.py` looks for `data/samples/1brs.pdb` one level above the project).

## What was copied

| from `projects/ensembits-eval/` | |
|---|---|
| `ensembits_eval/`, `checks/`, `env/`, `plans/`, `PROJECT.toml`, `README.md` | all |
| `experiments/`, `results/` | all (no file over 3.5 MB) |
| `data/01-smoke-crambin`, `03-hinge-panel`, `10-atlas-pgk-pilot`, `11-apo-2wzb-explicit-pilot` | all (small) |
| `data/04-single-chain-hinge` | `curated.json`, `curated_trial.json`, `geometry_details.json` |
| `data/06-paper-closure/ckpt` | `_fetched.json`, `_fetched_2.json` (download records) |
| `data/09-arxiv-closure` | `pairs/`, `audit/`, `atlas/training_overlap_ids.json`, `atlas/atlas_download_manifest.json` |
| `data/12-adk-explicit-validation` | per-replica PDB, frame and equilibration tables, `manifest.json`, `DATACARD.md`, `run_explicit.py`, `bench.json`, the solvated starts and box files |
| `data/13-adk-1ake-largebox` | `systems/`, `extract_report.json` |
| `data/14-structtokenbench-sensitivity` | `pairs_manifest.json`, `DATA_NOTES.md`, `load_check.*`, `scores/`, `g4/`, `review/`, `published/`, `tools/` |

From the platform: `assay/__init__.py`, `assay/ensembles.py`, `data/samples/{1brs,1cll,1crn}.pdb`, and from `data/inputs/` the structures the
runs started from (`1ake.pdb`, `4ake.pdb`, `1crn.pdb`, and the folders `ensembits-eval-05`, `-07`, `-08`).

## What was left out, and why

| left out | why |
|---|---|
| trajectories, backbone arrays, token arrays, the 22 platform runs | too large for Git; listed with SHA-256 in `DATA.md` and `DATA_MANIFEST.tsv` |
| `vendor/` (four third-party clones, about 150 MB) | other people's code; pinned by commit in `THIRD_PARTY.md` |
| downloaded weights, checkpoints, benchmark data, ATLAS trajectories | third-party, own terms; sources recorded |
| the two protein-design inputs (`fixed_hinge_...pdb`, `hinge_resequenced_...pdb`) | the author's separate design work; not decided. Referenced by name from `plans/hinge*.toml` and experiment 03 |
| `data/inputs/fail/` and the other platform example structures | test fixtures of the platform, not used by the paper |
| `data/12.../frames/summary/`, `dataset/run_summary.json`, `frames/final/{summary,run.log,bootstrap.log}` | these carry the cloud run's command line (the S3 staging bucket name and instance paths) |
| `data/12.../systems/rebuild_1`, `rebuild_2`; `data/13.../systems_8.60nm_superseded`, `local/` | structures that were built but never simulated, or superseded before the run |
| `experiments/12.../aws/last_instance_id.txt`, `experiments/13.../aws/last_instance_id.txt`, `.../last_launch.json` | machine state of the last cloud launch (instance ids), no documentary value |
| the paper: `main.tex`, `refs.bib`, the supplementary tables S1–S24 (`.tex` and PDF), the paper's figures, the scripts that draw its figures and write its tables, the build scripts and the number audit (everything that was under `projects/ensembits-eval/paper/`) | LaTeX and the paper's tooling are not part of this repository, at the author's request. They were copied first and removed on 2026-12-31 (118 files); they are in the Git history, in commit `407a73f` |
| `notes/`, the change logs and diffs, `CLAUDE.md` | working notes and superseded drafts, never copied |
| `.venvs/`, `__pycache__/`, `.DS_Store` | never copied |

## Written for this repository

`README.md`, `DATA.md`, `DATA_MANIFEST.tsv`, `THIRD_PARTY.md`, `PROVENANCE.md`, `MANIFEST.sha256`, `.gitignore`.
(`LICENSE` is the one the repository was created with.)

## Notes that still name the removed paper files

Two copied notes, left byte for byte as they were, name files under `projects/ensembits-eval/paper/` that are no longer here:
`experiments/13-adk-1ake-largebox/README.md` (lines 999–1000: the paper's Figure 1 and the script that drew it) and
`data/14-structtokenbench-sensitivity/DATA_NOTES.md` (line 338: a table of the paper's tokenizer setup). Nothing in the
repository reads, or checks the hash of, any removed file.

## What was scanned for, and what is still in the copied files

Every copied text file was searched for the patterns below on 2026-12-30, and the files that remain were searched again on
2026-12-31 after the paper was removed (only the temporary-directory count changed, 7 to 6). The table is the 2026-12-31 result, over
the 709 copied files. "Hash-pinned" means the file's SHA-256 is written in another file of this repository (a freeze record or
manifest), so editing it would break the pin; those files were left as they are.

| found in copied files | files | of which hash-pinned |
|---|---|---|
| the working checkout's absolute path (`/Users/<name>/...`) | 28 | 19 |
| a temporary-directory path (`/private/tmp/...`) | 6 | 5 |
| the name of the private S3 staging bucket | 7 | 4 |
| an EC2 instance id | 2 | 0 |

| searched for, not found | files |
|---|---|
| credential shapes (AWS access keys, GitHub or Hugging Face tokens, API keys) | 0 |
| the author's e-mail address | 0 |
| the author's GitHub handle | 0 |

The one e-mail-shaped string is Python, not an address: `Vt.T@np.diag(...)` in
`results/08-more-movers/recipes/recompute_stay_apart_medians.py.txt` (a matrix product).

The path hits are the original checkout's location and are not secrets. The bucket name and instance ids are not credentials, but they
name private cloud resources; decide whether to leave them, replace them in the unpinned files, or leave the files out, before the
repository is made public. The bucket name is in the experiment 12 and 12b notes, the 12b launch checklist, one launch script and the
logs and summaries of the 12b disk-gate attempt; the two instance ids are in the experiment 12 and 12b notes.

## Checks run on this copy (2026-12-30)

From `projects/ensembits-eval/`, with the interpreter of the original checkout's project environment and no bytecode written:

| check | result |
|---|---|
| `checks/check_stats.py` | passed |
| `checks/check_backbone.py` | passed |
| `checks/check_domains.py` | passed |
| `checks/check_hingebench.py` | skipped: `vendor/Ensembits` is not cloned |
| the other nine checks in `checks/` | not run (they need the tokenizer clone or data that is not here) |
| `import ensembits_eval.frames` (reaches `assay/ensembles.py`) | worked |

Nothing was re-simulated, and no tokenizer was run, for this copy. Every stored result is as the original checkout produced it.
