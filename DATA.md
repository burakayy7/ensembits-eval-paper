# Data that is not in this repository

Everything in the Git history is under 50 MB a file and the whole repository is about 86 MB. GitHub refuses a file over
100 MB and a trajectory cannot be taken out of a history again, so the data below is kept out. It is real, it exists in the
working checkout this repository was copied from, and its sizes and SHA-256 hashes are written down here so that anyone who
is given a copy can check it.

`DATA_MANIFEST.tsv` is the complete list (one row per file, 103 rows). The sizes and hashes are exact: they were computed
from the files on disk on 2026-12-30, and for the explicit-solvent set they were checked against the list the same files
were hashed into on 2026-12-28 (all 69 matched).

**None of this has been deposited anywhere that this repository knows about.** The paper's code-availability statement promises
code, pair manifests and supplementary tables, all of which are here (`PAPER_MAP.md`); it does not promise the trajectories or
arrays below. If they are to be shared, they need a deposit first (see the first row).

| what | files | size | where it is now |
|---|---|---|---|
| Explicit-solvent adenylate kinase, 9 replicas of 70 ns (experiments 12 and 12b) | 69 | 10.01 GiB | prepared for a Hugging Face dataset repository (a dataset card and an uploader were written on 2026-12-28, in a separate local folder). The notes from that day say no Hugging Face repository existed yet; nothing here records that it has been made or filled |
| Arrays our code derived from the published tokenizers (experiment 09) | 6 | 0.83 GiB | working checkout only |
| Experiment 14's Ensembits output and the reference arrays it is compared with | 6 | 0.45 GiB | working checkout only |
| The 22 sealed implicit-solvent ensembles that experiments 02, 05, 07 and 08 rest on | 22 runs | 0.38 GiB | working checkout only |

## Explicit-solvent adenylate kinase (69 files, 10.01 GiB)

`exp12/` (54 files) is experiment 12: 4AKE (open) and 1AKE (closed, ligand-free) in explicit TIP3P water, three replicas each.
`exp12b/` (15 files) is experiment 12b (the folder `13-adk-1ake-largebox`): 1AKE again, three replicas in a 9.00 nm box, with
velocities and forces saved at every frame.

**Do not use the 1AKE half of `exp12/` for anything long.** Its box was sized for the closed protein; when the protein opened
it came within 0.253, 0.633 and 0.264 nm of its own periodic image, so after about 10 ns those three trajectories describe the box as much as the
protein. `exp12b/` is the corrected 1AKE; the 4AKE half of `exp12/` was clean. The measurements and the withdrawn sentence are in
`projects/ensembits-eval/experiments/12-adk-explicit-validation/README.md` and
`projects/ensembits-eval/results/13-adk-1ake-largebox/report.md`.

## Third-party data this project downloaded and does not redistribute

Each is under its own terms; none is in this repository. Where each came from is recorded in the files named in the last column.

| what | size on disk | where the record is |
|---|---|---|
| Ensembits archive checkpoints (the lambda sweep) | 192 MB | `projects/ensembits-eval/data/06-paper-closure/ckpt/_fetched.json` and `_fetched_2.json` |
| ESM3, AminoAseed and DPLM-2 weights | about 1.6 GB | `projects/ensembits-eval/experiments/09-arxiv-closure/tokenizers/{esm3,aminoaseed,dplm2}.md` |
| StructTokenBench downloads and RCSB mmCIF files (experiment 14) | about 620 MB | `projects/ensembits-eval/data/14-structtokenbench-sensitivity/DATA_NOTES.md`, and the fetch scripts in `.../tools/` |
| ATLAS trajectories of `2wzb_A` (experiment 10) | about 180 MB | `projects/ensembits-eval/data/09-arxiv-closure/atlas/atlas_download_manifest.json` |

## Left out on purpose

Two input structures that are protein designs from a separate piece of the author's work, left out until the author says
they can go in: `data/inputs/fixed_hinge_C32_C36_H146_Zn_holo_prediction.pdb` and `data/inputs/hinge_resequenced_apo_full_atom.pdb`.
`plans/hinge.toml`, `plans/hinge-zn.toml` and experiment 03 (`run.py`, `README.md`, its results) refer to them by name.
They can be added.
