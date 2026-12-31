# Is there public multi-frame MD of open/closed single-chain hinges? (experiment 06, Part A, first step)

Done 2026-12-23 by a Sonnet agent (the Opus agent given the same task was stopped by safeguards before it produced
anything), from web sources, in one pass. This file is the agent's report as I received it, shortened, with two
things marked:

- **[checked]**: I checked the claim myself against the authors' Zenodo archive (member list read by HTTP range
  requests; archive DOI 10.5281/zenodo.23936269).
- **[unverified]**: the agent could not confirm it, or nobody did.

Nothing from the agent's search was downloaded into this repository, and no public frame was scored.

## Verdict

No public dataset covers this panel with a usable two-state (open, closed) pair under a protocol comparable to
Experiment 05's (implicit-solvent GBn2, amber14, 310 K, 3 replicas, 100 frames each), without overlapping the
tokenizer's training data.

## Datasets

| dataset | what it is | usable here? |
|---|---|---|
| ATLAS v2 | CHARMM36m, TIP3P, 3 × 100 ns per chain, one start state per protein | neither training nor a matched pair; different force field and solvent, so a different spec hash |
| mdCATH | evaluation set of the tokenizer; domain-level, so inter-domain hinges are cut | no: a hinge between domains is not inside one entry |
| BioEmu-CATH | training set of the tokenizer | no: training |
| MISATO | 10 ns MD per system, PDB-id named; training set of the tokenizer | no: training [checked: backbone caches for 1EZ9, 1ANF, 1LST, 4KAX, 1FTJ, 2QW1, 4MBP, 3MBP exist under `misato_real_bb/`] |
| MoDEL / MDposit | 10 ns-scale, various protocols | cross-protocol |
| DynaRepo | not pursued | - |
| BioEmu model samples | model output, not simulation | no |

## Per protein

| protein | what exists | note |
|---|---|---|
| AdK | nothing found | [checked: 4AKE and 1AKE are not among the authors' MISATO caches] |
| ARF6 | MISATO 4KAX only | a different complex |
| LAO | MISATO 1LST (training); no 2LAO | [checked: 2LAO absent from the authors' caches; 1LST present] |
| MBP | MISATO 1EZ9, 1ANF, 4MBP, 3MBP; MDposit 1EZ9 (`MD-A00CLH`) and 1ANF (`MD-A00CGO`), 500 frames each, same protocol | the only usable two-state pair, but 1EZ9 and 1ANF are in the training caches [checked] |
| LIVBP | MoDEL 2LIV plus 1Z16-1Z18 | cross-protocol |
| GGBP | MISATO 2QW1 only | training [checked] |
| GluA2 | MISATO 1FTJ only | training [checked] |
| T4 lysozyme | 55 MISATO entries, mostly L99A | training; a mutant series, not open/closed |
| DapF | ATLAS 2gke_A; MoDEL 1BWZ | cross-protocol; [unverified] whether 2GKE is the closed state |
| adenosine kinase | MISATO 1DGM only | training |
| arginine kinase | ATLAS 1m15_A only | one state |

## What it would take to use any of it

Ingesting frames from outside this platform would be a platform change (`assay.ensembles` FORMAT 1 is a sealed
manifest of files, counts and hashes made by `openmm.sample`), and different force fields give a different spec hash,
so the results would not be comparable with Experiment 05 anyway.

## [unverified] by the agent

MISATO's force field and frame count, BioEmu-CATH's solvent, ATLAS's TIP3P detail, whether 2GKE is closed, bulk access
to Dynameomics, DynPro, whether the BioEmu model itself saw these proteins, and whether MISATO validation/test rows
were used for fitting.
