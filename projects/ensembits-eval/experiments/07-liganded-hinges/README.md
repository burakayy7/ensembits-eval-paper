# 07-liganded-hinges

Experiment 05 could not use two of its four proteins: LAO and MBP were `incomplete — did not stay
apart`. It simulated every closed state **without the ligand that closes it**. This experiment asks
whether putting a ligand back makes one of them behave as a hinge, and if so, what experiment 05's
questions say about it. Written 2026-12-24, **before any frame of the new simulations was opened or
scored**; the part above `## Changes after this was frozen` is frozen by its hash
(`preregistered.json`) and `run.py score` refuses to run if it changes.

## What it asks

**One question, one protein.** Does MBP's closed state stay closed, and its open state stay open,
for 0.2 ns of implicit-solvent molecular dynamics, when the closed state is simulated **with the
maltose that 1ANF holds** (and both states are simulated afresh)? If yes, MBP is a third
stay-apart protein for experiment 05's questions at 1, 5 and 10 frames, and they are asked of it
under the same rules. If no, MBP stays `incomplete` and this experiment says why.

**LAO is not in this pre-registration, and why.** Experiment 05's LAO failed on its **open** state: the
worst open replica spent 61% of its frames closer to the closed start (own-side 0.39), while its
closed replicas stayed closed with no lysine in the file (own-side 1.0). A ligand in the closed state
cannot change an open state's drift, and the open state is the one that has no ligand. Lysine (1LST's
HETATM `LYS` 240) is also a free zwitterionic amino acid, for which amber14 has no template and OpenMM
ships no parameters, so the only way to simulate it is to invent some. Neither is a reason to rerun LAO
this way. Part L, below, says what could be done instead and that nothing was done.

## The panel and what changes from experiment 05

| | experiment 05 | this experiment |
|---|---|---|
| MBP open | 1OMP chain A, 370 residues, no ligand; `run_0124_mbp_open_sample` | **the same file, byte for byte** (`mbp_open_b.pdb`), simulated again; the seed is left at 0, which picks a fresh one for every replica |
| MBP closed | 1ANF chain A, 370 residues, **maltose left out**; `run_0125_mbp_closed_sample` | the same protein atoms **plus 1ANF's maltose**, kept (`keep_hetero`) and parameterised from the GLYCAM_06j file OpenMM ships, 373 residues, 5,782 atoms; simulated again |
| everything else | amber14, GBn2, 310 K, 3 replicas × 0.2 ns per state, 50 ps restrained warm-up and 50 ps free equilibration, a frame every 2 ps | **identical** |

- **The maltose.** 1ANF's chain B has two α-D-glucopyranose residues (`GLC` 1 and 2), joined O4 of 1 to
  C1 of 2. They are written with GLYCAM's residue names, which amber14 needs and the PDB does not use:
  `GLC` 1's O1 as `ROH` (the reducing end's hydroxyl), its other 11 atoms as `4GA`, and `GLC` 2 as `0GA`,
  with 1ANF's coordinates and atom names (GLYCAM's heavy-atom names) and the bonds written as `CONECT`.
  `prepare.py` wrote the file and checked that **no coordinate differs** from 1ANF's (0.0 Å for the
  protein atoms and for the maltose). Hydrogens are added by the run. Protein in ff14SB, sugar in GLYCAM:
  the pair AMBER uses together, with implicit-solvent radii assigned from the topology by element and
  bonding for every atom. This needed a change to the platform, made on its own (`openmm.sample` with
  `keep_hetero` now loads OpenMM's bundled GLYCAM_06j-1 for a kept residue that has a template there).
- **Why the open state is simulated again.** Experiment 05's open MBP ensemble sat one percentage point
  under the own-side rule (worst replica 0.89, rule 0.90). Reusing it would fix that draw in advance and
  decide MBP on the closed state alone; re-running only the closed state would let a known near-miss
  decide the outcome. So both states are new, the **new pair decides**, and experiment 05's MBP row is
  shown beside it and not used. This is decided before any new frame is read. **One shot:** no replica is
  repeated and no seed is chosen, whatever the scores are.
- **Expected sizes**, measured before launch with the adapter's own `prepare` and `solvate`
  (`plans/hinge-mbp-maltose.toml`): open 370 residues and 5,737 atoms; closed 373 residues (370 protein
  and `ROH`, `4GA`, `0GA`) and 5,782 atoms. A sealed ensemble with any other count is refused.
- **Ligands that stay dropped.** AdK's Ap5A and ARF6's nucleotides (and Mg²⁺) are still not simulated;
  those two proteins are experiment 05's runs, unchanged, and they stayed apart without them.

## Did the two states stay two states?

**Experiment 05's rule, unchanged** (`multiframe.stay_apart`; constants `STAY_OWN` 0.90, `STAY_GAP` 1.25,
`STAY_START` 0.5, `STAY_TRIM` 5 residues at each end): **C1**, in every one of the six replicas at least 90%
of the frames are closer (Cα RMSD) to their own start than to the other state's; **C2**, the median RMSD
between the two states' ensembles (all 10 × 10 frame pairs of each of nine replica pairs) is at least 1.25
times the median between replicas of one state and at least half the RMSD between the two starts; **C3**,
the platform's verdict is `pass` for both runs. All three → `stayed apart`; any failure →
`incomplete — did not stay apart`, shown and never pooled. The Cα of the protein only: the maltose is not
in the backbone (`backbone.load(..., ligands=("ROH", "4GA", "0GA"))` holds the topology to exactly those
three non-protein residues and refuses anything else).

**Descriptive, not a rule: did the maltose stay in its site?** For every replica, per frame: the distance
between the centre of mass of the maltose's heavy atoms and the centroid of the Cα atoms of the protein
residues that have an atom within 4.5 Å of it in the start (a distance that does not depend on how the frame
is rotated or translated). The median and the largest over each replica's frames are reported with the start
value. A maltose that left its site would explain a closed state that opened; it does not change the rule.

## What is computed if MBP stays apart

Exactly experiment 05's, for MBP, with nothing added: the seven measures, the frame choices (P = 1, 5, 10
even, 10 fps, ten P = 1 draws, five random sets each of 1, 5, 10), the floors, the held-out scores, the
localisation on classes without the ends and residues 311–314, the rigid core, and the labels of
experiment 05's README ("The decision rule", V1, V2, V2b, V3, the rescue labels) **as amended there**, by
`sweep.py` as it stands. The macro verdicts are then recomputed over the proteins that stayed apart with
MBP in them: the blind macro (without AdK) is over **ARF6 and MBP**, which is two proteins, the least
experiment 05's amendment 1 accepts; the all-protein macro is over AdK, ARF6 and MBP. AdK's and ARF6's
rows are experiment 05's stored scores (`results/05-…/scores.result.json`), not recomputed; the
**reproduction gate** below shows that this code reproduces them.

**Mixed settings.** MBP is simulated with its ligand and AdK and ARF6 without theirs, so a macro over the
three is a count over proteins run under different settings. It is reported, labelled, and **the
per-protein rows are the result**; no statement in this experiment is "across three proteins" without
saying that one has its ligand and two do not.

## Gates

1. **The inputs** (`prepare.py`): protein coordinates and maltose coordinates equal 1ANF's (largest
   difference 0.0 Å); the only bonds between the three ligand residues are ROH.O1–4GA.C1 and
   4GA.O4–0GA.C1. **Re-checked independently on 2026-12-24 before this README was frozen**, by a Sonnet agent
   with its own stdlib parser (it used no code of this repository, no GPU, and did not run OpenMM): the protein
   atoms equal experiment 05's closed input (2,860 lines, largest coordinate difference 0.000 Å) and 1ANF's;
   the 23 maltose atoms equal 1ANF's `GLC` B1 and B2 under the mapping above (0.000 Å, nothing missing or
   extra); the `CONECT` records are exactly the 24 heavy-atom pairs closer than 1.75 Å (ROH.O1–4GA.C1 1.350 Å,
   4GA.O4–0GA.C1 1.420 Å, which is also 1ANF's `LINK` value); the heavy-atom names and bonds of each residue
   equal the GLYCAM_06j-1 templates `ROH`, `4GA`, `0GA` (read from the XML), whose external bonds run in that
   direction and whose charges sum to 0; `glycam-hydrogens.xml` has hydrogen definitions for all three; both
   anomeric centres are α from the coordinates (anomeric O axial, trans to C6), so the unit is
   α-D-Glcp-(1→4)-α-D-Glcp with a free reducing end; the open input is byte-identical to experiment 05's
   (SHA-256 `b09ff2a6…fa0a9`); no ligand atom is within 2.0 Å of a protein heavy atom (closest 2.505 Å, 0GA.O6–Glu153
   OE1; 8 contacts under 3.0 Å). It also noted: 17 protein heavy atoms are missing in 1ANF (REMARK 470; PDBFixer
   adds them in the run, as it did in experiment 05), the file has no crystal water, and the reducing end's
   crystal geometry is strained (C1–O1 1.350 Å, O1–C1–O5 98.7°), which minimisation is expected to relax and
   which nothing here tests. It could not check the force-field assembly itself, which `check_engines` does
   (the sugar builds with charge 0 and the right atom counts) and the run's own minimisation shows.
2. **The platform**: both ensembles sealed, the sizes above, three replicas of 100 frames each, and the
   platform verdict recorded (C3).
3. **The reproduction gate**: the scoring code in this directory, run on experiment 05's ARF6 ensembles
   (`run_0120_arf6_open_sample`, `run_0121_arf6_closed_sample`), reproduces experiment 05's stored held-out
   scores, same-state and between-state means and residue-level AUCs at P = 1 and P = 10 for all seven
   measures to 1e-6. If it does not, nothing new is scored.

## Predictions, written before any new frame was looked at

Stated with the confidence I have now. They are scored against the result and none of them changes a rule.

1. **The closed replicas stay closed** (own-side ≥ 0.90 in all three, with the maltose): 80%. The ligand is
   what holds the real closed state; experiment 05's worst closed replica was at 0.11.
2. **The open replicas stay open** (own-side ≥ 0.90 in all three): 45%. Experiment 05's worst was 0.89 on
   an unchanged system, so this is close to a coin flip, slightly under because the rule needs three of three.
3. **C2 holds if C1 does:** 90%. **C3 holds for both runs:** 90%.
4. **MBP stays apart** (all of C1, C2, C3): 30%, which is the product of the above, not a separate belief.
5. **The maltose stays in its site** in every replica (median distance within 2 Å of its start value): 85%.
6. **If MBP stays apart, V1 at P = 10 (`latent` − `flip`) is `adds`** (and survives a change of frames): 65%.
   `latent` − `jaccard` at P = 10 is not `adds`: 75%. These are experiment 05's AdK and ARF6 outcomes, and
   a third protein need not follow them.

## What would count as an answer

- **MBP stays apart:** MBP is a third stay-apart protein, at the settings named above. Experiment 05's
  answers (a), (b), (c) are then restated with it, per protein first and then as the two macros, and the
  blind macro is **two proteins** (ARF6, MBP): the report says so wherever it quotes it. A verdict that
  rests on three proteins, one of them with a ligand, is not stated as a property of hinge proteins.
- **MBP does not stay apart:** it stays `incomplete — did not stay apart`. The report says which of C1, C2, C3
  failed, for which replicas, and what the maltose did. The ligand did not make the hinge; P = 10 conclusions
  stay on AdK and ARF6. No rerun, no rule change, no second try.
- **A platform or input problem** (a gate fails, a sealed ensemble has the wrong size): the protein is
  recorded `incomplete` with the reason, and nothing is scored.

## What this does not show, whatever it finds

- That GLYCAM and ff14SB together in implicit solvent give the right maltose pose or binding: the only
  check is whether it stays in its site for 0.2 ns, and that is descriptive.
- That 0.2 ns in implicit solvent represents closed or open MBP in solution, or any transition between them.
- Anything about LAO, LIVBP or any protein whose state was not simulated here.
- Anything across proteins that is not said per protein, given that the settings differ.
- Anything about the paper's other tasks, cross-protein vocabulary, or function.

## Part L: LAO, not run

What could be done is a separate decision, not part of this freeze: (a) leave LAO `incomplete`, as it is;
(b) simulate LAO's open state in explicit solvent, to see whether the drift is an implicit-solvent effect.
It needs no ligand and no new parameters, but it changes the solvent for LAO (so LAO would be a protein run
under yet another setting), and its cost has not been measured; (c) simulate 1LST's lysine, which needs
parameters made up for it and does not touch the open-state drift. If any of these is run, it is added under
"Changes after this was frozen" with its own rule written before its frames are read.

## How to run

```sh
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/07-liganded-hinges/prepare.py       # the two inputs
python3 -m assay run projects/ensembits-eval/plans/hinge-mbp-maltose.toml                                   # about 95 minutes on the local GPU
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/07-liganded-hinges/run.py freeze
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/07-liganded-hinges/run.py runs
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/07-liganded-hinges/run.py separation
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/07-liganded-hinges/run.py score     # the gate, then MBP (only if it stayed apart)
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/07-liganded-hinges/run.py report
```

## Changes after this was frozen

- **2026-12-24, after the runs were sealed and the stay-apart rule was applied, before any tokenizer score (none
  was made).** The frozen text scores MBP only if it stayed apart ("How to run", "What is computed if MBP stays
  apart"). It did not (C1 failed in one closed replica, 0.52; see "What it found"), so `run.py score` was not run, the
  reproduction gate on ARF6 was not run, and the code was changed to say so: `score` now refuses when the status is not
  `stayed apart`, and `report` writes a report from the separation alone (`results/07-liganded-hinges/report.md`).
  Prediction 6 (about V1 at P = 10) is therefore untested. No rule, threshold, frame choice or prediction was changed.
- **2026-12-24, before any score.** `find_runs` first read the kept ligand residues from a field `assay show --json`
  does not expose, so the manifest said the closed run kept none. The run did keep them (the adapter's own note says
  "kept 3 carbohydrate residues (0GA, 4GA, ROH) … GLYCAM_06j-1"). `find_runs` now reads that finding, and refuses a run
  whose kept residues are not exactly the plan's (the three for the closed state, none for the open one). Nothing that
  was computed from frames depended on it.
- **2026-12-24, after the runs.** One more independent check than the frozen text promised: a Sonnet agent
  recomputed C1, C2, the maltose-site distances and a timeline of `closed_r3` from the six trajectories with its own
  code. Every number it was asked for equals this directory's (all six C1 fractions, between 2.756 Å, within
  1.609 Å, start-to-start 3.737 Å, the site medians 1.210, 1.159, 1.846 Å). Its script and output are
  `results/07-liganded-hinges/recipes/independent_recompute.py.txt` and `_output.txt`; the first agent's summary is
  `recipes/input_check_summary.txt`. It also supplied what the separation result does not hold: `closed_r3` was closer to its
  own start in 50 of 50 frames before frame 50 and in 2 of 50 after.
- **2026-12-24, on the model of the agents.** The request for this experiment asked for Opus 5.0 agents. The agent tool
  has only an `opus` alias, which cannot be pinned to 5.0, and earlier `opus` agents on this project were stopped by
  Opus 5.5 safeguards. The two checks above were made by Sonnet agents.

## What it found

**MBP with its maltose did not stay apart under the rule written beforehand: `incomplete — did not stay apart`.**
The platform's verdict is `pass` for both runs (C3 holds), C2 holds (between 2.76 Å against within 1.61 Å, ratio
1.71, 0.74 of the 3.74 Å between the starts; experiment 05 had 1.73 against 1.70 Å), and **C1 fails in one of six
replicas**: the open copies stayed open (0.99, 1.00, 1.00 of frames closer to their own start) and two closed
copies stayed closed (1.00, 1.00) but `closed_r3` is at 0.52 (it was on its own side for frames 0 to 49 and off it
for 50 to 99). Without the maltose, experiment 05's three closed copies were at 0.11, 0.53 and 0.89; 3 of 3 against
1 of 3 under the 0.90 rule is not distinguishable from chance at three replicas (one-sided Fisher exact 0.2). The
maltose stayed near its site in every replica (median distance to the site's Cα centroid within 0.78 Å of its 1.07 Å
start value; largest single frame 2.82 Å), and was furthest from it in `closed_r3`, in the same window as the
protein moved. By the README, there is no second try, P = 10 stays on AdK and ARF6, and no tokenizer score was
made. LAO was not run (the reason is in "What it asks" and "Part L"). Predictions: right on the open state staying open
(45%) and the maltose staying in its site (85%), wrong on the closed state staying closed (80%) and on MBP staying
apart (30%). The report is `results/07-liganded-hinges/report.md`; the numbers are in `separation.result.json`.
