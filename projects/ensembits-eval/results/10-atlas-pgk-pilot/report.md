# Experiment 10 - one ATLAS chain (2wzb_A) against the implicit-solvent same-state floors of PGK1, closed and open

Written 2026-12-26 from `atlas_pgk_pilot.result.json`; the README (`experiments/10-atlas-pgk-pilot/README.md`) is the pre-registration,
frozen by hash (`preregistered.json`) before any ATLAS frame was opened. Its dated notes under the last heading record what changed
afterwards (the clock; 1,001 frames; the independent check; the shared start frame and the sensitivity variant added because of it;
the gate tolerance, and the correction of 2026-12-26). **One chain, three replicas, one tokenizer checkpoint. It is not Part 3 of experiment 09, which is still not done.**

## Correction, 2026-12-26 (read this first)

The chain is called "PGK1 closed" in the first version of this report and in the README because its id, `2wzb_A`, names 2WZB, the closed
crystal entry it was prepared from. **The structure ATLAS launched the replicas from is not the closed crystal structure.** `start_check.py`
(written for this correction; README note 8) puts frame 0 of the three replicas (one structure, bit for bit in the three; the package README calls it
the structure "after energy minimisation and equilibrations") **4.30 A from 2WZB and 0.97 A from 2XE6**, the open entry of the
same protein (396 C-alpha atoms in common; the two entries are 3.77 A apart). Its radius of gyration is 23.10 A
(2WZB 21.65, 2XE6 22.89). Its displacement from 2WZB points the way 2XE6's does (cosine 0.979) and is
1.12 times as long. **None of the 3,003 frames of the three replicas is nearer 2WZB than 2XE6**: the closest any frame comes to
2WZB is frame 0, and the median frame is 6.1 to 6.5 A from it
(radius of gyration 24.0 to 24.4 A).

**Why the start is open-like is not established.** The topology PDB has no HETATM record and the `.tpr` (GROMACS 2019.6) names no ligand
(a `strings` search, not a parse), so the ligands of 2WZB (ADP, 3-phosphoglycerate, trifluoromagnesate, Mg2+, Cl-) were not simulated;
ligand removal, minimisation and equilibration are all consistent with what is seen, and the package does not say what the equilibration
restrained or how long it ran (that is in `ATLAS_parameters.zip`, which was not read).

What this changes, and what it does not:

* **The registered reading is unchanged and its six predictions stay scored as registered** (README note 5: nothing is rescued afterwards). It compared
  an open-like ensemble with experiment 08's implicit CLOSED replicas.
* **The like-for-like reference is the implicit OPEN replicas.** That reading is added below, over every frame (`all_frames.py`) rather than
  ten per replica, beside the closed one.
* **Two statements of the first version are withdrawn.** "ATLAS has no open-state PGK trajectory": this chain, as launched, is open-like (it is not 2XE6, and
  not matched in ligand or force field). And, in the README's table, "loop refinement is listed as AlphaFold2": the package holds an AlphaFold2 pLDDT table, which it
  calls a per-residue confidence metric, and nothing that says AlphaFold2 modelled any residue; how residue 1 and residues 132-141 were modelled is not stated in the files read.
* **A gate for every future ATLAS chain**, Part 3 included: `start_check.py` before any floor is read (rule in its docstring and in README note 8). A chain is labelled by the entry
  its frame 0 is nearest, not by its id.

## The answer

**Registered reading (ten frames per replica, the start frame included, against implicit CLOSED; unchanged):** ATLAS's floor is lower, at ratios
0.73 to 0.80 for `flip`, `latent`, `z_pool` and `jaccard` at P = 5 and 10 (0.92 to 0.94 for `flip3`),
about the same at P = 1. At P = 10 the level-0 flip floor is 0.319 against 0.400, and the latent floor 1.76 against 2.21.

**Corrected, like-for-like reading (every post-start frame, in 100 disjoint sets at P = 10, against implicit OPEN):** at P = 10 the floors are **about equal** for
`flip` (ATLAS median 0.346, open 0.354, ratio 0.98, `overlapping`), `latent` (ratio 0.95, `overlapping`) and
`z_pool` (ratio 0.96, `overlapping`), and lower for `jaccard` (0.89, `below`) and `flip3` (0.97, `below`).
Set against the implicit open pairs on the registered frames the `flip` cell would have been `below` by only 0.007 (the largest ATLAS pair floor 0.323, the smallest open one 0.330); with every frame the three pair means are 0.354; 0.355; 0.324 against 0.348; 0.362; 0.348, which overlap.

**Against the implicit CLOSED state the same all-frame sets are lower** (0.81 to 0.85 at P = 10 for four measures, `flip3` 0.94),
every one of the 100 ATLAS sets below every implicit closed set, for all five measures. **Part of what the registered reading read as an explicit-solvent effect is a
difference between the two implicit states: the implicit OPEN floor is 14% below the implicit CLOSED one at P = 10 `flip`** (0.354 against 0.409; `latent` 1.97 against 2.24).
**The ATLAS floor does not fall away with time:** its P = 1 `flip` floor is 0.53 to 0.55 in every tenth of the 100 ns, while the replicas move to a median of 6 A from 2WZB.
No cell, in either reading, is `above`.

The two cells the README says answer the question, as registered (against implicit closed), with the corrected reading beside them:

| cell | registered frames (frame 0 included), vs closed | frames 1 to 1000 (start frame left out), vs closed | read together, as registered | all frames, vs implicit open (added) |
|---|---|---|---|---|
| level-0 `flip`, P = 10 | **below** (ratio 0.80) | overlapping (ratio 0.83) | **not settled by this chain** (the two readings disagree; the registered one is `below`) | **overlapping** (ratio 0.98) |
| `latent`, P = 10 | **below** (ratio 0.79) | below (ratio 0.82) | **below** | **overlapping** (ratio 0.95) |

So the README's rule, applied as registered, gives a **mixed** answer: `latent` is lower than the implicit closed state however the frames are chosen; the level-0 `flip` is
lower on the registered frames and the two cannot be told apart once the start structure is left out. Pair floors, ATLAS against
implicit closed: flip P = 10 0.321; 0.323; 0.314  against  0.350; 0.392; 0.457; latent P = 10 1.767; 1.833; 1.667  against  2.066; 2.299; 2.260. **Against the like-for-like open state neither cell is `below`.**

## What ran

* ATLAS `2wzb_A`: `2wzb_A_analysis.zip` (SHA-256 `b3c2127e...`), three replicas of 100 ns, **1,001 frames each** (frame 0 is the start), 416
  residues, of which **405 are crystal-resolved** and 11 modelled (residue 1 and 132-141). `frames.npz` was checked by an independent
  recomputation (bit-identical coordinates, RMSF within 1.2e-7 A) before it was frozen.
* The tokenizer is the pinned lambda = 10 checkpoint, CPU, on the 405 resolved residues (experiment 08 also tokenized resolved residues
  only); the 416-residue figures are written beside them in `atlas_pgk_pilot.result.json` and are within 0.01 of them at P = 10 for the flip (prediction 5).
* The registered reference is experiment 08's PGK `closed_r1..3` (403 resolved residues, 0.2 ns implicit solvent), **recomputed** from the sealed
  ensemble; the corrected reading adds `open_r1..3` from the same ensembles. **Gates, both passed:** the recomputed pair floors equal the stored `same_pair_means[3:6]` of
  `rvq_md_scores.result.json` with a worst difference of **0.0** (all 11 measures, P = 1, 5, 10); the pilot's whole-chain floors, chance levels
  and RMSF correlations equal experiment 09's `part3.floors_for_chain` with a worst difference of **4.8e-07** (the one float32
  measure, `cw3`, at float32 rounding; every float64 quantity agrees to 4e-16; README note 6). The two scripts of the correction have their own gates, both exact to 1e-6 and
  both **0.0**: the ATLAS registered frames, scored again, equal this experiment's stored resolved pair floors, and the implicit registered frames equal experiment 09's stored pair floors, open and closed.
* Frames: P = 1 frame 500; P = 5 frames 0, 250, 500, 750, 1000; P = 10 frames 0, 111, 222, ..., 1000 (registered); the variant without
  the start structure uses frames 501; 1, 251, 501, 750, 1000; 1, 112, 223, 334, 445, 556, 667, 778, 889, 1000. Implicit: the same rule on 100 frames.
* The corrected reading (`all_frames.py`): frames 1 to 1000 of each ATLAS replica in disjoint, evenly spread sets that use every frame once (P = 10: 100 sets of frames k, k + 100, ..., k + 900;
  P = 5: 200 sets; P = 1: 1,000 sets); the implicit replicas the same way over their 100 frames (10, 20 and 100 sets), open and closed. A set's floor is the mean of its three pair floors; a cell is the median and range over sets, and the
  README's three-against-three label is applied to the per-pair means (mean over sets). Every set is in `all_frames_floors.csv`.

## All fifteen cells, as registered (against implicit closed)

Floors are means over the three same-state pairs; `ratio` is ATLAS over implicit closed; the label compares the three ATLAS pair floors
with the three implicit pair floors (`below` = all three smaller than all three; `overlapping` = otherwise). **No p-value is claimed.**

| cell | ATLAS floor | implicit closed floor | ratio | **registered label** | ATLAS floor without start frame | ratio | label without start frame |
|---|---|---|---|---|---|---|---|
| P1 flip | 0.556 | 0.605 | 0.92 | **below** | 0.584 | 0.97 | overlapping (differs) |
| P1 flip3 | 0.980 | 0.977 | 1.00 | **overlapping** | 0.972 | 1.00 | overlapping |
| P1 latent | 3.393 | 3.453 | 0.98 | **overlapping** | 3.262 | 0.94 | below (differs) |
| P1 z_pool | 3.393 | 3.453 | 0.98 | **overlapping** | 3.262 | 0.94 | below (differs) |
| P1 jaccard | 0.125 | 0.129 | 0.97 | **overlapping** | 0.120 | 0.94 | overlapping |
| P5 flip | 0.346 | 0.448 | 0.77 | **below** | 0.391 | 0.87 | below |
| P5 flip3 | 0.869 | 0.926 | 0.94 | **below** | 0.894 | 0.96 | overlapping (differs) |
| P5 latent | 1.933 | 2.528 | 0.76 | **below** | 2.104 | 0.83 | below |
| P5 z_pool | 1.403 | 1.818 | 0.77 | **below** | 1.506 | 0.83 | below |
| P5 jaccard | 0.069 | 0.095 | 0.73 | **below** | 0.076 | 0.81 | below |
| P10 flip | 0.319 | 0.400 | 0.80 | **below** | 0.333 | 0.83 | overlapping (differs) |
| P10 flip3 | 0.827 | 0.900 | 0.92 | **below** | 0.850 | 0.94 | below |
| P10 latent | 1.756 | 2.209 | 0.79 | **below** | 1.822 | 0.82 | below |
| P10 z_pool | 1.173 | 1.499 | 0.78 | **below** | 1.220 | 0.81 | below |
| P10 jaccard | 0.061 | 0.081 | 0.76 | **below** | 0.066 | 0.82 | below |

11 of 15 registered cells are `below`, none `above`; without the start frame 10 are `below`. **5 cells change their label** between the two readings:
P1 flip, P1 latent, P1 z_pool, P5 flip3, P10 flip. **Three of those (P1 flip, P1 latent, P1 z_pool) are P = 1 cells, where the start frame
was never in the set: the two readings use frame 500 and frame 501, so those three show how far a label moves when the single frame is
one step along the trajectory, not an effect of the start structure.** The two that are about the start frame are P5 flip3, P10 flip. At P = 5 and 10 the registered ratios are 0.73 to 0.80 for `flip`, `latent`, `z_pool` and `jaccard`
and 0.92 to 0.94 for `flip3`; without the start frame 0.81 to 0.96; at P = 1 (registered) they are 0.92 to 1.00.

The start frame is part of the explanation but not all of it: leaving it out moves the P = 10 ratios from 0.80 to 0.83 (flip) and
from 0.79 to 0.82 (latent); the rest is a real difference between the two sets of replicas of whatever cause.

## All fifteen cells, every frame, against implicit open and closed (added 2026-12-26)

Median over sets (range in brackets); `ratio` is the ATLAS median over the implicit median; the labels are the README's three-against-three rule on per-pair means. **No p-value is claimed:** sets share replicas and frames, the implicit
side has 10 sets at P = 10 and 20 at P = 5, and its sets span 0.2 ns where ATLAS's span 100 ns.

| cell | ATLAS (sets) | implicit open | implicit closed | ratio vs open | ratio vs closed | label vs open | label vs closed |
|---|---|---|---|---|---|---|---|
| P10 flip | 0.346 [0.308, 0.382] (100) | 0.354 | 0.409 | 0.98 | 0.85 | overlapping | below |
| P10 flip3 | 0.836 [0.807, 0.863] (100) | 0.865 | 0.894 | 0.97 | 0.94 | below | below |
| P10 latent | 1.87 [1.78, 1.97] (100) | 1.97 | 2.24 | 0.95 | 0.84 | overlapping | below |
| P10 z_pool | 1.27 [1.20, 1.32] (100) | 1.32 | 1.52 | 0.96 | 0.83 | overlapping | below |
| P10 jaccard | 0.067 [0.063, 0.070] (100) | 0.075 | 0.082 | 0.89 | 0.81 | below | below |
| P5 flip | 0.393 [0.352, 0.433] (200) | 0.406 | 0.444 | 0.97 | 0.88 | overlapping | below |
| P5 flip3 | 0.895 [0.873, 0.915] (200) | 0.914 | 0.928 | 0.98 | 0.96 | below | below |
| P5 latent | 2.21 [2.11, 2.30] (200) | 2.31 | 2.53 | 0.96 | 0.87 | below | below |
| P5 z_pool | 1.60 [1.52, 1.66] (200) | 1.66 | 1.84 | 0.96 | 0.87 | overlapping | below |
| P5 jaccard | 0.079 [0.075, 0.084] (200) | 0.088 | 0.095 | 0.90 | 0.84 | below | below |
| P1 flip | 0.544 [0.473, 0.593] (1000) | 0.563 | 0.580 | 0.97 | 0.94 | below | below |
| P1 flip3 | 0.970 [0.948, 0.986] (1000) | 0.978 | 0.979 | 0.99 | 0.99 | below | below |
| P1 latent | 3.21 [2.90, 3.42] (1000) | 3.35 | 3.48 | 0.96 | 0.92 | below | below |
| P1 z_pool | 3.21 [2.90, 3.42] (1000) | 3.35 | 3.48 | 0.96 | 0.92 | below | below |
| P1 jaccard | 0.116 [0.097, 0.132] (1000) | 0.128 | 0.132 | 0.91 | 0.88 | below | below |

## The other readings

* **The floor falls with P** in ATLAS for all five measures (P = 10 below P = 1, and P = 5 below P = 1), as it does in the implicit closed state.
* **The floor tracks flexibility: no.** The RMSF correlation at P = 10 is -0.08 (flip), -0.07 (flip3), -0.05 (latent),
  0.01 (z_pool), 0.18 (jaccard); none reaches +0.3 and none is below -0.2 or above +0.2 in any of the 15 cells. Descriptive, one chain, no p-value.
* **Chance level of the level-0 flip:** 0.997 in ATLAS at P = 10 (0.997 implicit): a replica pair that
  matched at random would almost never share a level-0 code, so the same-state floor of about 0.3 to 0.6 is far from chance in both.
* **The three extra measures** (resolved, ATLAS / implicit closed; registered frames): at P = 10 `codeword` 1.36 / 1.74, `cw3` 2.25 / 2.66,
  `descriptor` 5.91 / 6.93; the same direction (lower in ATLAS), no labels made.
* **Replica drift (context only, read after scoring, none dropped):** ATLAS's own RMSD table gives a mean of 2.44, 2.76 and 2.43 A
  for R1, R2, R3 and a maximum of 4.28, 4.50, 4.15 A (from the open-like start, not from the crystal): the replicas move a good deal away from the start, and the floor does not fall as they do
  (see the corrected reading above).

## Predictions, scored as written (registered frames, against implicit closed)

The predictions named the closed state and the registered frames; they are scored on those and not re-scored after the correction.

| | what I wrote | observed | right? |
|---|---|---|---|
| 1 | flip P = 10: above 50%, overlapping 40%, below 10% | below | **wrong** (I gave it 10%) |
| 2 | latent P = 10: above 55%, overlapping 35%, below 10% | below | **wrong** (10%) |
| 3 | the floor is lower at P = 10 than P = 1 for all five measures: 85% | yes, all five | right |
| 4 | at least three of five RMSF correlations at P = 10 reach +0.3: 50% | none does | **wrong** |
| 5 | whole-chain and resolved flip floors at P = 10 within 0.03: 70% | +0.008 | right |
| 6 | chance level of the flip above 0.8 at every P: 70% | 0.997 or more | right |

Three of six. The two I was most wrong about were the direction of the floor: I expected a hundred times as much time in water to
decorrelate the replicas more. My guess for why it did not (ten frames spread over 100 ns of the same basin may make two replicas'
ensembles look more alike than ten frames from 0.2 ns do) was not tested here.

## What this does and does not show

* It shows that for this chain the floor does not shrink toward zero in explicit solvent over 100 ns: at P = 10 the `flip` floor is 0.346 (all 100 sets between 0.308 and 0.382), against 0.354 in the implicit open replicas.
  So the implicit-solvent same-state floor of experiments 05 and 08 is not an artefact that disappears with longer, explicit-solvent runs, for this PGK1 chain.
* At a matched state it shows **no clear lower floor for `flip`, `latent` and `z_pool`**: at P = 10 their ratios to the implicit open replicas are 0.95 to 0.98 and the cells overlap. `jaccard` (0.89) and `flip3` (0.97) are `below`.
  The lower floor of the registered reading is in large part the difference between the two implicit states, which is 14% at P = 10 `flip`.
* It does **not** show why the floors differ where they do: the force field, the water, the length, the way the loop and the start were built, the frame spacing, the ligands (none in either) and
  the equilibration all differ (README, table). Pairs share replicas; no test.
* "The open state" here is not 2XE6: the chain starts 0.97 A from it, is about 3 A from it at the median frame, and the implicit open replicas were started from 2XE6 without its 3-phosphoglycerate.
* It says nothing about other chains; Part 3 asked for at least 15 and has one, so the start-frame gate has been run on one chain. Prediction 6 of experiment 09 stays not scored.
* Whether the open and the closed state of PGK could still be told apart in explicit solvent is **not shown**, and this chain cannot show it: none of its frames is nearer the closed entry.
  That needs a closed-state trajectory of 2WZB in explicit solvent (a pilot is being prepared; nothing has been run on it).
* The frame choice matters here more than usual: the shared start frame lowers the registered P = 5 and P = 10 floors by construction, and
  experiment 08's implicit replicas do not share one. That is why the registered headline `flip` cell is "not settled".
