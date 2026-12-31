# 11-apo-2wzb-explicit-pilot

**DRAFT, 2026-12-26. NOT FROZEN.** Nothing below is a pre-registration until it has a freeze marker and a recorded hash, as experiments
08 and 10 have, and it has neither. Every threshold is a **proposal** for the person running this to change or strike. Only stage 0
(a throughput benchmark) has been run; no trajectory of apo 2WZB has been made, and no coordinate of the benchmarked systems was
compared with either crystal entry.

## What it asks

Staged, so that a cheap stage can stop an expensive one.

0. **Done.** How fast can apo 2WZB be run here, in which box and force field? (table below)
1. **Gate, one replica, 2 to 5 ns.** Does apo 2WZB (chain A of 2WZB, no ligand, no ion, no water in the file) in explicit solvent stay
   nearer 2WZB than 2XE6, or does it open as ATLAS `2wzb_A` did (frame 0 at 4.30 Å from 2WZB and 0.97 Å from 2XE6; experiment 10, note 8)?
2. **Only if stage 1 says "stays".** Matched explicit-solvent runs of apo 2XE6 and apo 2WZB, three replicas each, and whether the
   Ensembits comparison of the two states changes from the implicit-solvent one (experiment 08). **Not decided here** and not part of this draft's authority.

Stage 1 is a **gate and not a result**: one replica is an anecdote (root CLAUDE.md). It can stop the plan (it opens) and it cannot
show that the closed state is held (it stays for 2 to 5 ns, against 100 ns in ATLAS). It makes **no Ensembits number**: the
same-state floor needs at least two replicas of a state.

## Stage 0: what was measured (`results/11-apo-2wzb-explicit-pilot/benchmark.json`; the script is untracked, see below)

MacBook Air M4 (fanless), OpenMM 8.6.1, OpenCL. Input: experiment 08's 2WZB chain A, 10-residue internal gap built, 6,275 protein atoms.
PME, hydrogen bonds constrained, 2 fs, 310 K, barostat on, 0.15 M NaCl. Timed windows of 8 ps.

| force field | box, padding 1.0 nm | atoms (one build) | precision | measured, ns/day by window |
|---|---|---|---|---|
| amber14 + TIP3P, cutoff 1.0 nm | cube | 62,372 | single | 44.2, 44.0, 43.6 |
| amber14 + TIP3P, cutoff 1.0 nm | rhombic dodecahedron | 42,587 | single | 62.1, 60.8, 60.8 |
| amber14 + TIP3P, cutoff 1.0 nm | rhombic dodecahedron | 45,150 | **mixed: refused** ("No compatible OpenCL platform is available") | none |
| CHARMM36m, cutoff 1.2 nm, switch from 1.0 | rhombic dodecahedron | 45,306 | single | 23.3, 23.2, 23.2, 22.9, 22.5, 22.5, 22.1, 22.2 |

- **Box.** The dodecahedron has about 30% fewer atoms than the cube at the same padding (means of three and eight builds: 43,108 against
  61,202) and ran 39% faster. **The atom count is not reproducible**: the same input at the same padding gave 41,799 to 45,150 atoms
  over eight dodecahedron builds (8%) and 59,989 to 62,372 over three cube builds (4%). I did not look for the cause. Quote a count
  with its range, and keep the build that is run.
- **Precision.** Mixed is refused on the Apple GPU, as the platform's adapter already says; everything here is single.
- **Is `charmm36_2024.xml` CHARMM36m?** Its own header names `toppar/par_all36m_prot.prm` from `toppar_c36_jul24.tgz`, and its water file
  (`charmm36_2024/water.xml`) is CHARMM's TIP3P with a Lennard-Jones term on the hydrogens (epsilon 0.192 kJ/mol). I did not diff the
  parameters against a CHARMM36m release. **The platform's `charmm36` choice is a different file**: `assay/engines/scripts/openmm_adapter.py`
  maps it to the older `charmm36.xml` (`par_all36_prot.prm`, `toppar_c36_aug15`), which is CHARMM36 and not 36m.
- **Why CHARMM36m is 2.7 times slower** at nearly the same atom count: I did not isolate it. Its system carries a `CustomNonbondedForce`
  with two tabulated functions (74,103 exclusions) that amber14's does not, and its cutoff is 1.2 nm against 1.0. Both are
  consistent with the gap; neither was tested alone.
- **Drift over four minutes.** CHARMM36m fell from 23.3 to 22.2 ns/day (5%); amber14's three windows fell 2%. Whether a fanless machine
  keeps falling over hours is **not measured**.
- Extrapolated, **not measured**: 2 ns is about 2.1 h and 5 ns about 5.4 h in CHARMM36m (22.2 to 22.7 ns/day); 47 min and 2.0 h in
  amber14 in a dodecahedron. Three replicas of 10 ns would be about 32 h and 12 h.
- Not measured: the platform's own speed for the same system (it uses `amber14/tip3pfb.xml`), and any CUDA or EC2 speed.

## What the platform can and cannot do for this (read from the source, not run)

`openmm.sample` with `water = "explicit"` makes a **cubic** box with **1.0 nm padding**, a **1.0 nm cutoff**, and no setting for
either; `forcefield = "charmm36"` is the 2015 file above; its warm-up is minimise, then `restrained_ps` of backbone restraint, then release;
it keeps a frame and a line of measurements every `report_ps` (default 10 ps). It does **not** log RMSD to two reference structures or
the radius of gyration from minimisation onwards. So, with the platform as it is:

- the **gate** (stage 1) with CHARMM36m in a dodecahedron needs a stand-alone OpenMM script, like the benchmark's, whose frames are
  **never tokenized** and never presented as an ensemble;
- any frame that **Ensembits reads** has to come from `python3 -m assay` and be sealed (root CLAUDE.md), which means amber14 in a cube
  as things are, or a platform change (a `charmm36m` choice, a `box_shape` setting, their tests) made on its own and not inside this experiment.

## The apo or holo trigger (proposal)

**What is compared.** Cα RMSD after best-fit superposition on the residues that are resolved and identical in 2WZB, 2XE6 and the model, less
five at each end and less the gap-flagged ones: the 396 that `start_check.py` uses (2WZB and 2XE6 are **3.77 Å** apart on them). Computed
by that script's rule, so the two experiments agree. Logged **every 1 ps** for: the minimised structure, the whole restrained stage, and production; with the radius of gyration (2WZB 21.65 Å, 2XE6 22.89 Å).

**The rule is the nearest entry, not a distance.** Experiment 08's implicit-solvent PGK replicas (`results/08-more-movers/separation.result.json`, `proteins.pgk`) already sat
**1.55 to 1.82 Å** from their own start at the median (closed replicas; open ones 1.53 to 1.87), with first frames 1.22 to 1.63 Å away, last frames up to 2.30 Å, a
within-state median of 1.56 Å and a between-state median of 4.44 Å, and **every frame nearer its own start** (C1 = 1.0). So a small absolute RMSD
cannot be the rule (a 1.0 Å rule would have failed those runs), and half the entry distance, 1.89 Å, sits at the edge of what a healthy replica did. The nearest-entry fraction is primary and the RMSD is reported beside it.

| | rule (proposal) | then |
|---|---|---|
| **G0, start** | at the release of the restraint: nearer 2WZB than 2XE6, and RMSD to 2WZB ≤ 1.89 Å | otherwise stop: the start is already displaced (the ATLAS failure, found by exactly this check) |
| **Abort early** | after release, in any 500 ps block every frame is nearer 2XE6 than 2WZB | stop and report: it opened |
| **Stays** | after release, at least 90% of frames nearer 2WZB than 2XE6 (experiment 08's C1 threshold), and the same in the last 500 ps | stage 2 may be proposed (not decided here) |
| **Opens** | in the last 500 ps, at least 90% of frames nearer 2XE6 | the **holo** route: a holo 2WZB setup |
| **Undecided** | anything else | extend the same replica to 5 ns; no other change |

For scale, ATLAS's `2wzb_A` had **0 of 3,003** frames nearer 2WZB, with a median 6.1 to 6.5 Å from it and 3.0 to 3.4 Å from 2XE6; an opening of that kind is unmistakable on this rule.
The 90% is experiment 08's, not tuned. The RMSD to 2WZB and the radius of gyration are logged and reported either way.

**Opening is physics before it is a failure.** Without ADP, 3PG and trifluoromagnesate, an open apo PGK is not a force-field
error; the closed entry is a liganded one (raw 2WZB: ADP, 3PG, MGF, Mg²⁺ and Cl⁻ in chain A; raw 2XE6 has only 3PG). So "opens" is reported as
"the closed state is not held without its ligands in this model", never as "CHARMM36m is wrong".

**The holo route is not cheap and is not decided here.** ADP, 3-phosphoglycerate, MgF₃⁻ and Mg²⁺ need parameters; the platform's `keep_hetero` needs
force-field templates and has none for these. And **the question changes**: a liganded 2WZB against an unliganded 2XE6 compares two things at once, so a
holo move needs 3PG in 2XE6 too (the entry has it) or the comparison says it is unmatched; either way the spec hash changes and nothing is compared with experiment 08's runs except as "across a settings change".

## Ensembits inputs: protein only

Frames reach `backbone.py` as N, CA and C of **one chain, the 403 crystal-resolved residues**; the 10 residues PDBFixer builds are left out before tokenizing,
as in experiment 08. Water, ions and ligands never reach the tokenizer in any route. If the holo route is taken, the ligands change the conformational distribution and nothing
else: the tokenizer cannot see them, so a change in its output is **not** evidence that it reads them. (The raw 2XE6 entry has 3PG; if it is kept, say so in the result.)

## Physical drift is separated from tokenizer failure by the order of operations

1. **Physical first, before any frame is tokenized:** per frame the nearest entry, and per state C1 (at least 90% of a replica's frames nearer its own start), C2
   (between-state median RMSD at least 1.25 times the within-state one, and at least half the start-to-start RMSD) and C3 (platform verdict), with the radius of gyration. Experiment 08's rule, unchanged.
2. **Only states that pass C1 to C3 are tokenized as states.** The result reports the physical table beside every tokenizer number.
3. Reading (decided now, not after the numbers):

| physical result | Ensembits result | reading |
|---|---|---|
| both states stay apart | same floor and pair-AUC as experiment 08 within its own spread | better sampling did not change the tokenizer's result, **across a settings change** |
| both stay apart | AUC falls or the floor rises | a tokenizer-side change is a candidate; still not subtracted into a verdict (water, force field and length all changed) |
| a state drifts (C1 or C2 fails) | anything | **no tokenizer reading**: "the hinge was not held by this simulation". A lower AUC is then the simulation's, and is not reported as the tokenizer's |

## Frames and λ: fixed before any score

- **Frames.** Only production frames (after the restraint is released), never the restrained stage and never the start frame. P = 1, 5 and 10 evenly spaced over the
  production window, the disjoint-set reading of experiment 10 for the floors, and "first ten" and "farthest point" only as labelled sensitivity readings. **To fix at freeze:** whether
  the first 500 ps after release is dropped as relaxation (proposed: yes), and the frame spacing (the platform's `report_ps`).
- **λ.** The checkpoint `bioemu_cath_misato_lam10` (λ = 10, 256-D) at Ensembits commit `99ce204`, as in experiments 05 to 10. **No λ sweep**, no other checkpoint, and none chosen after a result. The
  authors' 192-D model is restricted and is not used. A result at another λ is a different question.

## Open decisions (the person running this)

1. Stage 1 route: stand-alone CHARMM36m dodecahedron (about 22 ns/day, gate only, matches ATLAS's force field family) or amber14 through the platform (cube, sealed frames, not ATLAS's force field).
2. The thresholds above (the 90% is experiment 08's C1; the 1.89 Å and the 500 ps blocks are mine and untested).
3. Whether a platform change (`charmm36m`, `box_shape`) is wanted for stage 2, as its own change.
4. Predictions with confidences, to be written at the freeze and not before.
5. Where a stand-alone OpenMM script may live: declare and pin `openmm` and `pdbfixer` in this project's `PROJECT.toml` and `env/`, or make the gate a platform feature (its own change).

## What this cannot show

No Ensembits number at stage 1. No statement about long-time stability from 2 to 5 ns. Not why ATLAS's chain starts open-like (its equilibration is in `ATLAS_parameters.zip`, which has not been read). No
comparison with ATLAS beyond "stays near 2WZB or not", since the force field family would match but the engine, switching and equilibration do not (GROMACS 2019.6 against OpenMM 8.6.1; ATLAS's `.mdp` unread).

## How it is run

Stage 0: `.venvs/openmm/bin/python -I projects/ensembits-eval/data/11-apo-2wzb-explicit-pilot/benchmark.py time charmm36m dodecahedron single 1.0 8 4000` from the repository root.
**The script is not in git.** It calls OpenMM directly, `tools/check_layout.py` rejects a project file that imports `openmm` without `PROJECT.toml` declaring and pinning it, and declaring it
would put an MD engine in this project's environment (a decision for the person running this, open decision 5). It is kept in this project's git-ignored `data/`; it reads experiment 08's input and writes nothing in the repository, and `benchmark.json` records how the timing was done so it can be rebuilt.
Stage 1 has no script yet and **has not been run**; it is not started without the person running this saying so.

## What it found

Stage 0 only; the table above. Nothing about any state of PGK.

## Changes after this was frozen

(not frozen)
