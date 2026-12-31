# 13-adk-1ake-largebox (experiment "12b")

**PRE-REGISTRATION of 2026-12-27, frozen by `run.py freeze` immediately before the launch.** The SHA-256 of this file above "Changes after this was frozen", the hashes of the number-producing code and the hashes of the system files are recorded in `preregistered.json` and printed by `run.py check`; nothing above that heading may change afterwards. **At the moment of the freeze no instance
had been launched and no money had been spent on this experiment**: what has run is the CPU build of the solvated system, a local 160 ps equilibration of
it, nine 20 s timing windows on this project's own GPU of the **superseded 8.60 nm** system (three systems, three rounds each; the 9.00 nm system was never
timed locally), CPU tests of the runner with tiny lengths, a stand-in run of the whole scoring pipeline on experiment 12's own frames, read-only AWS calls
and one AWS dry-run of the launch request (which launches nothing). **Of those, only four saw the 9.00 nm system** — the build, one 160 ps equilibration,
`physics_parity.py` and two short CPU runs of the runner — and "Review before the freeze" lists what was not repeated and why; **no further MD runs on this
machine**, by the user's standing order of 2026-12-27, so the instance's own bench stage is the first real run of this system. In text this experiment is
called **12b**; its folder is `13-adk-1ake-largebox`, because `tools/check_layout.py` accepts only `NN-slug` names and that rule is not weakened for a label.

**The box and the box gate were decided on 2026-12-27 by the person running this and are no longer proposals: 9.00 nm as built, box gate 8.75 nm.** The
first draft of this file proposed 8.60 nm with a gate floor of 8.40 nm, which guaranteed 1.03 nm of image clearance at the measured equilibrated edge and
0.96 nm at the floor — above the 1.0 nm abort line at the edge but not at the floor, and nowhere near the 1.2 nm clean line. 9.00 nm built guarantees
**1.46 nm** at the measured equilibrated edge and **1.31 nm at the gate floor**, so the gate itself now guarantees the clean line. It costs about **$1.2 to
$1.3** more and 6,663 more atoms. "Box history" below records what was built at each candidate edge. The thresholds and rules that the first draft marked *proposal* (G0, R3, the window-level clearance rule, the seeds, the $15 cap) were confirmed by the person
running this on 2026-12-27, and none was changed.

## What it asks

**In a periodic box large enough that the open protein cannot reach its own image, and with every simulation setting of experiment 12's 4AKE runs, does
apo 1AKE (closed crystal start) stay closed for 70 ns in three replicas; and what do the Ensembits numbers look like on the merged set of experiment 12's
three 4AKE replicas and these three 1AKE replicas?**

This experiment exists because experiment 12 could not answer the first half. Its 1AKE box was solvated with 1.0 nm padding around the **closed** crystal,
giving a rhombic dodecahedron of edge **6.7745 nm** as built and **6.546 nm** in production (`data/12-adk-explicit-validation/systems/1AKE_box.json`;
`lattice_vector_mean_nm` in `results/12-adk-explicit-validation/image_check.result.json`, the mean over all 7,000 frames of each replica: 6.546, 6.545,
6.546 nm). The protein then opened. Measured over all 42,000 production frames of experiment 12 (`image_check.py`, every frame against the 26
first-neighbour images of its own box, the shortcut verified against all 124 shifts of -2..2 on 200 frames per replica), the shortest distance from a
protein heavy atom to a heavy atom of its own periodic image was:

| replica | closest approach | at | first frame under 1.2 nm | first frame under the 1.0 nm cutoff | share of 70 ns under 1.0 nm |
|---|---|---|---|---|---|
| 1AKE_r1 | **0.253 nm** | 56.40 ns | 0.27 ns | 4.97 ns | 42.2% |
| 1AKE_r2 | **0.633 nm** | 48.72 ns | 0.93 ns | 15.13 ns | 1.8% |
| 1AKE_r3 | **0.264 nm** | 33.40 ns | 0.70 ns | 13.37 ns | 27.3% |
| 4AKE_r1, r2, r3 | 1.357 / **1.229** / 1.453 nm | 10.3 / 19.67 / 59.19 ns | never | never | 0% |

(The minima, the 1.0 nm times and the 1.0 nm shares are in `results/12-adk-explicit-validation/image_check.result.json`; the 1.2 nm times were recomputed
outside the repository from the same frames with the same measurement and are quoted from experiment 12's README note of 2026-12-27, late.) Experiment 12
therefore **withdrew** the sentence "the apo closed state is not held beyond about 10 ns in this model": opening the protein shrinks the clearance to its
own image, and contact with that image may itself push the opening, so cause and effect cannot be separated. What stays valid there is **4AKE at every
horizon** (never within 1.2 nm of its own image, held at H70) and **H0.2 in all six replicas** (closest approach 1.240 nm, 1AKE_r1). What is confounded
there is 1AKE at H25, H70 and the blocks B2 to B7.

**12b does not resurrect that claim.** It asks the question again in a box that does not touch its image, and it registers the clearance measurement as a
gate instead of discovering it afterwards. The scope is narrow on purpose: 1AKE chain A with AP5 and the crystal waters removed, three replicas of 70 ns
from one solvated start, local basin sampling around a crystal structure. **No claim about function, about kinetics, about a rate of opening or about a
free energy**; 70 ns of three replicas is not a hinge-transition landscape, and a state that leaves its crystal here is a statement about this force field
and this box, not about adenylate kinase.

## Where it sits: AdK is the calibration protein, not part of the blind macro

Adenylate kinase is the calibration protein of experiments 02, 03, 05 and 12: its settings, its implicit-solvent frames and its scores were looked at while
this project's pipeline was built. The blind macro of experiment 09 is ARF6, LIVBP, EF-Tu and PGK, and **nothing here enters it, its P = 10 reading or any
median over proteins**. AdK is in the five-protein stay-apart pool and that pool is unchanged. A merged state that fails to stay apart is reported as
physics, never as a tokenizer failure.

**The merge, and what it costs.** Layer A and Layer B here are computed on six replicas from two runs: **4AKE_r1..r3 are experiment 12's own frames**
(dodecahedron 8.2373 nm as built, 8.0905 nm in production, minimum image clearance 1.229 nm, clean at every window) and **1AKE_r1..r3 are this
experiment's** (9.00 nm as built). `run.py load_arrays` reads experiment 12's `frames_backbone.npz` hash-checked against its own `data_frozen.json`, and
its packaged per-frame tables hash-checked against that dataset's manifest, so the 4AKE half cannot drift; both halves use byte-identical crystal
references (`systems/references.npz` was copied from experiment 12 and checked against the SHA-256 in its `systems.json`, and `run.py` re-reads the input
PDB and refuses any difference at all). Every row of every table carries `source` = `exp12` or `12b`.

Three consequences, stated before the fact:

1. **Experiment 12's small-box 1AKE replicas are not part of this merge.** They stay in experiment 12, labelled confounded. Nothing is dropped there and
   nothing is re-scored there.
2. **State identity is now partly confounded with box size and with run.** The open state is sampled in a 8.09 nm box and the closed state in a box of
   about 8.90 nm, on two launches of the same instance type a day apart in wall-clock but at identical settings. A box that is **10% wider** (8.8963
   against 8.0905 nm, so 1.33 times the volume and 1.36 times the water) changes the solvent shell count and the PME grid; the physical settings are
   identical (below), so the expected effect on a Cα RMSD or on a token sequence is small. **It is untested here, and it is not zero**, and raising the
   box from 8.60 to 9.00 nm made it larger, not smaller: that is the price of the clearance margin. Any Layer B difference between the open and the closed
   half of the merged set carries it.
3. **The alternative was considered and not chosen.** Re-running 4AKE in the same 9.00 nm box would remove confound 2 at the price of a second launch of
   the same size: about **$12 more** at the central speed of the cost plan below (estimated; `results/13-adk-1ake-largebox/phase1_cost.json` gives $11.92
   for 3 x 70 ns of this system, and a 4AKE build at the same edge has a similar atom count), roughly doubling the bill of this experiment. It was not
   chosen because 4AKE's own box is already clean by measurement: no frame of any 4AKE replica came within 1.2 nm of its image, so nothing about the open
   half needs repeating. **The person running this confirmed on 2026-12-27 that 4AKE is not re-run** and that this paragraph is the disclosure. The choice
   buys a cleaner design for about the cost of the whole experiment; it was weighed and declined, not overlooked.

## What is the same and what is not

`physics_parity.py` serialises the OpenMM `System` and `Integrator` that each runner builds for the **same** solvated 1AKE system and compares them byte
for byte. Result on the 9.00 nm system (`results/13-adk-1ake-largebox/physics_parity.txt`, **PHYSICS PARITY: EQUAL**): the `System` XML SHA-256 is
`d66a96116d185132...` for both runners, the `Integrator` XML `a645b0df966e8d70...` for both, and so are the atom count (49,302), the constraint count
(47,558), the degrees of freedom (100,345) and the list of forces. (The `System` hash differs from the 8.60 nm build's `b4051df31eaf0802...` because the
system differs; the `Integrator` hash is the same, because the integrator does not depend on the system. What parity asserts is that the **two runners**
build the same objects from the same system, and they do.)

| | experiment 12 (its clean 4AKE runs) | this experiment |
|---|---|---|
| force field, water | `amber14/protein.ff14SB.xml` + `amber14/tip3p.xml` | the same |
| salt, pH | 0.15 M NaCl, `neutralize=True`, hydrogens at pH 7.0 | the same |
| thermostat | `LangevinMiddleIntegrator`, 310 K, friction 1 / ps | the same |
| barostat | Monte Carlo, 1 bar, every 25 steps (NPT) | the same |
| electrostatics | PME, 1.0 nm cutoff, `ewaldErrorTolerance` 5e-4 | the same |
| constraints, masses | `HBonds`, rigid water, hydrogens 4 amu (repartitioned) | the same |
| time step | 4 fs | the same |
| equilibration | minimise, 50 to 310 K in 30 ps at 2 fs, then 1000 / 300 / 100 / 30 / 10 kJ/mol/nm^2 heavy-atom restraint stepped down over 130 ps (160 ps in all, not counted as production) | the same schedule, the same code |
| production | 70 ns per replica in 1 ns segments, protein-only frames every 10 ps (7,000), checkpoints every 1 ns | the same |
| engine, precision | OpenMM 8.6.1, CUDA, `mixed`, one g6.xlarge (NVIDIA L4), us-east-1, On-Demand | the same |
| structure | `data/inputs/4ake.pdb`, chain A, 214 residues | `data/inputs/1ake.pdb` (SHA-256 `651e952f...`), chain A, the other 3 chains removed, `removeHeterogens(keepWater=False)` so **AP5 and the crystal waters go**, 214 residues (MET 1 to GLY 214), no missing residue and no atom rebuilt |
| **box** | dodecahedron from 1.0 nm padding: **8.2373 nm** built, 8.0905 nm in production | dodecahedron at a **fixed edge of 9.00 nm** (volume 515.48 nm^3), about **8.90 nm** after NPT (below) |
| **atoms** | 37,202 (11,265 waters, 35 Na, 31 Cl) | **49,302** (15,291 waters, 46 Na, 42 Cl, 3,341 protein atoms, net charge 0, 47,558 constraints) |
| **replicas, seeds** | 3 x 70 ns, seeds 1201-1203 | 3 x 70 ns, **seeds 1401, 1402, 1403** (`--seed-base` 1300, seed = base + 100 + replica number) |
| **order** | `4AKE_r1, 1AKE_r1, 4AKE_r2, ...` interleaved | `1AKE_r1, 1AKE_r2, 1AKE_r3` |
| **S3 prefix** | `exp12/` | **`exp12/12b/`** only; the runner, `launch.sh` and `user_data.sh` each refuse anything else |
| **budget** | $35 for 420 ns | **$15 for 210 ns** |
| **clearance monitor** | none (measured afterwards) | **live, every 100 ps**: warn under 1.2 nm, flag and stop under 1.0 nm |
| **box gate** | none | **equilibrated edge at least 8.75 nm** or production does not start |

Everything in the first block is byte-identical code taking identical arguments; everything in the second block is a difference this experiment is making
on purpose, and `results/13-adk-1ake-largebox/runner_diff_vs_exp12.txt` is the line-by-line diff of the two runners (23 hunks, none of which touches a
physical setting).

**The salt is "0.15 M" in the same sense in both, and that sense is a ratio to water, not to volume.** `Modeller.addSolvent(ionicStrength=0.15 M)` places
`round(n_water x 0.15 / 55.4)` ion pairs, so what is held fixed is ions per water. Counted from the three solvated PDB files (measured here, by counting
water oxygens and ion residues): **12b's 1AKE** 15,291 waters with 46 Na and 42 Cl, **0.1522 M** per water; **experiment 12's 4AKE** 11,265 waters with
35 Na and 31 Cl, **0.1525 M**; **experiment 12's small 1AKE** 5,528 waters with 19 Na and 15 Cl, **0.1503 M** (the rounding bites hardest in the smallest
box). Taken instead over the built box volume the same three are **0.1353**, **0.1302** and **0.1133 M**: the protein's own volume is a larger share of a
small box, so per-volume the three spread by 19% while per-water they agree to 1.5%. For the two halves of this merge — 12b's 1AKE and experiment 12's
4AKE — the per-water figures agree to **0.2%** and the per-volume figures are **3.9%** apart, which is the box difference confound stated
above and not a difference in how the salt was asked for. (At the superseded 8.60 nm edge the same two figures were 0.1525 M per water and 2% apart per
volume: the wider box moved the per-volume figure, not the per-water one.) The excess of Na over Cl is the protein's -4 charge being neutralised, in each
of the three.

**The temperature offset is kept and disclosed, not fixed.** Experiment 12's six replicas had a mean kinetic temperature of production of **311.02 K**
(310.97 to 311.07 K; `r3[*].mean_T_K` in `results/12-adk-explicit-validation/physical.result.json`) against a **310 K** target, **+0.3%**, inside R3's
registered limit of 310 +/- 2 K. **The cause is not isolated.** Two candidates, **neither of them tested**: (a) the integrator's reporting, since
`LangevinMiddleIntegrator` implements the LFMiddle discretization and returns half-step velocities, from which a reporter's kinetic temperature need not be
the on-step one; and (b) the 4 fs step with hydrogen mass repartitioning. Experiment 12's gate cannot separate them: one 20 ps window per state and step
gave 1AKE **311.47 K at 2 fs and 311.46 K at 4 fs**, 4AKE 309.71 K and 310.93 K (`bench.json`). **The 4 fs step alone is not to be blamed** — the short 2 fs
check read 311.47 K for 1AKE, above its own 4 fs window. Changing any integrator setting here would make these frames unmergeable with experiment 12's, so
nothing is changed and the offset is carried, disclosed, into every number this experiment reports.

**Why the box is 9.00 nm as built (not 8.24, not 8.55, not 8.60).**

* *What is measured.* `geometry_check.py` measured the maximum heavy-atom diameter `D` of **every one of the 42,000 frames** of experiment 12 exactly (the
  diameter of a point set is realised by two convex-hull vertices; a sample of 60 frames per replica was re-done against all heavy-atom pairs and agreed to
  1e-9 nm). The largest `D` in the **clean 4AKE** replicas is **7.2908 nm** (4AKE_r2 at 63.78 ns); the largest in any replica is **7.4392 nm**
  (1AKE_r1 at 57.92 ns), but that replica was itself in contact with its own image, so its diameter is not one the protein reached freely. The figure
  "about 6.9 to 7.0 nm" used in the planning notes was the **99.9th percentile** of the 4AKE diameters (6.9069 to 7.0986 nm), not the maximum; the maximum
  is what a box has to clear. All of this is in `results/13-adk-1ake-largebox/phase1_geometry.json`.
* *What is a bound.* In OpenMM's rhombic dodecahedron of edge `d` (`a = (d, 0, 0)`, `b = (0, d, 0)`, `c = (d/2, d/2, sqrt(2)/2 d)`) every one of the twelve
  shortest lattice vectors has length exactly `d` and none is shorter, so for any two heavy atoms and any non-zero lattice vector `L`,
  `|r_i - r_j - L| >= |L| - |r_i - r_j| >= d - D`. **`d - D` is a guaranteed lower bound on the image clearance of that frame**, whatever the protein does.
  It is pessimistic by construction: it assumes the longest axis lies exactly along a lattice vector, which never happened in experiment 12 (over its six
  replicas the minimum of the bound ran 0.32 to 1.15 nm below the minimum clearance that was measured; 0.36 to 0.43 nm in the three clean 4AKE ones. These
  are minimum against minimum, taken at different frames: at an individual frame the bound and the measured clearance came as close as 0.0074 nm).
* *What the equilibrated edge will be.* The 9.00 nm build was equilibrated locally with experiment 12's own 160 ps schedule and came to **8.8963 nm** (mean
  of the last 20 ps, sd 0.0045 nm; final frame 8.8942 nm; shrink **-1.153%**; `results/13-adk-1ake-largebox/phase1_local.json`). That was measured on this
  project's own device (Apple M4, OpenCL, single precision), not on an L4 — **and it is the last local GPU run of this experiment: the local timing windows
  were not repeated on this system, to stop the machine heating.** Compared **like for like** — the local mean of the last 20 ps against experiment 12's own
  mean of the last 20 ps of the same schedule, read from its `*_equilibration.tsv` — the same local method reproduced experiment 12's two
  **CUDA-measured** equilibrated edges to about **0.09%**: 4AKE 8.0844 against 8.0915 nm (**-0.088%**) and the small 1AKE box 6.5474 against 6.5464 nm
  (**+0.016%**); over all three replicas of each state the differences run -0.088% to -0.049% for 4AKE and -0.017% to +0.016% for 1AKE (re-derived here from
  those TSV files; the first draft of this file read the 1AKE reference as 6.5466 nm, which compared a mean against a final frame — the like-for-like value
  is 6.5464 nm and `cost_plan.py` now carries the mean-of-the-last-20-ps convention everywhere). **Provenance of the 8.0844 nm figure, because its source file no longer holds it.** It was computed from that local run's own
  `log_equil.tsv` on 2026-12-27 and recorded in `results/13-adk-1ake-largebox/phase1_local.json`, and the independent reviewer re-read it from
  the file during the first audit. **That file is now 0 bytes**: the local re-timing job had it reopened for writing when the job was stopped at
  the user's request (the laptop was overheating), and it was truncated. It cannot be reproduced without re-running the local equilibration,
  which has been ruled out, and nothing here is reconstructed from anything else. The 1AKE small-box file beside it and experiment 12's own
  `4AKE_r1_equilibration.tsv` — the 8.0915 nm side of the comparison — are intact. `phase1_local.json` carries the same note as `log_status`. Two routes that do **not** use the local run agree with it:
  a water-volume fit through experiment 12's two measured equilibrated volumes gives **8.8987 nm** (predicted), and the fractional shrink measured on the
  superseded 8.60 nm build applied to 9.00 nm gives **8.8656 nm** (predicted, and it under-predicts by construction — a larger box shrinks by a smaller
  fraction, because the protein's own incompressible volume is a smaller share of it, and the measured shrink fell from -1.493% at 8.60 nm to -1.153% at
  9.00 nm). The registered expectation is **8.8963 nm, range 8.846 to 8.919 nm**.
* *What that buys, stated no more strongly than it is.* **Guaranteed at least 1.2 nm — the clean line — at every edge the box gate admits.**
  Read as a diameter instead of a clearance: the bound drops below 1.2 nm only at **D = 7.55 nm** at the 8.75 nm gate floor and at
  **D = 7.70 nm** at the measured 8.8963 nm edge, i.e. **0.11 nm and 0.26 nm beyond the largest diameter anywhere in experiment 12** (7.4392 nm,
  itself produced in periodic contact). At the measured
  8.8963 nm edge the guaranteed bound is **1.4571 nm** against the 7.4392 nm diameter and **1.6055 nm** against the clean-4AKE 7.2908 nm; at the pessimistic
  end of the registered range (8.846 nm) it is **1.407** and **1.555 nm**; and at the **8.75 nm gate floor** it is **1.3108** and **1.4592 nm**. The bound
  falls to 1.2 nm only at an equilibrated edge of **8.6392 nm**, which is 1.3% below the gate floor and 2.9% below the measured edge, so **no run this
  experiment scores can be inside the warning band on the bound alone**. That is the whole reason for 9.00 over 8.60: at 8.60 the same arithmetic gave
  1.032 nm at the measured edge and 0.96 nm at the 8.40 nm floor, i.e. a design that relied on the live monitor to keep the 1.0 nm line rather than
  guaranteeing the 1.2 nm one. Beside the bound, and not to be confused with it, an **expected** clearance of **2.0345 nm** at the measured edge (1.8882 nm
  at the gate floor) follows from the largest effective extent any clean 4AKE replica actually reached along the tightest lattice direction (6.8618 nm = its
  mean edge minus its measured minimum clearance). The expected figure is measured but is **not** a bound: a protein that is free to re-orient can line up
  worse than experiment 12's ever did. The live monitor measures the real distance, so what it will see is the expected figure and the bound is the floor.
* *What that would have been on experiment 12's own conformations.* At the superseded 8.60 nm edge the independent review re-placed every production frame
  of experiment 12's six replicas, in its own orientation, in 12b's dodecahedron and computed the exact image clearance on about **12,000** frames: a
  **worst clearance of 1.70 nm**, **0 frames below 1.2 nm and 0 below 1.0 nm**, with 4AKE_r2 the worst case. **That measurement has not been repeated at
  9.00 nm**, and it is not in this repository's own code — `image_check.py` measures each frame in its own box and has no way to substitute another one, and
  the review's driver was a scratch script outside the repository. It is listed for the reviewer to redo. Nothing here depends on it: the 9.00 nm box is
  strictly larger than the 8.60 nm one at which those 12,000 frames already cleared 1.70 nm, so the figure can only improve, and the guaranteed bound above
  is what the design rests on. **The caveat was part of that measurement and still is**: experiment 12's three 1AKE conformations were produced *while* in
  periodic contact, so they are not a clean sample of what free apo 1AKE does in a large box, and the open-state half is 4AKE in its own box.
* *Why not 8.55 or 8.60 nm.* The bound against 7.4392 nm falls to 1.0 nm at an equilibrated edge of **8.4392 nm** and to 1.2 nm at **8.6392 nm**. The
  measured shrink of the 8.60 nm build (-1.493%) puts an 8.55 nm build at about **8.422 nm** equilibrated (derived, not measured), whose bound is about
  **0.983 nm** — under the 1.0 nm abort line. The 8.60 nm build itself was measured at 8.4716 nm, a bound of **1.032 nm**: above the abort line but inside
  the warning band, and only 0.03 nm above the line at which a replica would be stopped. **9.00 nm is the first candidate whose gate floor is itself above
  the 1.2 nm line** (8.75 - 7.4392 = 1.3108 nm). The first draft of this file said "no buildable box clears 1.2 nm against 7.4392 nm"; that was wrong as
  stated — it was true only of boxes at or below 8.60 nm built, and 9.00 nm clears it with 0.26 nm to spare at the gate floor.
* *What it costs.* 9.00 nm is 49,302 atoms against 42,639 at 8.60 nm (as hashed), 41,707 at 8.55 nm and 41,003 at 8.50 nm (see "Box history";
  `results/13-adk-1ake-largebox/phase1_build.json`). 15.6% more atoms than the 8.60 nm build is about 12% less speed under the atom-count model, i.e.
  **about $1.2 to $1.3** more on a run of about $10.50 to $11.90 (estimated, from the atom counts above and `cost_plan.py`'s linear model: the planning
  figure falls from 400.9 to 357.6 ns/day and the central cost rises from $10.46 to $11.70 at the 8.60 nm atom count, or to $11.92 with the dataset outputs'
  1% allowance included). That is the price of the two paragraphs above, and it is well
  inside the $15 cap.

**Box history.** Four candidate edges have been solvated with the same recipe, the same input file and the same build seed, and their atom counts and
volumes are on the record in `data/13-adk-1ake-largebox/systems/candidates.json` and `results/13-adk-1ake-largebox/phase1_build.json` (all measured):

| built edge | atoms | waters | Na / Cl | box volume | what became of it |
|---|---|---|---|---|---|
| 8.50 nm | 41,003 | 12,530 | 38 / 34 | 434.25 nm^3 | counted only |
| 8.55 nm | 41,707 (41,710 on a rebuild) | 12,764 | 39 / 35 | 441.96 nm^3 | counted only |
| 8.60 nm | 42,639 (42,642 on a rebuild) | 13,074 | 40 / 36 | 449.76 nm^3 | **built, hashed and equilibrated locally (8.4716 nm), then superseded on 2026-12-27 for clearance margin; never run** |
| **9.00 nm** | **49,302** | **15,291** | **46 / 42** | **515.48 nm^3** | **the system that would be run** |

**The system that would be run**, SHA-256 (`data/13-adk-1ake-largebox/systems/`): `systems.json` `d8dcfb100cb514df`, `candidates.json`
`534d6d45b9bd184b`, `1AKE_box.json` `e7b7e76329488d69`, `1AKE_solvated.pdb` `9dcff092000bd8f6`, `references.npz` `89de91f319aa25c3`, `start_ca.npz`
`ce060a9e8328ad38`. These five (all but `candidates.json`, which the runner and the scorer never read) are what `run.py freeze` records, and
`results/13-adk-1ake-largebox/stage1_files.sha256` carries them together with the SHA-256 of every file of this experiment, checkable with
`shasum -a 256 -c` from the repository root.

The superseded 8.60 nm system is kept at `data/13-adk-1ake-largebox/systems_8.60nm_superseded/` (git-ignored, with a one-line `NOTE.txt`). Its file hashes,
recorded here because they are the only remaining proof of what was built: `systems.json` `3fb7d40db044ce40`, `1AKE_box.json` `b41f33b171607827`,
`1AKE_solvated.pdb` `214ff2bd44f7f137`, `candidates.json` `7918259be9164e1b`, `start_ca.npz` `ce060a9e8328ad38`, `references.npz`
`89de91f319aa25c3` (the last two are byte-identical in the new build, because the crystal references and the start structure's Cα do not depend on the box).
**The rebuild is itself the evidence for the non-determinism this file warns about**: solvating at 8.60 nm again on the same day with the same seed gave
42,642 atoms where the hashed build gave 42,639, and 8.55 nm gave 41,710 where it had given 41,707. `Modeller.addSolvent` is not deterministic in its atom
count, which is why the system that is hashed is the system that is run and why nothing is rebuilt after the freeze.

## What is saved (the dataset)

**New on 2026-12-27, at the user's request: these frames are also meant to be a training dataset, so this run keeps far more per frame than
experiment 12 did.** `DATASET_SCHEMA.md` in this folder is the format — every file, its keys, dtypes, units, atom order and how to read it.
**All of it is output: no force, step, seed, thermostat, barostat or box changed**, which is what `physics_parity.py` proves by comparing the
serialised `System` and `Integrator` of the two runners byte for byte (**EQUAL**, with these writers in place).

| file | per | what it holds | size per replica |
|---|---|---|---|
| `seg_NNNN.dcd` | segment | protein positions, all 3,341 atoms, every 10 ps, with the frame's box | 0.28 GB |
| `seg_NNNN.tsv` | segment | the per-frame metrics (RMSD to both crystals, Rg, T, potential, volume) | under 1 MB |
| `extra_NNNN.npz` | segment | **protein velocities and forces** and both energies, every 10 ps | 0.56 GB |
| `full_NNNN.dcd` | segment | **full-system positions** (protein, water, ions), every 100 ps | 0.41 GB |
| `full_NNNN.npz` | segment | **full-system velocities and forces**, the same frames | 0.83 GB |
| `ckpt_NNNN.chk` | segment | **every** checkpoint: an exact restart state at every nanosecond | 0.61 GB (71 files of about 8.6 MB) |
| `system.xml`, `integrator.xml`, `protein_topology.pdb` | replica | the exact setup, serialised, so it can be rebuilt | about 12.5 MB |
| `frame0.pdb`, `log_equil.tsv`, `clearance.tsv`, `status.json` | replica | the start structure, the equilibration, the clearance trace, the hashes | under 3 MB |

**About 2.7 GB a replica and about 8.1 GB in all** (estimated, from the atom counts and the registered lengths; the checkpoint figure is
calibrated from experiment 12's measured tars at 0.166 to 0.182 KB an atom, and the serialised system was measured by the independent
reviewer; experiment 12's replicas were about 290 MB each, which is the protein-positions row alone). **How much of the 75 GB volume the AMI
leaves free has never been measured** — experiment 12's `bootstrap.log` has no `df` line — so the runner now **checks** it instead of assuming:
a free-space gate at the bench stage (`--min-free-gb`, default **25 GB**) aborts with exit **9** before the timed window and before anything is
written, and records what it saw in `bench.json` and after every upload in `summary.json`. 25 GB is about 1.5 times the **16.2 GB** peak
(three replica directories and three tars at once, estimated). The volume is not made bigger. Every per-segment file's SHA-256 goes into `status.json` beside the
protein DCD's, each tar's into `summary.json`, and S3 verifies the tar on upload.

**What is not saved, and what it would have cost** (the full list is in `DATASET_SCHEMA.md`): full-system positions at every 10 ps rather than
every 100 ps, about **4 GB more a replica** (estimated) — `--full-frame-ps 10` would do it and the decision is open until the freeze; solvent
velocities and forces between the 100 ps frames; and **anything beyond protein positions for experiment 12's three 4AKE replicas**, which ran
before any of this existed. **The merged set is therefore asymmetric as a dataset** — the three 1AKE replicas carry the extras and the three
4AKE ones do not — and re-running 4AKE with them would cost about $12 more (decision 3 of "Where it sits"), which was weighed and declined.

**Two cautions that belong on the data, not in a footnote.** Consecutive frames are **not independent samples**: three 70 ns trajectories at
10 ps spacing are three correlated walks, so a split has to be by replica or by time block and never by frame. And the velocities are the
integrator's **half-step** velocities (LFMiddle), so a kinetic energy computed from them is not the instantaneous one at the position frame;
that is also one of the two untested candidates for the +0.3% temperature offset disclosed above, and it is **not** claimed to be the cause.

**How this is checked, and where.** The writers are **fail-soft in production** — a failure is logged as `EXTRAS_FAILED seg N`, recorded in
`status.json` and `summary.json`, and the run goes on, so a dataset problem never costs this experiment its answer — and **fail-hard at the
bench stage**, where `extras_selftest` writes three production-like frames with the same functions on the real system, reads them back and
checks the shapes, the atom counts and finiteness; if that fails the run stops with `bench.json` carrying `extras_selftest: false` and the
reason, exit code 8, before one production hour. **The self-test advances the throwaway benchmark replica** (seed 1400, its own directory,
never scored) **by about 1,500 steps — 6 ps — before the timed window**, so that benchmark's 2 fs / 4 fs stability windows are not
bit-comparable with experiment 12's; every production replica is built and equilibrated from scratch and is untouched by it. Locally only the
I/O can honestly be tested, because **no OpenMM dynamics run on this machine**: `dataset_io_test.py` exercises the writers, their readers and
the free-space gate with synthetic arrays, a synthetic topology and a monkeypatched `shutil.disk_usage` (**12 of 12 checks passed**,
measured). **The instance's bench stage is the real test of this code path.**

## The run (what the script does; `md/run_explicit.py` is the specification and was tested on CPU)

* **Order**: `1AKE_r1, 1AKE_r2, 1AKE_r3`, one after another on one GPU, seeds 1401 / 1402 / 1403 (the barostat gets seed + 7, as in experiment 12).
* **Per replica**: minimise (tolerance 10 kJ/mol/nm), the 160 ps equilibration above, **the box gate**, then production in segments of 1 ns. A segment is a
  protein-only DCD of 100 frames (every 10 ps, positions as OpenMM keeps them, not centred), a text file with one line per frame (time, Cα RMSD to 4AKE and
  to 1AKE after superposition on all 214 Cα, Cα radius of gyration, temperature, potential energy, box volume) and a checkpoint. Restart reads
  `status.json`, keeps what it names and deletes the rest; an interrupted equilibration starts again. Spot is not supported (the account's Spot quota is
  0 vCPUs), so there is no checkpoint sync to S3. A replica stopped by the clearance monitor or the box
  gate is **not** resumed and **not** retried: its status says `FLAG_PBC` or `FLAG_BOX`, what it has is uploaded as `flagged_1AKE_rN.tar`, and **the whole
  run ends there — the replicas that have not started are abandoned and the machine switches itself off**. That is deliberate (a box that cannot hold this
  protein will not hold it in the next replica either, and the money is better not spent), but it means a flag at r1 leaves this experiment with one
  partial replica, which is reported as such and scores nothing that needs three.
* **The live clearance monitor** (new here, the reason this experiment exists): every **100 ps** and at the end of every segment, the exact shortest
  distance from a protein heavy atom to any periodic image of the protein, on the same position array that goes into the DCD, with the shift range derived
  from the frame's own triclinic box. It refuses to measure at all if two consecutive Cα atoms are more than 1.0 nm apart (wrapped positions would make the
  number a fiction). Under **1.2 nm** it logs a warning; under **1.0 nm** — the runner's own nonbonded cutoff — it writes `FLAG_PBC`, uploads the replica
  and switches the machine off. Experiment 12's three 1AKE replicas would have been stopped at 4.97 / 15.13 / 13.37 ns by this rule instead of each running
  70 ns. Every measurement goes to `clearance.tsv` and is uploaded per replica.
* **The box gate**, immediately after the equilibration of each replica and of the benchmark system: the equilibrated edge must be at least
  **`MIN_EDGE_NM` = 8.75 nm** (decided by the person running this, 2026-12-27), or production does not start (exit 7). It is deliberately a plain minimum
  edge, not an "edge minus diameter" rule, because the edge is what the design fixes and the diameter is a property of the trajectory. The arithmetic of
  8.75 nm is **8.75 - 7.2908 = 1.4592 nm** against the clean 4AKE maximum and **8.75 - 7.4392 = 1.3108 nm** against the contaminated 1AKE_r1 maximum, so
  **the floor itself guarantees the 1.2 nm clean line** against every diameter measured anywhere in experiment 12 — which the first draft's 8.40 nm floor
  did not (0.96 nm against 7.4392 nm). The floor sits **1.64% below the 8.8963 nm that was measured** — about eighteen times the 0.09%
  platform-to-platform difference that prediction carries (it is also many standard deviations of the 0.0045 nm NPT fluctuation, but the systematic margin
  is the one worth quoting) — so it trips only if something is badly wrong, and then it trips after one equilibration, for about **$0.15 to $0.30**. If it
  does trip on the benchmark replica, `bench.json` is still written and uploaded with the measured edge in it. **The gate, not the local prediction, is what
  makes the clearance claim true of the actual run**: whatever the instance's own NPT does, nothing that reaches production has an edge under 8.75 nm.
* **The benchmark gate, before any production**: the full equilibration of 1AKE, a timed 4 fs window of **60 s**, then 10 ps each at 2 fs, 4 fs, 4 fs, 2 fs
  from the same state (the order cancels linear drift). It writes `bench.json` about 6 to 8 minutes after launch and **stops the run, uploads its logs and
  switches the machine off** if any clause fails: (a) *stability* — the timed window's mean temperature within 310 +/- 5 K, the mean temperature at 4 fs
  within 3 K of that at 2 fs, the mean potential energy at 4 fs within the larger of 0.1% of the 2 fs value and four standard errors of the difference, and
  nothing non-finite; (b) *cost* — the **one formula** this experiment uses everywhere,
  `(210 / (timed_ns_per_day / 1.05) * 24 * (1 + extras_overhead) + 0.15) x 0.818019 + 0.15`, at or under the **$15** hard cap, with
  `extras_overhead` measured by the self-test above and not assumed; (c) *the dataset writers* — `extras_selftest` must have written and read back
  three production-like frames on this very system (exit 8 if not); and (d) *room on the disk* — at least `--min-free-gb` **25 GB** free where the run
  writes, against an estimated 16.2 GB peak, checked before anything is written (exit 9 if not, with the figure it saw in `bench.json`).
  Clauses (c) and (d) run **before** the timed window, so a failure there costs one equilibration and no production hour.
  **The timed window is divided by 1.05 before anything is projected from it**, because a gate window reads faster than production sustains: experiment 12 measured 534.7 against 508.34 ns/day for
  4AKE (+5.2%) and 859.6 against 829.54 for 1AKE (+3.6%), and `--gate-to-production` carries the larger of the two. The cap is reached at
  **282.7 ns/day of production**, i.e. a timed window under **296.9 ns/day** (the runner prints both, as `slowest_ns_per_day_that_passes` and
  `slowest_gate_reading_that_passes`; `cost_plan.py`'s `break_even_ns_per_day_at_budget` is the same 282.7 by the same arithmetic, at the same 1% extras
  allowance). The gate recomputes
  the whole projection from the speed it measures on the instance; every speed in "The cost plan" below is an estimate made before it runs.
* **Uploads**: a few-byte probe is written to the bucket and read back before anything starts (**if the instance's role cannot write, nothing is started**:
  it retries for 5 minutes, then exits 6). Each finished replica is one tar (about **2.7 GB**, estimated: the protein frames and metrics, the full-system frames, the velocity and force arrays,
  every checkpoint, the serialised system, the logs, the start structure and the status — see "What is saved (the dataset)"),
  uploaded with a SHA-256 that S3 verifies, read back with `head-object` and compared, before the next replica starts. Every key is under **`exp12/12b/`**;
  the 12 objects of experiment 12 under `exp12/` are never written to (the instance role's policy allows `exp12/*` and **no IAM call is made or permitted
  here**, which is why 12b borrows that bucket under a sub-prefix instead of getting its own). **Be exact about what prevents an overwrite**: the instance
  policy allows `PutObject` on all of `exp12/*`, experiment 12's own 12 objects included, so what keeps them safe is the three code guards — the runner's
  `--s3-prefix` check, `launch.sh`'s `PREFIX` check and `user_data.sh`'s own — and not the policy. Tightening the policy to `exp12/12b/*` would need an
  IAM write, which is neither wanted nor permitted here, so it was not done.
* **The machine**: us-east-1, one `g6.xlarge` On-Demand (one NVIDIA L4), 75 GB gp3 root volume with `DeleteOnTermination=true` (its free share
  after the AMI **has never been measured**, which is why the bench stage now checks it: `--min-free-gb` 25 GB, exit 9), the default VPC and its
  default security group (no inbound rule), a public IPv4 for the life of the instance only, no Elastic IP, no NAT gateway, IMDSv2 required,
  `InstanceInitiatedShutdownBehavior=terminate`. A **dead-man timer** is the first thing `user_data.sh` does (90 minutes); the runner re-arms it to
  **projected hours + 3 h** after the gate, *before* the first one is cancelled, checks that it took, and does not start production if it did not. The
  machine switches itself off on completion and on a fatal error, after trying to upload the replica in flight as `partial_1AKE_rN.tar`. `user_data.sh`
  also gives the runner **`--max-hours 19.0`**: the production hours the $15 cap buys at the all-in rate by the one cost formula below
  ((15 - 0.15) / 0.818019 - 0.15 = 18.00 h) plus one hour, so that a run which crawled after the gate passed stops before the next replica instead of
  spending the cap twice. **The dead-man timer is still the final backstop**; `--max-hours` is checked only between replicas.
  The image is the AWS Deep Learning Base OSS NVIDIA driver GPU AMI for Ubuntu 22.04, read from its SSM parameter at launch; today that resolves to
  **`ami-040726270aef8905a`** (parameter last modified **2026-12-22**, read read-only on 2026-12-27). **Experiment 12 did not record the AMI id it used**,
  which is why `launch.sh` now writes the id and that date into `aws/last_launch.json`. What pins the physics is not the AMI but the wheel:
  `openmm[cuda12]==8.6.1` with `numpy==2.4.6`, installed into a fresh venv on the instance and pinned in `env/requirements-md.txt`.
* `LAUNCH_CHECKLIST.md` in this folder is the ordered operating procedure (what to run, in what order, what each object in the bucket means, what the gate's
  go/no-go looks like, the teardown check, the download and hash check, and every S3 key this experiment can write).

## The start-frame gate (experiment 10, note 8), before any score

For every replica, **frame 0 of production** (the end of the equilibration; written as `frame0.pdb`): Cα RMSD to 4AKE and to 1AKE and the radius of
gyration, against the two crystals' (**7.1307 Å** apart on all 214 Cα, 7.2498 Å on the 204 left after trimming five residues at each end; Cα radius of
gyration **19.4566 Å** for 4AKE and **16.3727 Å** for 1AKE, re-derived from `systems/references.npz`, which is byte-identical to experiment 12's).
**G0 (*registered*, experiment 12's threshold unchanged): frame 0 is nearer its own crystal than the other one and within 2.0 Å of it.** A replica that fails
G0 stays in every table, labelled, and supports no stay-apart reading. No replica is dropped or re-run. The three 4AKE rows are experiment 12's and passed
there (own crystal 0.630, 0.663, 0.714 Å; the other crystal 7.15 to 7.17 Å). The local equilibration of the 9.00 nm build ended at **0.6712 Å** from the
1AKE crystal and 7.1022 Å from 4AKE, with a Cα radius of gyration of 16.4793 Å (measured, `phase1_local.json`; the superseded 8.60 nm build ended at
0.5981 Å and 7.1348 Å, so the box change moved frame 0 by 0.07 Å and both are far inside the 2.0 Å limit). That is what frame 0 of a production replica is
expected to look like; it is not one of them.

## Two layers of reporting, kept apart

**Layer A, physical.** Experiment 05's rule with its constants unchanged (`STAY_OWN` **0.90**, `STAY_GAP` **1.25**, `STAY_START` **0.5**, `STAY_TRIM` **5**
residues at each end), applied to **every horizon** below using the crystals as the starts: **C1**, in every replica at least 90% of its frames are nearer
(Cα RMSD, trimmed) its own crystal than the other; **C2**, the median RMSD between the two states' frames is at least 1.25 times the median between
replicas of one state and at least half the RMSD between the two crystals; **C3 is not available** (the frames do not come from the platform, so there is no
platform verdict) and is replaced by **R3 (*registered*, experiment 12's unchanged)**: every replica completed, mean temperature of production within
310 +/- 2 K, no non-finite value, box volume within 3% between 10 and 70 ns. Reported beside it, full length: the traces of RMSD to both crystals and Rg, so
that **an apo closed state relaxing toward the open one is shown as physics** (the 1AKE crystal is closed *by Ap5A*, which is not here) and is never
confused with a tokenizer failure.

**The registered clearance rule** (new here; experiment 12's image check was post-hoc and had no rule). Per replica and per window, on the **minimum
heavy-atom image clearance over ALL saved frames of that window** — not only the frames a frame choice hands the tokenizer:

```
>= 1.2 nm                  clean
>= 1.0 nm and < 1.2 nm     contact_warning   scored, and labelled wherever the number appears
<  1.0 nm (the cutoff)     incomplete        that window is not scored for Layer B, and is not a zero either
not measured               not_measured      which is also not a pass
```

A window in which **any** of the six replicas is `incomplete` gets no Layer B number at all, the replicas responsible are named in the result file, and a
prediction that needs that window is **not evaluable** with the reason given. `analysis.clearance_label` is the whole of the rule; `run.py clearance`
measures it on the three new replicas with `image_check.py` and takes the 4AKE half from experiment 12's stored `image_check.result.json` (its 1.2 nm
columns follow from its minima, because 4AKE never comes within 1.2 nm; where experiment 12's file cannot answer, the field says `incomplete` rather than
0).

**This rule is stricter than the description experiment 12 gave after the fact.** Experiment 12 called H10 "clean bar one frame of 60" because it looked at
the frames the tokenizer was given. Under the rule registered here, which looks at every saved frame of the window, experiment 12's own H10 would have been
**incomplete**: the window minima are **0.718 / 1.051 / 1.147 nm** for 1AKE_r1 / r2 / r3, so r1 is `incomplete` and r2 and r3 are `contact_warning`
(and B1 likewise). Applied to experiment 12's 66 replica-windows the rule gives 36 `clean`, 4 `contact_warning` and 26 `incomplete`, with H0.2 the only
horizon that stays clean for all six. **The two experiments' numbers are therefore not comparable at that point**: a window experiment 12 scored and
labelled "mixed" is a window 12b would not have scored at all.

**Layer B, Ensembits**, only for a horizon the clearance rule leaves scorable, and always printed beside Layer A's table: the checkpoint
`bioemu_cath_misato_lam10` (lambda = 10) at commit `99ce204`, as in experiments 05 to 12; the 11 measures of experiment 09 (`latent`, `flip`, `codeword` =
c0, `z_pool`, `jaccard`, `descriptor`, `angle`, `flip2`, `flip3`, `cw2`, `cw3`); P = 1, 5, 10 even, the farthest-point choice and the other frame choices of
experiment 05 **by their own names and definitions**, plus five random P = 10 sets with seeds 0 to 4; the same-state floor (three pairs per state), the
between-state distance, `pair_auc`, and the **held-out score over the 36 triples** with the repository's `adds` / `loses` / `reflects` verdict for `latent`
against `flip`. Frames reach the tokenizer as N, CA, C of the 214 residues of one chain; water and ions never reach it. Before anything is scored,
`run.py score` re-runs this code path on **experiment 05's implicit-solvent AdK frames** and refuses to score anything if it does not reproduce experiment
09's stored floors, held-out scores and AUCs at P1, P5, P10 and P10fps to within **1e-6** (it reproduced them at a difference of **0.0** in the stand-in
test below).

**The readings, registered here.** Experiment 12 fixed these ten after its freeze, because its wording admitted more than one; 12b registers them before,
with the same values. They are the readings the code uses.

1. **Frames of a horizon.** Frame *i* (0-based) of a replica's DCD is production time (*i* + 1) x 10 ps; `frame0.pdb` (t = 0) is not one of the 7,000 and is
   used for G0 only. H0.2 = frames 0..19 (10 to 200 ps), H10 = 0..999, H25 = 0..2499, H70 = 0..6999, B*k* = 1000(*k* - 1)..1000*k* - 1. A window's frame
   choices are made on that window's own frames by `multiframe.frame_choices`, whose P1 is the middle frame and whose `even` choices include the window's
   first and last frame. At H0.2 the P = 10 even choice is frames 0, 2, 4, 6, 8, 11, 13, 15, 17, 19, i.e. production times 10 to 200 ps, a mean gap of
   **21.1 ps** over a 190 ps span, against experiment 05's 0, 11, ..., 99 at 0 to 198 ps, **22.0 ps** over 198 ps: the two spacings agree to within a
   picosecond and the spacing is **not** a confound of prediction 5.
2. **Random P = 10 sets** are `R10z0..R10z4` (`backbone.choose_frames(n, 10, "random", seed)` with seeds 0 to 4). Experiment 05's own random choices
   (`R1s1..5`, `R5s1..5`, `R10s1..5`, seeds 1 to 5) and `P1d0..9` are computed too, by their own names, and are labelled as experiment 05's.
3. **G0** uses all 214 Cα (7.1307 Å, 19.4566 / 16.3727 Å are on all 214); **C1, C2 and the drift labels** use the trimmed Cα (5 residues at each end, so 204,
   RMSD between the crystals 7.2498 Å), as experiment 05's `stay_apart` does. The drift rule's "last 10 ns" is the last 1,000 frames of the window.
4. **R3's volume clause** is read as: the mean volume of 60 to 70 ns within 3% of the mean volume of 10 to 20 ns (a drift test, not a fluctuation test). The
   full range over mean is reported beside it and is not tested.
5. **Order of work.** The backbone arrays, the clearance measurement and Layer A (G0, C1, C2, R3, the drift labels) are computed first and handed to an
   independent recomputation **before** `freezedata`; no Ensembits score exists until the arrays and the code are frozen by their own hash. The Layer A
   numbers are therefore seen before that freeze; they are the registered physical gate, and Layer B's code does not depend on them.
6. **Prediction 5** reads the level-0 `flip` same-state floor at H0.2, P = 10 even, as `floors.flip.same_mean` (the mean of the six same-state pair floors,
   i.e. the average of the two states), against experiment 05's **0.471183800623053**.
7. **Prediction 6** reads "each state that holds at both" as: a state holds at a horizon when all three of its replicas are labelled `holds` there; for each
   state that holds at both H0.2 and H70, its level-0 `flip` same-state floor at P = 10 even (`same_mean_open` or `same_mean_closed`) at H70 is compared with
   H0.2. If no state holds at both, or either window is `incomplete`, the prediction is "not evaluable" and the floors are still shown.
8. **Prediction 7** reads the verdict as `multiframe.verdict` on the 36 per-triple gaps (`latent` minus `flip`, P = 10 even, H0.2): `adds` requires **every**
   per-triple gap above 0 **and** a mean of at least `MARGIN` = **0.05**; `loses` is the mirror; anything else is `reflects`.
9. **Prediction 8** reads "no trend" as: for a state whose three replicas hold in each of B1..B7, the seven block values of the level-0 `flip` same-state
   floor at P = 1 (mean of the three same-state pair floors of that block) have a Spearman rank correlation with the block number of absolute value below
   **0.786** (the 5% two-sided limit for seven points). A state that does not hold in every block, or a block the clearance rule makes `incomplete`, is
   shown, labelled, and does not score the prediction.
10. **Report and figures** (`report.py`, run after the scores) read only `physical.result.json`, `scores.result.json`, `clearance.result.json`,
    `traces_1ns.csv` and the stored implicit-solvent numbers of experiments 05 and 09; it is hashed at the launch freeze and again by `freezedata`.
    A change to it after either is printed by `run.py check` and is to be written down under "Changes after this was frozen" — it does not fail the
    check, because a report edit is not a change to a number's provenance, and experiment 12 made exactly that edit.

## Horizons (what a frame window is)

| name | production window | what it is for |
|---|---|---|
| **H0.2** | 0 to 0.2 ns (20 frames) | the **solvent effect**: matched in length to experiment 05's 0.2 ns |
| **H10**, **H25** | 0 to 10 ns, 0 to 25 ns | how the floor moves with the span the frames cover |
| **H70** | 0 to 70 ns | the **timescale effect**: with P = 10 the frames are about 7.8 ns apart |
| **B1..B7** | seven consecutive 10 ns blocks | stability of the P = 1 floor: a single frame per replica, the middle one of the block |

The frames of a window are chosen by `backbone.choose_frames` over that window's frames; P = 1 is the middle frame, not frame 0. The first 0.2 ns of
production contains the relaxation after the restraint is released; it is **kept** (as in experiments 05 and 12) and said so. `extract` additionally
refuses any replica whose mean production lattice edge falls outside the registered range **`BOX_PRODUCTION_NM` = (8.75, 9.00) nm** — the box is the thing
this experiment changed, so it is checked against the pre-registration and not merely recorded.

## The drift rule (pre-registered, so that nothing is decided after a number)

Per replica and per horizon: **holds** (C1 passes in that window: at least `STAY_OWN` = 0.90 of its frames nearer its own crystal), **crosses** (at least
0.90 of the frames of the window's last 10 ns, or of the whole window if shorter, are nearer the *other* crystal), **mixed** (anything else).

1. **Nothing is dropped, re-run, extended, restarted from another frame or replaced**, whatever the traces show. Six replicas enter every table at every
   horizon. The one exception is mechanical and is registered: a replica the clearance monitor flags under 1.0 nm **stops** and is not retried, because
   past that point it is measuring a protein interacting with its own image. If that happens, this experiment reports fewer than three 1AKE replicas, says
   so, and scores nothing that needs them.
2. A horizon at which any replica of a state does not **hold** is labelled "state not held at this horizon". Its Layer B numbers are still computed and
   shown where the clearance rule allows, but **no sentence reads them as the tokenizer's behaviour on two separate states**; they are labelled "mixed".
3. If the apo 1AKE replicas hold at H0.2 and H10 and cross by H70 **in a box whose clearance stayed above 1.0 nm throughout**, the report says "the closed
   apo state is not held beyond X ns in this model" and reads the tokenizer at the horizons where both states hold. That is a physical finding about AdK
   without its ligand — and it is the sentence experiment 12 had to withdraw, which is why the clearance condition is part of it here and not a footnote.
4. No ligand-bound 1AKE run is made here: Ap5A needs parameters and a bound state is a different question. It is named as the follow-up if 1AKE does not
   hold.

## Predictions (made before any frame of this experiment exists; the confidences are the lead's and are scored at the end, right and wrong)

**What a confidence means here.** It is the probability that the statement comes out **TRUE under the registered reading, given that the row is
evaluable**. A row can fail to be evaluable for two reasons: the clearance rule makes a window it needs `incomplete`, or fewer than three 1AKE replicas
exist because the monitor or the box gate stopped one. `p_evaluable` is a separate, equally pre-registered number for that. Both are in
`predictions_registered.json`, which `report.py` reads; it never takes a confidence from code.

**`p_evaluable` was raised on 2026-12-27 and no confidence was changed.** When the box went from 8.60 to 9.00 nm as built and the gate floor from 8.40 to
8.75 nm, the guaranteed image clearance of anything the gate admits went from 0.96 nm — inside the abort band — to **1.3108 nm**, above the clean line. A
clearance abort now needs a conformation **larger than any ever measured for this protein** (over 7.44 nm across, the largest being 1AKE_r1's 7.4392 nm,
itself produced in periodic contact). What is left in `p_evaluable` is instance or upload failure, so rows 1, 3a, 3b, 4, 5 and 7 went from 0.92–0.93 to
**0.96** and row 6, which needs all six replicas clean for the whole of H70, from 0.90 to **0.95**. Row 8 stays at **0.20 to 0.25**, because what limits it
is the new 1AKE holding in all seven of B1..B7 and not the clearance. **The confidences — the P(true | evaluable) figures — are untouched**: a bigger box
changes whether a row can be scored, not whether its statement is true once it is.

**These confidences are not blind.** Four rows (1, 2, 4, 6) have a half that is literally experiment 12's frames and cannot change, and three more (5, 7,
8) are informed by experiment 12's measured values at identical settings. The table says which, and `known_before_run` / `observed_in_exp12` say it in the
JSON. Row **2 is not re-predicted**: it is decided entirely by experiment 12's 4AKE half, was scored there at 80% and true, and is carried in the ledger
only so the merged table is complete.

| # | prediction (registered reading in brackets) | confidence | p(evaluable) | status |
|---|---|---|---|---|
| **1** | G0 passes for all six replicas of the merged set | **95%** | 0.96 | 4AKE half known true (0.630 to 0.714 Å); three new rows |
| **2** | all three 4AKE replicas are `holds` at H70 | *not re-predicted* | 1.00 | **settled in experiment 12** (0.96 to 1.00 of frames nearer the open crystal), scored there at 80% |
| **3a** | all three 1AKE replicas are `holds` at H70 in the larger box | **25%** | 0.96 | new |
| **3b** | at least one 1AKE replica `crosses` at H70 in the larger box | **50%** | 0.96 | new |
| **4** | at H0.2 all six are `holds` and C2 passes | **95%** | 0.96 | 4AKE half known; C2 recomputed on the merged pair |
| **5** | the level-0 `flip` same-state floor at H0.2, P = 10 even, averaged over both states, is below experiment 05's implicit 0.471183800623053 | **90%** | 0.96 | informed, not blind |
| **6** | that floor is higher at H70 than at H0.2 for each state held at both | **85%** | 0.95 (0.25 to 0.30 that the new 1AKE enters the comparison) | 4AKE half already true in experiment 12 (0.4019 to 0.4548) |
| **7** | at H0.2, P = 10 even, the held-out verdict of `latent` against `flip` over the 36 triples is `adds` | **85%** | 0.96 | informed: experiment 12 observed `adds`, +0.2125 |
| **8** | for a state `holds` in every block, the seven P = 1 block floors have a Spearman correlation with the block number of absolute value below 0.786 | **55%** | 0.20 to 0.25 | not evaluable in experiment 12 |

The reasons, written out so that they can be argued with:

* **Row 1, 95%.** Three of the six rows are experiment 12's and passed. The three new ones start from the same input file, the same chain and the same
   equilibration code, and the local run of that code on this very system ended 0.6712 Å from the 1AKE crystal — comfortably inside the 2.0 Å limit. The 5%
   is for a restrained equilibration in a bigger box behaving unlike the one that was measured. `p_evaluable` 0.96 is the chance that all three replicas
   produce their 70 segments (the pipeline needs them before it computes anything); in the 9.00 nm box a clearance flag needs a protein bigger than any
   ever measured, so what is left is an instance or upload failure.
* **Row 2.** Not re-predicted; see above.
* **Row 3a, 25%**, below experiment 12's 35%. Experiment 12's answer (false: two of three crossed) came from a box that was in contact with its own image from
   0.27 to 0.93 ns on and under the cutoff from 4.97 ns on, so it **cannot** be read as evidence about the model. It is, however, some evidence about how
   readily this system leaves the closed crystal at all: both replicas that crossed had done so by B2, early enough that the image contact at 5 to 15 ns
   cannot be the whole story, and the crystal is closed by a ligand that is not present. The published literature on ligand-free closed AdK in explicit
   solvent reports opening on the tens-to-hundreds of nanosecond scale; **that is not verified here** and no paper is cited for it, so it carries no weight
   beyond lowering the figure rather than raising it.
* **Row 3b, 50%**, up from experiment 12's 45%. Mirror of 3a, but not its complement: `holds`, `crosses` and `mixed` are three labels, and the state can end
   `mixed` in all three replicas (experiment 12's 1AKE_r2 was `mixed` at H70). If 3a is false, 3b can still be false. Writing them as complements would be
   the mistake; the three outcomes are not exhaustive in two rows, and a result in which 3a and 3b are both false is a real and informative outcome.
* **Row 4, 95%.** At 0.2 ns the protein has barely moved from a restrained equilibration (experiment 12: C2's between/within ratio 5.04 at H0.2) and the merged
   H0.2 clearance is certain to be clean (the start structure is 5.1925 nm across in an 8.90 nm box, a guaranteed 3.70 nm; even experiment 12's small box cleared 1.240 nm at
   H0.2). The 5% is for a C2 clause that depends on the new closed-state frames.
* **Row 5, 90%**, up from experiment 12's 70%, and **this one is informed, not blind**. `same_mean` is the average of three open-open and three
   closed-closed pair floors; the open pairs use only experiment 12's frames and reproduce its value exactly (0.40186915887850466, confirmed at a difference of 0.0 by the
   stand-in test). So the row is **false only if the new closed-state floor at H0.2, P = 10 even, is at least 0.5405** (derived:
   2 x 0.471183800623053 - 0.40186915887850466). Experiment 12's own closed floor at that window was 0.4393, and experiment 05's implicit closed-state floor
   was 0.497. A jump to 0.54 would be a surprise. The 10% is that surprise plus the change of box.
* **Row 6, 85%**, and the derivation is the reason. The 4AKE half is already decided: `same_mean_open` is computed from open-open pairs only, so at
   P = 10 even it is again 0.4019 at H0.2 and 0.4548 at H70, a rise — scored true in experiment 12 on these same frames, so this row is **informed, not
   blind**. The row is therefore **false only if** the new 1AKE **also** holds at both H0.2 and H70 (about **0.25 to 0.30**, close to row 3a, which is why
   that figure sits in the table beside `p_evaluable`) **and** its closed floor does **not** rise (about **0.35**). That is about **0.10** false, so about
   **0.90** true; it is **registered at 0.85** to leave room for failure modes not foreseen here. `p_evaluable` 0.95 is the chance that H70 is scorable at
   all, which needs every one of the six replicas above 1.0 nm for the whole 70 ns — guaranteed by the gate for the three new ones and measured for
   experiment 12's three, so what is left is again an instance or upload failure.
* **Row 7, 85%**, up from experiment 12's 75%. This is a repeat at identical settings of something experiment 12 measured: `adds`, mean gap +0.2125,
   every one of the 36 triples above 0, the smallest +0.1308, against a `MARGIN` of 0.05. Every triple mixes an open and a closed replica, so all 36 use new frames; the
   verdict is a sign-and-margin test and the margin was four times the threshold. Informed, not blind. The 15% is the new closed frames moving `flip` up or
   `latent` down enough to break the all-36 clause.
* **Row 8, 55%**, down from experiment 12's 60%, and **mostly a question of whether it can be scored at all**. `p_evaluable` is 0.20 to 0.25 and was **not**
   raised with the others: it needs a state whose three replicas are `holds` in **every** one of B1..B7, which is what limits it; the clearance half of the
   condition is no longer the binding one. 4AKE is known **not** to qualify (4AKE_r2 was
   `mixed` in B5 after an excursion to about 4 Å of the closed crystal around 49 ns), so only the new 1AKE can score it, which is close to row 3a again.
   The 55% is the conditional part: experiment 12's 4AKE series rose from 0.5981 (B1) to 0.6573 (B5) and fell back to 0.6215 (B7), a Spearman of **+0.68**
   against the 0.786 limit — consistent with flat, **not shown flat**, and uncomfortably close to the line.

**What follows if 3a and 3b are both false** (all three replicas `mixed`, or a mix of `mixed` and `holds` with none crossing): the three labels are not
exhaustive in two rows, so that outcome scores 3a false and 3b false without contradiction, and the report says "the closed state neither held nor crossed
at 70 ns" rather than choosing one. Nothing in the ledger is rewritten to cover it.

## What this cannot show

* Not a free energy and not a kinetics statement. Three replicas of 70 ns from **one** solvated start sample a local basin; they do not measure a rate of
  opening, a barrier or a population. "Stays closed for 70 ns" is not "is stable".
* One protein, the calibration one; one force field (ff14SB) and one water model (TIP3P); not CHARMM36m, not ATLAS's setup. One box shape.
* Apo only: AP5 and the crystal waters are removed, and the 1AKE crystal is closed *by* that ligand. A ligand-bound run is a different experiment.
* The mean kinetic temperature runs about **+0.3%** above target and the cause is not isolated (above). It is carried, not corrected, so that these frames
  can be merged with experiment 12's.
* **The box differs between the two states of the merged set** (8.09 nm for 4AKE, about 8.90 nm for 1AKE, so 10% wider and 1.33 times the volume) and the
  two halves come from two launches. Expected to be small, untested, not zero — and raising the box from 8.60 to 9.00 nm made it larger, not smaller.
* The clearance argument has two halves that must not be confused: a **bound** (`d - D`, guaranteed, 1.4571 nm at the measured edge against the largest
  diameter any replica reached, 1.3108 nm at the 8.75 nm gate floor) and an **expectation** (about 2.03 nm from the orientations experiment 12 sampled; the
  exact re-placement of its frames gave a worst case of 1.70 nm at the superseded 8.60 nm edge and has not been repeated at 9.00 nm). Only the live
  measurement is the fact.
* **The three 1AKE replicas are not fully independent draws.** Their seeds are consecutive (1401, 1402, 1403) and all three start from the same solvated
  coordinates; what decorrelates them is mainly three separate 160 ps restrained equilibrations and the thermostat's random stream, the scheme experiment
  12 used. Three replicas show that a result repeats under that scheme, not that it holds across independent preparations.
* No downstream task. Nothing here says whether a protein language model does better with these tokens.
* **The tokenizer is not being judged here.** AdK is the calibration protein; nothing in this experiment enters the four-protein blind macro of experiment
  09, its P = 10 reading or any median over proteins, and nothing here changes it.
* GPU runs are not bitwise reproducible, and `Modeller.addSolvent` is not deterministic in its atom count: the system that was hashed (49,302 atoms,
  `1AKE_solvated.pdb` SHA-256 `9dcff092000bd8f6...`) is the one that is run. Re-solvating at 8.60 nm on the same day with the same seed gave 42,642 atoms
  where the hashed 8.60 nm build had given 42,639 ("Box history"), which is that non-determinism measured rather than asserted.
* **What the guardrails do not cover, in two sentences.** Everything after the first S3 object has an automatic backstop — the box gate, the live clearance
  monitor, the benchmark gate, `--max-hours` and the dead-man timer — but the launch itself has none: between `run-instances` returning and `s3_probe.txt`
  appearing, nothing but a person watching can tell that an instance is running and spending, which is why `LAUNCH_CHECKLIST.md` puts a T+15 minute deadline
  and a `describe-instances` call on that one step. And a gate that fires stops the experiment rather than repairing it: a flagged replica is abandoned, the
  replicas after it never start, and what comes back is fewer than three replicas plus the reason, never a quietly shortened run.
* **Smaller operational residues, all bounded by the dead-man timer** (found by the review, not removed): `s3_put_verified` may retry one tar for up to two
  hours, so three systematic upload failures could outlast the three-hour timer margin and lose frames; a `RuntimeError` from the clearance monitor costs one
  retry from the last checkpoint and then ends the run at exit 4 with a partial tar; after a resume `clearance.tsv` can repeat a `t_ps` value; and
  `rearm_deadman`'s fallback can cancel the pending shutdown and then fail to arm the new one, leaving only the final `shutdown -h now`.
* **The gate's margin is a point estimate.** The gate divides its timed speed by `--gate-to-production` 1.05. Experiment 12 measured 1.0519 (4AKE) and
  1.0362 (1AKE). At 1.0519 the worst run the gate can still admit, one reading exactly 296.9 ns/day, costs about $15.03 and not $15.00; at a hypothetical 1.10 it
  would cost about $15.6. This matters only within about 5% of the break-even, and the expected gate reading (about 413) is about 39% above the 296.9 the
  gate needs — a thinner margin than the 8.60 nm build's, because the larger box is slower.

## The cost plan (estimates, labelled; `cost_plan.py`, `results/13-adk-1ake-largebox/phase1_cost.json`)

**Region, instance, purchase: us-east-1, g6.xlarge (one NVIDIA L4), On-Demand, $0.8048/h** (list price read 2026-12-26, not an invoice). Spot is
unavailable: the account's "All G and VT Spot Instance Requests" quota is 0 vCPUs.

**One rate and one formula, in `cost_plan.py` and in the runner.** The all-in rate is **$0.818019/h** = $0.8048 (instance) + $0.008219 (75 GB gp3, at
$0.08 per GB-month over 730 h) + $0.005 (one public IPv4). S3 is **not** in that rate: it is a flat **$0.15**, in both places or in neither, and it is in
both. The cost of a run is

```
cost = (210 / production_ns_per_day * 24 * (1 + extras_overhead) + 0.15 h) * $0.818019 + $0.15
```

where `extras_overhead` is the wall time the dataset writers cost: **1% is an allowance here, not a measurement**, and the gate replaces it with what its
own self-test measures on the instance (`bench.json`: `extras_overhead_fraction`, with the source it used named beside it). The flat S3 charge rose from
$0.05 to $0.15 when the dataset outputs took a replica's tar from about 290 MB to about 2.7 GB: about 8.1 GB for fourteen days at $0.023 per GB-month is
about $0.08 of storage plus requests, and the download is inside AWS's 100 GB a month of free egress (list prices, not an invoice).

where the 0.15 h is boot, the pip install, the gate, the three equilibrations and the uploads (experiment 12 measured 0.07 h of non-replica instance time
against its 16.06 h; 0.15 h is margin, and the runner raises it if the equilibration it measures says three of them would not fit). `md/run_explicit.py`
computes exactly this from the speed it measures, divided by `--gate-to-production`, which is why **one break-even exists: 282.7 ns/day of production, a
timed gate window of 296.9 ns/day.** The same rate applied to experiment 12's **measured** 16.06 instance-hours gives $13.29 against the $13.2 that
experiment recorded (its own S3 charge was smaller, because it stored 1.75 GB and not 7 GB) (itself an estimate from list prices; Cost Explorer had not posted the invoice when this was written).

**Three speed estimates exist, and none is measured on an L4 for this system:**

| estimate | ns/day | basis | how |
|---|---|---|---|
| A, atom-count model | **399.7** | production | linear in atom count through experiment 12's two *measured* L4 production speeds (508.34 at 37,202 atoms, 829.54 at 19,959), evaluated at 49,302; the same two points as a power law give 407.4, so the functional form matters by under 2%. It does not see that a wider box enlarges the PME grid |
| **B', the 8.60 nm local measurement scaled by atom count — the planning figure** | **357.6** | production | the **superseded 8.60 nm** system against experiment 12's own 1AKE system on this project's GPU (medians 68.55 and 141.84 ns/day, so 400.9 ns/day at 42,639 atoms), carried to 49,302 atoms with the exponent **-0.7865** of experiment 12's two measured L4 speeds. **The 9.00 nm system was never timed locally** (the local GPU runs were stopped so that the machine would not heat up), so this is one measurement plus one extrapolation, not a measurement of this system. The windows behind it were timed while other work was running on this machine (one-minute load averages 15 to 29), so a contended window reads slow and the figure is more likely pessimistic than optimistic |
| C, what the gate window should read | **412.6 (about 413)** | **gate window, not production** | experiment 12's *measured* gate speed of 534.7 ns/day at 37,202 atoms, scaled by the log-log slope -0.9205 of the two published L4 points experiment 12's own cost plan used. Divided by 1.05 it is **393.0 ns/day of production**; at experiment 12's measured 1.0519 for 4AKE, 392.2 |

**Estimate B', 357.6 ns/day of production, is the planning figure and the central row below** — $11.92 all-in — because an over-estimate of the hours is the
safe direction for a budget and the measurement behind it was taken under heavy load. Estimate C is what `LAUNCH_CHECKLIST.md` tells the operator to expect
from the gate; it is on the **gate-window basis**, which in experiment 12 read **3.6% to 5.2% above** the speed production sustained (534.7 against 508.34
ns/day for 4AKE, 859.6 against 829.54 for 1AKE), so a gate reading near 413 is a production speed near 393.

**The expected range is about $10.7 to $11.9**, by the one formula: $10.69 at estimate A's 399.7 ns/day, $10.87 at estimate C's production equivalent of
393.0, **$11.92 at the planning figure of 357.6**, and $14.83 if production runs 20% slower than that (286.1). Every row is an estimate; the gate replaces
all of them with a measurement about eight minutes after launch.

| scenario | ns/day | production hours | instance hours | all-in |
|---|---|---|---|---|
| central (estimate B') | 357.6 | 14.09 | 14.38 | **$11.92** |
| -10% | 321.8 | 15.66 | 15.97 | $13.21 |
| -20% | 286.1 | 17.62 | 17.94 | $14.83 |

**Hard cap $15**, and the break-even is **282.7 ns/day of production — one number, in `cost_plan.py` and in the runner alike** (as the timed gate window
reads it, 296.9 ns/day); below that the gate aborts after about $0.15 to $0.30 and the machine terminates. **The margin is thinner than it was at 8.60 nm**:
the -20% row is $14.83, $0.17 under the cap, and the break-even is only 21% below the planning figure instead of 31%. That is the cost of the clearance margin,
and the gate is what enforces it: **the gate recomputes everything from the speed it measures on the instance**, so these three rows are a budget, not a
prediction. A box that equilibrates larger than expected costs almost nothing extra (the atom count is fixed by the build; only the PME grid grows, under
$0.20 by the same model); a rebuild at a larger edge would add atoms, and +3% of edge is $11.26 by estimate A.

## Open decisions (the person running this)

1. **The box: 9.00 nm built. Decided by the person running this, 2026-12-27.** The first draft proposed 8.60 nm, which guaranteed 1.032 nm of image
   clearance at the measured equilibrated edge and 0.96 nm at its 8.40 nm gate floor: above the 1.0 nm abort line at the edge, under it at the floor, and
   inside the 1.2 nm warning band at both. The reason for 9.00 is margin — **1.4571 nm guaranteed at the measured 8.8963 nm edge and 1.3108 nm at the 8.75 nm
   floor**, so that even the largest heavy-atom diameter ever measured for this protein (7.4392 nm, 1AKE_r1 in experiment 12, and itself produced in
   periodic contact) stays above the clean line and well away from the abort line. It costs about **$1.2 to $1.3** more (central $11.70 against $10.46 at the same outputs, $11.92 with the dataset outputs) and
   **6,663** more atoms, and it is still well under the $15 cap. 8.50 and 8.55 nm were counted and rejected for the same reason as 8.60; nothing larger than
   9.00 nm was built, because 9.00 already clears the 1.2 nm line at the gate floor and more atoms are more money for no change in what can be claimed.
2. **`MIN_EDGE_NM` = 8.75 nm for the box gate. Decided by the person running this, 2026-12-27**, raised proportionally with the box from the first draft's
   8.40 nm. The arithmetic is in "The run": **1.4592 nm against 7.2908 and 1.3108 nm against 7.4392**, so the gate itself now guarantees the 1.2 nm clean
   line rather than relying on the live monitor to hold the 1.0 nm one. The floor sits 1.64% below the measured 8.8963 nm, about eighteen times the 0.09%
   platform-to-platform spread, so it should not trip on NPT noise; if it does trip, it trips after one equilibration for about $0.15 to $0.30. Raising it
   further would start risking an abort on noise for no gain; lowering it back toward 8.40 nm would make the guarantee weaker than the registered clearance
   rule the experiment is scored against.
3. **The window-level clearance rule** (*confirmed by the person running this, 2026-12-27*): `>= 1.2 nm` clean, `[1.0, 1.2)` `contact_warning` and scored, `< 1.0 nm` `incomplete` and not scored,
   taken over **all saved frames** of the window. This is deliberately stricter than experiment 12's after-the-fact reading, and it means experiment 12's
   H10 would not have been scored here. The alternative — applying the rule only to the frames the tokenizer is given — would have let experiment 12's H10
   through, and is not recommended.
4. **Seeds 1401, 1402, 1403** (*confirmed by the person running this, 2026-12-27*), documented and distinct from experiment 12's 1201-1203 and 1301-1303.
5. **Who may set `LAUNCH=yes`.** The person running this approved the launch in chat on 2026-12-27 on stated conditions, all met before this freeze (the 9.00 nm build passes parity, the independent geometry check passes, the projected all-in cost is under the $15 cap: $11.92 central, estimated). Only the lead's own launch step sets `LAUNCH=yes`; no other agent does, and `aws/launch.sh` without it is a dry run that launches nothing. The same applies to the one other EC2 write, `terminate-instances`, if the teardown check ever finds something.
6. **The all-in cap of $15** (*confirmed by the person running this, 2026-12-27*), with the gate's abort at 282.7 ns/day of production (a timed window of 296.9). Raising the cap to get past a failing gate is a change to this
   pre-registration and is to be written down, not done quietly.
7. **S3 clean-up.** The bucket `ensembits-md12-ceb64b8c` carries a lifecycle rule `expire-exp12`: `Expiration` **14 days**, filter prefix **`exp12/`**
   (read read-only on 2026-12-27). 12b's keys live **under** that prefix, so the rule covers them too. Experiment 12's 12 objects were written between
   **2026-12-26T22:25:40Z** and **2026-12-27T14:29:10Z** (1.75 GB in six replica tars plus six small files), so S3 will delete them of its own accord
   around **2027-01-10**, and 12b's objects about 14 days after they are written. **Until then this Mac holds the only other copy**; no agent deletes an S3
   object, and the off-Mac backup is the user's call.
8. **Re-running 4AKE in the same box** to remove the box-versus-state confound, for about $12 more (decision 3 of "Where it sits"). **Decided by the person
   running this, 2026-12-27: do not re-run 4AKE**; the one-sentence box-size and run disclosure stays, in "Where it sits", in "What this cannot show" and in
   `report.py`'s own limits section.
9. The thresholds inherited from experiment 12 and unchanged here: G0 2.0 Å, R3 (310 +/- 2 K, 3% volume drift), the 4 fs stability rule, `STAY_OWN` 0.90,
   `STAY_GAP` 1.25, `STAY_START` 0.5, `STAY_TRIM` 5, `MARGIN` 0.05, the Spearman limit 0.786. Changing any of them here would make the merged set
   incomparable with experiment 12's numbers.

## How it is run

Phase 1 (**done, no cost**), from the project directory:

```sh
../../.venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/build_systems.py            # the 9.00 nm system, hashed
../../.venvs/ensembits-eval/bin/python -I experiments/13-adk-1ake-largebox/geometry_check.py   # D and the bound, on experiment 12's 42,000 frames
../../.venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/local_benchmark.py equilibrate   # the 160 ps NPT edge; `speed` was NOT re-run at 9.00 nm
python3 -I experiments/13-adk-1ake-largebox/cost_plan.py                                       # the table above
../../.venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/physics_parity.py --systems data/13-adk-1ake-largebox/systems
../../.venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/clearance_monitor_test.py --frames 40
../../.venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/dataset_io_test.py    # the dataset writers, I/O only, no dynamics
../../.venvs/ensembits-eval/bin/python -I experiments/13-adk-1ake-largebox/standin_test.py --out <scratch dir>
BUCKET=... bash experiments/13-adk-1ake-largebox/aws/preflight.sh                              # read-only, ends with launch.sh's dry run
```

Phase 2 (**only after "Approved - launch"**), in this order, as `LAUNCH_CHECKLIST.md` sets out:

```sh
python3 -I experiments/13-adk-1ake-largebox/run.py freeze      # the README above its "Changes" heading, the code, and the five system files
python3 -I experiments/13-adk-1ake-largebox/run.py check       # must print that the frozen part and every recorded hash are intact
BUCKET=... INSTANCE_PROFILE=... bash experiments/13-adk-1ake-largebox/aws/preflight.sh
BUCKET=... INSTANCE_PROFILE=... LAUNCH=yes bash experiments/13-adk-1ake-largebox/aws/launch.sh
# watch s3://.../exp12/12b/ for s3_probe.txt, bench.json, the three tars and the clearance TSVs
bash experiments/13-adk-1ake-largebox/aws/teardown_check.sh    # must print CLEAN: 0 instances, 0 volumes, 0 elastic IPs, 0 NAT gateways
# download the tars and check their SHA-256 against summary.json, then:
../../.venvs/ensembits-eval/bin/python -I experiments/13-adk-1ake-largebox/run.py extract
../../.venvs/ensembits-eval/bin/python -I experiments/13-adk-1ake-largebox/run.py clearance --verify
../../.venvs/ensembits-eval/bin/python -I experiments/13-adk-1ake-largebox/run.py physical
#   -> independent recomputation of the arrays and Layer A here, before the next line
../../.venvs/ensembits-eval/bin/python -I experiments/13-adk-1ake-largebox/run.py freezedata
../../.venvs/ensembits-eval/bin/python -I experiments/13-adk-1ake-largebox/run.py score
../../.venvs/ensembits-eval/bin/python -I experiments/13-adk-1ake-largebox/run.py report
```

**The code that produces every number is written before the frames exist** — experiment 12 wrote its scoring code after them — and it is reviewed and
diffed against experiment 12's before the launch. Two freezes, not one, and they cover different things.

**`run.py freeze`, before the launch, and stricter than experiment 12's: code and system hashes are recorded at launch, not only the README's.**
`preregistered.json` holds the SHA-256 of **this README above its "Changes after this was frozen" heading**, of ten code and format files and of the five files of
the built system (`systems.json`, `1AKE_box.json`, `1AKE_solvated.pdb`, `references.npz`, `start_ca.npz` — the system is hashed because
`Modeller.addSolvent` is not deterministic and the box is what this experiment changed). The ten files are read in two classes, and `run.py check`
prints the status of every one:

* **number-producing** — `analysis.py`, `run.py`, `image_check.py`, `predictions_registered.json`, and the five system files. A change here makes `check`
  exit non-zero and `score` refuse, because it would change a number this experiment reports or the ledger it is scored against.
* **documented only** — `report.py`, `md/run_explicit.py`, `aws/launch.sh`, `aws/user_data.sh`, `DATASET_SCHEMA.md`, `dataset_io_test.py`. A change is printed as `CHANGED since freeze: document it
  under 'Changes after this was frozen'` and does not by itself fail `check`. Experiment 12 learned that editing the report after a freeze is routine (it
  did exactly that, and had to say so), and by scoring time the runner and the launch scripts are history; what matters is that the change is written down.

**`run.py freezedata`, after `extract`,** records the SHA-256 of `frames_backbone.npz`, `extract_report.json`, `analysis.py`, `run.py`, `report.py` and
`image_check.py`: the data and the code again, now with the frames in hand, and **`run.py score` refuses to score if any of those files has changed since**.
So the code cannot be edited between the data freeze and a score, and — new here — the code that was launched with is the code that was pre-registered. What
neither hash can do is prove the code was *written* before the launch; the evidence for that is outside the hash: this README, the diffs in
`results/13-adk-1ake-largebox/`, and the stand-in run below, all dated before any instance.

`md/run_explicit.py`, `build_systems.py` and `physics_parity.py` import `openmm` (and `pdbfixer`); `PROJECT.toml` declares them and `env/requirements-md.txt`
pins them; they run in the platform's `.venvs/openmm` locally and in a venv built on the instance, never in `.venvs/ensembits-eval`. The frames are not a
platform ensemble, so every result carries `ensembles = []` and says why in `no_frames_because`.

## Review before the freeze

**What changed after the review, and what was re-checked.** The independent review below was done on the **8.60 nm** draft. On 2026-12-27, after it, the
person running this approved the launch with one change: the box to **9.00 nm built** and the gate floor to **8.75 nm**. Everything that depends on the box
was then redone from the new system, in this order: the system was **rebuilt** (49,302 atoms; the 8.60 nm one moved to
`data/13-adk-1ake-largebox/systems_8.60nm_superseded/` with its hashes recorded under "Box history"), **equilibrated locally** for the full 160 ps
(8.8963 nm, measured), the **geometry table** recomputed over all 42,000 of experiment 12's frames with the new candidate edges (the 360-frame exact
all-pairs diameter check re-ran and agreed to 1e-9 nm), the **cost plan** recomputed, **physics parity** re-run on the new system (**EQUAL**; the `System`
XML hash changes with the system, the `Integrator` XML hash does not), the box numbers propagated into `run.py`, `md/run_explicit.py`, `analysis.py`,
`report.py`, `aws/launch.sh`, `LAUNCH_CHECKLIST.md` and `predictions_registered.json`, the **CPU tests that touch the box** re-run on the new system, and
the two diff files and `results/13-adk-1ake-largebox/stage1_files.sha256` regenerated last. `p_evaluable` was raised and **no confidence was changed**.

**The dataset outputs came after all of this** (2026-12-27, at the user's request): `md/run_explicit.py` now keeps every checkpoint and writes
full-system positions, full-system velocities and forces, the protein's velocities and forces, and the serialised system; `cost_plan.py` carries a 1%
wall-time allowance for them and a $0.15 flat S3 charge instead of $0.05; `DATASET_SCHEMA.md` and `dataset_io_test.py` are new. **It is output only** and
`physics_parity.py` was re-run with the writers in place and is still **EQUAL** with the same two XML hashes. Nothing about the box, the gates, the
clearance rule, the predictions or the scoring changed with it. See "What is saved (the dataset)".

**Five checks were redone or added on the 9.00 nm system itself** and are the only local runs of it: `dataset_io_test.py` (**12 of 12**, I/O only, no
dynamics), `physics_parity.py` (**EQUAL**),
`clearance_monitor_test.py --frames 40` (exact agreement, both verdicts fire), one **normal two-segment CPU `produce` run** (exit 0, box gate 8.8712 nm
against 8.75, clearance 3.71 to 3.74 nm, no warnings) and the **bench-stage box-gate failure** at a 9.5 nm floor (exit 7, `bench.json` written with the
measured 8.870 nm edge and `stopped_at: box_gate`).

**Four things were not redone, and are named rather than implied.** (a) The **nine local timing windows**: the 9.00 nm system was never timed locally, so the
planning speed is the 8.60 nm measurement scaled by atom count, "estimate B'". (b) The **exact re-placement** of experiment 12's frames in the new box: the
review's driver lives outside this repository and `image_check.py` cannot substitute a box, so it is left for the reviewer, and nothing here depends on it,
since a strictly larger box can only improve the 1.70 nm it measured at 8.60 nm. (c) The **full stand-in scoring run**, because the only scoring-code change
was the registered production box range and wording. (d) **Every other CPU test of the runner** — the crash and resume, the retry, the upload that fails
once, the `FLAG_PBC` paths, the `produce`-stage box gate, the budget gate at $15 and at $0.50, the dead-man re-arm, and the parser and `launch.sh`
refusals — which were last run on the superseded 8.60 nm system or on experiment 12's small one, and whose code paths changed only in constants and wording
(`results/13-adk-1ake-largebox/runner_diff_vs_exp12.txt` is the evidence, hunk by hunk). The reason for (a) and (d) is **the user's standing order of
2026-12-27: OpenMM dynamics run on AWS, not on this Mac.** What that leaves is plain: **the instance's own bench stage is the first real run of the 9.00 nm
system** — its equilibration, its box gate, `bench.json` and the five-minute speed gate — and that is cheap to fail, about $0.15 to $0.30, with
`LAUNCH_CHECKLIST.md` section 6 listing exactly which objects appear in the bucket after each way it can stop.

Two errors the rebuild exposed are corrected above: `cost_plan.py` had been comparing a *mean* equilibrated edge against a *final-frame* one (the
like-for-like 1AKE reference is 6.5464 nm, not 6.5466), and the claim that "no buildable box clears 1.2 nm against 7.4392 nm" was true only of boxes at or
below 8.60 nm built.

The review itself was done before the 8.60 nm draft was written, by agents working on their own files, on this Mac and with read-only AWS calls (**nothing
was launched**):

* **The runner.** CPU tests at tiny lengths of: a normal two-segment run on both the large-box system and experiment 12's small one; a crash after one
  segment and the resume; a retry inside one invocation; an upload that fails once and is retried; a box-gate failure (exit 7, `FLAG_BOX`, no production); a
  `FLAG_PBC` mid-segment with the unfinished segment's frames kept in the flagged tar; a box-gate failure **at the benchmark stage**, which writes and
  uploads `bench.json` with the measured edge before stopping (exit 7, no `flagged_*.tar`, since no replica had started); the gate passing and re-arming the
  dead-man timer; the gate failing
  at a $0.50 budget (exit 3, nothing produced); a dead-man timer that cannot be armed (production not started); `--terminate-on-exit` without a bucket, and
  an `--s3-prefix` of `exp12` or `exp12/other`, all refused by the parser; `PREFIX=exp12` refused by `launch.sh` before anything is uploaded; and an S3 write
  probe against a bucket it cannot write (exit 6, "nothing was started"). `LAUNCH_CHECKLIST.md` section 11 lists them with the commands.
* **Physics parity.** `physics_parity.py` on the final system: the serialised `System` and `Integrator` XML of experiment 12's runner and of this one are
  byte-identical, and so are the atom, constraint, degree-of-freedom and force lists. **PHYSICS PARITY: EQUAL** (`results/13-adk-1ake-largebox/physics_parity.txt`).
* **The scoring pipeline, on a stand-in.** `standin_test.py` built a stand-in 12b dataset out of experiment 12's own six replicas (symlinks, removed again)
  and ran `extract`, `clearance`, `physical`, `freezedata`, `score` and `report` against it in a scratch directory. Layer A reproduced experiment 12's
  stored result over **729** compared keys and Layer B over **49,292**, both with a largest difference of **0.0**; the reproduction gate against experiment
  09's stored AdK numbers also read 0.0 at P1, P5, P10 and P10fps. The registered clearance rule applied to experiment 12's stored minima gave **36 clean,
  4 contact_warning, 26 incomplete** over the 66 replica-windows with **0** label disagreeing with the rule, and with the gate on, H0.2 was the only horizon
  Layer B kept.
* **The clearance monitor.** `clearance_monitor_test.py` held the runner's own `image_clearance()` against `image_check.py`'s independent mdtraj/k-d-tree
  measurement on frames of each of experiment 12's three 1AKE replicas, plus an unpruned search over all 124 shifts on a subset, and exercised the warn and
  abort thresholds on a shrunken real box. **Exact agreement** (0.00e+00 nm on both the 26-shift and the 124-shift reference), at 200 frames per replica when
  it was first run and at 60 per replica when it was re-run after the review's changes; the warn (1.2 nm) and abort (1.0 nm) verdicts both fire on a box
  shrunk on purpose, and one call costs a median 13.4 ms on this machine, about 0.08% of production wall time at a 100 ps interval.
* **AWS, read-only.** `preflight.sh`, ending in `launch.sh`'s dry run, passes against the live account: bucket in us-east-1, `exp12/12b/` empty, experiment
  12's 12 objects present (1,753,489,307 bytes), On-Demand G and VT quota 8 vCPUs, AMI `ami-040726270aef8905a` (SSM parameter last modified 2026-12-22),
  `CLEAN: 0 instances, 0 volumes, 0 elastic IPs, 0 NAT gateways` in us-east-1 / us-east-2 / us-west-2, the box edge re-read from the box file, and
  AWS validating the launch request — with the instance profile attached — without launching. `PREFLIGHT OK`, re-run after the review's changes and
  again after the 9.00 nm rebuild (2026-12-27, SSO live): built box edge re-read as **9.0000 nm**, bundle 3.9 MB, `exp12/12b/` still empty,
  experiment 12's 12 objects still 1,753,489,307 bytes, and all three regions still `CLEAN`.

**The independent review (Opus 5.0), before the freeze.** One agent reviewed this pre-registration and `analysis.py`, `run.py`, `report.py`,
`image_check.py`, `md/run_explicit.py` and the `aws/` scripts, and re-derived the claims with code of its own rather than reading the ones here. What it
re-derived: **settings parity**, by serialising both runners' `System` and `Integrator` on two different solvated systems and comparing the XML hashes;
**the built system**, from `systems.json` against the PDB file; **the largest heavy-atom diameter** over all 42,000 of experiment 12's production frames
(convex hull, independently coded); **the exact image clearance** on 360 frames (60 per replica) by brute force with a k-d tree over all 124 lattice shifts of
-2..2 (62 enumerated, since a shift and its negative give the same distance), against this experiment's own monitor — agreeing to **4.4e-16 nm**, i.e. to
floating-point rounding — and the `d - D` bound tested numerically and holding on every one of them; **the clearance that 12b's box would have given** experiment 12's own conformations (the measurement quoted under "What that buys");
**the cost table**, recomputed from the measured speeds and list prices; **S3 containment**, with a live read-only listing of the bucket and of the
`exp12/12b/` prefix; and **the scorer's boundaries** together with the freeze and check behaviour, in a copy of this folder.

It found **no blocker** and **16 items**. Their disposition, with the change each one produced:

| # | what it found | disposition |
|---|---|---|
| 1, 2 | the two diff files in `results/` were older than the code they diff | **applied**: both regenerated after every other edit, and the hunk index in `LAUNCH_CHECKLIST.md` matches the new diff |
| 3 | a box-gate failure *at the benchmark stage* left no `bench.json`, so the measured edge would not have been uploaded | **applied**: `bench()` writes and uploads `bench.json` (with `box_gate.passes = false` and the edge) before the run stops, and the checklist says exactly what exists after each failure mode |
| 4 | the checklist still said `run.py` was the template scaffold | **applied**: the sentence is gone; `run.py freeze` works and is tested |
| 5 | "the same local method reproduced experiment 12's edges to within 0.06%" compared a mean to a final frame | **applied**: the like-for-like figure (mean of the last 20 ps against mean of the last 20 ps) is about **0.09%**, and the "9 standard deviations" margin of the box gate is restated as the **0.85%** systematic margin |
| 6 | two different planning speeds were each called the planning figure (400.9 and 472) | **applied**: one planning basis on the production basis, the gate-window figure labelled as such. At 49,302 atoms the same three estimates are 357.6 (B', planning, $11.92), 399.7 (A) and 412.6 on the gate basis, i.e. 393.0 production-equivalent |
| 7 | the gate projected hours and cost from a gate-window speed, which reads high | **applied**: `--gate-to-production` (1.05, from experiment 12's measured 1.052 and 1.036) divides the gate's own speed first, and one formula and one break-even now exist in the runner, `cost_plan.py`, this README and the checklist |
| 8 | after a failed `launch.sh` an instance can exist with nothing recorded, and nothing watches the gap between launch and the first S3 object | **applied**: the checklist adds `describe-instances` after any non-zero exit, a T+15 minute deadline on `s3_probe.txt`, and says this is the only money path with no automatic backstop. A client token was considered and **not** added |
| 9 | experiment 12's AMI id was never recorded | **applied**: `launch.sh` writes `aws/last_launch.json` with the AMI id and the SSM parameter's `LastModifiedDate` and prints them; the README says what pins the physics instead |
| 10 | the clearance claim read more strongly than the bound supports | **applied**: the claim was restated as "guaranteed at least 1.0 nm at the measured 8.47 nm edge (1.032 nm), 0.96 nm at the 8.40 nm gate floor", with the review's own exact measurement and its caveat beside it. **The 9.00 nm rebuild then made the claim stronger by making the box bigger**: 1.4571 nm at the measured 8.8963 nm edge, 1.3108 nm at the 8.75 nm floor |
| 11 | two all-in rates ($0.818 and $0.8213) and two break-evens (278.1 and 285.6) | **applied**: one rate, $0.818019/h, with S3 as a flat charge in both places (raised from $0.05 to $0.15 when the dataset outputs took a tar to about 2.7 GB); the runner's `--extras-usd-per-hour` default corrected from 0.0165 to 0.013219; `phase1_cost.json` recomputed from unchanged measured inputs |
| 12 | `env/requirements-md.txt` named experiment 12 only | **applied**: it names both experiments; the pins are unchanged, on purpose |
| 13 | 42,006 frames (it is 42,000); the dry run did not validate the instance profile; `watch` is not on every machine | **applied**: the count corrected, `preflight.sh` passes `INSTANCE_PROFILE` into the dry run, and the checklist uses a portable `while` loop. A fourth sub-item needed no change |
| 14 | the instance policy allows `PutObject` on all of `exp12/*`, experiment 12's objects included | **applied**: said plainly under "Uploads" — the three code guards are what prevent an overwrite, not the policy, and tightening it would need an IAM write, which was not done |
| 15 | operational notes: a clearance or box flag abandons the replicas that have not run; the runner had no wall-clock bound of its own | **applied in part**: "What happens if" says the flag abandons the rest, and `user_data.sh` passes `--max-hours 19.0` (the hours the cap buys, plus one), with the dead-man timer still the final backstop. The remaining notes of this item were taken as notes |
| 16 | the "150 mM" parity was asserted, not measured | **applied**: the realised salt is recomputed here from the three solvated PDB files and quoted per water and per box volume |

Two further changes came out of the same review round: `run.py freeze` now records code and system hashes (it had recorded only the README's, which is what
experiment 12 did), and `load_arrays`'s docstring no longer claims both halves of the merge are hash-checked in that function — experiment 12's half is, and
this experiment's own arrays are checked by `check_data`, which `score` calls and `physical` does not.

The review's scripts and their output were kept in a scratch directory outside the repository and are not durable; everything above is reproducible from the
method stated here, and the numbers it confirmed are the ones in `results/13-adk-1ake-largebox/`.

## What it found

Nothing: no instance has run, no trajectory exists.

## Changes after this was frozen

Everything above this heading is the pre-registration, frozen at **2026-12-28T00:25:51Z** (`preregistered.json`). Nothing above has been edited
since, and `run.py check` confirms it. Where a number below supersedes one above, it says so; the frozen text is left as it was written.

### 2026-12-28 — attempt 1: the free-space gate fired, and the volume is now 150 GB

**1. What ran, and what it cost (measured).** One `g6.xlarge` was launched at **2026-12-28T00:26:09Z**. `launch.sh` tried the default subnets in
order; **us-east-1b had no capacity**, so it took the next one and the instance ran in **us-east-1d**. The S3 write probe succeeded at
**00:27:21Z**, the benchmark replica was built at 00:27:25Z, its 160 ps equilibration finished at **00:28:09Z**, the box gate passed, and the
**free-space gate stopped the run at 00:28:10Z with exit 9**. The instance was terminated. The bill is about **$0.07** (estimated, from the
list-price rate over about two minutes of instance time plus the S3 requests; not an invoice). The five objects the attempt wrote are kept at
`results/13-adk-1ake-largebox/attempt1_disk_gate/`, SHA-256:

| file | SHA-256 |
|---|---|
| `bench.json` | `f16c3b019e46e65c8956b7f2aac1b96b46d76d95684ff7a5db01da96b253e25e` |
| `summary.json` | `24733a7ec7596fbd459503fb7343a18996d93d7e0d7f7bf94e70f25c60fa44ad` |
| `run.log` | `3c0a530a7e7677a4f830cfb0e4fa6f72f1e14db167153b950581e6189bee0c56` |
| `bootstrap.log` | `f2bba7924cda6e8e9768fc6ac1fc976b7581d0b643fc55d7fb961a13228d2857` |
| `s3_probe.txt` | `4a49ffef5cf2f76723c0c171a7d2c6c0df0c91cfd7a63fb5bfd2eaf59c8e993f` |

**2. The free space, measured for the first time (measured).** **22.77 GB free of the 75 GB volume**, so the AMI occupies about **52 GB** —
the figure "What is saved (the dataset)" says had never been measured. The gate's own threshold (`--min-free-gb` **25 GB**) and the **16.2 GB**
peak estimate it is held against are **unchanged**: the estimate was right and the volume was wrong. The gate did exactly what it was added to
do, two minutes in and before any production hour; this is the first time either new exit code has fired on hardware.

**3. The fix, and what moves with it.** The root volume becomes **150 GB** (about 98 GB free). `aws/launch.sh` now asks for
`VolumeSize=150`; nothing else about the machine changes. gp3 at 150 GB is $0.016438/h, so the all-in hourly rate goes from **$0.818019 to
$0.826238** and `--extras-usd-per-hour` from 0.013219 to **0.021438**. **The cost-plan section above keeps the 75 GB numbers; this table
supersedes them** (every row estimated, by the one formula above with the new rate; `results/13-adk-1ake-largebox/phase1_cost.json` is
recomputed):

| | frozen above (75 GB) | now (150 GB) |
|---|---|---|
| all-in hourly rate | $0.818019 | **$0.826238** |
| central, estimate B′ 357.6 ns/day | $11.92 | **$12.04** |
| −10 %, 321.8 ns/day | $13.21 | **$13.34** |
| −20 %, 286.1 ns/day | $14.83 | **$14.98** |
| estimate A, 399.7 ns/day | $10.69 | **$10.80** |
| estimate C production-equivalent, 393.0 ns/day | $10.87 | **$10.98** |
| break-even (production) | 282.7 ns/day | **285.6 ns/day** |
| break-even (as the gate window reads it) | 296.9 ns/day | **299.9 ns/day** |
| `--max-hours` | 19.0 h | **18.8 h** |
| dead-man timer at the central speed | 17.38 h | 17.38 h (projected hours + 3 h, unchanged in form) |

**The $15 cap is unchanged and is not raised.** The margin is now thin at the bottom of the table: the −20 % row is **$14.98**, two cents
under the cap. That is consistent rather than alarming — −20 % of the planning speed is 286.1 ns/day and the gate aborts below 285.6 — but it
means the scenario table's worst row now sits essentially *at* the break-even, and anything slower is refused by the gate before production
rather than discovered in the bill.

**4. The box, checked on hardware for the first time (measured).** On the L4, CUDA mixed precision: the 160 ps equilibration took **44.4 s**
and gave an equilibrated edge of **8.8943 nm**, against **8.8963 nm** predicted from this project's own Mac — a difference of **−0.022 %**,
four times smaller than the 0.09 % platform-to-platform figure the frozen text carries. The box gate passed against 8.75 nm. Frame 0 was
**0.6098 Å** from the 1AKE crystal and 7.2809 Å from 4AKE, with a Cα radius of gyration of **16.3417 Å** — inside G0's 2.0 Å limit, and close
to the 0.6712 Å the local run gave. Its measured image clearance was **3.9207 nm** at a 5.2168 nm diameter. So the one prediction this
experiment's design rests on has now been confirmed by the machine that will run it.

**5. What has still never run on hardware.** The **dataset writers' self-test** (`extras_selftest`) and the **timed speed window** — both come
after the free-space gate, so neither ran. Every speed and every cost above is still an estimate; `dataset_io_test.py` remains I/O only
(**12 of 12** locally). Attempt 2's bench stage is still the first real test of both.

**6. S3.** `exp12/12b/` now holds exactly six keys from attempt 1 — `bundle.tar`, `s3_probe.txt`, `bench.json`, `bootstrap.log`, `run.log`,
`summary.json`. **Attempt 2 overwrites every one of them**, attempt 1's copies are in `results/` (above), and **no S3 object is deleted**:
`aws/preflight.sh` now accepts exactly that set by name and refuses any other key under the prefix. No guard in `launch.sh`, `user_data.sh` or
the runner requires an empty prefix, so nothing had to be weakened to allow a second attempt. The `exp12/` prefix as a whole now lists **18
objects, 1,757,619,199 bytes** (experiment 12's 12, plus attempt 1's six) where the frozen text above records 12 and 1,753,489,307 — both
were right when they were written. The bucket's 14-day `expire-exp12` lifecycle rule covers the new keys too.

**8. The 150 GB volume is validated, not assumed (measured, read-only).** `aws/preflight.sh` ends in `launch.sh`'s dry run, and AWS checks the
block device mapping **before** it short-circuits on the DryRun flag. Asked for the same instance with a 10 GB volume it answers
`InvalidBlockDeviceMapping: Volume of size 10GB is smaller than snapshot 'snap-025ae125b321879f4', expect size >= 75GB`; asked for 150 GB it
answers `DryRunOperation: Request would have succeeded`. So the dry run that `PREFLIGHT OK` depends on really did accept this volume size.

**7. Documented-only files changed since the freeze**, as `run.py check` prints them (none of them produces a number this experiment reports):
`aws/launch.sh` (the 150 GB volume, `--max-hours` 18.8, the comments), `md/run_explicit.py` (the `--extras-usd-per-hour` default and the help
and comments that quoted the old rate and the 75 GB volume), and `DATASET_SCHEMA.md` (the volume sentence). `report.py`, `aws/user_data.sh`,
`dataset_io_test.py` and the four number-producing files are **unchanged**. `aws/preflight.sh`, `cost_plan.py`, `physics_parity.py` and
`LAUNCH_CHECKLIST.md` are not in the freeze set and also changed, as recorded above.

### 2026-12-28 — attempt 2: the run, the independent check, the scores

The "What it found" section above is part of the frozen text and still says "Nothing: no instance has run". It is left as written; **what the run found is
in `results/13-adk-1ake-largebox/report.md`** and summarised here. Everything below is measured unless marked estimated.

**1. The run (measured).** Attempt 2 was launched at **2026-12-28T00:38:50Z** (`i-0b53590ba706d9dfa`, `g6.xlarge`, **us-east-1a**: 1b and 1d had no
capacity and 1e does not offer the type), with the 150 GB volume. The bench stage passed: free disk 100.81 GB against 25 required, `extras_selftest`
true, gate speed 413.8 ns/day (394.1 production-equivalent after the 1.05 divisor), projected gate cost $11.03 against the $15 cap, equilibrated box
edge 8.9013 nm, frame 0 at 0.5958 Å from 1AKE and 7.168 Å from 4AKE. The dataset writers' overhead measured **1.79 %** at the bench stage, above the 1 %
the cost plan allowed; the gate used the measured figure, as designed. Production ran from **00:40:37Z to 13:23:06Z**; the three replicas took
**15,205.5 s, 15,139.4 s and 15,272.0 s of wall time** (**397.8, 399.5 and 396.0 ns/day** including the dataset writers), against the gate's 394.1.
Each replica uploaded one tar of **2,644,029,440 bytes**; the SHA-256 of each tar, computed on the instance, was re-computed after download and
matches `summary.json` and S3's own checksum: r1 `490ceb5b…926f2b`, r2 `4dff0ae9…74659b`, r3 `f9d75d71…63f5bc` (full values in
`data/13-adk-1ake-largebox/frames/final/summary.json`). The instance terminated itself after the last upload; `aws/teardown_check.sh` found **0 instances,
0 volumes, 0 Elastic IPs and 0 NAT gateways in us-east-1, us-east-2 and us-west-2** at 2026-12-28 17:3x UTC. **Estimated bill: about $10.5 to $10.7**
(12.74 h from launch to the last upload at $0.826238/h, plus a few minutes of shutdown and S3 requests; the list-price rate, not an invoice). Cost
Explorer, read the same evening, shows gross usage of $14.33 on 27 December and $6.78 so far on 28 December (still filling in), each fully offset by
credits, so the net is $0.00; those are whole-account figures, not this experiment's alone. The S3 objects under `exp12/12b/` expire on
**2027-01-12 00:00 GMT** (rule `expire-exp12`, 14 days).

**2. The box (measured).** Production mean lattice edge **8.898 nm** in all three replicas (8.8979, 8.8979, 8.8981), inside the registered 8.75 to 9.00 nm.
The registered image-clearance check over **all 7,000 saved frames of each replica** gives a closest approach to the protein's own periodic image of
**2.532 nm (1AKE_r1, 38.45 ns), 2.734 nm (r2, 55.60 ns) and 2.595 nm (r3, 58.95 ns)**: no frame under 1.2 nm and none under 1.0 nm, in any of the
four horizons. The runner's live monitor, which samples every 100 ps, read 2.776, 2.734 and 2.814 nm; the all-frame minimum is lower than the sampled one
in two replicas because it samples ten times as often (the independent check found the monitor and its own measurement equal to 5.1e-5 nm at every one
of the 700 sampled frames per replica). The 4AKE half is experiment 12's, still clean (closest 1.357, 1.229, 1.453 nm). **The contact that made
experiment 12's 1AKE numbers unusable (0.25 to 0.63 nm) is gone.**

**3. The independent check (measured).** A second agent re-derived G0, R3, C1, C2, the drift labels, per-frame RMSD and Rg, and the image
clearance of all six replicas from the raw DCD files with its own code, writing its numbers down before it opened the stored ones. **1,419 row-by-row
comparisons; every boolean, label, count and frame-choice set identical.** Eighteen floating-point rows lay outside the 1e-3 tolerance, and none
changes a verdict: (a) **eleven 4AKE clearance window-minima differ by at most 0.0011 nm**, because the stored 4AKE half is experiment 12's own
measurement on its packaged XTC files (a 0.001 nm coordinate grid); measuring those XTC files reproduces all 33 stored 4AKE figures exactly, so the
4AKE half of the clearance table carries about ±0.001 nm and the DCD-based minima are 1.3573, 1.2293 and 1.4536 nm; (b) **six R3 volume-window means**
differ by at most 0.0022 nm³ because the README does not say whether the frame at exactly 10,000 or 60,000 ps belongs to a window; the stored
pipeline excludes it (`t > 10 ns`, `t > 60 ns`), and with that reading the independent means equal the stored ones exactly; the drift is 3e-5 to
3.5e-4 against a limit of 3 % under either reading; (c) `first_frame_nearer_other_crystal_ns` of 1AKE_r3 is 25.85 ns on all 214 Cα and 25.86 ns on the
trimmed 204 (a descriptive field, not a gate). Two more things the check found that the frozen text does not say: the number of frames C2 compares
(`frames_between`) is not named in the README; the pipeline uses experiment 05's default of 10 evenly spaced frames per replica
(`multiframe.stay_apart`), which the independent check reproduced to 1e-3 Å; and `clearance.result.json` carries `verified_against_124_shifts: false`
for the 12b frames because the pruned lattice search was not run unpruned inside the pipeline; the checker proved that lattice shifts with any |n_i| ≥ 3 are
at least 16.1 nm away and so cannot matter, and ran the search with pruning off on 1,200 frames (every 35th, 200 per replica) with a difference of
**0.0**. Data health: no NaN, no repeated or missing frame, consecutive Cα distances 0.281 to 0.415 nm, box steps at most 0.039 nm. The check's
files are in `results/13-adk-1ake-largebox/independent_check/` (scripts, its own numbers, the comparison and its report; its roughly 90 MB of
intermediate arrays are not kept).

**4. What was scored.** `run.py freezedata` was run after the check and before any Ensembits score (`data_frozen.json`, frozen at
2026-12-28T18:18:56Z): `frames_backbone.npz` `ecf7fe29…8cdc`, `extract_report.json` `1d5b4e6a…4e26`. **The reproduction gate against experiment 09's stored
AdK numbers: largest difference 0.00e+00** at P1, P5, P10 and P10fps. The merged scoring ran in **269 s** on the Mac (CPU, 2 threads); it is the
tokenizer, not molecular dynamics. Of the nine registered predictions: rows 1, 3b, 4, 5, 6 and 7 came out **true**, row **3a came out false** (it
was registered at 25 %: not all three 1AKE replicas hold at H70), row 2 is experiment 12's own result and was not re-predicted, and row 8 is **not
evaluable** (no state holds in every block, so its premise is empty; it is reported as such, not as a pass).

**5. What the merged set shows (labels from the registered rules; not a verdict on the tokenizer).** At H0.2 and H10 all six replicas hold and C1 and
C2 pass. At H25 C1 fails (1AKE_r1 is mixed, 0.57 of its frames nearer its own crystal). At H70 4AKE holds in all three replicas (0.96 to 1.00) and the
three 1AKE replicas do not: **r1 mixed (0.23), r2 crosses (0.49), r3 crosses (0.42)**; C2 still passes at H70 (between/within 1.31) but fails in blocks
B4, B5 and B7. By block, the first block in which a 1AKE replica is not labelled `holds` is B2 (r1), B3 (r3, and r1 crosses) and B4 (r2). **In a box
with no periodic contact, apo 1AKE under this force field is therefore not held near the closed crystal for 70 ns in any of three replicas, and is
held through 10 ns in all three** (r2: 0.96). That is the direction of the reading experiment 12 withdrew, now measured without the contact; it
rests on three replicas from one solvated start, **apo** (the Ap5A that holds 1AKE closed in the crystal is not in the system), TIP3P and ff14SB, and
on a merged comparison whose two halves differ by box, day and run as well as by state (the 4AKE half ran in the 8.24 nm box, the 1AKE half in 9.00
nm, on different days; the one thing changed from experiment 12 for 1AKE is the box). Where the states merge, the Layer B numbers describe two
ensembles that have become one: **physics of apo AdK, not a tokenizer failure**. AdK is reported apart from the four-protein blind macro and nothing
here enters it.

**6. Documented-only files changed since the freeze**, as `run.py check` prints them, are unchanged since the list in item 7 above (`aws/launch.sh`,
`md/run_explicit.py`, `DATASET_SCHEMA.md`); `report.py` is unchanged from the freeze hash. `run.py check` after scoring: frozen part intact
(`3cee142b…7b00`), `analysis.py`, `run.py`, `image_check.py` and `predictions_registered.json` intact.

**7. `report.py`, figure only (28 Dec 2026, after the scores; now `3cb3c9f0e8c3b3df`, frozen `89f126cff3911bb1`).** In `fig2_floors` the label of the
dashed 0.471 line (experiment 05's implicit floor) ran through the 1AKE segment from H10 to H25 and its H10 marker. It now sits above the line at the
right-hand end, on two lines, where no series has a point above 0.471; and both figures are also written as PDF (`fig1_traces.pdf`,
`fig2_floors.pdf`) next to the PNG and SVG, so the paper can use vector files. Nothing else in `report.py` changed. Checked by regenerating the whole
report into a scratch copy of this folder before touching it: `report.md`, `scores.csv`, `compact_p10.csv`, `g0.csv`, `layer_a.csv`, `traces_1ns.csv`,
`predictions.json` and every other table are byte-identical to the stored ones, `fig1_traces.png` too; only the files `fig2_floors.{png,svg,pdf}` and the
new `fig1_traces.pdf` were copied in. No number moved. The paper's own Figure 1 (`paper/arxiv/figures/fig_explicit.pdf`) is drawn by
`paper/arxiv/gen/gen_e_fig.py` from the stored per-nanosecond traces and does not use these two files.
