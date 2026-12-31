# 12-adk-explicit-validation

**DRAFT, 2026-12-26. NOT FROZEN.** Nothing below is a pre-registration until `run.py freeze` has recorded its hash, and it has not been run. Every threshold
marked *proposal* is for the person running this to change or strike before the freeze. **No instance has been launched and no money has been spent**: what
has run is the CPU build of the two solvated systems, CPU tests of the runner with tiny lengths, three read-only AWS calls (quotas, prices, the Spot advisor)
and one AWS dry-run of the launch request (which launches nothing).

## What it asks

**When the two crystal states of adenylate kinase (4AKE open, 1AKE closed, chain A, the ligand Ap5A of 1AKE removed) are each run three times in explicit
solvent for 70 ns, (a) do they stay two states, and (b) what does the Ensembits tokenizer say about the same-state floor and the held-out score, against what
it said for the same two structures in experiment 05's 0.2 ns of implicit solvent?** The comparison is split on purpose into two questions that would
otherwise be confounded: the **solvent effect** (explicit against implicit at the *same* 0.2 ns of production) and the **timescale effect** (10, 25 and 70 ns of
explicit solvent against its own first 0.2 ns).

## Where it sits: AdK is the calibration protein, not part of the blind macro

Adenylate kinase is the calibration protein of experiments 02, 03 and 05: its settings, its implicit-solvent frames and its scores were looked at while this
project's pipeline was built. The blind macro of experiment 09 is ARF6, LIVBP, EF-Tu and PGK, and **nothing here enters it, its P = 10 reading or any median over
proteins**. AdK is in the five-protein stay-apart pool (AdK, ARF6, LIVBP, EF-Tu, PGK) and that pool is unchanged. A result here calibrates the implicit-solvent
protocol against explicit solvent on the protein with the most reference data; it is **not** a test of the tokenizer on an unseen protein.

## What is the same and what is not

| | experiment 05, AdK (`plans/adk.toml`, the platform's `openmm.sample`) | this experiment |
|---|---|---|
| structures | `data/inputs/4ake.pdb` (SHA-256 `ff798ee8...`), `data/inputs/1ake.pdb` (`651e952f...`), chain A, AP5 and crystal waters removed, 214 residues, no gaps | the same two files, same chain, same removals (checked by hash in `build_systems.py`) |
| protein force field | amber14 (`amber14-all.xml`) | `amber14/protein.ff14SB.xml`, the protein file `amber14-all.xml` includes: **same protein parameters** |
| solvent | implicit, GBn2, 0.15 M | explicit TIP3P (`amber14/tip3p.xml`), 0.15 M NaCl plus neutralising ions, PME, 1.0 nm cutoff |
| box | none | **rhombic dodecahedron**, 1.0 nm padding, built once and hashed (below) |
| time step | 2 fs | **4 fs**, hydrogens 4 amu (repartitioned), bonds to hydrogen constrained, rigid water |
| thermostat, barostat | Langevin, 310 K | LangevinMiddle 310 K, 1 / ps; Monte Carlo barostat 1 bar every 25 steps (*proposal*: production is NPT) |
| start | the platform's minimised structure, restrained warm-up, 0.05 ns equilibration | minimised, heated 50 to 310 K in 30 ps, then 1000 / 300 / 100 / 30 / 10 kJ/mol/nm^2 heavy-atom restraint stepped down over 130 ps, then released (0.16 ns, not counted) |
| production | 0.2 ns per replica, 100 frames 2 ps apart | **70 ns per replica**, protein-only frames every 10 ps (7,000), checkpoints every 1 ns |
| replicas | 3 per state, one start structure, three seeds | the same: **3 per state, one solvated start per state, seeds 1201-1203 (4AKE) and 1301-1303 (1AKE)** |
| engine, precision | OpenMM through the platform's adapter on this Mac (the adapter falls back from mixed to single precision where the device refuses mixed) | OpenMM 8.6.1 CUDA, `mixed` |

**Everything differs except the protein and the state**, so the comparison with experiment 05 is across a settings change **on purpose**: described, never
subtracted into a verdict about the tokenizer. The two systems differ from each other too: the box is sized by the protein (2R + padding), so the open state has
**37,202 atoms** (11,265 waters, 35 Na, 31 Cl; box edge 8.24 nm, 395 nm^3) and the closed state **19,959 atoms** (5,528 waters, 19 Na, 15 Cl; 6.77 nm, 220 nm^3). Both
have net charge 0 and 3,341 protein atoms; PDBFixer rebuilt no atom and no residue. The solvated start structures and boxes are in `data/12-adk-explicit-validation/systems/`
(git-ignored); their SHA-256 are in `systems.json`. `Modeller.addSolvent` is not deterministic in the atom count, so the system that was hashed is the one that is run:
two rebuilds with other seeds gave 37,256 and 37,484 (4AKE) and 19,965 and 19,956 (1AKE).

## The run (what the script does; `md/run_explicit.py` is the specification and was tested on CPU)

* **Order**, interleaved so that matched open / closed pairs finish early: `4AKE_r1, 1AKE_r1, 4AKE_r2, 1AKE_r2, 4AKE_r3, 1AKE_r3`, one after another on one GPU.
* **Per replica**: minimise (tolerance 10 kJ/mol/nm), the equilibration above, then production in segments of 1 ns. A segment is a protein-only DCD of 100 frames
  (every 10 ps, positions as OpenMM keeps them, not centred), a text file with **one line per frame** (time, Cα RMSD to 4AKE and to 1AKE after superposition on all 214 Cα, Cα radius of
  gyration, temperature, potential energy, box volume) and a checkpoint. During equilibration the same line is written every 1 ps. Restart reads `status.json`,
  keeps what it names and deletes the rest; an interrupted equilibration starts again. Spot is not supported (below), so there is no checkpoint sync to S3.
* **The 5-minute gate, before any production** (Phase 2): the full equilibration of each state, a timed 4 fs window, then 10 ps each at 2 fs, 4 fs, 4 fs, 2 fs from the
  same state (the order cancels linear drift). `real_total_cost = (420 / ns_per_day_4AKE) * 24 * hourly_rate + 0.50` is computed from the **slower** state's measured speed, as the brief says; the
  same cost with each state at its own speed is reported beside it and is not what gates. **The run stops, uploads its log and switches the machine off if that cost is over
  $35, or if 4 fs fails the stability rule** (*proposal*: mean T of the timed window within 310 +/- 5 K, mean T at 4 fs within 3 K of mean T at 2 fs, mean potential energy at 4 fs within the larger of 0.1% of that at 2 fs and four standard errors of the difference, no non-finite value). Its limit: with a 1 / ps thermostat a marginal integrator shows up as a shift of the potential energy, not as heating, so the temperature clause alone would not catch it.
* **Uploads**: before the gate, a few-byte probe is written to the bucket and read back (**if the instance's role cannot write, nothing is started**). Each finished replica is one tar (frames, logs, start structure, last checkpoint, status), uploaded with a SHA-256 the server verifies, read back and compared (a failed read-back does not re-send the tar; every call has a timeout),
  before the next replica starts. The machine switches itself off on completion or a fatal error, after trying to upload the replica in flight as `partial_*.tar`. A replica that fails is tried a second time from its last checkpoint before the run gives up.
* **Dead-man timer**: armed first, by `user_data.sh` (90 minutes); after the gate the runner arms the new one (projected hours + 3 h) *before* anything is cancelled, checks that it took, and does not start production if it did not.

## The start-frame gate (experiment 10, note 8), before any score

For every replica, **frame 0 of production** (the end of the equilibration; written as `frame0.pdb`): Cα RMSD to 4AKE and to 1AKE and the radius of gyration, against the two
crystals' (**7.13 Å apart** on these 214 Cα, 7.25 Å on the 204 left after trimming five at each end; Cα radius of gyration **19.46 Å** for 4AKE and **16.37 Å** for 1AKE, computed from `references.npz`). **G0 (*proposal*): frame 0 is nearer its own crystal than the other one and within 2.0 Å of it** (a start already
displaced is the ATLAS `2wzb_A` failure). A replica that fails G0 stays in every table, labelled, and supports no stay-apart reading. No replica is dropped or re-run.

## Two layers of reporting, kept apart

**Layer A, physical.** Experiment 05's rule with its constants unchanged (`STAY_OWN` 0.90, `STAY_GAP` 1.25, `STAY_START` 0.5, `STAY_TRIM` 5 residues at each end), applied to **every horizon** below
using the crystals as the starts: **C1**, in every replica at least 90% of its frames are nearer (Cα RMSD, trimmed) its own crystal than the other; **C2**, the median RMSD between the two
states' frames is at least 1.25 times the median between replicas of one state and at least half the RMSD between the two crystals; **C3 is not available** (the frames do not come from the platform, so there is
no platform verdict) and is replaced by **R3 (*proposal*)**: every replica completed, mean temperature of production within 310 +/- 2 K, no non-finite value, box volume within 3% between 10 and 70 ns. Reported
beside it, full length: the traces of RMSD to both crystals and Rg, so that **an apo closed state relaxing toward the open one is shown as physics** (the 1AKE crystal is closed *by Ap5A*, which is not here) and is never confused with a tokenizer failure.

**Layer B, Ensembits**, only for a horizon at which Layer A holds for the states used, and always printed beside Layer A's table: the checkpoint `bioemu_cath_misato_lam10` (lambda = 10) at commit `99ce204`, as in experiments 05 to 10;
the 11 measures of experiment 09 (`latent`, `flip`, `codeword` = c0, `z_pool`, `jaccard`, `descriptor`, `angle`, `flip2`, `flip3`, `cw2`, `cw3`); P = 1, 5, 10 even, the farthest-point
choice and the other frame choices of experiment 05 **by their own names and definitions**, plus five random P = 10 sets with seeds 0 to 4; the same-state floor (three pairs per state), the between-state
distance, `pair_auc`, and the **held-out score over the 36 triples** with the repository's `adds` / `loses` / `reflects` verdict for `latent` against `flip`. Frames reach the tokenizer as N, CA, C of the 214 residues of one chain, from the DCD and
`frame0.pdb`; water and ions never reach it.

## Horizons (what a frame window is)

| name | production window | what it is for |
|---|---|---|
| **H0.2** | 0 to 0.2 ns (20 frames) | the **solvent effect**: matched in length to experiment 05's 0.2 ns |
| **H10**, **H25** | 0 to 10 ns, 0 to 25 ns | how the floor moves with the span the frames cover |
| **H70** | 0 to 70 ns | the **timescale effect**: with P = 10 the frames are about 7.8 ns apart |
| **B1..B7** | seven consecutive 10 ns blocks | stability of the P = 1 floor: a single frame per replica, the middle one of the block |

The frames of a window are chosen by `backbone.choose_frames` over that window's frames; P = 1 is the middle frame, not frame 0. The first 0.2 ns of production contains the
relaxation after the restraint is released; it is **kept** (as in experiment 05, where the 0.05 ns equilibration was not part of the 0.2 ns) and said so.

## The drift rule (pre-registered, so that nothing is decided after a number)

Per replica and per horizon: **holds** (C1 passes in that window), **crosses** (at least 90% of the frames of the window's last 10 ns, or of the whole window if shorter, are nearer the *other* crystal), **mixed** (anything else).

1. **Nothing is dropped, re-run, extended, restarted from another frame or replaced**, whatever the traces show. Six replicas enter every table at every horizon.
2. A horizon at which any replica of a state does not **hold** is labelled "state not held at this horizon". Its Layer B numbers are still computed and shown, but **no sentence reads them as the tokenizer's behaviour on two separate states** (a floor
   between replicas that sit in different basins is not a same-state floor); they are labelled "mixed".
3. If the apo 1AKE replicas hold at H0.2 and H10 and cross by H70, the report says "the closed apo state is not held beyond X ns in this model" and reads the tokenizer at the horizons where both states hold. That is a physical finding about AdK without its ligand.
4. No ligand-bound 1AKE run is made here: Ap5A needs parameters and a bound state is a different question (what the platform's `keep_hetero` cannot do for it today). It is named as the follow-up if 1AKE does not hold.

## Predictions (made before any frame exists; confidences are mine and are scored at the end, right and wrong)

1. G0 passes for all six replicas (**90%**).
2. All three 4AKE replicas hold at H70 (**80%**).
3. All three 1AKE replicas hold at H70 (**35%**); at least one 1AKE replica **crosses** at H70 (**45%**).
4. At H0.2 all six replicas hold and C2 passes (**90%**).
5. The level-0 `flip` same-state floor at H0.2, P = 10, even, averaged over the two states, is **lower** than experiment 05's implicit-solvent value for AdK (0.471; `rvq_md_scores.result.json`, `proteins.adk.choices.P10.floors.flip.same_mean`) (**70%**; basis: experiment 10's one chain, ratio about 0.8 at P = 5 and 10, across other proteins and a different force field).
6. The same floor at H70 is **higher** than at H0.2 for each state that holds at both (**75%**).
7. At H0.2 the held-out verdict for `latent` against `flip` at P = 10 is `adds` (**75%**; experiment 05's AdK scores were 0.753 for `latent` and 0.584 for `flip`, 36 triples).
8. The P = 1 floor shows no trend across B1..B7 for a state that holds throughout (**60%**; the seven values lie within the spread of the three replica pairs).

## What this cannot show

One protein, the calibration one. Three replicas per state from **one solvated start each**, so replicas differ by velocities and thermostat noise and not by start; the floor is a floor of that design. A 70 ns window does not sample the open-closed
transition, so "stays apart" means "stays near its own crystal for 70 ns in this force field", not that the states are stable. GPU runs are not bitwise reproducible. TIP3P and ff14SB, not CHARMM36m / ATLAS's setup. Nothing about ligand-bound AdK, or any claim about function.

## The cost plan (estimates, labelled; `cost_plan.py`, `results/12-adk-explicit-validation/phase1_*.json`)

**Region, instance, purchase: us-east-1, g6.xlarge (one NVIDIA L4), On-Demand, $0.8048/h.** The Spot quota ("All G and VT Spot Instance Requests") is **0 vCPUs in all three regions** and a request is a human review at AWS, so Spot cannot be launched today;
On-Demand "G and VT" quota is 8 vCPUs in us-east-1 and 0 in the other two. Live Spot was also not 25-30% cheaper for the chosen type (22% off at best in one zone, 10% in the dearest; the Spot advisor reports an interruption rate above 20% for it). Expected: **about 16 h, about $13 all-in** (compute $13.0 plus about $0.3 for the root disk, the public IPv4 address and S3); a speed of 0.5 times
my estimate still costs about $26. The gate stops the run if the slower state runs below about 235 ns/day. **Every speed here is an estimate from one published L4 benchmark; none is measured on EC2.** The guardrails are in `aws/`: a 75 GB gp3 root volume (the AMI's own snapshot size, the smallest AWS allows) that is deleted with the instance, the default VPC with no inbound rule, no NAT gateway, no Elastic IP,
IMDSv2 required, a dead-man timer armed first (90 minutes) and re-armed to projected hours + 3 h after the gate, and `InstanceInitiatedShutdownBehavior=terminate`.

## Open decisions (the person running this)

1. The region / instance / purchase above, or a Spot-quota request first (a possible saving of about $6 and a day's wait; not recommended).
2. Production in NPT (proposal) or NVT.
3. Boxes sized per structure (as built) or one common box (the open state's), which would make the closed state about 1.9 times slower and is not recommended.
4. Phase 2 needs two things that do not exist and that write to the AWS account: one S3 bucket and one IAM role with an instance profile that can read and write one prefix of that bucket (`aws/phase2_prereqs.sh`, `aws/instance-policy.proposed.json`; none has been created).
5. The thresholds marked *proposal* (G0 2.0 Å, R3, the stability rule).
6. Whether the six replicas run on one instance (about 16 h) or two (the vCPU quota allows two g6.xlarge: about 8 h, the same cost plus about $0.3).
7. **If the blind LIVBP were run instead** (1Z15 open 47,348 atoms, 1Z16 closed 38,410, both built the same way on CPU, 344 residues, 3 x 70 ns per state): about **23 h and about $19 all-in** on the same g6.xlarge by the same estimate (range $15 to $27 for speeds 1.3 to 0.7 times the estimate); inside the $35 cap. LIVBP is in the blind macro, so a run on it is a different experiment with its own pre-registration, not a swap.

## How it is run

Phase 1 (done, no cost): `.venvs/openmm/bin/python -I experiments/12-adk-explicit-validation/build_systems.py --repeat 3`; `python3 -I experiments/12-adk-explicit-validation/cost_plan.py`; CPU tests of
`md/run_explicit.py` (`produce` with `--platform CPU` and tiny lengths: a crash after one segment and the resume, an upload that fails once and is retried, the shutdown hook; `all` with a budget of $0.50 to exercise the gate); `bash aws/launch.sh` with `BUCKET=placeholder` (a dry run).
Phase 2 (only after "Approved - launch"): `run.py freeze`; `aws/phase2_prereqs.sh` with `CONFIRM=yes`; `aws/launch.sh` with `LAUNCH=yes`; watch `s3://.../exp12/` for `bench.json` and the replica tars; `aws/teardown_check.sh`; download, hash, and the scoring.
The scoring code is written after the frames exist and frozen by its own hash before any score, as experiments 09 and 10 did.
`md/run_explicit.py` and `build_systems.py` import `openmm` (and `pdbfixer`); `PROJECT.toml` declares them and `env/requirements-md.txt` pins them; they run in the platform's `.venvs/openmm` locally and in a venv built on the instance, never in `.venvs/ensembits-eval`.

## Review before the freeze

An **Opus 5.0 agent** read `md/run_explicit.py` independently (it ran CPU checks and the gate on the two real systems on this Mac, and started nothing on AWS) and reported 11 findings. **Fixed**: no write test of the bucket before the gate; a failed read-back re-sent the whole tar and no call had a timeout; the dead-man timer was cancelled before the new one was armed, unchecked; the potential-energy tolerance was tighter for the closed state than its noise allows; `--terminate-on-exit` was accepted without a bucket; the DCD header's time step was the frame spacing instead of the integrator step; one exception abandoned the replica in flight and the machine; checkpoints and status were renamed without being flushed; a non-finite position raised a linear-algebra error before the guard; the gate's first context stayed alive while the second was built. **Not changed**: the barostat frequency stays 25 (the platform's own; about 4% of the bill). It found the Kabsch RMSD, the degrees of freedom, `periodicdistance` in this triclinic box, the reduced-form box, the resume ordering, atom order, hydrogen-mass repartitioning and the restraint reaching zero **correct**. Its measured speeds on this Mac's GPU (OpenCL, single precision, not the target hardware): **86.0 ns/day for 4AKE and 152.6 for 1AKE**, which would fail the $35 gate here at $94.83.
The fixes were then re-tested on CPU (a write-denied bucket stops the run with exit 6 and nothing started; a crash with one attempt uploads the partial replica and stops the machine; a crash with two attempts resumes from the checkpoint and completes; an upload that fails once is retried; `--terminate-on-exit` without a bucket is refused; the DCD header reads 4 fs and 2 ps per frame in the test).

## What it found

Nothing: no instance has run, no trajectory exists.

## Changes after this was frozen

**2026-12-26, 22:24Z.** Frozen after the person running this replied "Approved - launch"; every proposal and default in "Open decisions" stands as written (NPT, boxes sized per structure, the thresholds marked *proposal*, one instance, us-east-1 g6.xlarge On-Demand). `preregistered.json` holds the hash.

**2026-12-26, 22:25Z, launch.** Bucket `ensembits-md12-ceb64b8c` (us-east-1), role and instance profile `ensembits-md12-instance`, instance `i-09e358bfa84923a80` (g6.xlarge, us-east-1b, one NVIDIA L4, On-Demand, 75 GB gp3 deleted with the instance). Not a change to anything frozen. One fix in `aws/phase2_prereqs.sh`, found by running it: IAM rejects the `"Comment"` key that the proposed policy file carried, so the first `put-role-policy` failed and the policy was applied a minute later with the key dropped (the policy is otherwise exactly the proposed one: get and put on `exp12/*`, list with that prefix).

**2026-12-26, 22:29Z, the gate, measured on the instance** (`bench.json`, CUDA mixed, 4 fs, 160 ps equilibration first): 4AKE **534.7 ns/day** (the cost plan assumed 500), 1AKE **859.6** (assumed 887); 4 fs against 2 fs: dT +1.22 K and dPE +558 kJ/mol for 4AKE (tolerance 1128), dT -0.01 K and dPE -162 kJ/mol for 1AKE (tolerance 784); both states pass the stability rule. Gate cost `(420 / 534.7) * 24 * 0.8048 + 0.5` = **$15.67** against $35; each state at its own speed **$12.84**, 15.3 h. Frame 0 of the start structures: 4AKE 0.69 A from 4AKE and 7.20 A from 1AKE; 1AKE 0.65 A from 1AKE and 7.24 A from 4AKE (these are the benchmark's own equilibrations, not the production replicas; G0 is judged on the six production start frames). Production started at 22:29:41Z; the dead-man timer was re-armed to 18.3 h.

**2026-12-27, run finished and checked.** The runner exited with code 0 at 14:29:15Z (16.06 instance-hours, launch to shutdown; about $12.93 of compute, $0.13 root disk, $0.08 public IPv4 at list prices, so about **$13.2 all-in**, an estimate from list prices and not the invoice). All six replicas were produced in the registered order, each of 70 segments of 1 ns; each tar uploaded on the first attempt and its SHA-256 matches the one the instance recorded, after download. No replica was dropped, re-run, extended or restarted; the log has no retry and no error. After the instance ended, `teardown_check.sh` showed 0 instances, 0 volumes, 0 Elastic IPs and 0 NAT gateways in us-east-1, us-east-2 and us-west-2. Measured speeds in production: 4AKE about 509 ns/day, 1AKE about 830 ns/day (the gate measured 534.7 and 859.6). No score has been computed. The frames were also packaged as a dataset (`package_dataset.py`, `data/12-adk-explicit-validation/dataset/`: one PDB, one XTC of 7,000 frames and one per-frame table per replica, a manifest of hashes and a data card); that is a repackaging of the same frames and changes nothing registered above.

**2026-12-27, readings of the registered text, fixed before any Ensembits score** (the frozen wording above admits more than one; these are the ones the code uses, stated so that none is chosen after a number):

1. **Frames of a horizon.** Frame *i* (0-based) of a replica's DCD is production time (*i* + 1) x 10 ps; `frame0.pdb` (t = 0) is not one of the 7,000 and is used for G0 only. H0.2 = frames 0..19 (10 to 200 ps, the "20 frames"), H10 = 0..999, H25 = 0..2499, H70 = 0..6999, B*k* = 1000(*k* - 1)..1000*k* - 1. A window's frame choices (`P1`, `P5`, `P10`, `P10fps`, ...) are made on the window's own frames by `multiframe.frame_choices`, whose P1 is the middle frame and whose `even` choices include the window's first and last frame.
2. **Random P = 10 sets.** The README says "five random P = 10 sets with seeds 0 to 4". Those are computed as `R10z0`..`R10z4` (`backbone.choose_frames(n, 10, "random", seed)`). Experiment 05's own random choices (`R1s1..5`, `R5s1..5`, `R10s1..5`, seeds 1 to 5) and its other choices (`P1d0..9`) are computed too, **by their own names**, as the README says, and are labelled as experiment 05's.
3. **G0** uses all 214 Calpha (the figures the README quotes are on all 214); **C1, C2 and the drift labels** use the trimmed Calpha (5 residues at each end), as experiment 05's `stay_apart` does. The drift rule's "last 10 ns" is the last 1,000 frames of the window.
4. **R3's volume clause**, "box volume within 3% between 10 and 70 ns", is read as: the mean volume of 60 to 70 ns is within 3% of the mean volume of 10 to 20 ns (a drift test, not a fluctuation test: an NPT box of this size fluctuates by about 1% in standard deviation, so a 3% limit on the full range would fail on thermal noise). The full range over mean is reported beside it and is not tested.
5. **Order of work.** The backbone arrays and Layer A (G0, C1, C2, R3, the drift labels; no tokenizer) were computed first, and then handed to an independent recomputation, **before** `freezedata`; no Ensembits score exists until the arrays and the code are frozen by their own hash. The Layer A numbers were therefore seen before the freeze; they are the registered physical gate, and Layer B's code does not depend on them.
6. **Prediction 5** reads the level-0 `flip` same-state floor at H0.2, P = 10 even, as `floors.flip.same_mean` (the mean of the six same-state pair floors, i.e. the average of the two states), against experiment 05's 0.471.
7. **Prediction 6** reads "each state that holds at both" as: a state holds at a horizon when all three of its replicas are labelled `holds` there; for each state that holds at both H0.2 and H70, its level-0 `flip` same-state floor at P = 10 even (`same_mean_open` or `same_mean_closed`) at H70 is compared with H0.2. If no state holds at both, the prediction is "not evaluable", and the floors are still shown.
8. **Prediction 7** reads the verdict as `multiframe.verdict` on the 36 per-triple gaps (`latent` minus `flip`, P = 10 even, H0.2).
9. **Prediction 8** reads "no trend" as: for a state whose three replicas hold in each of B1..B7, the seven block values of the level-0 `flip` same-state floor at P = 1 (mean of the three same-state pair floors of that block) have a Spearman rank correlation with the block number of absolute value below 0.786 (the 5% two-sided limit for seven points). A state that does not hold in every block is shown, labelled, and does not score the prediction.
10. **Report and figures** (`report.py`, run after the scores) only read `physical.result.json` and `scores.result.json`; it is part of the code frozen by `freezedata`.

**2026-12-27, 16:08Z, data and code frozen.** `run.py freezedata` recorded the SHA-256 of `frames_backbone.npz`, `extract_report.json`, `analysis.py`, `run.py`, `report.py` and `package_dataset.py` in `data_frozen.json`, after the independent recomputation and **before any Ensembits score**. The recomputation was done by a separate agent (Opus 5.0) that did not read this code and did not import `ensembits_eval`: its own DCD reader and PDB parser, its own Kabsch. It compared **all 42,000 frames** of N, CA, C with `frames_backbone.npz` (largest difference 7.6e-6 A, float32 rounding), and re-derived G0 (largest difference 2.8e-7 A), the share of frames nearer the own crystal, the drift label, C1, C2 and the state-held flags for all 11 horizons and six replicas (**all 66 shares identical, all 66 labels identical**, ratios within 2.5e-7), and R3 (floating-point identity); it found no frame split across the periodic box (consecutive Calpha distance 2.78 to 4.14 A over all frames), no non-finite value, no repeated or missing frame at a segment boundary, and DCD cell volumes equal to the table's. Layer A (`physical.result.json`) was computed before the freeze (change 5 above); no Ensembits number existed before it. The scoring path (`analysis.score_choice`) was tested before the freeze on **experiment 05's implicit-solvent AdK frames only** and reproduced experiment 09's stored floors, held-out scores and AUCs with a difference of 0.0 at P = 1 and P = 10; `run.py score` repeats that as its gate (P1, P5, P10, P10fps; limit 1e-6) and refuses to score anything else if it fails. The gate's code reads experiment 09's `part1.py` and `common.py` by path, unchanged.

**2026-12-27, results** (`results/12-adk-explicit-validation/`: `physical.result.json`, `scores.result.json`, `scores.csv`, `report.md`, `predictions.json`, `fig1_traces`, `fig2_floors`). The "What it found" section above was written before any frame existed and is not edited; the findings are here and in `report.md`. `run.py score` ran with the reproduction gate at 0.0 difference (experiment 09's stored AdK floors, held-out scores and AUCs, P1, P5, P10, P10fps, all 11 measures) and then scored 4 horizons x 34 frame choices and 7 blocks at P = 1, 242 s on CPU. Frames are not a platform ensemble (`ensembles = []`, `no_frames_because` in each result).

*Layer A.* G0 passes for all six replicas (own crystal 0.60 to 0.73 A, the other 7.15 to 7.26 A). **H0.2 and H10: both states held, C1 and C2 pass** (between / within 5.04 and 3.34). **H25: 4AKE held; 1AKE_r1 and r3 mixed** (0.64 and 0.66 of frames nearer 1AKE), C1 fails, C2 passes (2.11). **H70: 4AKE_r1, r2, r3 hold** (1.00, 0.96, 1.00); **1AKE_r1 and r3 cross** (0.36 and 0.24 nearer 1AKE), 1AKE_r2 mixed (0.65); C1 and C2 fail (between / within 1.25, between / crystal gap 0.60). In 10 ns blocks the two replicas that cross (1AKE_r1, r3) have left the closed crystal by B2 (10 to 20 ns); 1AKE_r2 is mixed from B4; **4AKE_r2 made one excursion toward the closed crystal around 49 ns** (to about 4 A of 1AKE) **and came back** (B5 mixed, 0.75). R3 passes for all six (mean T 310.97 to 311.07 K; box volume change at most 0.03%). The apo closed state is therefore **not held beyond about 10 ns in this model** (drift rule 3) **[withdrawn, see the note dated 2026-12-27, late: withdrawal, below; the 1AKE box is too small once the protein opens and the two cannot be separated]**, and 4AKE is held for 70 ns.

*Layer B* (P = 10, even; level-0 `flip` same-state floor open / closed / mean; held-out latent / flip; verdict of latent against flip). Experiment 05, 0.2 ns implicit: 0.445 / 0.497 / **0.471**; 0.753 / 0.584. **H0.2:** 0.402 / 0.439 / **0.421** (ratio 0.89); between 0.636; pair AUC 1.00; **0.820 / 0.607; `adds`** (mean +0.212, all 36 triples above 0, smallest +0.131). **H10:** 0.428; 0.729 / 0.580; `adds` (+0.149). **H25** (1AKE not held): 0.444; pair AUC 0.94; `adds` (+0.144), labelled mixed. **H70** (1AKE not held): 0.469 (4AKE 0.455, 1AKE 0.483); between-state 0.471; **pair AUC 0.51**; 0.552 / 0.501; `reflects` (+0.051), labelled mixed. At P = 1: H0.2 floor 0.544 against 0.623 implicit, latent 0.728 / flip 0.560 `adds`; H10 `reflects` (+0.072). At P = 5 the same pattern (H0.2 0.446 against 0.477; `adds` through H25; `reflects` at H70). Chance level of a flip 0.996 to 0.997 throughout.

*The eight predictions.* **[nine rows: prediction 3 was registered in two parts and each is scored on its own (3a, 3b); see item 6 of the note dated 2026-12-27, late, below]** 1 true (90%); 2 true (80%); 3 "all three 1AKE hold at H70" **false** (35%); 3 "at least one 1AKE crosses" true (45%); 4 true (90%); 5 true (70%; 0.421 against 0.471. **The confound named here, a different frame spacing, does not exist: see the correction dated 2026-12-27, evening, below**); 6 true (75%; only 4AKE holds at both H0.2 and H70: 0.402 to 0.455); 7 true (75%); **8 not evaluable** under the registered reading (no state holds in every block, 4AKE_r2 being mixed in B5); the Spearman correlation of the P = 1 floor with the block number is +0.68 for 4AKE and -0.07 for 1AKE (limit 0.786), shown, not scored.

**`report.py` was edited after `freezedata`** (figure 1's legend moved off a data line; the "How to read this (limits)" section added to `report.md`). It reads results and changes no number. Its hash in `data_frozen.json` is that of the earlier version (`623b903e...`); the version that wrote the report has SHA-256 `a9f809e34ea86c0acf98b06e21d3eda0ecc17f678a5107a69fe2026448915d15`. `analysis.py` and `run.py`, which produced every number, are unchanged and were hash-checked by `run.py score`.

**2026-12-27, evening, after the scores: `report.md` was read by a reviewer, six points were checked against the code and the stored results; four corrections to the report, one check that was not registered, no change to any score or prediction.** `scores.result.json`, `physical.result.json`, `predictions.json`, `scores.csv`, `layer_a.csv`, `g0.csv` and `traces_1ns.csv` are byte-identical before and after (`cmp`). `report.py` was edited again (SHA-256 now `3703cfbab225690b...`; the earlier version named above was `a9f809e34ea86c0a...`, the frozen one `623b903e...`), reads one more result file (`bench.json`, a copy of the one in the dataset, `62fae03d2d0d0c48...`) and, when it exists, `image_check.result.json`, and reads experiment 05's stored `verdicts.csv`.

1. **Frame spacing, wrong in `report.md` and in the results note above.** `backbone.choose_frames(n, 10, "even")` is `np.linspace(0, n - 1, 10)` rounded, so it spreads over the whole window. Over H0.2's 20 frames it picks frames 0, 2, 4, 6, 8, 11, 13, 15, 17, 19 (10, 30, 50, 70, 90, 120, 140, 160, 180, 200 ps; mean gap 21.1 ps); over experiment 05's 100 frames, 0, 11, ..., 99 (0, 22, ..., 198 ps; gap 22.0 ps). The spacing is the same to within a picosecond, so it is not a confound; the sentence is gone from the limits. Prediction 5 compared floors and is unaffected.
2. **H0.2 looks cleaner than both H10 and experiment 05** (level-0 flip floor at P = 1: 0.544 against 0.625 and 0.623; held-out latent at P = 10: 0.820 against 0.729 and 0.753). Now said in the limits. The reading offered (the first 0.2 ns after the restraint was released, three replicas from one structure) is a reading and was not tested.
3. **Temperature.** The six means run from 310.97 to 311.07 K against 310 K: a steady +1.0 K, inside the registered limit. The gate's 2 fs against 4 fs windows do not explain it (1AKE read 311.47 K at 2 fs and 311.46 K at 4 fs; 4AKE 309.71 and 310.93 K, one 20 ps window each). Cause not established; noted in the limits.
4. **Periodic images of 1AKE (new, not registered, not checked before the launch).** `image_check.py` (`d75a9ed2f6a94992549c92648626998d262c16371430316a2421ecc6bb388f8f`) measures, for every saved frame, the shortest heavy-atom distance between the protein and its own image; its first-neighbour shortcut was verified against all 124 shifts on 200 frames per replica. The 1AKE box is 6.55 nm in production (6.77 nm as built) and 4AKE's 8.09 nm. 4AKE never comes closer than 1.23 nm. 1AKE comes within 0.25 nm (r1), 0.63 nm (r2) and 0.26 nm (r3) of its own image, and is under the 1.0 nm cutoff in 42%, 2% and 27% of its 70 ns; r1 first goes under 1.0 nm at 4.97 ns, before it is nearer the open crystal (8.91 ns). The frames given to the tokenizer are clean at H0.2 (closest 1.24 nm) and at H10 bar one frame of the 60 (1AKE_r1, 0.98 nm). So the 1AKE drift labels at H25, H70 and B2 to B7 describe this box and not only the protein, and the Layer B numbers there were already labelled mixed. Whether apo 1AKE would stay closed longer in a larger box is not known. A repeat with a box sized for the open state would be a new experiment and a new launch; it has not been started.
5. **7.13 against 7.25 A.** 7.13 is the Calpha RMSD of the two crystals over all 214 residues (G0 uses it); 7.25 is over the 204 left after five residues at each end are dropped, which is what C1, C2, the drift labels and experiment 05's Table 10 use. Both recomputed from `references.npz`.
6. **Copy.** The H70 C2 ratio is 1.2470, which printed as 1.25 beside a "no" against the 1.25 rule: ratios now print three decimals. The heading said eight predictions over nine rows (3 is in two parts): fixed. The `latent vs flip` column of experiment 05's rows, blank, is filled from experiment 05's `verdicts.csv` (`adds`, +0.080, +0.143, +0.168 at P = 1, 5, 10). A table of all eleven measures at P = 10 (H0.2, H10, implicit) is added, for the paper.

**2026-12-27, late: withdrawal.** The periodic-image check of the evening note (item 4) is followed through to the sentence it undermines, and five points of wording are
settled. **No score, no prediction and no result file changed.** Every file of `results/12-adk-explicit-validation/` except `report.md` and the four figure files is
byte-identical before and after (`cmp`: `physical.result.json`, `scores.result.json`, `predictions.json`, `scores.csv`, `layer_a.csv`, `g0.csv`, `traces_1ns.csv`,
`bench.json`, `image_check.result.json`, `phase1_cost.json`, `phase1_pricing.json`). `report.py` was edited once more, to add a generated section "Corrections after the
scores" that restates the six points with the numbers read back out of the result files: its SHA-256 is now `efd59d2cb68ee47a1cc7237124e4a92dfe5658b70cd514a1b131e8d101ab10c8`
(the version before it was `3703cfbab225690b...`, before that `a9f809e34ea86c0a...`, and the one frozen in `data_frozen.json` is still `623b903e...`, the documented mismatch
above). Re-running it left `fig1_traces.png` and `fig2_floors.png` byte-identical, so neither drawing changed; the two SVGs do differ from their previous versions, in
matplotlib's embedded date and in the element ids it generates per run — checked line by line for `fig1_traces.svg`, and taken from the identical PNG for `fig2_floors.svg`.
`analysis.py` and `run.py`, which produced every number, are untouched and are the files `run.py score` hash-checks; `python3 -I run.py check` still reports the frozen part
of this README intact (`8b4de237...`).

1. **Frame spacing at H0.2, re-derived.** The evening note's item 1 stands and is now checked two ways: `backbone.choose_frames(20, 10, "even")` returns frames
   0, 2, 4, 6, 8, 11, 13, 15, 17, 19, and `windows.H0.2.choices.P10.frames` in `scores.result.json` — the frames that were actually scored — is the same list. Those are
   production times 10, 30, 50, 70, 90, 120, 140, 160, 180 and 200 ps: a mean gap of **21.1 ps** over a **190 ps** span, against experiment 05's 0, 11, ... 99 at 0 to 198 ps,
   **22.0 ps** over **198 ps**. The two spacings agree to within a picosecond, so the spacing is not a confound of prediction 5. No sentence in this README, `report.py` or
   `report.md` now says "about 10 ps apart" other than where it is quoted as the error that was made.
2. **Withdrawn: "The apo closed state is therefore not held beyond about 10 ns in this model (drift rule 3)".** The sentence is in the *Layer A* paragraph of the results note
   of 2026-12-27 above. It is left as it was written, with a bracketed pointer to this note beside it, and it is **not** a finding of this experiment. Withdrawn because cause
   and effect cannot be separated in this box: opening the protein shrinks the clearance to its own periodic image, and contact with that image may itself push the opening.
   * *The box.* 1AKE was built as a rhombic dodecahedron of edge **6.7745 nm** (cell volume 219.85 nm^3; `data/12-adk-explicit-validation/systems/1AKE_box.json`) and ran at
     **6.546 nm** (the mean lattice-vector length of the three replicas over all 7,000 frames each: 6.546, 6.545, 6.546 nm, `lattice_vector_mean_nm` in
     `image_check.result.json`; the mean production cell volume, 198.32 nm^3 from the R3 windows of `physical.result.json`, gives 6.5457 nm by the same geometry). The evening
     note's "6.55 nm in production" and the working note's "about 6.54 nm" are that one measurement rounded up and down; **6.546 nm** is the measured figure. 4AKE for
     comparison: 8.2373 nm built, 8.0905 nm in production (374.47 nm^3).
   * *The clearance* (shortest distance from a protein heavy atom to a heavy atom of the protein's own periodic image, every saved frame). 1AKE r1 / r2 / r3: closest
     **0.253 / 0.633 / 0.264 nm** at 56.40 / 48.72 / 33.40 ns; first frame under **1.2 nm** at **0.27 / 0.93 / 0.70 ns**; first frame under the **1.0 nm** nonbonded cutoff at
     **4.97 / 15.13 / 13.37 ns**; share of the 70 ns under 1.2 nm **61.7% / 13.4% / 49.3%**, under 1.0 nm **42.2% / 1.8% / 27.3%**. The minima, the 1.0 nm times and the 1.0 nm
     shares are `image_check.result.json`'s (the evening note's "0.25 / 0.63 / 0.26 nm" and "42%, 2%, 27%" are these rounded; the one disagreement with the working notes is
     r1's minimum, which is 0.2529 nm and not 0.254 nm). The 1.2 nm figures are not in that file: they were recomputed outside the repository from the same dataset XTCs with
     the same measurement as `image_check.py` (its `nearest_image` over the 26 first-neighbour shifts of each frame's own box), and that recomputation reproduced every stored
     minimum, 1.0 nm time and 1.0 nm share exactly. **4AKE never comes within 1.2 nm either**: closest 1.357 / 1.229 / 1.453 nm, no frame of any of its three replicas under
     1.2 nm.
   * *What stays valid.* 4AKE is clean at every horizon and holds at H70. **H0.2 is clean in all six replicas** (closest approach 1.240 nm, 1AKE_r1). At **H10**, of the 60
     frames that P = 10 gives, one is under the cutoff (1AKE_r1, 0.976 nm) and the next closest is 1.265 nm. G0, R3, and C1 and C2 at H0.2 and H10 stand, and so does every
     Layer B number read at those two horizons.
   * *What is confounded.* 1AKE at **H25**, **H70** and the blocks **B2 to B7**: the drift labels there describe this box as much as the protein, and the Layer B numbers at
     those windows (already labelled mixed) inherit it. **Predictions 3a and 3b no longer test the model.** They stay in the table with their registered confidences and their
     observed values — nothing registered is dropped — but neither is evidence about apo AdK in water. The change of the held-out verdict from `adds` to `reflects` at H70 is
     confounded for the same reason: the 1AKE half of every H70 ensemble has image contacts.
   * The follow-up is experiment **12b** (folder `13-adk-1ake-largebox`): 1AKE only, every setting identical to the 4AKE runs here, in a box sized for the open state. Its
     folder is scaffolded and its pre-registration is being written; **no instance has been launched and no frame of it exists**, and nothing in this experiment waits on it.
3. **Temperature: the clause to use, replacing the wording of item 3 of the evening note** (that item is left as written). The mean kinetic temperature of production is
   **311.02 K** over the six replicas (310.97 to 311.07 K; `r3[*].mean_T_K` in `physical.result.json`) against a **310 K** target, **+0.3%**, inside R3's registered limit of
   310 +/- 2 K. **The cause is not isolated.** Two candidates, **neither of them tested here**: (a) the integrator's reporting — the runner uses OpenMM's
   `LangevinMiddleIntegrator`, whose own documentation says it implements "the LFMiddle discretization" and that "LFMiddle returns half step (leapfrog) velocities, while
   BAOAB returns on-step velocities" (docs.openmm.org, the page for `LangevinMiddleIntegrator`, read 2026-12-27; that page says nothing about the kinetic energy or the
   temperature a reporter computes from those velocities, so the step from half-step velocities to a temperature that reads high is an inference, not something quoted); and
   (b) the 4 fs step with hydrogen mass repartitioning. The gate's windows cannot separate them: one 20 ps window per state and step gave 1AKE 311.47 K at 2 fs and 311.46 K
   at 4 fs, 4AKE 309.71 K and 310.93 K (`bench.json`). **The 4 fs step alone is not to be blamed** — the short 2 fs check read 311.47 K for 1AKE, above its own 4 fs window.
4. **7.1307 A against 7.2498 A, both measured, neither a correction of the other.** `crystal_ca_rmsd_A` in `physical.result.json` is **7.1307 A**, the Calpha RMSD of the two
   crystals over all 214 Calpha, and that is what G0 is judged against. `start_rmsd_A` is **7.2498 A**, the same two structures over the 204 Calpha left after five residues
   are dropped at each end, and that is what C1, C2, the drift labels, experiment 05 and the blog paper's Table 10 use. Both were re-derived here from
   `systems/references.npz` with an independent Kabsch superposition: 7.1307 and 7.2498 A. The difference is the trimming alone.
5. **The H70 C2 ratios, unrounded.** between / within is **1.2470** (`between_over_within`) against the registered 1.25, and between / crystal gap **0.6029**
   (`between_over_start`) against 0.5, both in `physical.result.json`. So C2 fails at H70 **on the first clause alone, and narrowly**; the gap clause passes. `report.py`
   prints this ratio to three decimals in the table and to four in its corrections section, so that 1.2470 is never shown as "1.25" beside a "no" again.
6. **"The eight predictions" heads nine rows.** Prediction 3 was registered in two parts and each part is scored on its own (3a, 3b), so the table has nine. The heading in the
   results note above now carries a bracketed pointer to this item; it is not rewritten. `report.py`'s own heading already reads "The predictions, scored (eight, prediction 3
   in two parts, so nine rows)". The frozen text above the "Changes after this was frozen" heading says "eight" because eight is what was registered, and it is correct there.
