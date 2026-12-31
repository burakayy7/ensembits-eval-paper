# Launch checklist — experiment 12b (this folder, `13-adk-1ake-largebox`)

Apo 1AKE, three replicas of 70 ns, in a box **9.00 nm** across, so that the open state cannot reach its own periodic image. Every physical
setting is experiment 12's (`physics_parity.py` proves it); what is new is the box, the live image-clearance monitor and the box gate.
**The box and the gate floor were raised from 8.60 / 8.40 nm to 9.00 / 8.75 nm by the person running this on 2026-12-27**, so that the gate
itself guarantees the 1.2 nm clean line; every number in this file is the 9.00 nm one unless it says otherwise.

**Nothing in `aws/` has been run against a live launch.** Steps marked **(needs your approval)** write to the AWS account or freeze a
pre-registration; the rest are read-only. Run everything from the project directory (`projects/ensembits-eval`) with
`AWS_PROFILE=proteincad`. If SSO has expired, `aws sso login --profile proteincad` is yours to run, not the agent's.

---

## 0. What it should cost, and what stops it

| | value | where it comes from |
|---|---|---|
| atoms | 49,302 | measured by the build (`data/13-adk-1ake-largebox/systems/systems.json`, 9.00 nm edge; 15,291 waters, 46 Na, 42 Cl, 47,558 constraints) |
| what the gate window should read | about **413 ns/day**, **on the gate-window basis** | **estimated**: experiment 12's *measured* 534.7 ns/day at 37,202 atoms, scaled by the log-log slope −0.9205 of `cost_plan.py`'s two published L4 points. A gate window reads high: in experiment 12 by 3.6 % to 5.2 % |
| what production should then sustain | about **393 ns/day** | 413 ÷ `--gate-to-production` (1.05, from experiment 12's measured 534.7/508.34 = 1.052 and 859.6/829.54 = 1.036) |
| the **planning** speed | **357.6 ns/day** of production | estimate B' of `cost_plan.py`: the local-ratio figure measured on the **superseded 8.60 nm** system (400.9 ns/day at 42,639 atoms, under heavy load and so probably pessimistic), carried to 49,302 atoms with the exponent −0.7865 of experiment 12's two measured L4 speeds. **The 9.00 nm system was never timed locally.** This is the planning basis, not 413 |
| wall time | about 12.8 h production at 393, about 14.1 h at the planning 357.6 | estimate from the two lines above |
| all-in rate | **$0.826238 /h** | $0.8048 On-Demand (list price, us-east-1, read 2026-12-26) + $0.016438 for **150 GB** gp3 + $0.005 for one public IPv4. The volume was 75 GB and the rate $0.818019 until 2026-12-28, when attempt 1 measured 22.77 GB free of it and the free-space gate stopped the run. S3 is not in the rate: it is the flat $0.15 of `--overhead-usd` — raised from $0.05 when the dataset outputs took a replica's tar from about 290 MB to about 2.7 GB (estimates, not an invoice) |
| projected cost | about **$10.98** if the gate reads 413; **$12.04** at the planning speed; expected range about **$10.8 to $12.0**, and **$14.98** — two cents under the cap — if production runs 20 % under the planning speed | the one formula: `(210 / production_ns_per_day * 24 * (1 + extras_overhead) + 0.15 h) × $0.826238 + $0.15`, in `cost_plan.py` and in the runner alike. `extras_overhead` is the wall time the dataset writers cost: 1 % here as an allowance, measured by the gate's own self-test on the instance |
| hard cap | **$15** (`--budget-usd 15`, `--total-ns 210`) | the gate aborts and switches the machine off above it |
| break-even | the gate fails below **285.6 ns/day of production**, i.e. a timed window under **299.9 ns/day** | the one formula solved for the speed: 210 × 24 × 1.01 / ((15 − 0.15)/0.826238 − 0.15) = 285.6. The runner prints both as `slowest_ns_per_day_that_passes` and `slowest_gate_reading_that_passes`; `cost_plan.py` prints the same 285.6 |
| dead-man timer | 90 min from boot, then projected + 3 h | `aws/user_data.sh` arms the first one before anything else; the runner re-arms after the gate, from the **gate-corrected** projection |
| the runner's own bound | `--max-hours 18.8` | the production hours $15 buys ((15 − 0.15)/0.826238 − 0.15 = 17.82 h) plus 1 h, passed by `user_data.sh`; checked between replicas only, so the timer is still the final backstop |

---

## 0b. The two gates that can stop the run before it costs anything

**The box gate**, straight after the equilibration of the benchmark replica (so it costs about $0.15 to $0.30 to fail): the equilibrated box edge
must be at least `--box-gate-min-edge-nm` / `MIN_EDGE_NM`, **default 8.75 nm**. It is a plain minimum edge and not an
"edge − diameter ≥ clearance" rule on purpose: the edge is what the design fixes, the diameter is a property of the trajectory. The diameters
measured over all 42,000 production frames of experiment 12 (`results/13-adk-1ake-largebox/phase1_geometry.json`) are at most 7.2908 nm in the
clean 4AKE replicas and 7.4392 nm in 1AKE_r1 — which was itself in contact with its own image, so that figure is not a diameter the protein
reached freely. What 8.75 nm buys:

| | worst case at an 8.75 nm edge |
|---|---|
| against 7.2908 nm (clean 4AKE maximum) | **1.4592 nm** |
| against 7.4392 nm (1AKE_r1, itself image-contaminated) | **1.3108 nm** |

**Both are above the 1.2 nm clean line**, which is the point of the 9.00 nm box: the first draft's 8.60 nm build with an 8.40 nm floor bought
1.10 nm and 0.96 nm, i.e. it relied on the live monitor to hold the 1.0 nm abort line. The bound falls to 1.2 nm only at an equilibrated edge of
8.6392 nm, 1.3 % below this floor.

The 9.00 nm build equilibrated to **8.8963 nm** (mean of the last 20 ps, sd 0.0045 nm; final 8.8942 nm; shrink −1.153 %) in a local run of
experiment 12's own 160 ps equilibration schedule on this project's Mac (Apple M4, OpenCL, single precision; measured,
`results/13-adk-1ake-largebox/phase1_local.json`). Compared **like for like** — the local mean of the last 20 ps against experiment 12's own mean
of the last 20 ps, read from its `*_equilibration.tsv` — that method reproduced experiment 12's two CUDA-measured edges to about **0.09 %**:
4AKE 8.0844 against 8.0915 nm (−0.088 %) and the small 1AKE box 6.5474 against 6.5464 nm (+0.016 %). **The 8.0844 nm figure's source file is
now 0 bytes**: it was computed from that run's own `log_equil.tsv` on 2026-12-27, recorded in `phase1_local.json` and re-read from the file by
the independent reviewer during the first audit, and the file was then truncated when the local re-timing job — which had it reopened for
writing — was stopped at the user's request. It cannot be reproduced without re-running the local equilibration, which has been ruled out;
nothing is reconstructed. The 1AKE small-box file and experiment 12's own `4AKE_r1_equilibration.tsv` (the 8.0915 nm side) are intact. Two routes that do not use the local run
agree: a water-volume fit through those two measured volumes gives **8.8987 nm**, and the fractional shrink of the superseded 8.60 nm build applied
to 9.00 nm gives **8.8656 nm** (both predicted, not measured; the second under-predicts, because a larger box shrinks by a smaller fraction). The
gate floor of 8.75 nm sits **1.64 % below** the 8.8963 nm measurement, about eighteen times that platform-to-platform difference (it is also many
standard deviations of the 0.0045 nm NPT fluctuation, but the systematic margin is the one worth quoting), so it trips only if something is badly
wrong; if it does, the run stops after the benchmark replica's equilibration (about $0.15 to $0.30), `bench.json` is still written and uploaded
with the measured edge in it, and the cause is investigated before another launch. **The gate, not the prediction, is what makes the clearance
claim true of the run**: nothing that reaches production has an edge under 8.75 nm.

**The instance's bench stage is the first real run of the 9.00 nm system** (no local MD is run on this Mac any more; section 11 says which
checks did see it). What you will see, in order: `s3_probe.txt` at about 4 minutes, then `bench.json` at about 6 to 8 minutes. Read
`states.1AKE.box_gate` first — `equilibrated_box_edge_nm` against `required_min_edge_nm` 8.75 and `passes`. If it says `false`, the run has
already stopped, `stopped_at` is `box_gate`, there is no timed window and no cost projection in the file, `summary.json` carries
`flag_box.replica = null`, there is **no** `flagged_*.tar` and **no** `clearance_*.tsv`, the exit code is 7 and the bill is about $0.15 to
$0.30. If it says `true`, read `passes` at the top of `bench.json` for the stability and cost clauses (section 6).

**The live clearance monitor** is the real protection and runs regardless: the shortest distance between a protein heavy atom and any
periodic image of the protein, exactly (triclinic vectors, the shift range derived from the box), every 100 ps and at the end of every
segment, into `clearance.tsv` and the log. Under 1.2 nm it warns; **under 1.0 nm — the nonbonded cutoff — it writes `FLAG_PBC`, uploads what
the replica has and ends the run**, so a contaminated replica cannot burn hours. Experiment 12's 1AKE replicas would have been stopped at
4.97 / 15.13 / 13.37 ns by this rule instead of running 70 ns each.

## 1. Before any money is spent (read-only, no approval needed)

```sh
# 1.1 nothing physical differs from experiment 12 (prints a table; exit 0 only if every physical row is equal)
../../.venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/physics_parity.py \
    --systems data/13-adk-1ake-largebox/systems

# 1.2 the clearance monitor against experiment 12's own measurement of the same quantity
../../.venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/clearance_monitor_test.py --frames 200

# 1.3 the CPU tests of the runner (section 11 below has the exact commands and what they printed)

# 1.4 the repository's own rules
cd ../.. && python3 tools/check_layout.py && python3 tools/check_all.py --project ensembits-eval
```

## 2. Freeze the pre-registration — **(needs your approval)**

```sh
python3 -I experiments/13-adk-1ake-largebox/run.py freeze     # writes preregistered.json: the README's SHA-256, the code hashes, the system hashes
python3 -I experiments/13-adk-1ake-largebox/run.py check      # must print that the README still matches and every recorded hash is intact
```

The predictions, G0/C1/C2/R3 and the clearance gate must be in README.md **before** this, and the README must not be edited above its
"Changes after this was frozen" heading afterwards. Do not launch without it: an unfrozen pre-registration makes the scores unscoreable.

**This freeze is stricter than experiment 12's, which hashed its README alone.** `preregistered.json` also records `code_sha256` for
`analysis.py`, `run.py`, `report.py`, `image_check.py`, `md/run_explicit.py`, `aws/launch.sh`, `aws/user_data.sh` and
`predictions_registered.json`, `DATASET_SCHEMA.md` and `dataset_io_test.py`, and `systems_sha256` for the five files of
`data/13-adk-1ake-largebox/systems/` that are run
(`systems.json`, `1AKE_box.json`, `1AKE_solvated.pdb`, `references.npz`, `start_ca.npz`). `run.py check` prints the status of every one:

* a change in **`analysis.py`, `run.py`, `image_check.py`, `predictions_registered.json` or a system file** makes `check` exit non-zero and
  `run.py score` refuse — those produce the numbers, or the ledger the numbers are scored against;
* a change in **`report.py`, `md/run_explicit.py`, `aws/*`, `DATASET_SCHEMA.md` or `dataset_io_test.py`** is printed as `CHANGED since freeze: document it under 'Changes after this was
  frozen'` and does not by itself fail `check`. Experiment 12 edited its report after its own freeze and had to say so; by scoring time the
  runner and the launch scripts are history. Write the change down under that heading.

`run.py freezedata`, after `extract`, records the data and the code hashes again, with the frames in hand.

## 3. Preflight — read-only, nothing is created

```sh
BUCKET=ensembits-md12-ceb64b8c INSTANCE_PROFILE=ensembits-md12-instance bash experiments/13-adk-1ake-largebox/aws/preflight.sh
```

It checks: who you are; the bucket is in us-east-1; what is already under `exp12/12b/` — **since attempt 1 of 2026-12-28 that is exactly six
keys** (`bundle.tar`, `s3_probe.txt`, `bench.json`, `bootstrap.log`, `run.log`, `summary.json`), which preflight accepts **by name** and
**attempt 2 overwrites**; any other key under the prefix is refused. Attempt 1's copies live in
`results/13-adk-1ake-largebox/attempt1_disk_gate/`, and **no S3 object is deleted, by anybody**. No guard in `launch.sh`, `user_data.sh` or the
runner requires an empty prefix, so nothing was weakened to allow a second attempt. It also checks that experiment 12's objects are
there untouched; the On-Demand "G and VT" vCPU quota in us-east-1 is at least 4; the AMI id and the date its SSM parameter last changed; that no
instance, volume, Elastic IP or NAT gateway exists in us-east-1 / us-east-2 / us-west-2; and it ends with `launch.sh`'s **dry run** (AWS validates
the request and launches nothing). **That dry run really does validate the 150 GB volume**: AWS checks the block device mapping before it
short-circuits on the DryRun flag — the same request with a 10 GB volume is refused with
`InvalidBlockDeviceMapping: Volume of size 10GB is smaller than snapshot 'snap-025ae125b321879f4', expect size >= 75GB`, and with 150 GB it
answers `DryRunOperation: Request would have succeeded` (both checked read-only on 2026-12-28). `INSTANCE_PROFILE` is passed through to that dry run, so the `--iam-instance-profile` the live launch would use
is validated too; without it the instance could not write its results and the runner would stop at its S3 probe. It makes **no `aws iam` call**: the role and instance profile `ensembits-md12-instance` already exist from experiment 12 and
nothing here may change an IAM policy. Everything must say `ok` / `CLEAN` / `PREFLIGHT OK`.

## 4. Launch — **(needs your approval: "Approved — launch")**

```sh
BUCKET=ensembits-md12-ceb64b8c INSTANCE_PROFILE=ensembits-md12-instance \
  LAUNCH=yes bash experiments/13-adk-1ake-largebox/aws/launch.sh
```

Without `LAUNCH=yes` it is a dry run. Before it launches anything it refuses, loudly:

* a `PREFIX` that is not `exp12/12b` or below it (experiment 12's objects live beside it and are never overwritten);
* a bundle key that is not exactly `exp12/12b/bundle.tar`;
* a built box edge under 8.90 nm (that would be experiment 12's small box, or the superseded 8.60 nm build — and the small box is the one
  thing this experiment exists to fix; the primary build is 9.00 nm);
* a placeholder left unsubstituted in the user data.

It then uploads `exp12/12b/bundle.tar` (the runner plus the four system files), reads the AMI id and its SSM parameter's `LastModifiedDate`,
and launches one `g6.xlarge` On-Demand in the first default subnet with capacity (**attempt 1 found us-east-1b had none and took the next**): **150 GB** gp3 `DeleteOnTermination=true`, default VPC and default
security group (no inbound rule), a public IPv4 for the life of the instance only, no Elastic IP, no NAT gateway, IMDSv2 required,
`InstanceInitiatedShutdownBehavior=terminate`, tags `Name=exp12b-adk-1ake-largebox` and `Project=ensembits-eval`. The instance id is written
to `aws/last_instance_id.txt`, and the id, the AMI id, that date, the subnet, the prefix, the budget, the box-gate floor, `--max-hours` and the
bundle hash to `aws/last_launch.json` (experiment 12 did not record its AMI id; this is the fix).

**This is the only step on the money path with no automatic backstop.** Everything after the first S3 object is watched by something — the box
gate, the clearance monitor, the benchmark gate, `--max-hours`, the dead-man timer — but between `run-instances` and `s3_probe.txt` only a person
can tell that an instance is running. So:

* **(a) After any non-zero exit of `launch.sh`, check before retrying.** An instance can exist although the CLI call failed, and then
  `aws/last_instance_id.txt` and `aws/last_launch.json` were never written:

  ```sh
  aws ec2 describe-instances --region us-east-1 --filters Name=tag:Project,Values=ensembits-eval \
      Name=instance-state-name,Values=pending,running \
      --query 'Reservations[].Instances[].[InstanceId,State.Name,LaunchTime,PublicIpAddress]' --output text
  ```

  Nothing listed → the launch really did fail and may be retried. Something listed → **do not launch a second one**; that instance is the run.
* **(b) T+15 minutes: if `s3_probe.txt` has not appeared under `exp12/12b/` fifteen minutes after launch, run the same `describe-instances`.**
  An instance that is still running with no `s3_probe.txt` means the user data did not run: no runner, no dead-man re-arm, and the only timer is
  the 90-minute one from boot — if even that was armed. **Terminate it**; `bootstrap.log` may or may not have been uploaded, and
  `aws ec2 get-console-output --region us-east-1 --instance-id <id>` is worth reading first.
  Terminating is an EC2 write: **the person running this approves and runs it**, the agent does not (the command is in section 7).

## 5. What to watch, in order (read-only; about 13 to 15 h in total)

```sh
# `watch` is not on every macOS; this is the portable form. Ctrl-C to stop it.
while true; do
  date -u +%FT%TZ
  aws s3api list-objects-v2 --bucket ensembits-md12-ceb64b8c --prefix exp12/12b/ \
    --query 'Contents[].[Key,Size,LastModified]' --output text
  sleep 300
done
aws s3 cp s3://ensembits-md12-ceb64b8c/exp12/12b/bench.json -            # the gate, about 8 min after launch
aws s3 cp s3://ensembits-md12-ceb64b8c/exp12/12b/clearance_1AKE_r1.tsv - # the clearance trace, after each replica
```

**The first thing to watch for is `s3_probe.txt`, and it has a deadline: fifteen minutes (section 4b).** Nothing else in this section is
urgent; that one is, because an instance with no `s3_probe.txt` is an instance with no runner watching it.

| when | object | what it means |
|---|---|---|
| about 4 min | `s3_probe.txt` | the role can write; nothing is started before this succeeds |
| about 6–8 min | `bench.json` | the gate (section 6). If it is absent and the instance is gone, read `bootstrap.log` |
| about 10 min | `run.log` grows | equilibration of r1, then the box gate |
| about 4.3 h at 393 ns/day, 4.7 h at the planning 357.6 | `1AKE_r1.tar` (**about 2.7 GB**, estimated: see section 8 and README.md, "What is saved"), `summary.json`, `clearance_1AKE_r1.tsv` | r1 done and verified; r2 starts |
| about 8.6 / 12.8 h, or 9.4 / 14.1 h at the planning speed | `1AKE_r2.tar`, `1AKE_r3.tar` | r2, r3 |
| any time | `flagged_1AKE_rN.tar` | the clearance monitor or the box gate stopped that replica; **the run ends and the machine terminates** |
| any time | `partial_1AKE_rN.tar` | a fatal error; whatever the replica had is there |

## 6. The gate's go / no-go (the runner decides this itself; this is how to read it)

`bench.json` → `passes`. It is `true` only if **all three** hold (the third is new on 2026-12-27, with the dataset outputs):

* `all_stable` — the timed window's mean temperature is within 310 ± 5 K, the mean temperature at 4 fs is within 3 K of the mean at 2 fs,
  and the mean potential energy at 4 fs is within the larger of 0.1% and four standard errors of the value at 2 fs; and
* `disk_free_gb` ≥ `disk_required_gb` (`--min-free-gb`, 25 GB) — there is room for about 16.2 GB of replica directories and tars
  (estimated). **Attempt 1 measured 22.77 GB free of the then 75 GB volume** — the AMI occupies about 52 GB — **and this gate stopped the run at exit 9**; the volume is 150 GB from attempt 2 on, about 98 GB free, and the gate still checks and records the figure;
* `extras_selftest` — the dataset writers wrote three production-like frames on this system and read them back with the right shapes,
  atom counts and finiteness (`extras_selftest_detail` has what it measured, including `seconds_per_frame_with_extras` against
  `seconds_per_frame_plain`). This clause runs **before** the timed window, so a broken writer costs one equilibration; and
* `real_total_cost_usd_gate` ≤ `budget_usd` (15.0), where the cost is the **one formula** of section 0:
  `(210 / (ns_per_day_4fs_timed / 1.05) * 24 * (1 + extras_overhead) + 0.15 h) × $0.826238 + $0.15`, with `extras_overhead` measured by the
  bench stage's own self-test of the dataset writers and printed as `extras_overhead_fraction` beside the source it used.
  The division by `--gate-to-production` is the point: `ns_per_day_4fs_timed` is a *gate window*, and in experiment 12 a gate window read
  3.6 % to 5.2 % above production. `bench.json` prints both speeds (`ns_per_day_4fs_timed_gate` and `ns_per_day_production_equivalent`) and
  both break-evens (`slowest_ns_per_day_that_passes` = 285.6 of production, `slowest_gate_reading_that_passes` = 299.9 as the window reads it).

`false` → the runner uploads `bench.json`, `run.log` and `summary.json`, exits 3 and switches the machine off (terminate). Nothing was
produced and the bill is about $0.15 to $0.30. Expected `ns_per_day_4fs_timed` is about 413; **below 299.9 as the window reads it (285.6 of production)
the gate fails by design** — do not raise the budget to get past it without saying so in the README.

`bench.json` also carries the box gate for the benchmark system (`states.1AKE.box_gate`): `passes: false` there means the equilibrated edge
came out under 8.75 nm and **the run stops before production**, which is the cheapest possible failure (exit 7). Section 0b has the arithmetic.

**What exists in the bucket after each way the run can stop** (so that an absence is read correctly):

| how it stopped | exit | in `exp12/12b/` afterwards |
|---|---|---|
| box gate fails on the **benchmark** replica | 7 | `s3_probe.txt`, **`bench.json`** (with `states.1AKE.box_gate.passes = false`, the measured edge, and no timed window or cost projection), `run.log`, `summary.json` with a `flag_box` whose `replica` is `null`. **No `flagged_*.tar` and no `clearance_*.tsv`** — no production replica had started, and the benchmark's own `clearance.tsv` stays on the instance disk, which is deleted with it |
| **not enough free space** | **9** | `s3_probe.txt`, **`bench.json`** with `passes: false`, `stopped_at: "disk_free"`, `disk_free_gb` and `disk_required_gb`, the box gate's numbers and **no** timed window, self-test or cost projection; `run.log`, `summary.json`. No tars. It fires after the benchmark replica's equilibration and before anything is written, so the bill is about $0.15 to $0.30 |
| the dataset writers fail their self-test | **8** | `s3_probe.txt`, **`bench.json`** with `extras_selftest: false` and `extras_selftest_detail.reason`, `stopped_at: extras_selftest`, the box gate's numbers and **no** timed window or cost projection; `run.log`, `summary.json`. No tars. It fires after the benchmark replica's equilibration, so the bill is about $0.15 to $0.30 |
| stability or cost gate fails | 3 | `s3_probe.txt`, `bench.json` (`passes: false`), `run.log`, `summary.json`. No tars |
| box gate fails on a **production** replica | 7 | the above plus `flagged_1AKE_rN.tar` and `clearance_1AKE_rN.tsv` for that replica, `summary.json` with `flag_box.replica` set |
| the clearance monitor flags a replica | 7 | `flagged_1AKE_rN.tar` (the unfinished segment's frames included), `clearance_1AKE_rN.tsv`, `summary.json` with `flag_pbc`, plus any replica that finished earlier. **The replicas after it never start** |
| a fatal error | 4 | `partial_1AKE_rN.tar` for the replica in flight, `summary.json`, `run.log`, plus any finished replica |
| `--max-hours` reached between replicas | 5 | the finished replicas, `summary.json` saying which one it stopped before |
| the user data never ran | — | **nothing but what `launch.sh` uploaded** (`bundle.tar`), possibly `bootstrap.log`. That is section 4b's case |
| everything worked | 0 | `s3_probe.txt`, `bench.json`, three `1AKE_rN.tar`, three `clearance_1AKE_rN.tsv`, `summary.json`, `run.log`, `bootstrap.log` |

## 7. Teardown check (read-only; run it as soon as the last tar is in S3)

```sh
bash experiments/13-adk-1ake-largebox/aws/teardown_check.sh      # us-east-1, us-east-2, us-west-2
```

Must print `CLEAN: 0 instances, 0 volumes, 0 elastic IPs, 0 NAT gateways`. If an instance is still listed, terminate it:
`aws ec2 terminate-instances --region us-east-1 --instance-ids "$(cat experiments/13-adk-1ake-largebox/aws/last_instance_id.txt)"`
— **(needs your approval, and it is the only EC2 write besides the launch)**.

## 8. Download and verify (read-only; **about 8.1 GB**, estimated)

```sh
mkdir -p data/13-adk-1ake-largebox/runs && cd data/13-adk-1ake-largebox/runs
for k in summary.json bench.json run.log bootstrap.log clearance_1AKE_r1.tsv clearance_1AKE_r2.tsv clearance_1AKE_r3.tsv \
         1AKE_r1.tar 1AKE_r2.tar 1AKE_r3.tar; do
  aws s3 cp "s3://ensembits-md12-ceb64b8c/exp12/12b/$k" .
done
# the three hashes must match summary.json's tar_sha256, which S3 also verified on upload
shasum -a 256 1AKE_r*.tar
python3 -I -c 'import json;s=json.load(open("summary.json"));print({k:v["tar_sha256"] for k,v in s["replicas"].items()})'
for r in 1 2 3; do aws s3api head-object --bucket ensembits-md12-ceb64b8c --key "exp12/12b/1AKE_r$r.tar" \
  --checksum-mode ENABLED --query '[ContentLength,ChecksumSHA256]' --output text; done
```

**Check the disk before you start**: the three tars are about **8.1 GB** in all (estimated — about 2.7 GB each: protein frames and
metrics, full-system frames, the velocity and force arrays, every checkpoint at about 8.6 MB, the serialised system at about 12.5 MB, and
the logs; experiment 12's were about 290 MB each, which was the protein positions alone). Unpacking them doubles that. `README.md`, "What is saved (the dataset)", and
`DATASET_SCHEMA.md` say what each file holds, and `status.json` inside every tar carries the SHA-256 of **every** per-segment file, so a
single bad file can be found without re-downloading the tar. The download itself is inside AWS's 100 GB a month of free egress.

Only after all three match, and after the off-Mac backup the user asks for, is deleting anything from S3 on the table —
**(needs your approval; the agent never deletes an S3 object)**.

## 9. Every S3 key this experiment can write

All of them are under `exp12/12b/`, and the runner refuses any other prefix (`--s3-prefix`), as does `launch.sh` (`PREFIX`) and
`user_data.sh`. Experiment 12's objects under `exp12/` are never written to.

| key | written by |
|---|---|
| `exp12/12b/bundle.tar` | `launch.sh`, only with `LAUNCH=yes` |
| `exp12/12b/bootstrap.log` | `user_data.sh`, on failure and at the end |
| `exp12/12b/s3_probe.txt` | the runner, before anything else |
| `exp12/12b/bench.json` | the runner, at the gate |
| `exp12/12b/summary.json`, `exp12/12b/run.log` | the runner, after each replica and at exit |
| `exp12/12b/1AKE_r1.tar`, `_r2`, `_r3` | the runner, verified upload (SHA-256 checked by S3 and read back). About 2.7 GB each (estimated): see section 8 |
| `exp12/12b/clearance_1AKE_rN.tsv` | the runner, best effort, after each replica |
| `exp12/12b/partial_1AKE_rN.tar` | the runner, on a fatal error |
| `exp12/12b/flagged_1AKE_rN.tar` | the runner, on FLAG_PBC or FLAG_BOX |

## 10. The diff against experiment 12's runner, hunk by hunk

`results/13-adk-1ake-largebox/runner_diff_vs_exp12.txt` is `diff -u` of the two files (23 hunks). None of them changes a physical setting;
`physics_parity.py` checks that independently, by serialising both builders' `System` and `Integrator` and comparing them byte for byte.

| hunk | what it does |
|---|---|
| 1 | the docstring: one state, the live monitor, the box gate, the budget, and the dataset outputs |
| 2 | two imports the dataset writers need (`shutil`, `struct`) |
| 3 | `STATES` and `DEFAULT_ORDER`: 1AKE only, r1, r2, r3 |
| 4 | `S3_PREFIX = "exp12/12b"`, the one prefix this experiment may write under |
| 5 | the `PBCFlag`, `BoxGate`, `ExtrasSelfTest` and `DiskFree` exceptions, `free_gb`, and the dataset writers as plain functions: `write_npz_durable`, the two npz schemas, `extra_arrays`, `full_arrays`, `read_dcd_header`, `check_npz_file` (the functions `dataset_io_test.py` exercises) |
| 6 | the periodic-image section: `image_clearance`, `heavy_diameter` and their two block helpers |
| 7 | the counters on the replica (clearance warnings, minimum, calls, seconds), `box_gate_result`, and `extras_setup_failed` |
| 8 | `build()` writes the serialised system, integrator and protein topology (`write_setup`) |
| 9 | `measure(..., with_extras=)`: the state is asked for velocities and forces **in production only** |
| 10 | `Replica.clearance` and the TSV header; and the dataset writers as methods: `write_setup`, `extras_fail`, `extras_begin`, `wants_extras`, `extras_frame`, `extras_flush_and_close`, `extras_finish` |
| 11 | `Replica.box_gate`, called at the end of `equilibrate`; and `stale_candidates`, the one resume rule over `seg_*`, `ckpt_*`, `full_*` and `extra_*` |
| 12 | the frames-per-measurement arithmetic, and the refusal to resume a replica already flagged |
| 13 | the monitor's settings and the new keys into `status.json`; the warning count restored on resume; the per-segment minimum starting at infinity |
| 14 | the production loop: the monitor call and the extras calls inside the frame loop, the per-segment fields in `status.json`, **every** checkpoint kept (experiment 12 deleted `ckpt_{seg-2}`), the clearance in the log line, `flag()`, and `package(include_partial=)` so a flagged replica keeps its part files |
| 15 | the text of the S3 write probe |
| 16 | `extras_selftest`: three production-like frames written with the production writers on the real system and read back, before the speed gate |
| 17 | the box gate at the bench stage (`bench.json` written and uploaded with its numbers before the exception is re-raised), the **free-space gate** and the **dataset self-test**, both wired in before the timed window, and the timed window for the one state |
| 18 | the box gate and the measured per-call cost of the monitor into `bench.json` |
| 19 | the cost arithmetic for one state: the gate speed divided by `--gate-to-production`, the **measured** extras overhead folded into the projected hours, the all-in rate, `--overhead-hours` (raised if the measured equilibrations would not fit), and the break-even on both bases |
| 20 | the new flags and the changed defaults (seeds 1401–1403, budget 15, total-ns 210, the monitor, the box gate's 8.75 nm floor, the extras at $0.021438/h, the $0.15 S3 overhead, 0.15 overhead hours, the 1.05 gate-to-production factor, the free-space gate `--min-free-gb` 25, and the dataset outputs `--full-frame-ps`, `--no-extras-npz`, `--extras-overhead-fraction`) |
| 21 | `ExtrasSelfTest` caught at the bench stage (exit 8) and `DiskFree` (exit 9), and the dead-man re-arm from the one-state, gate-corrected projection |
| 22 | `PBCFlag` and `BoxGate` are not retried by the attempt loop |
| 23 | the clearance, the extras and the free space after each upload into `summary.json`, the per-replica TSV upload, the handler that writes the flag, uploads and terminates, and `include_partial=True` on the fatal-error upload too (experiment 12 dropped the segment in flight) |

## 11. The CPU tests of the runner, as they were run

All of them ran on this Mac's CPU with tiny lengths, from the project directory, on 2026-12-27. `OUT` is a directory under the system
temporary directory; nothing was written inside the repository.

**Which of them saw the 9.00 nm system, and which did not.** The box was raised from 8.60 to 9.00 nm after most of these had already run.
Five checks were then redone or added: `dataset_io_test.py` (**12 of 12**, I/O only), `physics_parity.py` (**EQUAL**, with the dataset
writers in place), `clearance_monitor_test.py --frames 40`
(exact agreement, both verdicts fire), the **normal two-segment `produce` run** (exit 0, box gate 8.8712 nm against 8.75) and the
**bench-stage box-gate failure** at `--box-gate-min-edge-nm 9.5` (exit 7, `bench.json` written with the measured 8.870 nm edge).
**Every other row below was last run on the superseded 8.60 nm system or on `SMALL`, and has not been repeated**, because no local MD may
run on this machine any more (the user's standing order of 2026-12-27: simulations run on AWS) and because what changed in those code paths
is constants and wording — the box-gate floor, the registered box range, the planning speed and the docstrings — and not control flow.
`results/13-adk-1ake-largebox/runner_diff_vs_exp12.txt` is the evidence for that claim, hunk by hunk.
**So the instance's own bench stage is the first real run of the 9.00 nm system**: its equilibration, its box gate, `bench.json` and the
five-minute speed gate. That is by design — the gate is cheap to fail (about $0.15 to $0.30) and section 6 says exactly which objects appear
in the bucket after each way it can stop. `BIG` is 12b's own system (`data/13-adk-1ake-largebox/systems`, **9.00 nm,
49,302 atoms**, 15,291 waters, 46 Na, 42 Cl, 47,558 constraints; `1AKE_solvated.pdb` SHA-256 `9dcff092000bd8f6…`); `SMALL` is experiment 12's 1AKE system
(`data/12-adk-explicit-validation/systems`, 6.775 nm, 19,959 atoms), which needs `--box-gate-min-edge-nm 6.0` to get past the box gate.

| test | system | what it showed |
|---|---|---|
| normal run, 2 segments | SMALL, **BIG (9.00 nm, re-run)** | exit 0; equilibration, box gate, frames, metrics, checkpoints, tar. On the 9.00 nm system: 11 ps of CPU equilibration ended at **8.8712 nm**, the box gate passed against 8.75 nm, frame 0 cleared 3.714 nm at a 5.299 nm diameter, the two segments cleared 3.715 and 3.739 nm with 0 warnings, and `status.json` said `complete`. (11 ps is not a settled box: section 0b. The superseded 8.60 nm system read 8.462 to 8.470 nm here.) |
| crash after one segment, `--attempts 1` | SMALL | exit 4, `status.json` names segment 1 |
| resume, same arguments | SMALL | "resuming after segment 1 of 2", exit 0 |
| crash with `--attempts 2` | SMALL | the retry resumed inside the one invocation, exit 0 |
| upload that fails once | BIG | `attempts: 2` in `summary.json`, key `exp12/12b/1AKE_r1.tar`, exit 0 |
| box gate fails in `produce` | SMALL (6.598 nm), 8.60 nm BIG with `--box-gate-min-edge-nm 9.0` (8.463 nm) | exit 7, `FLAG_BOX`, no production. **Not re-run on the 9.00 nm system**; the bench-stage row below covers the same gate on it |
| box gate fails at the **bench** stage (`all`, `--box-gate-min-edge-nm 9.5`) | **BIG (9.00 nm, re-run): 8.870 nm** | exit 7; `bench.json` **written and uploaded** with `box_gate.passes = false`, `equilibrated_box_edge_nm` 8.87, `required_min_edge_nm` 9.5, `stopped_at: box_gate` and an explicit note that no timed window, no 2 fs / 4 fs check and no cost projection were made; `run.log` and `summary.json` with `flag_box.replica = null`; no `flagged_*.tar`. (At 8.60 nm the same test used a 9.0 nm floor and read 8.4696 nm.) |
| `FLAG_PBC` | SMALL with the thresholds raised | exit 7, flagged tar uploaded, `RUNNER_SHUTDOWN_CMD` called |
| `FLAG_PBC` mid-segment (the measurement replaced by a falling sequence) | SMALL | warn at 1.150 nm, flag at 0.950 nm, the 3 frames of the unfinished segment kept in the tar, `status.json` `FLAG_PBC`, 2 warnings |
| gate passes at $15, dead-man re-armed | BIG | $1.82 at the CPU's 12.5 ns/day gate window (11.9 production-equivalent) with `--total-ns 1.0`; the log prints the whole formula; timer re-armed to 311 min (projected 2.17 h + 3 h); `--max-hours` then stopped it, exit 5 |
| the projected cost scales with `--gate-to-production` | SMALL, `--total-ns 210` at 1.00 / 1.05 / 1.20 | the projected hours and cost rise with the factor and the break-even falls in production terms while the gate-reading break-even rises; section 6 |
| gate fails at $0.50 | SMALL, BIG | exit 3, nothing produced |
| dead-man timer cannot be armed | — | `rearm_deadman` raises and production is not started (unit test, and seen for real when a test used a command that does not exist on macOS) |
| `--terminate-on-exit` without `--s3-bucket` | — | refused by the parser |
| `--s3-prefix exp12` / `exp12/other` | — | refused by the parser |
| `PREFIX=exp12` / `exp12/other` in `launch.sh` | — | refused before anything is read or uploaded |
| S3 write probe against a bucket it cannot write | — | retried for 5 minutes, then exit 6, "nothing was started" |
| `dataset_io_test.py` (**new, 2026-12-27**) | synthetic arrays, an eleven-atom synthetic topology and a monkeypatched `shutil.disk_usage`, no Context | **12 of 12** checks passed: `extra_NNNN.npz` and `full_NNNN.npz` round-trip to their schemas, a wrong shape, a non-finite value, a missing key and a file that is not a DCD are each caught, a DCD header round-trips, the resume rule's glob sees `seg_*`, `ckpt_*`, `full_*` and `extra_*` and nothing else, and the free-space gate passes with room, fires without it, writes its `bench.json` and maps to exit 9. **I/O only**: the real test of these writers is `extras_selftest` on the instance |
| `clearance_monitor_test.py --frames 40` | experiment 12's three 1AKE replicas (**re-run**) | exact agreement with `image_check.py`: 0.00e+00 nm against both the 26-shift and the 124-shift reference on 40 frames per replica; the 1.2 nm warning and the 1.0 nm abort both fire on a box shrunk on purpose; one call costs a median 7.8 ms (worst 14.5 ms), about 0.044% of production wall time at a 100 ps interval and 357.6 ns/day |
| `physics_parity.py` | **BIG (9.00 nm, re-run)** | `PHYSICS PARITY: EQUAL`; `System` XML SHA-256 `d66a96116d185132…` and `Integrator` XML `a645b0df966e8d70…` for both runners, with 49,302 atoms, 47,558 constraints and 100,345 degrees of freedom |

To repeat any of them:

```sh
PY=../../.venvs/openmm/bin/python; R=experiments/13-adk-1ake-largebox/md/run_explicit.py
BIG=data/13-adk-1ake-largebox/systems; SMALL=data/12-adk-explicit-validation/systems
TINY="--platform CPU --equil-scale 0.02 --frame-ps 2 --clearance-ps 4 --order 1AKE_r1"

$PY -I $R produce --systems $BIG   --out "$OUT/a" $TINY --production-ps 8 --segment-ps 4                       # normal, exit 0
$PY -I $R produce --systems $SMALL --out "$OUT/b" $TINY --production-ps 8 --segment-ps 4 --box-gate-min-edge-nm 6.0 \
     --attempts 1 --fail-after-segment 1                                                                       # exit 4; rerun to resume
$PY -I $R produce --systems $BIG   --out "$OUT/c" $TINY --production-ps 4 --segment-ps 4 --s3-bucket test-bucket  # with a stub `aws` on PATH
$PY -I $R produce --systems $BIG   --out "$OUT/d" $TINY --production-ps 4 --segment-ps 4 --box-gate-min-edge-nm 9.5  # exit 7, FLAG_BOX
RUNNER_TEST_IGNORE_STABILITY=1 RUNNER_DEADMAN_CMD=true RUNNER_SHUTDOWN_CMD=true \
  $PY -I $R all     --systems $BIG --out "$OUT/bg" --platform CPU --equil-scale 0.02 --bench-seconds 2 \
     --total-ns 1.0 --budget-usd 15 --box-gate-min-edge-nm 9.5                     # exit 7 at the bench stage, bench.json written
RUNNER_TEST_IGNORE_STABILITY=1 RUNNER_DEADMAN_CMD=true \
  $PY -I $R all     --systems $BIG --out "$OUT/e" --platform CPU --equil-scale 0.02 --bench-seconds 2 \
     --total-ns 1.0 --budget-usd 15 --max-hours 0.0001                                                         # exit 5 after the re-arm
RUNNER_TEST_IGNORE_STABILITY=1 \
  $PY -I $R bench   --systems $BIG --out "$OUT/f" --platform CPU --equil-scale 0.02 --bench-seconds 2 \
     --total-ns 1.0 --budget-usd 0.50                                                                          # exit 3
```

The stub `aws` for the upload tests is a 25-line script that stores objects in a directory and fails the first `.tar` put; `--total-ns` is
reduced only so that a CPU's 10 ns/day lands inside the $15 cap, and `RUNNER_TEST_IGNORE_STABILITY` is set because 11 ps of equilibration on
a CPU is not an equilibrium. Neither is ever set on the instance.

**None of the commands above may be run on this Mac any more.** The user's standing order of 2026-12-27 is that OpenMM dynamics run on AWS, not
here; what is still allowed locally is `physics_parity.py` (it builds and serialises the objects and steps nothing),
`clearance_monitor_test.py` (numpy and mdtraj over frames that already exist), `run.py freeze` / `check` in a scratch copy, `py_compile`,
`bash -n`, `tools/check_layout.py`, `tools/check_all.py` and the read-only `aws/preflight.sh` with its launch dry run.
