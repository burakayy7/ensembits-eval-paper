# Experiment 07 — MBP with its maltose

Written 2026-12-24 from the separation of the two new runs. The README (frozen by hash before any new frame was
opened) is the pre-registration; this is what the frames did.

## The answer

**MBP with its maltose did not stay apart under the rule that was written beforehand. It is
`incomplete — did not stay apart`, it is not pooled, and no tokenizer score was made for it.** The
conclusions of experiment 05 do not change: P = 10 still rests on two stay-apart proteins, AdK and ARF6.

It is closer than without the ligand. Five of the six replicas stayed on their own side. The sixth, a closed
copy, did not, and one replica is enough to fail the rule (C1 asks for every replica).

## What ran

| state | entry | residues / atoms | run | platform verdict | wall min | kept ligand residues |
|---|---|---|---|---|---|---|
| open | 1OMP | 370 / 5737 | run_0126_mbp_open_b_sample | pass | 41.6 | none |
| closed | 1ANF | 373 / 5782 | run_0127_mbp_closed_maltose_sample | pass | 44.3 | 0GA, 4GA, ROH |

Both runs have the platform's verdict `pass` (native contacts 0.976 and 0.978, secondary structure retained 0.921
and 0.920, radius-of-gyration drift −0.6% and +0.9%). The closed run kept the maltose as three GLYCAM residues
(`ROH`, `4GA`, `0GA`) beside the amber14 protein; the open run is the same input file as experiment 05's, run
again with a fresh seed.

## Did the two states stay two states?

Experiment 05's rule, unchanged: C1 every replica at least 90% of its frames closer to its own start, C2 the
between-state RMSD at least 1.25 times the within-state one and at least half the start-to-start RMSD, C3 the
platform's verdict `pass`. AdK, ARF6, LAO and MBP without maltose are experiment 05's own numbers, for scale.

| protein | status | between-state RMSD | within-state RMSD | ratio (need ≥ 1.25) | start-to-start RMSD | between / start (need ≥ 0.5) | own side, worst replica (need ≥ 0.90) | C1 | C2 | C3 |
|---|---|---|---|---|---|---|---|---|---|---|
| AdK | stayed apart | 8.61 | 2.44 | 3.53 | 7.25 | 1.19 | 1.00 | yes | yes | yes |
| ARF6 | stayed apart | 4.91 | 1.34 | 3.66 | 4.27 | 1.15 | 1.00 | yes | yes | yes |
| MBP + maltose (this experiment) | incomplete — did not stay apart | 2.76 | 1.61 | 1.71 | 3.74 | 0.74 | 0.52 | NO | yes | yes |
| LAO, no lysine (Exp 05) | incomplete — did not stay apart | 3.56 | 1.60 | 2.23 | 4.68 | 0.76 | 0.39 | NO | yes | yes |
| MBP, no maltose (Exp 05) | incomplete — did not stay apart | 1.73 | 1.70 | 1.02 | 3.74 | 0.46 | 0.11 | NO | NO | yes |

**C1 fails, in one replica; C2 and C3 hold.** Per replica, against experiment 05's MBP (no maltose):

| replica | share of frames closer to own start: experiment 05 (no maltose) | this experiment (with maltose) | median RMSD to own start, now (A) | median RMSD to the other state's start, now (A) |
|---|---|---|---|---|
| closed_r1 | 0.11 | 1.00 | 1.39 | 3.63 |
| closed_r2 | 0.53 | 1.00 | 1.34 | 3.78 |
| closed_r3 | 0.89 | 0.52 | 2.12 | 2.39 |
| open_r1 | 0.90 | 0.99 | 1.89 | 2.86 |
| open_r2 | 0.97 | 1.00 | 1.49 | 3.23 |
| open_r3 | 0.89 | 1.00 | 1.71 | 3.40 |

- **The open state now stays open** in all three replicas (0.99, 1.00, 1.00); in experiment 05 it sat at 0.90,
  0.97, 0.89. The open input file is the same; the difference is three new random starts, so this is also the
  size of draw-to-draw variation for an unchanged system.
- **The closed state stays closed in two of three replicas** (1.00, 1.00) and not in the third (`closed_r3`, 0.52).
  Without the maltose all three fell under the 0.90 rule (0.11, 0.53, 0.89). With three replicas per state, 3 of 3
  against 1 of 3 is not distinguishable from chance (one-sided Fisher exact test 0.2), so this is a direction and
  not a demonstration that the ligand is what held the other two.
- **When `closed_r3` left.** An independent recomputation (below) found it entirely on its own side for frames
  0–49 (50 of 50) and almost entirely off it for frames 50–99 (2 of 50 closer to its own start). It did not reach the
  open start: in the second half its mean RMSD is about 2.6 Å to its closed start and
  about 1.9 Å to the open start (its closest approach to the open start was 1.58 Å), where the two starts are
  3.74 Å apart. It moved partway, at about 100 ps of production, and stayed there. Its first 100 ps, with the maltose in place, looked like the other two.
- **C2 now holds** (between 2.76 Å against within 1.61 Å, a ratio of 1.71, and 0.74 of the start-to-start RMSD of
  3.74 Å); in experiment 05 it failed (1.73 against 1.70 Å).

## Did the maltose stay in its site?

Descriptive, not a rule. The distance from the maltose's centre of mass to the centroid of the Cα atoms of the 16
protein residues within 4.5 Å of it in the input:

| replica | median distance, maltose to site (A) | smallest | largest | median minus start |
|---|---|---|---|---|
| r1 | 1.21 | 0.49 | 2.04 | +0.14 |
| r2 | 1.16 | 0.51 | 2.26 | +0.09 |
| r3 | 1.85 | 0.71 | 2.82 | +0.78 |
| start (input file) | 1.07 |  |  |  |

In every replica the median is within 2 Å of the start (the largest rise is 0.78 Å, in `closed_r3`), so the
pre-registered prediction about the site held. In `closed_r3` the distance rose from about 1.3–1.8 Å in the first
half to about 1.9–2.3 Å in the second, in the same window in which the protein moved; the other two replicas
stayed at 0.8–1.7 Å. That is two things that happened together in one replica. It does not say which led.

## The predictions, scored

Written before any frame was opened (README, "Predictions").

| # | prediction | stated | outcome |
|---|---|---|---|
| 1 | all three closed replicas stay closed (≥ 0.90) | 80% | **wrong**: 1.00, 1.00, 0.52 |
| 2 | all three open replicas stay open (≥ 0.90) | 45% | right: 0.99, 1.00, 1.00 |
| 3 | C2 holds if C1 does; C3 holds for both | 90%, 90% | C1 did not, so the conditional was not tested; C2 held anyway, C3 held |
| 4 | MBP stays apart | 30% | **wrong** |
| 5 | maltose stays in its site (median within 2 Å of start, every replica) | 85% | right (largest 0.78 Å) |
| 6 | if it stays apart, V1 `latent` − `flip` at P = 10 is `adds` and `latent` − `jaccard` is not | 65%, 75% | not tested: it did not stay apart |

The two I was most confident of at the start were the closed state staying closed (80%) and the maltose staying
put (85%). One of the two failed, in a third of the closed replicas.

## What the independent checks said

Two Sonnet agents, each with its own code and none of the repository's, because the decision rests on a few
numbers. (The request asked for Opus 5.0 agents. The agent tool offers only an `opus` alias that cannot be pinned
to 5.0, and earlier `opus` agents on this work were stopped by Opus 5.5 safeguards, so none was used.)

- **Before the runs** (`recipes/input_check_summary.txt`, summarised in the README): the maltose input file equals
  1ANF's atoms and bonds, the sugar maps onto the GLYCAM templates the right way round, both centres are α.
- **After the runs** (`recipes/independent_recompute.py.txt` and `_output.txt`): from the six trajectories and the
  start files, with its own superposition (checked against `mdtraj.rmsd` to 3e-5 Å), it reproduced all six C1
  fractions (0.99, 1.00, 1.00, 1.00, 1.00, 0.52), between 2.756 Å, within 1.609 Å, start-to-start 3.737 Å, the
  maltose site (16 residues, start 1.068 Å, medians 1.210, 1.159, 1.846 Å) and the largest and smallest distances.
  It found no residue-name or numbering mismatch between the topologies and the start files. Its first attempt
  had a bug of its own in the within-state pairs, fixed before the numbers above.

## What this means for experiment 05's questions

Nothing is added. The questions were asked of the proteins whose states stayed two states, and MBP is again not
one. P = 10 stays on AdK and ARF6, LAO and MBP stay `incomplete`, and experiment 05's report is not changed. The
ligand did not rescue MBP as a third protein, and by the README's rule there is no second try: no replica was
repeated, no seed chosen, and no threshold moved to let `closed_r3` through.

## What this does not show

- That maltose is why two closed replicas stayed closed: three replicas per state, 0.2 ns, and a test that cannot
  tell 3 of 3 from 1 of 3.
- That a longer run, a different force field or explicit water would keep all three. Any replica of any state
  could move further in more time; this window is 0.2 ns of implicit solvent.
- That the GLYCAM maltose beside ff14SB is a good model of the bound sugar. It stays near its site and that is all
  that was looked at.
- Anything about LAO: it was not run. Its failure was its open (apo) state drifting closed, which a ligand in the
  closed state cannot affect, and lysine has no template in amber14 (README, "Part L"). LAO stays `incomplete`
  from experiment 05, and whether to test it in explicit solvent, without a ligand, is open.
- Any tokenizer result for MBP. None was made, as the README says: it scores only a protein that stayed apart.
  A descriptive run on the frames that exist (not pooled, labelled as chosen after seeing the result) would be a
  separate step, and would not change the outcome above.
