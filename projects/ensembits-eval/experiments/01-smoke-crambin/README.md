# 01-smoke-crambin

**What it asks.** Does the whole pipeline work, from platform frames to
Ensembits tokens to a comparison, and what do the comparison numbers look like
on a protein with nothing interesting to find?

**What would count as an answer.** Yes: two replicas of one protein go through
the pinned tokenizer and come back as 46 tokens each, deterministic, with the
agreement between them stated beside what chance would give. No: any step
fails, or the numbers cannot be reproduced by running it again. It is *not*
asked whether Ensembits is any good, because crambin cannot say.

**How it was run.**

```sh
python3 -m assay run projects/ensembits-eval/plans/frames.toml
python3 -m assay ensembles                       # note the run id
.venvs/ensembits-eval/bin/python projects/ensembits-eval/experiments/01-smoke-crambin/run.py --run <run id>
```

**What it found.** Run on 19 December 2026 on `run_0023_1crn_sample` (crambin,
implicit solvent, 310 K, 2 replicas × 1 ns, a frame every 10 ps, spec hash
`ccf89e89`, code `82ea41c+dirty`), CPU, Ensembits commit `99ce204`. The run
passed (native contacts 0.996, secondary structure 0.899, Rg drift 0.0001). It
is the second run of this plan: the first, `run_0022`, was made before the
platform's ensemble code was reviewed and corrected (its frames carried a unit
cell they should not have had, which this project never reads), and both are in
the table because the difference between them is a result too.

The pipeline works end to end. Agreement is the number of the 46 residues given
the identical level-0 token; "chance" is what matching at random would give from
the same token frequencies, about 1 in 60 to 70.

| compared | `run_0023` | `run_0022` | chance |
|---|---|---|---|
| replica 1 against replica 2, ten frames each, evenly spaced | 32 of 46 (0.70) | 35 (0.76) | 0.016 |
| replica 1 against replica 2, one frame each (the middle one) | 27 (0.59) | 29 (0.63) | 0.013 |
| a replica's one frame against its own ten | 20 and 27 | 29 and 28 | 0.010 to 0.014 |
| the static starting structure against each replica's ten | 26 and 27 | 29 and 30 | 0.012 to 0.014 |
| ten frames against 1, 2, 5 frames of replica 1 | 20, 36, 35 | 29, 34, 30 | 0.010 to 0.016 |

**What it shows.** Two independent nanoseconds of a rigid protein get the same
token on about two residues in three to three in four when each is given ten
frames, and on a little over half when each is given one. Ten frames agreed
between replicas better than single frames did in both runs (32 against 27,
35 against 29 of 46), which is two draws and not a trend.

**The two runs are the same question asked twice.** Same plan, same seeds, same
settings, same spec hash: OpenCL in single precision does not reproduce a
trajectory, and the agreement between replicas moved by three residues of 46,
and one cell of the last row by nine (29 to 20). That is the scale of noise a
later comparison has to beat, and it is a reason to want at least three replicas
and several draws of frames before reading anything into a difference of a few
residues. Nothing in this experiment is large enough to be read that way.

**What it does not show.**

- *That the tokens reflect dynamics.* The chance level only says the tokens are
  residue-specific: 46 residues use 45 or 46 different tokens. Crambin barely
  moves, so a tokenizer that read only the static structure would agree with
  itself between replicas about as well, and the static-against-ensemble row
  (26 to 30 of 46) says that is not far off. Whether a token changes when a
  residue's *motion* changes needs a protein that moves and a pair of conditions
  known to differ: experiment 03.
- *Anything about a protein that moves*, for the reason above.
- *The effect of the number of frames*, beyond "two runs, one draw each".
- *Anything on a GPU*: it ran on the CPU, and `mps` was not tried.
- *That these frames resemble Ensembits' training data* in length, temperature
  or solvent: see the project README.
