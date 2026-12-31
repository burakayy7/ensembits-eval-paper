# 02-adenylate-kinase-calibration

**Why this is its own experiment.** Nothing here is a de novo design. Adenylate
kinase (E. coli, 214 residues) is a natural protein with the same sequence
crystallised open (4AKE, apo) and closed (1AKE, with the inhibitor Ap5A), and
two copies of each state in every crystal. That gives what a designed hinge
cannot give: a large motion that is known to be real, and copies of one state
that are known to be the same. It is a calibration, so that a later result on a
designed hinge can be read against numbers measured where the answer is known.

**What it asks.** Two things, on a motion of 7 Å in Cα RMSD:

1. *The noise floor.* How much do Ensembits' tokens and latents change between
   two copies of the **same** state? A change between two states is only news
   if it exceeds that.
2. *The hinge.* Past that floor, does the encoder tell the states apart, and
   does the **decoder**, which is what turns a token back into a set of frames?
   Where on the chain: the residues that moved, or the ones whose surroundings
   changed?

**What would count as an answer.** Written after the crystal half had run and
before the MD half did.

- *The floor* is the same-state flip rate and latent distance, quoted beside
  every between-state number.
- *The encoder separates the states* in a region if, for the residues there,
  the between-state flip rate and latent distance sit clearly above the
  same-state ones, and the held-out latent test (below) is above its chance of
  0.5 in every reference/held-out/other triple.
- *The decoder separates them* in a region if the held-out decoded-loss test is
  above 0.5 in every triple. The margin in decoded loss is stated beside it,
  because a fraction can clear 0.5 by far less than the decoder's own error
  against a real residue (about 7 on this loss), and "separates" would then say
  more than was measured.
- *The experiment could not tell* if the MD replicas of the two states did not
  stay apart (`state_separation_in_md` says by how much), because then they are
  not two states.

**The held-out test.** Encode a *reference* (a chain, or a replica's frames).
Per residue, is it closer to a held-out ensemble of its **own** state than to
one of the **other** state? By latent distance, and by the loss of its decoded
set against each (the paper's FAPE-plus-dihedral loss, the one the decoder was
trained on). Chance is 0.5. Same-state copies are the noise it has to see
through, so the test carries its own floor. The residues are not independent
draws; the range across triples is quoted instead of an interval.

**How it was run.**

```sh
# the crystal half: no simulation
curl -sS -o data/inputs/4ake.pdb https://files.rcsb.org/download/4AKE.pdb   # open, apo
curl -sS -o data/inputs/1ake.pdb https://files.rcsb.org/download/1AKE.pdb   # closed, with Ap5A
.venvs/ensembits-eval/bin/python projects/ensembits-eval/experiments/02-adenylate-kinase-calibration/run.py crystal

# the MD half (chain A only: the chain is named on each structure in the plan)
python3 -m assay run projects/ensembits-eval/plans/adk.toml
python3 -m assay ensembles                                   # note the two run ids, and that each has 3341 atoms
.venvs/ensembits-eval/bin/python projects/ensembits-eval/experiments/02-adenylate-kinase-calibration/run.py md \
    --open-run <4ake run> --closed-run <1ake run> [--verdict fail ...]       # ten frames, evenly spaced: md.result.json
#   ... --p 1                 one frame per replica: md.p1-even.result.json
#   ... --scheme fps          farthest-point frames:  md.p10-fps.result.json
```

Both files were checked before use: chains A and B of each have 214 residues
numbered 1-214 with no gaps, an identical sequence and a complete N/CA/C
backbone, and the loader's Cα positions equal a plain reading of the file's
columns (first alternate location) to 0.02 Å. Frames per ensemble, their
choice, the number of replicas and every setting of the simulations are in each
`*.result.json`.

## What the crystal half found

Measured on 21 December 2026, CPU, Ensembits commit `99ce204`; `4ake.pdb`
sha256 `ff798ee8791878eb…`, `1ake.pdb` `651e952f55f1317f…`. Result:
`results/02-adenylate-kinase-calibration/crystal.result.json`. One frame per
chain, so the "held-out" members are the other chain of the same file (same
state) and the two chains of the other file.

**The motion.** One fit over all 214 residues: Cα RMSD 7.13 Å. Fitting only the
146 CORE residues (everything outside 30-59 and 122-159) and asking how far
each residue is from where it is in the other state: CORE median 1.3 Å (90th
percentile 3.2, max 5.6, so the core is not perfectly still), NMP median 11.4 Å,
LID 16.0 Å. The two chains of one file differ by 0.61 Å (open) and 0.35 Å
(closed). Residues are split into tiers by that displacement: *still* under
1 Å (45), *mid* 1 to 3 Å (83), *moved* 3 Å and over (86).

| | still | mid | moved | all |
|---|---|---|---|---|
| **same state**, 2 pairs: level-0 token differs | 0.28 | 0.30 | 0.33 | 0.31 |
| latent distance (median) | 1.65 | 1.80 | 1.88 | 1.83 |
| descriptor change, paper loss (median) | 5.11 | 5.80 | 5.95 | 5.76 |
| **between states**, 4 pairs: level-0 token differs | 0.46 | 0.64 | 0.71 | 0.63 |
| latent distance (median) | 2.71 | 3.67 | 4.26 | 3.61 |
| descriptor change, paper loss (median) | 7.70 | 8.28 | 8.43 | 8.25 |
| held-out, closer to own state by **latent** (chance 0.50) | 0.84 | 0.86 | 0.89 | 0.87 |
| held-out, closer to own state by **decoded loss** (chance 0.50) | 0.59 | 0.65 | 0.67 | 0.65 |
| decoded loss to own state / to other state (median) | 6.67 / 7.07 | 6.74 / 7.12 | 6.90 / 7.28 | 6.76 / 7.18 |

The two same-state pairs flip at 0.285 and 0.327; the four between-state pairs
at 0.62 to 0.64. Over 8 reference/held-out/other triples the overall latent
fraction ranged 0.83 to 0.89 and the decoder fraction 0.53 to 0.72. For scale,
the median distance between neighbouring level-0 codes is 3.58.

**What it shows.**

- *The floor is high.* Two crystal copies of one state, 0.35 to 0.61 Å apart,
  get a different level-0 token at 31% of residues, and that does not depend on
  how far the residue moves between states. A between-state flip rate of 0.63
  is twice that, not ten times. Synthetic jitter reproduces the floor: noise of
  0.09 to 0.15 Å per coordinate (0.16 to 0.26 Å RMS) on 4AKE chain A flips 28%
  to 41% of its tokens.
- *The encoder separates the states, in every tier.* Between-state flips and
  latent distance are about double the floor, rising with how far a residue
  moved (flips 0.46, 0.64, 0.71), and the held-out latent test is 0.84 to 0.89
  against a chance of 0.5, with the lowest triple at 0.83.
- *The decoder separates them, but only just.* Above 0.5 in every triple (0.65
  overall, 0.53 to 0.72 across triples), so by the criterion above it
  separates; but the decoded set is only 0.42 closer in loss to its own state
  than to the other (6.76 against 7.18), when the decoder's own error against a
  real residue is about 7 and two real copies of one state are 5.8 apart. On a
  motion of 7 Å in RMSD, and 11 to 16 Å at the two domains, the decoded set is
  a poor place to read the state from. So the decoder's weakness at the designed
  hinge pair measured earlier (two designed structures, not yet an
  experiment of its own) is not specific to a small hinge. That pair was measured differently (copies of
  one structure, nearest decoded slot) and is not directly comparable.
- *It is not simply what moved.* The LID moves furthest (16 Å) and is the
  least visible domain: 0.48 of its tokens flip between states, 0.79 on the
  latent test, 0.56 on the decoder test. The NMP-binding domain, which moves
  11 Å, is the most visible: 0.93, 0.98, 0.79. The descriptor is made from a
  residue's 16 nearest neighbours, so a domain that moves as a rigid body keeps
  its interior neighbourhoods. Counting how many of a residue's 15 neighbours
  are different residues in the other state (the model's own neighbour list):

  | neighbours changed | residues | flips | latent (median) |
  |---|---|---|---|
  | same state, none | 286 | 0.30 | 1.72 |
  | same state, 1-2 | 141 | 0.30 | 2.03 |
  | between states, none | 176 | 0.40 | 2.52 |
  | between states, 1-2 | 524 | 0.62 | 3.52 |
  | between states, 3-5 | 128 | 0.93 | 6.01 |
  | between states, 6-15 | 28 | 0.86 | 9.79 |

  Across the between-state residues the rank correlation of latent distance
  with the number of neighbours changed is 0.55, and with how far the residue
  moved 0.26. 68% of LID residues have any neighbour change, against 80% of
  CORE and 92% of NMP. That is an association over one pair of structures, not
  an intervention; it says the tokens follow a residue's surroundings better
  than its displacement.

**What it does not show.**

- *Anything about molecular dynamics.* These are crystals. Chains A and B share
  a crystal and its packing, so they are not independent copies in the strict
  sense; their 0.35 to 0.61 Å difference may be smaller than the
  fluctuation in solution, in which case this floor is on the low side. The MD
  half is how to find out.
- *That the two states differ only in backbone.* 1AKE has Ap5A bound and 4AKE
  has nothing; the tokenizer is given the backbone only.
- *The effect of the number of frames:* every ensemble here is one frame.
- *That the descriptor, and not the encoder, is the cause of the floor.* The
  neighbour-order mechanism seen on the designed hinge is an association there
  too, and no step has been replaced to test it.

## What the MD half found

Measured on 21 December 2026, CPU, Ensembits commit `99ce204`. Frames:
`run_0118_4ake_sample` (spec `71b4bb8f`) and `run_0119_1ake_sample` (spec
`8ad6d523`), both `openmm.sample` from `plans/adk.toml`: chain A only (3,341
atoms), implicit solvent (GBn2), 310 K, 3 replicas of 0.2 ns each after 50 ps
of restrained warm-up and 50 ps of equilibration, a frame every 2 ps (100 per
replica), code `4a25171+dirty`. Both passed the platform's own checks (native
contacts 0.968 and 0.963, secondary structure retained 0.896 and 0.884, Rg
drift +0.021 and -0.002), so the default verdict filter was enough. Results:
`results/02-adenylate-kinase-calibration/md.result.json` (ten frames per
replica, evenly spaced, 22 ps apart), `md.p1-even.result.json` (one frame) and
`md.p10-fps.result.json` (ten frames by farthest-point sampling).

A first attempt at these runs (`run_0101_4ake_sample`, `run_0117_1ake_sample`)
simulated both copies in the crystal's asymmetric unit, because the plan named
the chain in the wrong place; the project refused them (428 residues) and
nothing here uses them. See `plans/adk.toml`.

**Did the states stay two states?** Yes. The closed replicas stayed close to the
closed crystal and far from the open one: over the residues that move between
the crystals, their median Cα displacement after fitting the CORE is 2.1 to
2.5 Å from the closed crystal and 10.1 to 11.6 Å from the open one; from first
frame to last they ended 0.2 to 0.8 Å nearer the open crystal than they
started, which is small beside the 11 Å between the states. The open replicas
are the loose ones: 2.4 to 3.7 Å from the open crystal, and open replica 3
reached 7.7 Å by its last frame, moving *away* from closed (12 to 15 Å). MD
open against MD closed is 12.0 Å (range 10.5 to 13.9; the crystals are 11.1);
two replicas of one state are 3.4 Å apart (range 2.4 to 4.4). So the condition
under which this half "could not tell" did not occur.

| | crystal copies, 1 frame | MD, 1 frame | **MD, 10 frames** | MD, 10 frames, fps |
|---|---|---|---|---|
| **same state**: level-0 token differs | 0.31 | 0.62 | **0.47** | 0.46 |
| latent distance (median) | 1.83 | 3.72 | **2.47** | 2.40 |
| **between states**: level-0 token differs | 0.63 | 0.70 | **0.64** | 0.66 |
| latent distance (median) | 3.61 | 4.32 | **3.71** | 3.65 |
| held-out, own state by **latent** (chance 0.50) | 0.87 | 0.62 | **0.75** | 0.77 |
| range over triples | 0.83 to 0.89 | 0.54 to 0.68 | **0.66 to 0.86** | 0.67 to 0.84 |
| held-out, own state by **decoded loss** (chance 0.50) | 0.65 | 0.54 | **0.61** | 0.61 |
| range over triples | 0.53 to 0.72 | 0.42 to 0.66 | **0.44 to 0.77** | 0.44 to 0.74 |
| decoded loss to own / to other (median) | 6.76 / 7.18 | 7.20 / 7.32 | **7.26 / 7.43** | 7.21 / 7.40 |

Same-state is 6 pairs (3 per state) and between-state 9; the held-out test has
36 reference/held-out/other triples, which reuse the same six replicas and are
not 36 independent tests. The "MD, 1 frame" column is the one to set beside the
crystals, which were one frame per chain; the ten-frame columns ask a different
question (the encoder is given a set of frames), and are what the project's
other experiments use. By tier, ten frames, evenly spaced (still, mid, moved):
same-state flips 0.35, 0.49, 0.52; between-state 0.48, 0.65, 0.72; held-out
latent 0.76, 0.71, 0.79; held-out decoder 0.58, 0.62, 0.61. By domain (CORE,
NMP, LID): same-state flips 0.47, 0.60, 0.39; between-state 0.62, 0.90, 0.50;
held-out latent 0.74, 0.87, 0.72; held-out decoder 0.61, 0.66, 0.55.

**What it shows**, against the criteria written above:

- *The floor is higher in MD than between crystal copies, and the encoder
  needs the ten frames to get past it.* One MD frame per replica flips 62% of
  tokens between replicas of the same state (the crystal copies: 31%), and 70%
  between states, so the gap that was 0.32 on crystals is 0.08. Ten frames bring
  the floor to 0.47 and the between-state rate stays about where it was (0.64),
  a gap of 0.17. Part of this is not tokenizer noise: replicas of one state
  here differ by a median 3.4 Å (2.4 to 4.4) at the residues that move, where
  the two crystal copies differ by 0.90 Å (open) and 0.31 Å (closed) in the
  same measure, so this floor includes what the simulated protein does within
  a state, which is the floor a comparison between MD ensembles of a designed
  protein will face. Synthetic jitter of 0.26 Å RMS on one MD frame flips
  0.40, below the one-frame MD floor of 0.62.
- *The encoder separates the states with ten frames, in every tier and every
  triple, but less than on crystals.* Between-state flips and latent distance
  exceed the same-state ones in each tier, and the held-out latent test is 0.75
  with its lowest triple at 0.66 (chance 0.5); on crystals it was 0.87 and
  0.83. With one frame it is above 0.5 in every triple only by a little (lowest
  0.54), so by the criterion as written it passes, and the margin is small.
- *The decoder does not separate them by the criterion.* The held-out decoded
  loss test is 0.61 on average but 0.44 in the worst triple, below 0.5, so
  "above 0.5 in every triple" is not met (one frame: 0.54 and 0.42). The decoded
  set is 0.17 closer in loss to its own state than to the other (7.26 against
  7.43), when the decoder's own error against a real residue is about 7; on
  crystals the margin was 0.42. The decoder's weakness at a large motion is
  therefore not an artefact of using crystals; it is no better on MD frames.
- *The LID is again the least visible domain.* It moves furthest and gets
  0.50 flips between states (0.39 within), 0.72 on the latent test and 0.55
  on the decoder test; the NMP domain gets 0.90 (0.60), 0.87 and 0.66. That
  matches the crystal half; the neighbour-change analysis of the crystal half
  was not repeated on MD frames.
- *Which ten frames made little difference.* Evenly spaced and farthest-point
  frames agree to within 0.03 on every fraction in the table (the ends of the
  ranges included) and within 0.07 on every distance or loss, so within this
  pair of schemes the frame choice is not what moves the numbers. How many
  frames does: one against ten.

**What it does not show.**

- *That 0.2 ns, three replicas and one starting structure per state are enough.*
  Replicas of a state start from the same coordinates, which should make them
  more alike than independent starts would, so the floor is probably on the
  low side and the held-out own-state test is probably easier than it should
  be; the open state also wandered (up to 7.7 Å from its crystal), so it is not
  one point. Nothing here samples the open-closed transition, and the closed
  state stayed closed for 0.2 ns only; a longer run could differ.
- *That implicit solvent at 310 K looks like Ensembits' training frames.* The
  checkpoint is `bioemu_cath_misato_lam10`; whether 0.2 ns of GBn2 is close to
  that data was not measured.
- *That the numbers carry to another protein.* They are one protein, one pair
  of states, one number of frames. They are what a designed-hinge comparison
  must be read against, and that comparison has to be measured on the design.
- *The 1AKE state without its ligand as a model of 1AKE with it.* The
  inhibitor Ap5A was dropped (the closed backbone stayed closed anyway), and 2
  residues have alternate locations, of which the first was used.
- *The mechanism.* That tokens follow a residue's neighbour list was an
  association on crystals, and no step of the model has been replaced to test
  it.

**For a designed hinge.** In this setup (implicit solvent, 310 K, 0.2 ns), ten
frames of one state flip about 0.47 of level-0 tokens against ten frames from
another replica, and ten frames of two states that differ by 11 Å (the NMP
domain) to 16 Å (the LID) in the crystals flip 0.64. A comparison on a de novo hinge has to be read against a
floor of that order, measured again for that protein.
