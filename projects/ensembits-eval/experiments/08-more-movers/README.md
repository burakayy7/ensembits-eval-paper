# 08-more-movers

Experiments 05 and 06 rest on two proteins. Experiment 05 simulated four (AdK, LAO, MBP, ARF6); only AdK and
ARF6 stayed two states, so the ten-frame results of 05 and the λ sweep of 06 are over two proteins, one of them
(AdK) the calibration protein whose answers were known beforehand. Experiment 07 tried to rescue MBP with its
ligand and did not. This experiment adds proteins that **stay two states in the same molecular dynamics**, so that
the same questions are asked of more than two. Written 2026-12-25, **before any frame of the new simulations was
opened or scored**; the part above `## Changes after this was frozen` is frozen by its hash (`preregistered.json`)
and `run.py score` refuses to run if it changes.

## What it asks

Experiment 05's questions (its README, "What would count as an answer": (a) does going from one to ten frames help
`latent` and `flip` more than `jaccard` and `descriptor`, (b) is a low-z hinge rescued, (c) does `flip` still lose
to `latent` at ten frames and how big is its floor), and experiment 06's (does the answer depend on the SFTD weight
λ), asked of the proteins in experiment 05's pool **plus every protein of the four below that stays apart**. No
rule is new. What is new is which proteins are in the pool, and how they were chosen.

## Which proteins, and why these

**The source is experiment 04's list of 45 verified movers** (its manifest, frozen 2026-12-22): pairs of one chain
in two states, aligned, with every substitution, break, ligand and motion measured. **The rule, written before any
frame of a candidate was made**, from geometry and what the platform can build, not from any simulation:

1. soluble and single-chain (the EM membrane proteins are not simulated here: implicit solvent without a membrane);
2. the same sequence in both states (no substitutions): the two simulations are of one protein;
3. at most 440 residues (about 55 minutes a state or less);
4. a Cα RMSD between the aligned starts of at least **3.0 Å**. This is a convention, set from what the protocol has
   shown: the replicas of experiment 07's MBP sit 1.3 to 2.1 Å (median) from their own start over 0.2 ns, so a pair whose
   starts are 2.4 Å apart has its midpoint inside that spread and C1 below could not tell one state from the other;
5. nothing the build cannot make under experiment 05's settings: no structural ion (below), and any gap built from
   SEQRES (below);
6. not already run (AdK, LAO, MBP, ARF6 are experiment 05's; MBP's ligand is experiment 07's).

Applied to the 45, six pairs meet it. **Four are run, and two are not**:

| protein | entries (open → closed) | residues | gap | RMSD between starts | motion (experiment 04) | run |
|---|---|---|---|---|---|---|
| LIVBP, *E. coli* | 1Z15 → 1Z16 | 344 | none | 6.45 Å | PBP type I hinge closure, 58° | **yes**: its files were made for experiment 05 and held back for time only |
| EF-Tu, *E. coli* | 6EZE → 2BVN | 372 aligned, 385 built | 13 built | 11.27 Å | domain 1 turns ~90° against domains 2/3 (nucleotide switch) | **yes** |
| ArgK, *Limulus* | 3M10 → 1M15 | 347 aligned, 356 built | 9 built | 3.09 Å | guanidino-kinase domain closure with a loop folding, 35° | **yes** |
| PGK1, human | 2XE6 → 2WZB | 403 aligned, 413 built | 10 built | 3.74 Å | hinge-bending closure, 29°, 99.5% closure share | **yes** |
| GGBP, *E. coli* | 2FW0 → 2FVY | 305 | none | 3.58 Å | PBP type I hinge closure, 31° | **no**: both entries hold a structural Ca²⁺ and the force field has no calcium template in implicit solvent (measured 2026-12-25: "No template found for residue 305 (CA)"). Explicit solvent would be another setting |
| MurD, *E. coli* | 1EEH → 2UAG | 425 aligned | 3 gaps | 14.08 Å | C-terminal domain turns ~107° | **no, for time only**: about 55 minutes a state; the next protein if one is wanted |

Not on the list because of rule 2: adenosine kinase of *T. gondii* (3 substitutions between its entries) and PAI-1
(1); because of rule 3: Src, firefly luciferase, serum albumin, UshA and the larger kinases, motors and
ATPases (449 residues and up); because of rule 4: DapF (2.45 Å), GluA2 (2.35 Å) and the rest of the 45 (under
3 Å). The rule was applied once, to experiment 04's manifest, and not tuned; the six that pass are the ten rows
with `subgroup` x-ray, no substitution, at most 440 aligned residues and 3.0 Å or more, less the four proteins
already run.

**What this selects for, and it is stated plainly.** These are pairs with a large, clean motion. A protein whose
two states then do not stay apart in the MD is `incomplete` and is not pooled, as in experiment 05, so the pool
that answers the questions is, by construction, made of proteins whose two simulated states persist for 0.2 ns in
implicit solvent. That is the same condition AdK and ARF6 had to meet, and it is the condition under which "ten
frames of an ensemble" means anything for these proteins; it is not a random sample of hinge proteins.

## How the frames are made, and what is new

**Everything experiment 05 did, unchanged:** amber14, GBn2 implicit solvent, 310 K, 3 replicas of 0.2 ns per
state, a 50 ps backbone-restrained warm-up and 50 ps of free equilibration, a frame every 2 ps (100 per
replica), no ligand, no ion, no water in the file (`plans/hinge-livbp.toml`, `-eftu`, `-argk`, `-pgk`, each
differing from `plans/hinge-lao.toml` only in its two input files). The MD seed is left at 0, which picks a fresh
one for every replica and records it. **One shot:** no replica is repeated and no seed is chosen, whatever the
scores are. Each state is simulated without the nucleotide, substrate and metal its entry holds (EF-Tu's GNP and
Mg²⁺, ArgK's ADP, arginine, Mg²⁺ and nitrate, PGK's ADP, Mg²⁺ and AlF₃ analogue), as experiment 05 simulated every
closed state without the ligand that closes it. The closed states that held on without it in experiment 05 (AdK,
LAO) and the ones that did not (MBP) are the reason the stay-apart rule exists.

**What is new: an unresolved gap.** EF-Tu, ArgK and PGK have residues no crystal resolved, inside the chain
(13, 9 and 10). Given a clean ATOM-only file, the platform's build **bonds the two sides of the gap to each other**
(measured 2026-12-25 on ArgK and PGK: the peptide bond joins a C and an N 8.3 Å and 10.6 Å apart). That is not
simulated here. Instead each clean file keeps the chain's **SEQRES records**, which is what PDBFixer builds an
internal gap from (it builds internal gaps only: chain ends are left out, as the adapter already says); the
adapter reports "built N missing residues into M gap(s)" and `run.py runs` checks N against the plan. A built loop
is a guess. It is simulated, and **it is left out of every frame's backbone before anything is compared**
(`backbone.load(..., numbers=...)` keeps exactly the residue numbers the experiment has coordinates for, and
refuses anything else), so that residue *i* of an array is residue *i* of the start structure. The tokenizer then
sees a chain with its gap open, which is how a crystal structure with a break is given to it everywhere in this
project (experiment 04 did the same with static pairs). Residues next to a gap are masked out of the residue classes
by the same rule experiment 04 used (`hingebench`'s join mask). The platform's own checks (C3 below) are over the
whole simulated chain, loops included.

**Sizes, measured before launch** with the adapter's own build (`results/08-more-movers/recipes/expected_build.py.txt`,
`expected.json`): LIVBP 344 residues and 5,163 atoms in both states; EF-Tu 385 and 5,945; ArgK 356 and 5,617; PGK
413 and 6,275. In every case the residues the platform builds are exactly the ones planned, and the two states of a
protein come out with the same sequence, loops included. A sealed ensemble with any other count is refused.

**Time.** About 75 minutes for LIVBP and 2 × 45 to 50 minutes each for the others, a little over 6 hours of GPU in
all (from experiment 05's and 07's measured wall times, scaled by atoms: LAO 24 to 25 minutes a state at 3,649
atoms, MBP 42 to 50 at about 5,700). The runs go one after another on the local GPU.

## Did the two states stay two states?

**Experiment 05's rule, unchanged** (`multiframe.stay_apart`; constants `STAY_OWN` 0.90, `STAY_GAP` 1.25,
`STAY_START` 0.5, `STAY_TRIM` 5 residues at each end): **C1**, in every one of the six replicas at least 90% of
its frames are closer (Cα RMSD, over the residues that have coordinates) to their own start than to the other
state's; **C2**, the median RMSD between the two states' ensembles (all 10 × 10 frame pairs of each of nine replica
pairs) is at least 1.25 times the median between replicas of one state and at least half the RMSD between the two
starts; **C3**, the platform's verdict is `pass` for both runs. All three → `stayed apart`; any failure →
`incomplete — did not stay apart` (or `— the platform's checks failed`), shown with its numbers and never pooled.

## What is computed for a protein that stayed apart

Exactly experiment 05's, with nothing added: the seven measures, the frame choices (P = 1, 5, 10 even, 10 fps, ten
P = 1 draws, five random sets each of 1, 5, 10), the floors, the held-out scores, the localisation on classes
without the first and last five residues, the rigid core, and the labels of experiment 05's README ("The decision
rule", V1, V2, V2b, V3, the rescue labels) **as amended there** (the blind macro is the answer, a verdict is `adds` or `loses`
only if it survives a change of frames, `ceiling` is flagged, the rescue labels), by
`sweep.py` as it stands. A protein that did not stay apart is not scored.

**The pool.** AdK and ARF6 are experiment 05's stored scores, not recomputed; the **reproduction gate** shows
that this code reproduces ARF6's at P = 1 and P = 10 (every held-out score, same-state mean, between-state mean
and residue-level AUC of all seven measures within 1e-6; if it does not, nothing new is scored). The **blind
macro** (the answer, by experiment 05's amendment 1) is over every protein that stayed apart except AdK: ARF6 and
the new ones; it needs at least two, so with no new protein it is again "could not tell". The macro over all
proteins is shown beside it. **One vote per protein, and no interval on a mean of few proteins** (it would not
mean anything); per-protein values and their range are shown.

**Settings.** The four are simulated under the settings of AdK and ARF6 (no ligand, no ion, implicit solvent,
the same MD). What differs is the structure: three of them have a built loop that is simulated and left out of the
analysis, and AdK, ARF6 and LIVBP have none. That is said wherever a pooled number is quoted; it is not a change
in the settings the spec hash covers.

## Part C: the λ sweep, on the larger pool

If at least one new protein stays apart, experiment 06's Part B is run again over **every protein that stayed
apart (AdK, ARF6 and the new ones)** with **experiment 06's procedure and decision rules unchanged**: the 11
published checkpoints (λ from 0 to 500, of which λ = 10 is the pinned model; `e0` is λ = 0.1) with `nosftd` beside
them (the same files, the same gates), the contrasts Q, W, F, G at P = 10, and the same labels. The only reading that needs stating for more than two proteins: where the
frozen rule says "in both proteins" it is read as **in every protein of the sweep**, in the same direction for F
and G. Reported beside it, descriptive and deciding nothing: in how many of the proteins each checkpoint differs
from λ = 10. Experiment 06's gate 2 is run for AdK and ARF6 (to 1e-6 against experiment 05) and applied to the new
proteins at λ = 10 against this experiment's own scores. The code for it is written after Part B's result is
known and goes under "Changes after this was frozen" with that date; no rule in this paragraph changes then.

## Predictions, written before any frame was looked at

Stated with the confidence I have now; they are scored against the result and none of them changes a rule. The
evidence behind them: experiment 05's two failures were an open state drifting closed (LAO) and a closed state
opening without its ligand (MBP); experiment 07 left one closed MBP replica at 0.52; the two proteins that held
(AdK, ARF6) have starts 7.3 and 4.3 Å apart.

1. **LIVBP stays apart:** 45%. A large motion (6.4 Å) in a periplasmic binding protein of the same kind as MBP and
   LAO, which failed, but of type I, and with the biggest separation of the three.
2. **EF-Tu stays apart:** 65%. An 11 Å separation of rigid domains joined by a linker: 0.2 ns is short for it to
   reverse. The risk is a domain that relaxes without its nucleotide.
3. **ArgK stays apart:** 30%. Only 3.1 Å apart, near the 3 Å floor of the selection rule, and part of its motion is a loop folding.
4. **PGK stays apart:** 40%. 3.7 Å apart; a hinge between two large domains, with a built loop of 10 residues
   in the middle of the chain.
5. **At least two of the four stay apart:** 60% (the product of 1 to 4, taken as independent).
6. **The platform's verdict is `pass` in all eight runs:** 70%.
7. **In every new protein that stays apart, V1 `latent` − `flip` at P = 10 is `adds`:** 65%, as it was in AdK and
   ARF6 (+0.17, +0.20).

## What would count as an answer

- **Two or more new proteins stay apart:** the blind macro is over at least three proteins (ARF6 and two or more
  new), and experiment 05's (a), (b), (c) are restated by its own rules, per protein first and then as the two
  macros, with the proteins that have a built loop named. Part C is run.
- **Exactly one stays apart:** the blind macro is over two proteins, the least experiment 05's amendment 1
  accepts; (a), (b), (c) are restated with that said, and Part C is run.
- **None stays apart:** P = 10 stays on AdK and ARF6, experiment 05's and 06's conclusions stand, and the report
  says that the six best pairs the frozen list holds did not give a third. No rerun, no rule change, no second try.
- **A platform or input problem** (a sealed ensemble of the wrong size, a loop count that is not the plan): the
  protein is `incomplete` with the reason, and nothing is scored for it.

## What this does not show, whatever it finds

- Anything about a hinge protein in general: the pool is proteins whose simulated states persist, chosen from
  the pairs experiment 04 verified and the platform can build.
- That a state that stayed apart for 0.2 ns of implicit solvent would for longer, or in water, or that the
  open-to-closed motion happens; the closed states are simulated without what closes them in the crystal.
- That a built loop is right. It is a guess, simulated and left out of the analysis; the loop's own motion is not
  evidence about anything.
- Anything about the proteins left out (GGBP's calcium, MurD's time) or about LAO and MBP, which are experiments
  05 and 07's.
- Anything about the paper's other tasks, cross-protein vocabulary, or function.

## Independent check of the inputs

Checked on 2026-12-25, before this README was frozen, by a Sonnet agent with its own stdlib parser (it used no
code of this repository and did not run OpenMM or PDBFixer). For EF-Tu, ArgK and PGK, open and closed: every clean file
equals the recorded hash and its source equals the recorded source hash; there is no HETATM, no hydrogen, occupancy is 1.00
and the chain is A everywhere; every ATOM line equals the original chain's first-alternate-location atom to 0.0000 Å, with
no heavy atom of a kept residue missing; the kept residue numbers equal `numbers` and the SEQRES records equal the
original's, line for line; `built_ids` is exactly the integers inside the one gap of each protein (EF-Tu 42–54, ArgK
311–319, PGK 132–141, at the same place in both states); the two states have the same sequence position by position; the
largest peptide C–N distance outside a gap is 1.36 Å; the names SEQRES gives at the built ids are the same in both states
(EF-Tu ALA ALA ARG ALA PHE ASP GLN ILE ASP ASN ALA PRO GLU, ArgK THR ARG GLY GLU HIS THR GLU SER GLU, PGK LYS ASP ALA
SER GLY ASN LYS VAL LYS ALA); no clash under 2 Å between non-adjacent residues. LIVBP's two files are experiment 05's
(hashes match, residues 1 to 344, no gap). It also noted, as properties of the source entries and not of the clean
step: PGK's 2WZB residue 128 has a distorted backbone (CA–C 1.32 Å, N–CA 1.55 Å; an alternate-location residue) and two
residues of 2XE6 are mildly off (208, 399), which minimisation is expected to relax and nothing here tests; the first
residues of each chain with no coordinates (up to 9 in EF-Tu) are not built (the adapter leaves chain ends alone, which
the pre-flight confirms: 385, 356 and 413 residues); the closed states were crystallised with ligands that are not
in the file; and each built loop's ends lie much closer than an extended chain's (ArgK open: 9 residues across 7.3 Å),
so the loops must fold back, as loops do. It could not check what PDBFixer builds there, which the pre-flight did:
residues, atoms and ids as planned, and the same sequence in both states.

## How to run

```sh
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/08-more-movers/prepare.py          # the inputs
python3 -m assay run projects/ensembits-eval/plans/hinge-livbp.toml                                        # then -eftu, -argk, -pgk; about 6 hours in all
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/08-more-movers/run.py freeze
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/08-more-movers/run.py runs
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/08-more-movers/run.py separation
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/08-more-movers/run.py score        # the gate, then every protein that stayed apart
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/08-more-movers/run.py report
```

## Changes after this was frozen

**2026-12-25 (about 03:30 UTC) — MurD is a conditional fifth protein.** Added before any frame of any new
simulation was sealed or read (LIVBP, the first run, was still in its first state), at the user's decision: asked
whether to add MurD to the queue if fewer than three of the four stayed apart, they answered "yes, if that happens you
can add it to the queue". The frozen table above says MurD was "no, for time only: the next protein if one is wanted".

- **The rule.** After LIVBP, EF-Tu, ArgK and PGK have all been simulated, `run.py runs` and `run.py separation` are run on
  those four. If **fewer than three** are `stayed apart` (an `incomplete` of any kind, or a run that did not seal, counts
  as not), MurD is simulated, with the settings of the other four, one shot. If three or four stayed apart it is **not**
  run. The decision uses only the four proteins' stay-apart status, which is the part of the separation check that
  involves no tokenizer and no score. `queue_gate.sh.txt` (in `results/08-more-movers/recipes/`) makes the decision
  once and writes what it saw, so it is not made by hand after the scores are known. If MurD runs and stays apart it is
  one more protein of the pool, for the blind macro, the pooled tables and Part C, by the rules above and with nothing
  else changed; if it runs and does not stay apart it is reported as `incomplete`, like the others.
- **What was added.** `prepare.py` (a fifth entry: the inputs of the first four were checked byte-identical before and
  after), `plans/hinge-murd.toml`, `expected.json` (437 residues, 6,566 atoms, 12 residues built: ids 198, 220–224 and
  240–245, the same in both states, same sequence), and `run.py` (MurD is an optional protein: absent from every table
  if it was not run). The inputs were checked by the same kind of independent agent (below, if its report is in).
- **What MurD is.** 1EEH (open, with UMA) → 2UAG (closed, with ADP, Mg, UMA and a carbamylated lysine): 425 aligned
  residues, 14.08 Å between the starts, the C-terminal domain turned about 107° against the other two; three gaps. Three
  things about its inputs, as for the others: six residues of 1EEH and three of 2UAG have coordinates in their entry
  that the other lacks and are left out to make the two the same set (EF-Tu and the others have the same); residue 198
  is an ordinary lysine in 1EEH and a carbamylated lysine (KCX, a hetero residue) in 2UAG, which is dropped with the
  other hetero atoms, so it is built as an ordinary lysine in both states; and, as for the others, each state is
  simulated without its ligands, so the closed state is a ligand-free closed form that may relax.
- **Predictions, written before any frame exists.** MurD stays apart: **50%**. The 14 Å separation is the largest of
  the five and the domains are rigid, but 0.2 ns without ATP and substrate is the situation in which LAO's open state
  and MBP's closed state failed, and three loops are built. The platform's verdict is `pass` in both runs: **60%** (a
  larger protein, three built loops).
- **Independent check of MurD's inputs** (2026-12-25, a Sonnet agent with its own stdlib parser; scripts and output in
  `results/08-more-movers/recipes/input_check_murd_*`): the hashes, the content of both clean files, the residue
  numbers, every coordinate against the original chain (largest difference 0.0000 Å; 14 alternate-location atoms in
  2UAG take the 'A' record), the SEQRES records against the original's, the gaps (197→199, 219→225, 239→246), the same
  sequence in both states, the peptide geometry (largest C–N 1.36 Å outside a gap, none above 1.6 Å, no clash under 2 Å)
  all agree with the record. **One difference, expected:** the SEQRES name at the built residue 198 is LYS in 1EEH and
  KCX in 2UAG (its MODRES); the clean file copies the original SEQRES. The adapter's own build (the pre-flight above)
  gives an ordinary lysine at 198 in both states (same 437 residues, same sequence, 12 built), so the two states
  simulated have one sequence. It also noted a 31° non-planar peptide at 410–411 in 2UAG, no cis peptides, no disulfide
  (closest SG–SG 4.56 Å), and that it did not run PDBFixer.
- **Cost.** About 2 hours of GPU more (a little over 6,500 atoms against 5,100 to 6,300), measured nowhere yet; the total
  becomes about 8 hours. The conditional run is the only change to the time stated above.


**2026-12-25 (04:20 to 04:35 UTC) — LIVBP was scored, and Part C's code was written and tried, before EF-Tu, ArgK and PGK
existed.** What was done, so that nothing the reader sees was seen first by anyone else:

- LIVBP's two runs sealed at 04:18 UTC (both `pass`, 34.1 and 38.2 minutes). `run.py runs` and `separation` were run on them:
  `stayed apart` (every replica 1.00 on its own side; between-state median 6.21 Å, within-state 1.66 Å, ratio 3.75; start
  RMSD 6.44 Å, so between/start 0.96). Then `run.py score` was run once as a trial of the code, with the reproduction gate on
  ARF6 passing at **0.0 difference over 28 numbers** at P = 1 and P = 10. LIVBP's trial held-out `latent` was 0.576 at P = 1 and
  0.655 at P = 10, and V1 `latent` − `flip` at P = 10 was `adds` (+0.112). **The final scoring is run again once every run is in,
  over every protein that stayed apart, and LIVBP's numbers must come out identical; a difference is reported.** No rule was
  looked at or changed because of what LIVBP showed.
- **Part C's code** (`run.py sweep` and `run.py contrasts`; the code the README's Part C says is written later) was written at
  that point, copying experiment 06's sweep and `decide` with three changes and nothing else: the proteins are every protein
  that stayed apart (AdK and ARF6 from experiment 05's runs, then the new ones); gate 2 is against experiment 05's scores for
  AdK and ARF6 and against this experiment's `scores.result.json` for the new proteins; and "in both proteins" is read as
  "in every protein of the sweep", as Part C above says, with the count of proteins that differ per checkpoint shown beside it.
  The checkpoints are experiment 06's (its `checkpoints.json`; the `lam10` file's hash is checked against the pinned
  `f2023eb6…61d39b4`). **A trial sweep over AdK, ARF6 and LIVBP** (three proteins) ran only to test the code: gate 2
  **0.0 difference over 315 numbers**, `jaccard`, `descriptor` and `angle` bit-identical under all twelve checkpoints. Its three
  protein labels were seen (Q: mixed, W: does not depend on λ, F: depends on λ, G: mixed; the "mixed" for Q comes from λ = 500
  turning LIVBP's `adds` into `reflects`). It is not a result: the final sweep is over every protein that stayed apart and
  replaces it.
- Nothing above changes a rule, a threshold, a frame choice or a prediction.

**2026-12-25 (05:15 UTC) — a second independent check of the four gapped proteins' inputs, by an Opus 5.0 agent** (the
agent type the user configured for this; the two checks above were made by Sonnet agents, which the Opus agent was not
shown). Its own stdlib parser, no repository code, no PDBFixer or OpenMM; scripts and output in
`results/08-more-movers/recipes/input_check_opus_*`. For EF-Tu, ArgK, PGK and MurD, both states, **16 of 16 hashes, the file
shape, the residue numbers, every coordinate against the original chain (largest difference 0.0000 Å), the SEQRES records,
the gaps and `built_ids`, and the sequence of the two states agree with the record**; the largest peptide C–N outside a gap is
1.36 Å and nothing is under 2.0 Å between non-adjacent residues (the closest pairs are 2.21 Å, Tyr326 OH to Glu378 OE2 in
open EF-Tu, and 2.38 Å, Arg204 NH2 to Arg230 NH2 in closed EF-Tu, both inherited from the entries). It adds, as properties of the source entries and not of the clean step: PGK's 2WZB residue 128 and 2XE6
residues 202, 208 and 399 have a backbone bond out of the 1.38–1.55 / 1.45–1.62 Å ranges; the only cis peptides are
Trp204–Pro205 in ArgK and Arg205–Pro206 in PGK. It notes that `built_ids` is the union of the two states' gaps, not each
state's own (residues with coordinates in their own entry but not in the other were dropped to match; the counts equal
`left_out_to_match`). **One difference, the same as the Sonnet agent's:** residue 198 of MurD is `LYS` in the open file's
SEQRES and `KCX` in the closed file's. The Opus agent infers that a rebuild would try to insert KCX in the closed state and
that "this is the one thing I would fix before using MurD". That inference is checked, and it does not hold: the adapter
runs `findNonstandardResidues` and `replaceNonstandardResidues` (openmm_adapter.py, `try_pdbfixer`), which turns KCX into its
standard parent, and the pre-flight build above, which is the adapter's own `prepare` and `solvate` on these exact files,
gives LYS at residue 198 in both states with the same 437 residues and the same sequence. It is an observation of the build,
not of the run. **If the MurD run does differ** (a build error, or another sequence), `run.py runs` refuses it and it is
reported as `incomplete` with the platform's sentence. The clean file is not changed, because MurD is conditional and its
inputs are as they were when they were hashed.

**2026-12-25 (06:45 to 07:15 UTC) — three of the four runs are in; stay-apart results and their independent recompute.**
EF-Tu's runs sealed at 05:42 UTC and ArgK's at 07:03 (all four `pass`, 42, 42, 40 and 41 minutes; the platform built 13 and
9 residues as planned). `run.py runs` and `separation` give, by the frozen rule:

| protein | status | worst replica (own side) | between / within (need ≥ 1.25) | between / start (need ≥ 0.5) |
|---|---|---|---|---|
| LIVBP | stayed apart | 1.00 | 6.21 / 1.66 Å = 3.75 | 0.96 |
| EF-Tu | stayed apart | 1.00 | 11.49 / 1.94 Å = 5.93 | 1.02 |
| ArgK | **incomplete — did not stay apart** | **0.40** (`open_r3`) | 2.24 / 1.52 Å = 1.47 | 0.74 |

ArgK fails C1 in one replica only (the other five are at 1.00) and passes C2 and C3. **It is not scored and not pooled,
and not re-run; the prediction (30% that it stays apart) was right.** An **Opus 5.0 agent recomputed C1 and C2 with its
own code (its own Kabsch fit, checked against `mdtraj.rmsd` to 4e-5 Å), before it looked at any number of mine**; its
scripts and numbers are in `results/08-more-movers/recipes/recompute_stay_apart_*`. Every `closer_to_own_start` of the 18
replicas, the medians and the ratios agree (the medians to 5e-15, the start RMSDs to 1e-7 Å, which is float32 coordinate
round-off), as do `c1_own_side`, `c2_gap_kept` and the status of all three; the DCDs have 100 frames, the atom counts equal
the topologies', and the C-alpha residue numbers equal `structures.json`'s. It was not asked to check C3 or the seals. About
ArgK's failing replica it found: the share is 0.64 over frames 0–49 and 0.16 over frames 50–99; it is closer to the open start
for the first 20 frames, crosses over between frames 20 and 40, and stays on the closed side (0 of 10 for frames 40–59); the
median RMSD of its frames is 2.08 Å from the open start and 1.93 Å from the closed one (the starts are 3.02 Å apart). It is a
drift of the open state toward the closed one, as LAO's was.

**2026-12-25 (08:40 to 08:50 UTC) — PGK sealed, the MurD gate decided, the scoring was run.** PGK's runs sealed at 08:39 UTC
(both `pass`, 44.9 and 50.9 minutes; the platform built 10 residues as planned). **PGK stayed apart** (every replica 1.00 on its
own side; between-state median 4.44 Å, within-state 1.56 Å, ratio 2.84; start RMSD 3.78 Å over the 393 residues left after the
ends are trimmed, 3.74 Å over all 403, the two figures of one quantity; between/start 1.17), against the README's 40%. The
gate (`recipes/queue_gate_decision.txt`) counted three of the four (LIVBP, EF-Tu, PGK) and **did not run MurD**, by the rule
above; nothing of MurD was simulated. An Opus 5.0 agent recomputed PGK's C1 and C2 with its own code before it saw mine: all six
`closer_to_own_start` equal 1.00 and the medians agree to 3e-8 Å (scripts in `recipes/recompute_stay_apart_pgk*`). `run.py score`
was then run once over LIVBP, EF-Tu and PGK (ArgK is not scored): the ARF6 reproduction gate passed at **0.0 over 28 numbers**,
and LIVBP's scores equal the trial's over **15,122 numbers, largest difference 0.0**. Part C's final sweep was then started
over AdK, ARF6, LIVBP, EF-Tu and PGK. Nothing in this paragraph changes a rule.

**2026-12-26 - the ligand list of PGK was wrong in two places (a correction of words; no run, no number and no rule changes).**
The frozen text above (the paragraph on what each state is simulated without) says PGK's closed state held "ADP, Mg²⁺ and AlF₃ analogue", and `plans/hinge-pgk.toml` said "ADP, Mg and AlF3 analogue".
The raw entries (`data/04-single-chain-hinge/2WZB/2WZB.pdb` and `.../2XE6/2XE6.pdb`) hold: **2WZB** (1.47 A; "the catalytically active fully closed conformation of human phosphoglycerate kinase in complex with ADP, 3PG and magnesium trifluoride"):
Mg²⁺ (1 atom), Cl⁻ (1), ADP (27), 3-phosphoglycerate, 3PG (11), **trifluoromagnesate, MgF₃⁻, residue MGF (4 atoms)**, and 617 waters, in chain A only; **2XE6** (1.74 A, "the open binary complex with 3PG"): 3PG (11 atoms) and 360 waters.
There is no aluminium in either, so "AlF₃ analogue" was wrong, and 3PG and Cl⁻ were left out of the list. As before, **none of them is in the clean files or in the simulation**: both states were run without any ligand, ion or water (the plan and the stay-apart numbers are as they were).
`plans/hinge-pgk.toml`'s description was corrected to match; its description is not part of the spec hash, and the two recorded spec hashes (runs 0134 and 0135) were recomputed from the plan before and after the edit and are equal.
Why it matters (experiment 10): the closed entry holds ADP, 3PG and the magnesium trifluoride, the open one only 3PG, so "open" and "closed" here are the two apo states of two ligand-bound crystals.

## What it found

Full text, tables and checks: `results/08-more-movers/report.md`. In short:

1. **LIVBP, EF-Tu and PGK stayed apart; ArgK did not** (one open replica, 0.40 on its own side). **MurD was not run**, by the
   rule in "Changes after this was frozen". The pool is now five proteins (AdK, ARF6, LIVBP, EF-Tu, PGK) and the blind macro
   four (ARF6, LIVBP, EF-Tu, PGK), against two and one before.
2. **(a) No**: Δ`latent` − Δ`jaccard` +0.002 and − Δ`descriptor` −0.043 are `reflects`; the level-0 tokens (`flip`, `codeword`)
   gain less than both (`loses`, all four comparisons, on every choice of frames).
3. **(c) Yes**: `latent` − `flip` at P = 10 is +0.143 in the blind macro, `adds` on every choice; the `flip` floor at P = 10
   is 0.32 to 0.47 in all five.
4. **(b) Partly, not shown by the rule**: only PGK has anything to rescue (`latent` pair-level AUC 0.85 → 0.98); fps calls it
   a full rescue, so the consistency test fails.
5. **New relative to experiment 05**: Δ`latent` − Δ`flip` is `adds` in the macro (+0.060), every protein's mean gap positive and
   none `adds` alone on every choice of frames.
6. **Part C**: with experiment 06's rules over the five, W, F and G keep their labels (does not depend, depends, mixed) and
   **Q moves from "does not depend" to "mixed"**, through PGK at λ = 5 and LIVBP at the degenerate λ = 500.
7. Predictions: 1, 2, 3, 5 and 6 held, 4 was the one I rated at 40% and it stayed apart, 7 failed (PGK is `reflects`).
8. Every gate passed (ARF6 reproduction, LIVBP's trial against the final, Part C's gate 2 at 525 numbers, all at 0.0), and the
   stay-apart numbers were recomputed by Opus 5.0 agents with their own code.
