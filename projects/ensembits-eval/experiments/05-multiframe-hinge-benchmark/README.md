# 05-multiframe-hinge-benchmark

Part 2 of the single-chain hinge benchmark. Experiment 04 scored one frame per
structure on 92 crystal and cryo-EM pairs. This one runs molecular dynamics of
both states of a few of those proteins and scores **one, five and ten frames per
ensemble**, so that three things the crystals could not say can be said:

1. what the same-state floor is when the "same state" is three independent
   simulations (it is much larger than between two crystals; experiments 02 and 03);
2. whether giving the encoder a set of frames helps it more than it helps
   measures that use no network, and more than it helps *the encoder's own
   one-frame outputs averaged* (the control that isolates the set encoder);
3. whether the hinges that sat inside the one-frame floor in experiment 04
   (LAO, MBP) come out above their MD floor at ten frames.

Everything is measured with the pinned tokenizer (`bioemu_cath_misato_lam10`,
commit `99ce2047dbee8f752b50439a29ea6095c93be320`), on the CPU. This file was
written **before any frame of the new simulations was looked at and before any
Ensembits score was computed** (the first new run started at 2026-12-22 23:59 UTC).
`preregistered.json` records the SHA-256 of everything above the heading
"Changes after this was frozen" and the time it was written; `run.py score` refuses
to run if that text has changed, and anything added afterwards goes under that
heading, dated, with the reason. Nothing below uses a result of this experiment. Where it uses an
earlier one, it says which.

**Review.** The inputs were checked against their source files by an independent
agent (below). An independent adversarial review of this *design* was attempted and
**did not run**: the model's safeguards stopped that agent (a platform message, not a
finding). So this design has had no review other than the author's, and the
verdict thresholds in particular are conventions that nobody has attacked.

## The panel

Four proteins that are soluble, single-chain, and clean to simulate, from
experiment 04's table (`results/04-single-chain-hinge-benchmark/per_protein_results.csv`),
chosen by the roles the brief gave them. Exp 04's one-frame numbers are quoted
only to say why each is here.

| protein | open → closed | residues | atoms (measured before launch) | Cα RMSD | why it is here | what the simulation drops |
|---|---|---|---|---|---|---|
| adenylate kinase (AdK) | 4AKE → 1AKE | 214 | 3,341 | 7.13 Å | high NN-changed (0.79), the calibration protein; **frames reused**, `run_0118_4ake_sample` and `run_0119_1ake_sample` from experiment 02 | Ap5A |
| lysine/arginine/ornithine-binding protein (LAO) | 2LAO → 1LST | 238 | 3,649 | 4.70 Å | a rigid low-z classic hinge: 52°, 99.9% closure, exp 04 mean z 2.29 against an X-ray control median of 1.67 and maximum of 3.02 | lysine |
| maltodextrin-binding protein (MBP) | 1OMP → 1ANF | 370 | 5,737 | 3.77 Å | the medium hinge: 36°, 98% closure, exp 04 z 2.50 | maltose |
| ADP-ribosylation factor 6 (ARF6) | 1E0S → 2J5X | 164 | 2,675 | 4.17 Å | a high-NN-changed mover (0.82) that is not AdK; **it is a nucleotide switch, not a hinge** (no rigid domain found in exp 04) | GDP/BME/NH₄ and GSP/Mg²⁺ |

- **Open → closed is the crystal's label, and every closed state is simulated
  without the ligand that closes it** (Ap5A, lysine, maltose, GSP). That is
  flagged on every number that uses it: a closed backbone is not a closed protein
  with its ligand. ARF6 is nucleotide-free in *both* states, and the open state
  1E0S has its first nine residues removed so that its residues match 2J5X's; ARF6
  is the protein most likely to relax toward one state and be marked
  `incomplete — did not stay apart`. It is kept because the brief named it and
  because a failure to stay apart is a result.
- **Not run in this experiment, and why.** GGBP: both entries carry a structural
  Ca²⁺ that would be dropped. TGAK: its two entries differ at three residues, so the
  two simulations would be of two sequences. USHA is not among experiment 04's
  movers under 420 residues. LIVBP (1Z15 → 1Z16, 344 residues, 58°, z 2.04, the
  largest rotation at low z; its plan, `plans/hinge-livbp.toml`, is written and its
  inputs are made) is held back for **time only**: five proteins would take about
  3.6 h of MD against the 2.5 h this experiment was approved for. If it is run
  later, the report says so and says nothing here was changed to fit it.
- **Why four proteins, and what that limits.** With AdK reused the new MD is three
  proteins; the macro-averages are over **at most four proteins, one vote each**,
  and fewer if one fails to stay apart. No interval is quoted on a four-protein
  mean (it would not mean anything); per-protein values and their range are.

## How the frames were made

`plans/hinge-<protein>.toml`, each with two structures (open and closed) and one
`openmm.sample` assay with the **same settings as `plans/adk.toml`, which made
experiment 02's and 03's frames**: three replicas of 0.2 ns per state (seeds 1, 2,
3 of the platform) after a 50 ps backbone-restrained warm-up and 50 ps of free
equilibration, implicit solvent (GBn2, 0.15 M salt), amber14, 310 K, 2 fs, pH 7,
platform "fastest" (OpenCL, single precision, on the M4), a frame every 2 ps (100
per replica), waters and ligands dropped, the platform's default checks as gates
(native contacts ≥ 0.65, secondary structure retained ≥ 0.7, Rg drift ≤ 0.15). The
platform's code and the engine's settings did not change between the AdK runs and
these (`git diff 4a25171 HEAD -- assay` is empty; the AdK runs recorded
`4a25171+dirty`, so the working tree they were made from is not recoverable and
that comparison is as good as it can be made).

- **The chain is named on the structure, not in settings** (the silent dimer of
  experiment 02). The input files are clean: one chain, ATOM records only, exactly
  the residues both states have, no SEQRES (so PDBFixer builds no loop), no
  HETATM (1LST's lysine is a HETATM residue *named LYS*, which the adapter would
  otherwise keep as a residue of the chain). `prepare.py` wrote them; an independent
  check of each against its source file is in `results/…/verification.json`. The
  count to hold the sealed ensembles to: LAO 238 residues and 3,649 atoms, MBP 370
  and 5,737, ARF6 164 and 2,675 in both states (computed with PDBFixer and
  hydrogens at pH 7 before launch; they match because PDBFixer rebuilds the side
  chains one crystal is missing). A sealed ensemble with any other count is
  refused.
- **What an independent check of the eight input files found** (a separate agent,
  its own parser and alignment, before any frame was looked at;
  `results/05-multiframe-hinge-benchmark/input_check.txt`). Every file matches its
  source: no coordinate differs (15,183 atoms), nothing but ATOM records of chain A,
  identical sequence and numbering position by position in both states of each
  protein, no chain break (largest C–N 1.45 Å), and the missing heavy atoms are
  exactly those the entries' own REMARK 470 lists (LAO 3 and 7 residues, MBP 5 and 6,
  ARF6 0 and 3). Things to know, all disclosed rather than fixed:
  - **1ANF (MBP closed) has a distorted backbone at Ala312–Lys313**, in the deposited
    structure: ω 99.9° (wwPDB REMARK 500 lists it), a C–N–CA angle of 171°, an O…CB
    contact of 1.98 Å, in an entry with 83 bond-angle deviations (the others have 0 to
    15). The cleaning reproduced it faithfully. Minimisation should remove it; it is
    not repaired by hand (that would be changing the structure so that it simulates),
    and the report looks at that stretch in the saved frames.
  - **1E0S (ARF6 open) loses a covalently bound β-mercaptoethanol on Cys155** (Cys155
    is an ordinary free cysteine here), the GDP and the ammonium, and residues 2–10,
    which make 37 heavy-atom contacts under 4 Å with 11 residues; the open ARF6
    starts at an artificial N-terminus (Asn11) with that surface exposed.
  - **Both closed states are unliganded**: the bound lysine (1LST) is a HETATM residue
    named LYS and leucine (1Z16) a HETATM named LEU, correctly left out, 2.6 to 2.8 Å
    from the protein with 12 to 13 residues within 4 Å.
  - **Cis peptides** that are real (Ala15–Pro16 in LAO; a non-proline Gly75–His76 in
    LIVBP) and **four disulfides** (LAO Cys38–Cys45, LIVBP Cys53–Cys78, in both
    states); there are no SSBOND records in the clean files, so OpenMM bonds them by
    distance (SG–SG under 0.3 nm); the report checks the topologies for them.
- **Measured before launch:** the GPU runs one of these systems at 47 ns/day
  (bare OpenMM, 3,341 atoms), two at once at 24.2 each and three at once at 15.8
  each, so they run one after another. The wall times of the new runs, from the
  platform's own records, are in `manifest.csv`; the estimate was about 2.5 h for
  the three new proteins (scaled from AdK's 18.5 and 22.5 min per state at 3,341
  atoms and 42 and 45 min at 6,682, about linear in atoms; ±10%).

## Did the two states stay two states?

Experiment 02 asked this of AdK with a measure particular to AdK (the CORE-fitted
displacement of its moved tier). A protein-independent version, **fixed here before
any new frame was looked at**:

For a protein with start structures S_open and S_closed (the simulated residues'
Cα) and, for each of the six replicas, all 100 of its frames, the Cα RMSD (one
least-squares fit over all residues) of the frame to its own start and to the other
state's start.

- **C1, own side.** In *every* replica, at least 90% of its frames are closer to
  their own start than to the other state's.
- **C2, the gap is kept.** The median RMSD between the two states' ensembles
  (nine replica pairs, ten evenly spaced frames from each) is at least 1.5 times the
  median between replicas of one state (six pairs, the same construction), **and**
  at least half the RMSD between the two starts.
- **C3, the platform's own verdict** for each of the two runs is `pass`. A run that
  fails its gates (frames of a protein that came apart) is not used, whatever C1
  and C2 say.

A protein that meets C1, C2 and C3 is **`stayed apart`** and is in every
macro-average. A protein that fails any is **`incomplete — did not stay apart`**
(or `incomplete — the platform's checks failed`): its row stays in the manifest and
in the sweep table, marked, with its numbers shown but never pooled, and it is not
counted in a macro-average or a verdict. The thresholds are conventions, not
calibrated: 90% so that one wandering replica fails the protein, 1.5× so that a
between-state gap smaller than the within-state spread fails it. The AdK values
(computed after this was written) are in the report beside the new proteins', with
the note that AdK's separation was already known from experiment 02.

## The frames given to the tokenizer

Per replica, from its 100 saved frames (index 0 to 99, 2 ps apart; the first is
50 ps of equilibration after the end of warm-up):

| name | which frames | used for |
|---|---|---|
| `P=1` | the middle one, index 50 (`choose_frames(100, 1, "even")`) | the primary one-frame result; the same choice as experiments 02 and 03 |
| `P=5` | 0, 25, 50, 74, 99 (evenly spaced) | the middle point of the sweep |
| `P=10` | 0, 11, 22, …, 99 (evenly spaced) | the primary ten-frame result |
| `P=10 fps` | `backbone.fps_frames(trajectory, 10)`: farthest-point sampling on Cα RMSD, which is how Ensembits' training ensembles were chosen | whether the choice matters at ten |
| `P=1, ten draws` | each of the ten `P=10` frames alone | the robustness of `P=1`: a single frame is a draw |
| `random sets` | five seeded random subsets (seeds 1–5, `choose_frames(…, "random", seed)`) for each of P = 1, 5, 10 | the spread due to which frames were chosen |

Frames are chosen identically for every ensemble of a protein (same indices
within a scheme), except `fps`, which is chosen per replica from its own frames.
The frame choice is a variable and is named on every number.

## The measures

Per residue, between two ensembles of the same residues. The five of experiments 03
and 04 are computed by the same code (`baselines.Measurer.between`) and the AdK
numbers of experiment 03 must reproduce first (below). **The decoder is skipped.**

| name | what it is | no network? |
|---|---|---|
| `flip` | the level-0 token of the ensemble differs (0 or 1). **Only its mean is ever summarised, never a median or a 90th percentile** | no |
| `latent` (z) | \|z_a − z_b\| of the 128-D encoder outputs, each ensemble encoded **as a set of P frames** | no |
| `codeword` | L2 distance between the two level-0 codebook vectors | no |
| `jaccard` | 1 − Σmin/Σmax of the two ensembles' 16-nearest-neighbour **integer count** vectors (in how many of the P frames each residue is among the 16); ordinary Jaccard distance at P = 1 | yes |
| `descriptor` | the checkpoint's reconstruction loss between the two ensembles' real descriptors (Hungarian-matched over frames) | yes |
| `angle` *(added)* | `max(\|Δφ\|, \|Δψ\|)` between the ensembles' **circular-mean** φ and ψ per residue (the mean direction of the P angles; at P = 1 it is `pairs.turn`, the quantity the hinge class is defined from); NaN where neither is defined, such a residue being left out of that measure's means | yes |
| `z_pool` *(added)* | each of the P frames encoded **alone** (P = 1), the P latents averaged per residue, and then \|mean z_a − mean z_b\| | no |

`angle` is added because the brief asked for a backbone-angle baseline so that
localization is not biased against Jaccard. `z_pool` is added as the direct control
for "does the set encoder add anything over averaging": it is Ensembits' own
single-frame output, pooled the way a user without the set encoder would pool it.
At P = 1 `z_pool` equals `latent` exactly, so every difference between them is
the set encoder's. Neither was in experiments 03 or 04; both are decided here, before
any score.

## What is computed, per protein

For every protein that stayed apart, and for every frame choice in the table above:

**(1) The floor and the between-state shift.** The **same-state** values are the
six pairs of replicas of one state (three per state); the **between-state** values
are the nine pairs of an open replica with a closed one. Per measure: the mean
over pairs and residues of each, their ratio, the **pair-level AUC** (the whole-
protein mean of each pair; the probability that a random between-state pair has a
larger mean than a random same-state pair, over 9 × 6 = 54 comparisons, a tie
counting half; chance 0.5, and 1.0 has a chance probability of 1 in 5,005 for
exchangeable pairs, which these are not quite, since the pairs share replicas), and
the **residue-level AUC** (the same, pooled over residues, as in experiment 03).

**(2) The held-out triple test**, as in experiments 02 and 03: for each of the 36
triples (reference replica, another replica of its state, a replica of the other
state; 6 × 2 × 3), per residue, 1 if the reference is closer to its own state's
held-out replica by measure *m*, 0 if closer to the other state's, ½ on a tie;
the protein's score is the mean over residues and triples, and the range over
triples is quoted. **Δ(P = 1 → P = 10)** of a measure is its score at P = 10 minus
at P = 1, per triple (the 36 triples are the same at every P) and then their mean.

**(3) Localization inside the protein.** Residue classes from the two *start*
structures alone (`hingebench.geometry`, one frame each; no tokenizer): **hinge**
residues turn by at least 30° (the median max(|Δφ|, |Δψ|) over the start pair),
**backbone-unchanged** residues by less than 10°, **strictly rigid** residues have
the same 16 neighbours in both starts and are not hinge. Per measure and frame
choice, the per-residue between-state shift (mean over the nine pairs) and the
**AUC of hinge against backbone-unchanged residues** (the probability that a
random hinge residue has the larger shift; chance 0.5; reported only if both
classes have at least 10 residues). The same AUC on the shift **minus the same-state
shift** (mean over the six same-state pairs) is reported beside it, because in MD a
loop that is floppy in both states shifts without being a hinge. The classes are
torsion-defined, so `angle` is expected to do well by construction and Jaccard is
*not* favoured by them (that is why the brief asked for `angle`); z and the
descriptor read torsions as inputs, so they are partly favoured too, which is
stated wherever the comparison is made.

**(4) The rigid-core leak check.** At the strictly rigid residues only: the
residue-level AUC of the between-state values against the same-state values
(chance 0.5; a measure that only sees what moved gives 0.5 here), and the ratio of
the two means, at P = 1 and P = 10. A **leak** is declared for a measure in a
protein where the AUC is at least 0.65 (a convention, not calibrated).

## The decision rule, unchanged from experiment 03

On a paired per-triple difference *g* between two held-out scores, in a protein:

- **adds** if every one of the 36 per-triple differences is above 0 and their mean
  is at least +0.05;
- **loses** if every one is below 0 and their mean is at most −0.05;
- **reflects** otherwise ("could not tell"; it is not "equal").

**Macro (one vote per protein, over the proteins that stayed apart):** the mean of
the per-protein mean gaps, together with the count of proteins that said adds /
reflects / loses. The macro verdict is **adds** if the macro gap is at least +0.05
*and* the mean gap is above 0 in every protein; **loses** if it is at most −0.05
*and* below 0 in every protein; **reflects** otherwise. The 36 triples of a protein
reuse six ensembles, so a per-protein verdict is about those simulations and no
more; a four-protein macro is about these four proteins.

**The verdicts that are pre-registered (the rest are descriptive):**

- V1, at P = 1, 5 and 10: `latent` − `flip`, `latent` − `jaccard`, `latent` − `descriptor`.
- V2, the gain from one to ten frames: Δ`latent` − Δ`flip`, Δ`latent` − Δ`jaccard`,
  Δ`latent` − Δ`descriptor`. A comparator that already scores at least 0.95 at P = 1
  is marked `ceiling`: it could not gain, and a "loses" against it is not evidence.
- V3, the set encoder against its own pooling: `latent` − `z_pool` at P = 5 and 10,
  and Δ`latent` − Δ`z_pool`.

Every other pair (`codeword`, `angle`, and the P=1-ten-draws and random-set
variants) is shown with the same labels and marked **not pre-registered**. The
decision to call a P = 1 result "robust to which frame" rests on the ten-draw and
random-set tables: if the verdict of V2 on the middle frame differs from the one on
the ten single-frame draws, the report says so and does not choose.

**(b) Is a hinge rescued?** For LAO and MBP, per measure, the pair-level AUC at
P = 1 and P = 10. A measure **separates the states above the floor** if its
pair-level AUC is 1.0 (every between-state pair above every same-state pair);
**partly** if it is at least 0.9 (49 of 54 comparisons) and is larger than at P = 1;
**not** otherwise. "Rescued" means `latent` goes from not above the floor at P = 1 to
above (or partly above) it at P = 10 on the **even** choice, with the **fps** choice
and the random-set spread not contradicting it.

## The reproduction gate

Before any new score is made, the code computes AdK at P = 1 and P = 10 (evenly
spaced) from `run_0118` and `run_0119` and compares with
`results/03-baselines-and-hinge-panel/adk-md.result.json`: the 36 triples, the
held-out score of `token`, `latent`, `codeword`, `jaccard` and `descriptor`, and
the same-state and between-state means of the five measures. If any differs by 1e-6
or more, **nothing else is scored** and the difference is reported. (The numbers to
hit: held-out `latent` 0.620 → 0.753, `jaccard` 0.651 → 0.782, `descriptor` 0.562 →
0.751, `token` 0.539 → 0.584, P = 1 → P = 10.)

## Predictions, written before any new frame was looked at

AdK's results at P = 1 and P = 10 are known from experiments 02 and 03, so
predictions about AdK are **not blind**; the others are. Each is written to be wrong.

1. **The floor falls with P.** In every protein that stayed apart, the same-state
   mean of every measure at P = 10 is below its value at P = 1 (AdK, known: the
   `flip` floor 0.62 → 0.47).
2. **The gap grows more than the floor falls.** The between-state / same-state ratio
   of `latent` is larger at P = 10 than at P = 1 in every such protein (AdK, known:
   1.18 → 1.49).
3. **Ten frames help `latent`.** Its held-out score is higher at P = 10 than at P = 1
   in every protein, with a macro gain of at least 0.05 (AdK, known: 0.620 → 0.753).
4. **(a) The gain is not the set encoder's.** In V2, `latent` does **not** add over
   `jaccard` or `descriptor` (reflects or loses) in at least two of the three
   proteins that are not AdK, because pooling raw neighbour counts or descriptors
   gains about as much (AdK, known: Δ`latent` +0.133, Δ`jaccard` +0.131,
   Δ`descriptor` +0.189). `latent` adds over `flip` in V2 in a majority of proteins
   (AdK, known: Δ`flip` +0.045).
5. **(c) `flip` still loses to `latent` at ten frames.** In V1 at P = 10, `latent`
   adds over `flip` (or at least reflects with a positive macro gap) in a majority of
   proteins, and the `flip` same-state floor at P = 10 is at least 0.30 in every
   protein (AdK, known: 0.47): a level-0 token flips for 30% or more of residues
   between two simulations of one state.
6. **V3, the set encoder against averaging.** I have no strong prior. The
   prediction is **reflects** (|macro gap| < 0.05) at P = 10 in a majority of
   proteins; a "adds" would be the first evidence that the set encoder uses more
   than the mean of the single-frame latents, and I would not believe it from four
   proteins without the random-set tables agreeing.
7. **(b) Rescue.** At P = 1, `latent`'s pair-level AUC is below 0.9 in both LAO and
   MBP (inside the floor, as in experiment 04). At P = 10 it is at least 0.9 in at
   least one of them. `jaccard` and `descriptor` reach 1.0 at P = 10 in every protein
   that stayed apart (experiment 04's AUCs for them were 0.98 and 0.91).
8. **Localization.** At P = 10, in at least two of the three non-AdK proteins,
   `angle` has a hinge-versus-unchanged AUC at least as large as `latent`'s (the
   class is torsion-defined), and `latent` is larger than `flip` by at least 0.05.
9. **The leak.** `latent` has a rigid-core AUC at least 0.10 above `jaccard`'s in at
   least two of the four proteins at P = 1 (experiment 04: X-ray rigid-core `latent`
   AUC 0.81; `jaccard` is built from the same neighbour sets that define "rigid").
10. **Even against fps at ten.** Every held-out score differs by less than 0.03
    between the even and the fps choice, and every V1 verdict is the same (AdK,
    known from experiment 02: within 0.03 on every fraction).
11. **Which proteins stay apart.** LAO and MBP do (a closed backbone without its
    ligand stays closed for 0.2 ns, as AdK's did); ARF6 is the one most likely to
    fail C1 or C2 or C3 (I put it at about 40%).

## What would count as an answer

- **(a) P = 1 → P = 10: does it help `latent` and `flip` more than `jaccard` and
  `descriptor`?** *Yes* for a measure if V2 says adds, macro, against **both**
  comparators; *no* if it says reflects or loses against either; *could not tell*
  if fewer than three proteins stayed apart or a comparator is `ceiling`.
- **(b) Is a low-z hinge rescued?** Per protein, by the rule above.
- **(c) Does `flip` still lose to `latent` at ten frames, and how big is the floor?**
  V1 `latent` − `flip` at P = 10, macro and per protein; the same-state means of all
  measures at P = 10 per protein, with the range across proteins.
- **(d) The caveats**, in the report, whatever the numbers.

## What this does not show, whatever it finds

- **That 0.2 ns of implicit solvent and one start per state are enough.** Replicas
  of a state share their starting coordinates and differ in their velocities, so the
  same-state floor is probably *lower* than independent starts would give, and the
  held-out test easier. Nothing here samples the open-closed transition.
- **That a ligand-free closed state is the closed state.** Every closed state, and in
  ARF6 both, is simulated without what closes it.
- **That the implicit-solvent frames resemble Ensembits' training frames.** Not
  measured.
- **Anything about proteins other than these four,** or about a mover with a larger
  or smaller motion than 3.8 to 7.1 Å; a four-protein macro is a small number.
- **A claim about function** of any of them.

## How to run

```sh
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/05-multiframe-hinge-benchmark/prepare.py
.venvs/openmm/bin/python -I projects/ensembits-eval/experiments/05-multiframe-hinge-benchmark/expected_atoms.py data/inputs/ensembits-eval-05/*.pdb
for k in arf6 lao mbp; do python3 -m assay run projects/ensembits-eval/plans/hinge-$k.toml; done
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/05-multiframe-hinge-benchmark/run.py separation   # no Ensembits
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/05-multiframe-hinge-benchmark/run.py score        # the reproduction gate first
.venvs/ensembits-eval/bin/python -I projects/ensembits-eval/experiments/05-multiframe-hinge-benchmark/run.py report
```

## Changes after this was frozen

- **2026-12-23, before any score.** `expected_atoms.py` (run in the OpenMM environment,
  not this project's) and the independent input check's two scripts and output were
  moved out of the project's code to `results/05-multiframe-hinge-benchmark/recipes/*.txt`,
  unchanged in content, because `tools/check_layout.py` correctly refuses project scripts
  that import `openmm`, `pdbfixer` or a sibling module the project does not declare. They are
  records of measurements made elsewhere, not code this project runs. Where the text above
  says `experiments/05-…/expected_atoms.py` or `results/…/input_check.txt`, read
  `results/05-…/recipes/expected_atoms.py.txt` (run it with `.venvs/openmm/bin/python -I`
  after copying it to a `.py` file) and `recipes/input_check_output.txt`.

- **2026-12-23, after an independent design review and before any new frame was opened or
  scored.** The frozen text says the design had no review. It was then reviewed: an Opus 5 agent
  was stopped by the model's safeguards twice (a platform message, not a finding), and a Sonnet
  agent did it, reading this README and the code and opening no frame of any new run (it used
  AdK, the start structures and experiments 03 and 04). It found no arithmetic defect in
  `multiframe.py`, `sweep.py` or `run.py`, confirmed the reproduction gate (largest difference
  7.1e-8 at P = 1 and 2.8e-7 at P = 10, on one, two and six threads) and the quoted
  numbers, and found design problems. A summary of its findings is in
  `results/05-multiframe-hinge-benchmark/recipes/design_review_summary.md`. When these
  changes were made, ARF6 and LAO (open) had sealed and the rest was running; `run.py runs`,
  `separation` and `score` had not been run on any of it. Each change below says why. They
  override the frozen text where they differ, and they are all decisions made from geometry or
  from AdK, which was known beforehand.
  1. **The answer to (a), (b) and (c) is the macro over the proteins that are not AdK
     ("blind"), with AdK beside it as the reproduction.** AdK's V2 gaps are known
     (Δ`latent` − Δ`descriptor` −0.055, Δ`latent` − Δ`jaccard` +0.002), and the macro rule
     needs every protein's mean gap above 0, so a macro `adds` against `descriptor` was
     impossible before any new score. Both macros are reported; the blind one answers the
     questions and needs at least two non-AdK proteins that stayed apart, else "could not
     tell". This replaces "could not tell if fewer than three proteins stayed apart".
  2. **A verdict is `adds` or `loses` only if it survives a change of frames.** The label of
     the primary even choice, of fps (where there is one), of the ten-draw P = 1 (where P = 1
     is involved) and of at least four of the five random sets must agree; otherwise it is
     reported as `reflects` and marked `unstable`, with the even-choice label shown beside
     it. The same is applied to the macro label of each basis. Why: the middle frame (index
     50) is one draw. On AdK, `latent` scores 0.620 on it and 0.629 to 0.666 (mean 0.648,
     sd 0.013) on the ten single-frame draws, which inflates every gain from P = 1 by about
     0.02 to 0.03; V2 `latent` − `flip` says `adds` on the middle frame and `reflects` on the
     ten-draw average and on nine of the ten draws (the review's figures, from AdK frames
     that experiment 03 used). The 36 triples cannot show this, because the frame choice is
     the same in all of them. This replaces "the report says so and does not choose".
  3. **V2b, pre-registered:** Δ`flip` − Δ`jaccard`, Δ`flip` − Δ`descriptor`,
     Δ`codeword` − Δ`jaccard`, Δ`codeword` − Δ`descriptor`, by the same rule. The brief's (a)
     asks about the L0 tokens, and V2 as frozen compared only `latent`. A gain normalised by
     the room left, (S₁₀ − S₁) / (1 − S₁), is added to the sweep table as a descriptive column
     (the baselines start lower, `descriptor` at 0.56 against `latent`'s 0.62 on AdK).
  4. **`ceiling` is set if either measure of a comparison scored at least 0.95 at one frame
     (0.98 at five or ten), and the macro rows count the proteins flagged.** The frozen
     sentence said a comparator at ceiling makes a "loses" not evidence; it is the other way
     round for a capped comparator (it biases Δ`latent` − Δ`comparator` toward `adds`), and a
     capped `latent` makes a `loses` uninformative. An answer of "yes" to (a) needs no
     flagged protein in the macro.
  5. **Stay-apart, before it was run on any new protein.** (i) **C2's ratio is 1.25, not
     1.5.** C1 only asks that a frame has not crossed the midpoint between the two starts,
     and any drift orthogonal to the start-to-start axis passes it; C2 is the real filter.
     With replica spread *w* and start separation *s*, orthogonal drift gives a
     between-state RMSD of about √(*w*² + *s*²), so a ratio *r* is passed when
     *s* ≥ √(*r*² − 1) *w*: 1.12 *w* at 1.5, 0.75 *w* at 1.25 (and 0 at 1.0, which the
     frozen rationale "a gap smaller than the within-state spread fails it" describes). At
     1.5, MBP (*s* = 3.77 Å) needs a median replica-to-replica RMSD under 3.37 Å, ARF6
     (4.17) under 3.73, LAO (4.70) under 4.20; AdK's was 2.42 Å at 214 residues, and a 370-residue
     chain with free termini in implicit solvent can exceed 3.4. At 1.25 states that overlap
     still fail. This makes it easier to count as `stayed apart`; it is a convention chosen
     from this geometry and not from any new frame, every protein's ratio is in the report, and
     a reader who prefers 1.5 can read it off. (ii) **The RMSDs of C1 and C2 leave out the first
     and last five residues**, which wander in implicit solvent and say nothing about the
     states. (iii) **C2's "ten evenly spaced frames from each" means every pair of those ten,
     10 × 10 per pair of replicas** (it could have meant ten time-matched pairs; RMSD to the
     start drifts with time, so the two differ). A protein that fails is still shown with its
     numbers, marked, and never pooled, as before and as the brief asks.
  6. **Localisation: the primary is the AUC of the shift minus the same-state shift
     ("excess"), on classes without the first and last five residues and, for MBP, residues
     311 to 314.** The raw AUC and the untrimmed ones are reported beside it. Why: the raw AUC
     mostly measures how floppy a residue is, and the ranking of the measures reverses between
     the two scales (AdK at P = 1, hinge against unchanged: `angle` 0.82 raw and 0.45 excess,
     `latent` 0.63 and 0.60, the highest excess), so a README that does not say which answers
     "does `latent` localise" leaves the answer to the reader. The classes are contaminated
     at the ends: LAO's start pair has only 4 hinge residues, two of them its chain ends (1 and
     238), so **LAO's localisation is not estimable** (fewer than the 10 the rule needs) and
     is reported as such, with no substitute class; MBP's hinge class includes 1, 2, 4 and 5 at
     the N terminus and 312 and 313, the peptide that 1ANF deposited distorted (ω 99.9°) and
     that minimisation will relax, which would read as a hinge shift. The rigid class is
     trimmed the same way. The number of proteins behind each macro localisation mean is
     printed (the frozen code printed the number that stayed apart even where LAO had none).
  7. **(b), the rescue labels:** `already above at P=1` (pair-level AUC 1.0 at both one and
     ten frames: nothing to rescue), `rescued` (1.0 at ten, not at one), `partly rescued`
     (at least 0.9 at ten and above its P = 1 value), `not`. The frozen function called 1.0 at
     both `above`, which a table would read as a rescue; on AdK `flip`, `codeword`, `jaccard`
     and `z_pool` are already 1.0 at P = 1 (the dev run), so prediction 7's first half is
     probably false for AdK and there is nothing there to rescue. A **pair-level margin**
     (the lowest between-state pair mean over the highest same-state pair mean, minus 1) is
     reported beside the AUC, because 1.0 hides how far apart the groups are. "Not
     contradicting" means the fps choice gives the same label and every random set of ten is
     on the same side of 0.9 as the even choice. **"1 in 5,005" is withdrawn:** with six
     exchangeable replicas the smallest permutation p-value is 1 in 10, the 54 comparisons
     are not independent, and the pair-level AUC is a descriptive criterion, not a test. It
     measures the floor between replicas that share one starting structure, not experiment
     04's floor between independent crystals; the answer to (b) says so.
  8. **Sweep and run plumbing.** `per_protein_p_sweep.csv` has the gain from P = 1 (raw and
     normalised), the pair-level margin, and the localisation AUCs trimmed and untrimmed; a
     protein whose runs are missing, doubled, of the wrong size or short of frames is
     recorded as `incomplete — frames missing or not what the plan made` and left out, and the
     others go on (the frozen code stopped everything); statuses use the em dash of the brief;
     CSV floats print eight significant digits.
  9. **How the predictions are scored (their text is unchanged).** 1 (the floor falls with P)
     is nearly guaranteed by averaging and is reported, not counted as evidence. 4 and 5 and 6
     are read on the robust labels and the three non-AdK proteins ("a majority" is at least
     two of three); 4's AdK "known" claim that `latent` adds over `flip` in V2 holds only on the
     middle frame; 5 does not count "reflects with a positive macro gap" as a win; 7's second
     half is "rescued or partly rescued" under the labels above. 8's first half (`angle` at
     least as large as `latent`) is true by construction, since the classes are defined from
     the angles, so it is reported and not counted; its second half is scored on the excess
     AUC, over the proteins with an estimable value, which excludes LAO. 10 is left as
     written; AdK's largest even-against-fps difference is 0.020 (`flip`), and with several
     proteins it may fail.
  10. **Things to know about the design, not changed.** V3's Δ`latent` − Δ`z_pool` equals its
      P = 10 level gap exactly (`z_pool` is `latent` at P = 1), so V3 has two distinct
      verdicts and the pre-registered macro verdicts are 14, not 15, with no correction for
      multiplicity. The five random sets use one time index for all six replicas, so five
      seeds are five draws. The 36 triples reuse six ensembles. `Measurer`'s cache holds every
      prepared item of the 29 frame choices of four proteins in memory (the review put it at
      2 to 3 GB).
  11. **Ties in derived AUC inputs (2026-12-23, found by an independent re-derivation of
      AdK's model-free numbers, before any new frame was scored).** The per-residue shifts and
      excess shifts of the localisation, and the pair means of the pair-level AUC, are rounded
      to 10 decimals before they are ranked. Why: two AdK residues (a hinge one and an
      unchanged one) have exactly equal excess shifts, 6224/130815, which float64 separated by
      one ulp because the pairs were summed in another order, so `rankdata` counted a win where
      the rule says a half: the jaccard excess AUC at P = 1 was 0.52917 against the exact
      0.52891. Residue-level AUCs and the held-out scores are not rounded (their ties are
      exact), which keeps the reproduction of experiment 03 bit for bit. The re-derivation
      (by a Sonnet agent; an Opus 5 agent was stopped by the safeguards before it produced a
      number) recomputed from the definitions, with its own k-nearest-neighbour search, dihedrals,
      Kabsch and rational arithmetic, 96 numbers for `jaccard` and `angle` on AdK at P = 1, 5, 10
      (floor, between, ratio, pair-level AUC and margin, held-out mean and range, localisation raw
      and excess on the trimmed classes, rigid-core AUC and ratio, class sizes) and the stay-apart
      numbers (between 8.612 Å, within 2.440 Å, ratio 3.53, starts 7.250 Å; all replicas 100% on
      their own side). Before the rounding 95 of the 96 agreed with the pipeline's to 4e-15 and
      the 96th was this tie; after it all 96 agree. It also noted that the 16-nearest-neighbour set includes the residue itself
      (slot 0), as in experiments 03 and 04, which the brief's wording ("excluding") does not say;
      nothing here changes.

## What it found

Ran on 2026-12-23; the numbers, the run ids and the caveats are in
`results/05-multiframe-hinge-benchmark/report.md`. In short:

- **Two of the four proteins stayed two states** (AdK, ARF6). LAO and MBP are
  `incomplete — did not stay apart` (prediction 11 was wrong) and are shown, not
  pooled. One blind protein is pooled, so (a), (b) and (c) are "could not tell" by the
  rule above; the report describes what AdK and ARF6 show.
- In those two, ten frames raise the held-out score of every measure, `latent`
  (+0.133, +0.118) about as much as `jaccard` (+0.131, +0.090) and less than the raw
  `descriptor` (+0.189, +0.178); the mean of the ten single-frame latents scores
  higher than the set encoder. The level-0 `flip` gains least, still differs between
  two replicas of one state at 39% to 47% of residues at ten frames, and `latent`
  beats it by +0.17 and +0.20.
- AdK at P = 1 and P = 10 reproduces experiment 03 (largest difference 7.1e-8 and
  2.8e-7).

Not shown, as written above: that 0.2 ns of implicit solvent with one start per state
is enough, that a ligand-free closed state is the closed state, anything about
function. A move toward the other state's structure was seen in two of the three new
proteins; the frames do not say why.
