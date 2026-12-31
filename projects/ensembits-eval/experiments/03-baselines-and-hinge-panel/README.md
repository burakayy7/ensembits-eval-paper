# 03-baselines-and-hinge-panel

**Why this is its own experiment.** Nothing here is a de novo design except one
row of the panel. It extends the calibration of experiment 02 (adenylate
kinase) with the thing that experiment could not say: **what a number from
Ensembits is worth compared with what you would get without it.** Everything is
measured with the pinned checkpoint (`bioemu_cath_misato_lam10`, commit
`99ce204`), on the CPU.

**What it asks.**

1. *Baselines.* On the AdK data of experiment 02 (4AKE/1AKE crystals, and the
   0.2 ns MD of `run_0118_4ake_sample` and `run_0119_1ake_sample`), does the
   held-out state-separation test score higher with Ensembits than with two
   measures that use no neural network: the change in each residue's 16
   nearest-neighbour set, and the paper's own descriptor loss between the real
   descriptors?
2. *Strain.* Is the 0.87 held-out crystal score carried by the residues that
   visibly changed (hinge or neighbourhood), or do the rigid cores separate the
   two crystals too, which would mean the encoder reads something subtler than
   the hinge (crystal form, refinement, a few tenths of an angstrom)?
3. *Panel.* On five more pairs of states (MBP, LAO, calmodulin, T4 lysozyme and
   the designed 146-residue zinc-gated hinge), where do Ensembits' changes fall
   against the changes in the raw measures?

## The measures

All per residue, between two ensembles `a` and `b` of the same residues:

| name | what it is | no network? |
|---|---|---|
| `flip` | the level-0 token differs (0 or 1) | no |
| `latent` | \|z_a − z_b\|, the 128-D encoder output before rounding | no |
| `codeword` | \|c₀[t_a] − c₀[t_b]\|, the distance between the two **level-0 codebook vectors**. 0 when the tokens are equal | no |
| `jaccard` | 1 − Jaccard overlap of the 16-nearest-Cα-neighbour sets the descriptor is built from (the residue itself is one of the 16, as in the model). For P frames each residue has a neighbour *frequency* vector, and the distance is 1 − Σmin/Σmax of two of them, which is the Jaccard distance when P = 1 | **yes** |
| `descriptor` | the paper's reconstruction loss (FAPE over the 16 neighbour frames + 3× dihedral sin/cos error, Hungarian-matched over frames) between the **real** descriptors of the two ensembles | **yes** |

`decoder` is the held-out test only: the same loss, between the *decoded* set of
the reference and the real descriptors of the held-out ensemble. It is the
measure of experiment 02 and is kept so that experiment's numbers reproduce.

**The held-out test, unchanged from experiment 02.** For a reference, a
held-out ensemble of its own state and an ensemble of the other state, per
residue: is the reference closer to its own state, by measure *m*? A tie counts
a half. Chance is 0.5. The triples are all (reference, held-out, other) from the
same pool, as before, and they reuse the same few ensembles, so the **range
across triples is quoted, not an interval.** `decided` is the share of
residues where the two distances were not equal: a measure that is mostly ties
scores near 0.5 *because it does not commit*, and that is a different failure
from being wrong.

**Same/between ratio.** The mean of a measure over all residues of all
between-state pairs, divided by the mean over all same-state pairs. 1.0 means
the measure cannot tell the two apart; bigger is better. `auc_between_vs_same`
is the probability that a random between-state residue-pair measurement is
larger than a random same-state one (chance 0.5).

## Part 1: the strain ablation

The residue classes are made from the structures alone, never from Ensembits:

- **hinge/linker**: the median over the cross-state pairs of
  max(|Δφ|, |Δψ|) is at least **30°**. The same-state copies' own spread in φ/ψ
  is measured and reported with it, so 30° is read against it; 20° and 45° are
  run as sensitivity.
- **neighbourhood-changed (NN-changed)**: the residue's 16-neighbour set
  differs in more than half of the cross-state pairs. **NN-stable**: identical
  in all of them. Residues in between are *mixed*.
- **strictly rigid**: NN-stable and not hinge.

The held-out score is recomputed on: all residues; without hinge; without
NN-changed; without both; the strictly rigid ones only; and the hinge,
NN-changed and both-together ones only. A control draws 200 random masks of the
same size as each removal. This is on the crystals, as asked; the same masks are
also applied to the MD frames, labelled as such.

**The confound this cannot remove.** Chains A and B of 4AKE share a crystal,
and so do those of 1AKE: a test of "closer to a held-out copy of my own state"
cannot tell *the state* from *the crystal form* (packing, resolution,
refinement program, the ligand). The rigid-core result is evidence about
"subtle", not about "state". The MD frames do not have this problem, but they
all start from the one crystal structure per state.

## Part 2: the panel

| protein | state A | state B | residues compared |
|---|---|---|---|
| AdK (from Part 1) | 4AKE chains A, B | 1AKE chains A, B | 214 |
| MBP | 1OMP | 1ANF (with maltose) | 370 |
| LAO | 2LAO | 1LST (with lysine) | 238 |
| calmodulin | 1CFC, 25 NMR models | 1CLL (4 Ca²⁺) | 4–147 |
| T4 lysozyme | 150L chains A–D | 148L chain E | 1–162 |
| designed hinge | `hinge_resequenced_apo_full_atom` | `fixed_hinge_C32_C36_H146_Zn_holo_prediction` | 146 |

The mapping, the chain used, the residues dropped and why are measured and
written in the result (`mapping`), not assumed. Residues are paired by their
number in the file, and the pairing is refused if the sequences disagree at
more than a few positions without that being said.

Per protein: global Cα RMSD (one superposition over every residue), the share
of residues with a changed 16-neighbour set, and the five measures between the
states. Where **either state has two or more copies** (AdK, T4L, calmodulin) the
copies give the same-state floor, and the held-out test is run (two-sided when
both states have copies, **one-sided** otherwise: references only from the state
that has copies). Where neither does (MBP, LAO, the designed pair) there is no
floor and no held-out test, and what is reported is the **enrichment**: for each
measure, the probability (AUC, chance 0.5) that a residue of the hinge ∪
NN-changed class has a larger value than a rigid one, and the ratio of the means.

**Circularity, stated now.** The classes are defined from φ/ψ and from the
neighbour sets. The descriptor *contains* both (its entries are neighbour
frames and the φ/ψ sines and cosines), so `descriptor` and `jaccard` are
enriched at those residues almost by construction. What is informative is
whether Ensembits' latent is as enriched as they are, less, or more.

## Predictions, written before anything ran

These are guesses, to be scored.

- At P = 1 on the crystals, the raw descriptor loss separates the states at
  least as well as the latent. It holds all the geometry; the encoder compresses it.
- `jaccard` is mostly ties on the crystals, and so scores near 0.5 with a low
  `decided` share.
- On the strictly rigid residues the latent score falls but stays above 0.5
  (it reads the crystal, not only the hinge).
- Where Ensembits might add something: at P = 10, where its encoder is built to
  pool frames and the raw loss has to match them.

## What would count as an answer

For a dataset and a measure *m* against Ensembits' `latent`, by the **paired
difference per triple** (same reference, same held-out, same other):

- *Ensembits adds value over m* if latent − m is above 0 in every triple and
  its mean is at least 0.05.
- *it just reflects m* if the differences straddle 0, or their mean is within
  0.05.
- *it loses signal relative to m* if m − latent is above 0 in every triple and
  its mean is at least 0.05.

A margin of 0.05 is of the size of the spread across triples seen in
experiment 02 and is a convention, not a test.

For the strain ablation: the rigid cores *leak* if the strictly-rigid score is
above 0.5 in every triple; they do *not* if the range reaches 0.5. The raw
`descriptor` score on the same residues says whether that signal is in the
geometry or only in the encoder.

Where there is no held-out test (no copies), the comparison is the enrichment
AUC of `latent` against that of *m*: *more enriched* if the latent's is larger
by more than 0.05, *less enriched* if smaller by more than 0.05, *similar*
otherwise. (Added before the panel was run, when the code for it was written;
the Part 1 rules above were written before any number existed.)

For the panel: *the experiment could not tell* for a protein if the mapping
fails (sequences disagree, or fewer than 16 residues map), if a state has only
one structure and the question needs a floor, or if either class (hinge ∪
NN-changed, rigid) has fewer than 10 residues.

## How it was run

```sh
cd projects/ensembits-eval
# structures: public PDB ids into data/03-hinge-panel/pdb/ (git-ignored); the
# designed pair is data/inputs/ at the repository root
../../.venvs/ensembits-eval/bin/python experiments/03-baselines-and-hinge-panel/run.py adk \
    --open-run run_0118_4ake_sample --closed-run run_0119_1ake_sample
../../.venvs/ensembits-eval/bin/python experiments/03-baselines-and-hinge-panel/run.py panel
../../.venvs/ensembits-eval/bin/python experiments/03-baselines-and-hinge-panel/run.py report
```

## Added after the numbers were seen

Everything above was written before the first number. These came after, and
are marked *post hoc* in the report:

- the comparison of the quantized outputs (token, codeword, decoded set) with
  the no-network measures, per triple;
- the split of the held-out score by whether Jaccard committed or tied, and the
  held-out score per reference;
- the regrouping of T4 lysozyme's chains by their own Cα RMSD;
- the exact integer counts for neighbour frequencies. An independent
  recomputation (a separate agent given only the definitions above) found that
  float32 fractions decided about 220 of 7,704 exact ties by rounding in the
  MD P=10 Jaccard; counts are integers now, and the score moved from 0.780 to 0.782;
- a statement that the residue classes are circular for Jaccard in the ablation
  too, not only in the panel: on NN-stable residues its distance to the other
  state is 0 by definition, so its rows there are guaranteed, not found, and
  every "only" row is selected on the cross-state difference of the same four
  chains the test scores.

## What it found

The write-up is `results/03-baselines-and-hinge-panel/report.md`, the one-row-
per-data-set table `summary.csv`, the strain ablation in long form
`part1_ablation.csv`. In one paragraph, on one protein and for one pair of
states: the latent z is no better than the raw descriptor loss in any data set,
and ahead of 16-neighbour Jaccard only on crystals, only on the cells where
Jaccard ties; the token, codeword and decoded set score below z; the 28
strictly rigid residues still separate the two crystals (0.78), so the 0.87 is
not a hinge effect, though two chains of a crystal cannot tell state from
crystal form; in the panel, z follows neighbourhood change as the raw
descriptor does and token flips do not, and the T4L and calmodulin rows are
not clean two-state pairs. Not run: MD for the panel (see the report for why).
