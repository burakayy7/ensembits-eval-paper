# 04-single-chain-hinge-benchmark

**Why this is its own experiment.** Experiments 02 and 03 looked at a handful
of proteins, and the one with the most data (adenylate kinase) has a noise
floor made from two chains of the *same crystal*. This one asks the same
question across many unrelated proteins, with a floor made the way a floor
should be: two **separate** PDB entries of the same protein in the same state.
Everything is measured with the pinned checkpoint (`bioemu_cath_misato_lam10`,
commit `99ce204`), on the CPU, at **P = 1**: one frame per structure. No MD and
no multi-frame ensemble is run here.

**What it asks.**

1. *The P = 1 floor and the separation.* Across diverse single-chain proteins,
   how large is the shift Ensembits reports between two entries of one state
   (the empirical floor), and does a mover (open against closed) sit above it by
   more than a no-network measure does?
2. *Where inside a protein.* Within one hinge protein, where whole-crystal noise
   is common to every residue, does the shift fall on the residues that moved
   and not on the rigid core? And how much shift is left in the rigid cores of
   movers that the controls do not have?
3. *Which motions.* Which kinds of motion (small or large rotation, closure or
   twist, many or few neighbourhoods changed) does it track best, and where does
   the continuous latent beat the discrete level-0 token?

This README is the part written **before any Ensembits number was computed**.
Sections added later are under "Added after" and say what they were added in
response to.

## The measures

Per residue, between the one frame of structure `a` and the one frame of `b`,
over the same residues (these are `baselines.Measurer.between`, the code
experiment 03 used and checked):

| name | what it is | network? |
|---|---|---|
| `latent` | \|z_a − z_b\|, the 128-D encoder output before quantization | yes |
| `flip` | the level-0 token differs (0 or 1) | yes |
| `codeword` | distance between the two level-0 codebook vectors | yes |
| `jaccard` | 1 − \|N_a ∩ N_b\| / \|N_a ∪ N_b\| of the 16-nearest-Cα-neighbour sets the descriptor is built from (the residue is one of its own 16). Built from **integer** neighbour counts, so a tie is exact | no |
| `descriptor` | the checkpoint's own FAPE-plus-dihedral loss between the two *real* descriptors | no |

The decoder is not used: experiments 02 and 03 found it cannot resolve states.

## The pairs

All of the following are decided by structures alone. **Nothing about Ensembits
is looked at to choose a pair.** The pairs are listed in `candidates.csv`
(proposals, with their source) and `curate.py` re-checks every rule below from
the PDB's own records and the downloaded files, writing `pairs_manifest.csv`
with each pair's verdict and the rule that failed. A proposal that fails is
listed as excluded, not removed.

**Single chain.** The protein is a monomer: the PDB's own biological assembly 1
holds exactly one polymer chain (X-ray). For the cryo-EM subgroup the target is
still one copy of one chain, and antibody fragments, nanobodies or fiducials in
the assembly are allowed and recorded (`partners`), because almost no cryo-EM
structure of a single chain is solved alone. A partner that *induces* the state
(a G protein) is allowed only if recorded as such. Exactly one chain of each
entry is read, the one with the fewest residues missing a backbone atom among
the copies, ties by chain id; which one is a recorded variable.

**Strict parsing.** `backbone.read_pdb`: ATOM records only; HETATM never part of
the backbone (ligands, ions, modified residues and amino-acid ligands such as
1LST's LYS are listed and left out); first alternate location; a residue
without N, CA and C is left out and listed; an insertion code refuses the file;
PDB format only (an entry with no `.pdb` file is ineligible and listed as such).
X-ray entries must be single model.

**Mapping.** The two chains are aligned by **sequence**, not by residue number
(constructs differ in numbering): matching blocks of the one-letter sequences,
with same-length unmatched stretches paired one to one as substitutions
(`ensembits_eval/hingebench.py: align_chains`). Required: at least 98% identity
over the aligned residues, at least 90% of the shorter chain aligned, and at
least 100 aligned residues. Substitutions inside the aligned region are kept and
listed; residues in only one structure are left out of both and listed.
Residues next to a numbering gap in the compared set (one position either side)
are **masked from every per-residue summary**, because the model's dihedral
there joins two residues that are not bonded; they still go to the model.

**Movers (open against closed).** Same UniProt entry, X-ray (or cryo-EM, in its
own subgroup), resolution of each at most 3.0 Å (EM: at most 4.0 Å, as the PDB
states it), the two states differ in a documented way (apo against ligand-bound,
or a labelled open against closed), global Cα RMSD over the aligned residues at
least **1.5 Å**. The target is 15 to 25 X-ray families and 3 to 6 EM ones. The
mechanics are not a criterion: hinge, shear, closure and twist are all wanted,
and the domain-fit below only labels them.

**One pair per family.** A family is the PDB's 30%-sequence-identity cluster of
the target entity. Where several valid pairs exist in one family, the one with
the best (lowest) worse-of-two resolution is kept, ties by larger Cα RMSD, then
by PDB id. Fold-level sharing (the periplasmic binding proteins) is not removed,
because the families are different proteins; instead every macro-average is
also given with those proteins counted as one fold group, so no group dominates.

**Same-state controls (X-ray).** Two **different PDB entries** of the same
single-chain protein, in the same ligand state (both apo, or both with the same
ligand), not in the same deposition series where that is visible, resolution of
each at most 3.0 Å and within 1.0 Å of each other where the PDB offers a choice,
same alignment rules, Cα RMSD at most 2.5 Å, and **no dynamic domain with a
rotation of 10° or more** in the domain-fit (a pair that has one is not a
control, whatever its labels say). Controls are taken from the mover families
where entries exist, and from other single-chain families otherwise; target 10
to 15. EM same-state controls are added only if clean pairs are found. Two
chains of one entry are never a control.

The RMSD limits are sanity limits and not the partition: the mover and control
groups are allowed to overlap in RMSD, and `AUC(global Cα RMSD)` is reported as
the yardstick any measure has to be read against.

**The manifest is frozen before scoring.** `curate.py` and the domain-fit
(`run.py geometry`) make no use of Ensembits, so the pair list may be adjusted by
them. When they are done the SHA-256 of `pairs_manifest.csv` is written into
"Added after" below, and only then does `run.py score` run. A pair that fails to
score is `incomplete` in every table, not dropped.

## What is computed for a pair

**Geometry (no network).**

- Global Cα RMSD over the aligned, unmasked residues after one least-squares
  superposition; the fraction of residues whose 16-neighbour set differs
  (`nn_changed_fraction`); the residue classes of experiment 03 for one frame
  each: *hinge* (max(|Δφ|, |Δψ|) ≥ **30°**), *NN-changed* (the 16-set differs),
  *NN-stable* (identical), *strictly rigid* (NN-stable and not hinge). A class
  with fewer than 10 residues is not estimable.
- **Domain-fit** (`ensembits_eval/domains.py`), a documented stand-in for
  DynDom because DynDom is not installable here (no PyPI project under the six
  names tried on 2026-12-22: DynDom, DynDom1D, DynDom1D_Python, dyndom1d,
  pydyndom, dyndom-py; its original program was not downloaded or built) and
  written after the method of Hayward and Berendsen (Proteins 1998), simplified:
  1. for every window of 5 consecutive residues (no numbering gap), the best
     superposition of its N, CA, C atoms from state A onto B gives a rotation
     vector (axis × angle); it belongs to the window's central residue;
  2. k-means (k = 2 to 5, 20 restarts, k-means++, seed 0) clusters those vectors;
     segments under 5 residues are relabelled unassigned and domains under
     20 residues are dropped;
  3. the **fixed** domain is the largest; each other domain's rotation relative
     to it is the screw motion between the two states after the fixed domains
     are superposed: angle, translation along the axis, axis;
  4. a domain is **dynamic** if the displacement of its Cα atoms from the
     rotation about the axis alone (external) is at least its own deviation after
     its own best fit (internal): ratio ≥ 1.0 (DynDom's default);
  5. k is the largest value in 2..5 at which every kept domain is dynamic;
  6. **closure share** = 100·sin²φ, where φ is the angle between the screw axis
     and the line joining the two domain centres of mass in state A: 100 for an
     axis perpendicular to that line (hinge-like closing), 0 for an axis along it
     (twist). A motion with share ≥ 50 is *closure-dominated*, otherwise
     *twist-dominated*. This is **this project's own definition** and is not
     DynDom's percentage;
  7. **bending residues** are those within 2 positions of a junction between two
     different domains' segments. They are descriptive only; the localization
     below uses the dihedral-defined hinge class.
  For a motion with several moving domains the reported one is the dynamic domain
  with the largest angle, and `n_dynamic_domains` is given. "None found" (no
  dynamic domain) is a category, not a failure.
  The script is held, in `checks/check_domains.py`, against a synthetic protein
  with a segment turned by a known angle (recovered to 3°), a structure against
  itself (no dynamic domain), and two sanity values remembered from the DynDom
  database and **not** taken as truth: MBP 1OMP/1ANF a rotation of 25–45°,
  AdK 4AKE/1AKE two moving domains.

**Ensembits and the baselines.** The five measures of the table above, per
residue, one structure per state, on the aligned unmasked residues. Whole-protein
summaries per pair: **mean** (the primary one), **median** and **90th
percentile** of each measure over residues. One row per pair, so every protein
has one vote.

## The evaluations

**1. Floor and separation (whole protein).** Median and IQR/range of each
measure's mean across the same-state controls (the P = 1 floor) and across the
movers. **ROC-AUC** (probability that a random mover's value exceeds a random
control's, a tie a half) for the mean, median and 90th percentile, for each of
the five measures and for global Cα RMSD, **X-ray alone, EM alone, and the two
together labelled as such**. 95% intervals are percentile bootstrap over
proteins (movers and controls resampled separately, 4000 draws, seed 0). An AUC
is reported only if both groups have at least 4 proteins; below that the values
are listed and no AUC is quoted.

**2. Localization (inside a mover).** For every mover, each measure's AUC and
fold-enrichment (mean at the first set over mean at the second) for:

- (a) *moving* = hinge ∪ NN-changed, against *strictly rigid*. **Jaccard and
  part of the descriptor are defined from the same neighbour sets as the class,
  so their numbers here are by construction** (Jaccard is 0 at every NN-stable
  residue) and are marked, and left out of every adds/loses decision;
- (b) *hinge* (turn ≥ 30°) against *backbone-unchanged* (turn < 10°, both angles
  defined) residues. Neither class uses the neighbour sets, so (b) is the
  localization that may be used to compare Ensembits with Jaccard and the
  descriptor. A residue whose only change is its neighbours' (an interface
  residue) is on the unchanged side of (b) on purpose.

*The rigid cores.* For movers and controls alike, the mean of each measure over
that pair's strictly rigid residues (at least 10). The AUC of mover cores
against control cores says how much whole-crystal strain persists across
different proteins. Jaccard is 0 on both sides by construction.

**3. Types and correlations.** Movers grouped by (a) the angle of the dynamic
domain with the largest rotation: **small < 20°, medium 20° to 45°, large > 45°**,
and *none found*; (b) closure-dominated or twist-dominated; (c) the fraction of
residues with a changed 16-neighbour set: **low < 0.30, mid 0.30 to 0.60,
high ≥ 0.60**; each with the median, range and n of the whole-protein mean of
each measure, beside the overall macro-average with one vote per family and the
same with the periplasmic binding proteins as one fold group. Spearman ρ across
pairs between each of latent and flip (and the three others) and (a) global Cα
RMSD, (b) rotation angle (movers with a dynamic domain), (c) the NN-changed
fraction. These are descriptive, not adjusted for the number of them, and
`nn_changed_fraction` is a function of Jaccard's own definition.

## The rule for "adds", "reflects" and "loses"

Where Ensembits' latent *z* is compared with another measure *m* (the descriptor,
Jaccard, the token flip, the codeword) on a quantity that is one number per
protein (an AUC from 1 or 2b, or a rigid-core mean), take the per-protein or
per-resample difference *z − m*. **adds** if its mean is ≥ +0.05 and the lower
end of its 95% bootstrap interval is above 0; **loses** if its mean is ≤ −0.05
and the upper end is below 0; otherwise **reflects**, which means *could not
tell*, not *equal*. For whole-protein AUCs the bootstrap resamples the proteins
and recomputes both AUCs on the same resample. For the localization the interval
is over movers. Rigid-core and (a) localization results that are by construction
are reported and not decided. A comparison with fewer than 8 proteins is not
decided.

## Predictions

Written down before any score:

1. *z*, the descriptor and Jaccard all separate movers from controls with AUC
   above 0.8 on the mean, and none of the three is clearly ahead of the others
   (*reflects*); the token flip and the codeword are lower than *z* (experiments
   02 and 03).
2. The P = 1 floor from separate entries is not small: the median same-state
   control has a flip rate above 0.2, as the 0.31 between two chains of one
   crystal in experiment 02.
3. Localization (b): *z* and the descriptor put hinge residues above
   backbone-unchanged ones (AUC between 0.6 and 0.85 for the median mover) and the
   flip is lower than *z* (experiment 03, 0.52 to 0.65 against 0.69 to 0.76).
4. The strictly rigid cores of movers shift more than those of controls (AUC 0.55
   to 0.8 for *z* and the descriptor): whole-crystal strain, or a real
   long-range change, persists.
5. *z* and flip correlate positively with global Cα RMSD (ρ > 0.5) and with the
   NN-changed fraction.
6. No prediction is made for the EM subgroup against X-ray, or for which of closure
   and twist is tracked better.

What the experiment can say is limited in advance by its size: with about 20
movers and 12 controls an AUC has an interval about ±0.1 wide, and a family-by-
family reading is anecdote.

## How it was run

```sh
cd projects/ensembits-eval
.venvs/ensembits-eval/bin/python -I experiments/04-single-chain-hinge-benchmark/run.py curate     # network: RCSB metadata and files
.venvs/ensembits-eval/bin/python -I experiments/04-single-chain-hinge-benchmark/run.py geometry   # no Ensembits
# freeze: the manifest hash goes under "Added after"
.venvs/ensembits-eval/bin/python -I experiments/04-single-chain-hinge-benchmark/run.py score
.venvs/ensembits-eval/bin/python -I experiments/04-single-chain-hinge-benchmark/run.py report
.venvs/ensembits-eval/bin/python -I experiments/04-single-chain-hinge-benchmark/verify_pairs.py
```

Specs, scripts and the candidate list are in this directory; the tables
(`pairs_manifest.csv`, `per_protein_results.csv`, `summary_by_type.csv`),
`report.md` and the `result.json` files are in
`results/04-single-chain-hinge-benchmark/`, where this project keeps its results.
Downloaded files are untrusted and kept in
`data/04-single-chain-hinge/<entry>/`, one directory each; every Python run
that reads them is `-I`.

## Added after, before any Ensembits score

Everything below was decided after the sections above were written and the
candidate pairs were proposed, **before any Ensembits or baseline number was
computed for any benchmark pair**. The geometry (RMSD, residue classes, the
domain-fit) was looked at, because the pairing rules use it; the tokenizer was
used only for the reproduction gate on MBP and LAO, whose numbers are experiment 03's.
Each item says what it was a response to.

1. **Who proposed the pairs.** Three Opus agents proposed candidates from the PDB's
   public records (`proposals/`, with their own notes of what they rejected and why): 36
   X-ray movers and 19 matching controls, 22 more X-ray controls from other proteins, and
   16 EM movers and 14 EM controls. `curate.py` re-checked every rule from the PDB's own
   records and `run.py geometry` applied the rules that need coordinates; neither trusted a
   proposal. 108 proposals in all, one added by hand (below).
2. **Adenylate kinase.** My rule "assembly 1 holds one polymer chain" is a proxy for "single
   chain", and it excludes 4AKE: the PDB's assembly 1 for it is the two-chain asymmetric unit,
   author-defined as a dimer, though E. coli adenylate kinase is a monomer in solution. The
   brief names AdK and experiments 02 and 03 use chain A of 4AKE and 1AKE, so that pair is
   admitted through a **named exception** (`assembly_exception` in `candidates.csv`: the rule
   becomes a flag and the reason is carried into the manifest). The proposals' stand-in
   (4X8H/4X8L, P177A mutants) is listed and excluded as the same family. No other proposal
   uses an exception.
3. **Partners that define the state (EM).** The README allowed antibody fragments and
   nanobodies and said a state-inducing partner was allowed "only if recorded as such". On
   looking at the candidates that is not clean enough for a pair of states of one chain: the
   mu-opioid receptor pair compares a G-protein-bound active state with an antagonist- and
   megabody-bound inactive one, and the two SpCas9 states differ in the nucleic acid bound.
   Both are **excluded** (`manual_exclusion`) and stay listed. Conformation-selective
   nanobodies and Fabs (P-gp, SERT, NTCP, ferroportin) were kept and are flagged in `partners`.
4. **How many pairs.** The numbers in "The pairs" (15 to 25 X-ray families, 3 to 6 EM, 10 to 15
   controls) were targets for what to propose. Every proposal that passes every rule is kept: there
   is no cap, because the cost of one more pair is nothing and an AUC over four or six proteins
   says very little. The EM subgroup is therefore larger than the "3 to 6" the brief gave as an
   example. Controls that share a protein with a mover, and controls that do not cite the
   movers' paper, are reported as sensitivity groups beside the whole set.
5. **Alignment.** The Mapping paragraph says matching blocks (`difflib`). A check made for this
   experiment found it can slide a deletion by one residue where two neighbouring residues
   are equal, which pairs a residue with one that is elsewhere in space. It was replaced by a
   global alignment with free ends (match 2, mismatch -1, gap -3) and a small tie-break
   towards the residue-number offset most residues share (`hingebench._needleman_wunsch`);
   the rest of the paragraph stands.
6. **Unknown residues.** An `UNK` residue (the first 120 residues of some MRP1 entries are
   deposited that way) is neither a match nor a mismatch: it is aligned, kept in the
   structure, counted in `unknown`, and left out of the identity.
7. **Family key.** The PDB's `rcsb_cluster_membership` field is empty in current records; the
   30%-identity cluster is read from `rcsb_polymer_entity_group_membership` at the 30% cutoff.
8. **What the strict reader refused.** An insertion code refuses the file, as written. It
   removed two controls (trypsin 1C5P, TEM-1 1XPB) and the Cα-only model 1EPS. Nothing was
   changed to admit them.
9. **Fold groups.** Pairs that share a fold are given one `fold_group`
   (`merge_candidates.py`): the periplasmic-binding-protein-like proteins (MBP, LAO, LIVBP,
   GGBP, GluA2, lactoferrin), the ABC transporters, the P-type ATPases and a few more. Every
   macro-average is given with one vote per family and with one vote per fold group.
10. **Cryo-EM against X-ray is confounded with membrane against soluble.** 15 of the 16
    proposed EM movers and all of the EM controls are membrane proteins, and the X-ray set is
    mostly soluble. A difference between the two groups cannot be attributed to crystal packing.
    The agent that proposed them found no clean soluble single-chain open/closed cryo-EM pair.

**The frozen manifest** (the first one; replaced after the correction below). After the geometry stage, with 91 pairs included:
`bae14f3e25daeb2f93310626443fc878961bea7177cab953dee686286214d4ad` (`results/04-single-chain-hinge-benchmark/pairs_manifest.csv`, recorded in
`frozen.json`). `run.py score` refuses a different file.

## Corrected after the first scoring

The manifest above (SHA-256 `bae14f3e…`, 91 pairs) was scored once. An independent check of the
outputs, made by a separate agent that wrote its own parser, aligner and neighbour search, then
found that my aligner paired a few residues across a gap in the numbering when the sequence
allowed it: ferroportin 6W4S A237 and G238 with 8BZY 289 and 290 (27 and 19 Å apart after one
global fit), VMAT2 123 to 125 with 51 to 53, ERAP1 557 with 552. A scan of every pair for aligned
runs at an unusual numbering offset found one more (MRP1 104). My own check had missed them
because its limit on the displacement of an aligned residue (35 Å) was too loose.

**The rule added**, the same for every pair and chosen without looking at any score:
`hingebench.drop_islands` drops an aligned run of fewer than five residues whose numbering
offset is not the pair's usual one (the mode). A longer run at another offset is a real
renumbering or insertion and is kept. The rest of the Mapping paragraph stands.

**What it changed.** Four pairs changed (VMAT2, ferroportin, ERAP1, MRP1), by at most 0.13 in
any whole-protein mean. One inclusion changed, by the pairing rules and not by a score: the
rhodopsin control 1U19/3C9L, which the faulty alignment had put at 2.52 Å (over the 2.5 Å
limit), is at 2.36 Å and is in. No pair was removed. The cryo-EM controls MRP1 5UJA/9LGB
and ATP13A2 7N72/8IEN stay out (4.72 Å, now 2.82 Å). The inclusion of one control moved the
largest X-ray control value of z from 2.60 to 3.02 and the headline AUCs by 0.00 to 0.02.

**What was done.** `curate.py` and `run.py geometry` were rerun (the manifest's alignment
columns come from `curate.py`), the manifest was frozen again, all 92 pairs were scored again,
and every number in the report is from the corrected run. The new SHA-256 is
`4e428666b42750b724efcef6b5527309bd2c1b83cc1ab32b8b248b9192b05de3`; `frozen.json` holds it, and
`bae14f3e25daeb2f93310626443fc878961bea7177cab953dee686286214d4ad` was the first. The two RMSD
columns that shared one name now have two: `ca_rmsd_aligned_A` in the manifest (what the pairing
rules use) and `ca_rmsd_unmasked_A` in the results (what every analysis uses).

**Post hoc.** The resolution checks, the per-method correlations, the by-method splits of the
types and the detection counts in the report were added after the first look at the tables. They
are descriptive, they decide nothing, and the report labels them.

**What it found.** Ran on 2026-12-22: `results/04-single-chain-hinge-benchmark/report.md`, with the
tables beside it. In short, at one frame: the floor between separate entries is large; movers
separate from controls (AUC of z 0.92 in X-ray, 0.94 in cryo-EM) but 16-neighbour Jaccard
separates them better (0.98, 0.98) and the raw descriptor equally; z localizes changed-torsion
residues better than the token flip and no better than the descriptor; the size of the shift follows the
fraction of residues whose neighbourhood changed and the resolution, not the rotation angle.
Predictions 2 and 3 held, 4 held in direction, 1 and 5 held in part. The resolution checks were
made after the first look at the scores and are labelled post hoc in the report.
