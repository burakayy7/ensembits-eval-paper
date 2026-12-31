# Experiment 08 — more movers

Written 2026-12-25 from the sealed ensembles of LIVBP, EF-Tu, ArgK and PGK. The README is the pre-registration (frozen by hash
at 03:15 UTC, before any frame of these simulations was opened); its "Changes after this was frozen" section lists
everything done after that, in order. Ensembits `bioemu_cath_misato_lam10` at commit
`99ce2047dbee8f752b50439a29ea6095c93be320`, scored on the CPU; the frames are from `openmm.sample` (implicit solvent, 310 K,
3 replicas of 0.2 ns per state, a frame every 2 ps) read through `assay.ensembles`; the decoder was not run.

## The answer

1. **Three of the four new proteins stayed two states: LIVBP, EF-Tu and PGK. ArgK did not.** ArgK failed the rule in one
   replica (an open copy that spent 60% of its frames nearer the closed start, 0.40 on its own side), it is
   `incomplete — did not stay apart`, it is shown and not pooled, and it was not re-run. **MurD was not run**: the rule
   written beforehand was to run it only if fewer than three of the four stayed apart, and three did.
2. **The pool that experiment 05 and 06 rested on goes from two proteins to five** (AdK, ARF6, LIVBP, EF-Tu, PGK), and the
   *blind* macro, the one that answers the questions because AdK's results were known beforehand, **from one protein to
   four** (ARF6, LIVBP, EF-Tu, PGK). Experiment 05 had to say "could not tell" to (a), (b) and (c) for want of proteins;
   that is no longer the case for (a) and (c).
3. **(a) Does one → ten frames help `latent` and the level-0 tokens more than `jaccard` and `descriptor`? No.** Blind macro,
   Δ(P = 1 → 10): `latent` − `jaccard` +0.002 and `latent` − `descriptor` −0.043, both `reflects`; `flip` − `jaccard` −0.058 and `flip` − `descriptor` −0.103, `codeword` the same, all four `loses` on every
   choice. The two raw baselines gain at least as much as the set encoder, and the level-0 tokens gain much less.
4. **(c) Does `flip` still lose to `latent` at ten frames? Yes, and its floor is high.** `latent` − `flip` at P = 10: blind
   macro +0.143, `adds` on every choice of frames (ARF6 +0.202, LIVBP +0.112, EF-Tu +0.182, PGK +0.078). The `flip`
   same-state floor at P = 10 is 0.32 to 0.47 in all five proteins (AdK 0.471, ARF6 0.391, PGK 0.373, EF-Tu 0.333, LIVBP
   0.323): between a third and a half of the residues carry a different level-0 token in two replicas of one state, from
   0.53 to 0.62 at one frame.
5. **(b) Is a low-z hinge rescued? Partly, in the one protein that had something to rescue, and by the rule's own
   consistency test not shown.** In ARF6, LIVBP and EF-Tu the `latent` pair-level AUC is already 1.0 at P = 1. In PGK
   it is 0.85 at P = 1 and 0.98 at P = 10 (`partly rescued`; 1.00 on the fps choice, 0.96 to 0.98 on the five random
   sets), so the direction is the same on every choice but the label is not, and the README's test counts that as
   not consistent. `jaccard` goes 0.91 → 1.00 there, consistently. Section 5.
6. **One result that experiment 05 did not have: Δ`latent` − Δ`flip` is `adds` in the blind macro (+0.060)** and in the
   macro over all five (+0.066), because every protein's mean gap is above zero (ARF6 +0.070, LIVBP +0.048, EF-Tu
   +0.080, PGK +0.041). It is a statement about a consistent direction, not about size: none of the four is `adds` on its own
   on every choice of frames (EF-Tu is `adds` on the even choice only), and the gap is under +0.05 in two of them.
7. **The set encoder still does nothing the plain mean of the ten latents does not.** `latent` − `z_pool` at P = 10 is
   −0.012 to −0.016 in each of the four, macro −0.014, `reflects`.
8. **The λ sweep (Part C), over the five proteins.** Experiment 06's procedure and rules, unchanged, over the five stay-apart
   proteins (its eleven published checkpoints and `nosftd` beside the pinned λ = 10 model): **three of its four labels carry
   over unchanged and one moves.** W (`z_pool` − `latent`) *does not depend on λ*: `reflects` in every protein at every
   checkpoint. F (the `flip` floor) *depends on λ*: it falls as λ rises in all five (Spearman with log λ −0.98 to −0.99) and is
   0.000 at the degenerate λ = 500. G (`latent`'s gain from one to ten frames) is *mixed*, as before. **Q (`latent` −
   `flip`) moves from *does not depend on λ* to *mixed*,** for two reasons the larger pool brought: PGK's label is
   `reflects` at λ = 10 (+0.078) and `adds` at λ = 5 (+0.093), and LIVBP's `adds` becomes `reflects` at λ = 500. At every
   other checkpoint every protein's Q label is its λ = 10 label. Section 7.

What this does not show is in section 8: the pool is proteins that stayed apart in 0.2 ns of implicit solvent without their
ligands, picked from experiment 04's verified list by a rule written beforehand, and it is five proteins.

## 1. What was run

{{manifest}}

All eight runs have the platform's verdict `pass` (every replica met every check; the numbers are in `manifest.csv`). The
four plans (`plans/hinge-livbp.toml`, `-eftu`, `-argk`, `-pgk`) differ from experiment 05's LAO plan only in the input
files. The seeds were left at 0, which draws a fresh one per replica and records it. The runs went one after another on the
local GPU (M4, OpenCL single precision): from 03:05 UTC when LIVBP started to 08:39 when PGK sealed, 5.6 hours (the README
estimated about 6). Nothing was repeated and no seed was chosen.

Three of the four have a gap in the chain that the crystal did not resolve (EF-Tu 13 residues, ArgK 9, PGK 10). The platform
built each from the chain's SEQRES records, and **the built residues are left out of every frame before anything is
compared** (`backbone.load(..., numbers=...)`), so the tokenizer sees the chain with its gap open, as a crystal structure
with a break is given to it everywhere else in this project. LIVBP, AdK and ARF6 have no gap. This is the one structural
difference inside the pool, and it is said wherever a pooled number is quoted. The inputs were checked by three
independent agents (section 9).

## 2. Did the two states stay two states?

Experiment 05's rule, unchanged: **C1** every replica has at least 90% of its frames closer (Cα RMSD, the first and last
five residues left out) to its own start than to the other state's; **C2** the between-state median RMSD is at least 1.25
times the within-state one and at least half the RMSD between the starts; **C3** the platform's verdict is `pass` for
both runs. AdK, ARF6, LAO and MBP are experiment 05's numbers and MBP + maltose is experiment 07's, shown for scale.

{{stay}}

Per replica, the fraction of frames nearer the replica's own start (the new proteins):

{{own_side}}

- **LIVBP, EF-Tu and PGK passed everything**, every replica at 1.00. The state ratio is largest in EF-Tu (5.9: an 11.3 Å
  turn of one domain against the other) and smallest in PGK (2.8; the starts are 3.8 Å apart, and the between-state median
  is 4.4 Å against 1.6 Å within a state).
- **ArgK fails C1 in one replica of six.** `open_r3` starts on the open side, crosses over between frames 20 and 40, and sits
  on the closed side for the rest (0.64 of frames 0 to 49 and 0.16 of frames 50 to 99 nearer its own start; its median RMSD is 2.08 Å from the open start and
  1.93 Å from the closed one, which are 3.02 Å apart). C2 and C3 hold, and the other five replicas are at 1.00. This is the
  failure that LAO's open state had in experiment 05: a ligand-free state drifting toward the other. One replica is
  enough to fail the rule, as it was for MBP with its maltose in experiment 07.
- **Against the predictions in the README** (LIVBP 45%, EF-Tu 65%, ArgK 30%, PGK 40% to stay apart): LIVBP, EF-Tu and PGK
  stayed apart and ArgK did not, so the two I put under 50% went one each way. Of the two pairs near the 3 Å floor of the
  selection rule, PGK (3.78 Å) stayed apart and ArgK (3.09 Å) did not; two cases cannot say where the floor belongs.

**The README's predictions, against what happened** (written before any frame was looked at; none changed a rule):

| # | prediction | outcome |
|---|---|---|
| 1 | LIVBP stays apart, 45% | **yes** |
| 2 | EF-Tu stays apart, 65% | **yes** |
| 3 | ArgK stays apart, 30% | **no**: one open replica drifted to the closed side |
| 4 | PGK stays apart, 40% | **yes** (the one I rated least likely of the three that did) |
| 5 | at least two of the four stay apart, 60% | **yes**: three |
| 6 | the platform's verdict is `pass` in all eight runs, 70% | **yes**: all eight pass, native contacts 0.970 to 0.987 |
| 7 | in every new protein that stays apart, V1 `latent` − `flip` at P = 10 is `adds`, 65% | **no**: LIVBP (+0.112) and EF-Tu (+0.182) are `adds`, PGK is `reflects` on the even choice (+0.078; `adds` on fps, +0.083) |
| MurD | stays apart 50%, platform `pass` 60% | **not scoreable**: MurD was not run |

An Opus 5.0 agent recomputed C1 and C2 with its own code, before looking at any of these numbers, for LIVBP, EF-Tu and ArgK,
and another for PGK (section 9): every number agrees.

## 3. The held-out score, the floor, and the pooled answer

The held-out score is the chance that, for a held-out replica, the measure is closer to the same-state replicas than to the
other state's (0.5 is chance; 36 triples). **More frames help every measure in every protein.** `latent` goes 0.576 → 0.655
(LIVBP), 0.658 → 0.785 (EF-Tu), 0.541 → 0.603 (PGK), against ARF6's 0.712 → 0.830 and AdK's 0.620 → 0.753; the same-state
floor falls for every measure in all five proteins, which averaging does by itself and is reported, not counted as evidence.

{{heldout}}

The floor, as the same-state mean of each measure (lower is better; `flip` is the fraction of residues whose level-0 token
differs between two replicas of one state):

{{floor_same}}

And as the ratio of the between-state mean to the same-state mean, which is how far apart the two states are in token space
compared with the noise between replicas of one state:

{{floor_ratio}}

At ten frames the ratio of `latent` is 1.49 (AdK), 1.90 (ARF6), 1.80 (EF-Tu), 1.25 (LIVBP) and 1.22 (PGK). **LIVBP and PGK
sit close to the unpooled LAO (1.20) and MBP (1.10) although they passed the stay-apart rule, and the ratio does not follow the
size of the motion**: LIVBP's starts are 6.4 Å apart and its ratio is 1.25, ARF6's are 4.2 Å apart and its ratio is 1.90. What
the stay-apart rule measures (the backbone stays near its own start) and how far apart the tokenizer puts the two states are
different quantities, and passing the first does not imply much of the second. Why LIVBP, whose motion is large but is carried
by 6 to 7 residues of a 344-residue chain (section 6), separates so little is not tested here.

## 4. The verdicts (a) and (c)

V1 compares `latent` with another measure at each P; V2 compares its gain from P = 1 to 10; V2b compares the gains of the
level-0 tokens with those of the raw baselines. `adds` and `loses` need every one of the 36 triples to agree and a mean gap
of at least 0.05; otherwise `reflects`, which means the experiment could not tell, not that the two are equal. A label stands
only if it survives a change of frames (the even choice, fps, the ten-draw P = 1 and at least four of five random sets);
otherwise it is `reflects`, marked unstable. The macro label needs a mean gap of at least 0.05 and **every protein's mean gap
on the same side of zero**, and one vote per protein: with four proteins that is a weaker condition than "every protein is
`adds` on its own".

**The blind macro (ARF6, LIVBP, EF-Tu, PGK), the answer:**

{{macro_blind}}

The same over all five, with AdK, whose gaps were known:

{{macro_all}}

- **(a):** `latent` − `jaccard` and `latent` − `descriptor` in V2 are `reflects` in the macro (the label that survives a change
  of frames) and in each of the four proteins (EF-Tu's gap against `descriptor` is `loses` on the fps and the ten-draw
  choices and `reflects` on the even one, so it is marked unstable); the gaps are negative against `descriptor` in all four
  (−0.060, −0.011, −0.066, −0.033) and straddle zero against `jaccard` (+0.028, −0.010, +0.004, −0.013). `flip` and `codeword` lose to both comparators in the macro on every choice. No
  comparator is at its ceiling (0.95 at P = 1) in any protein. **So ten frames do not give `latent` or the level-0 tokens
  more than `jaccard` and `descriptor` get from them.** This is experiment 05's answer for AdK and ARF6, now with four
  proteins behind it, and it is the answer to the paper's claim that the set encoder is what ten frames are for.
- **(c):** `latent` beats `flip` at P = 10 in V1 in the macro on every frame choice; per protein ARF6, LIVBP and EF-Tu are
  `adds` (PGK `reflects` on the even choice, +0.078, and `adds` on fps, +0.083). That is a difference in a held-out score,
  not a statement about what the tokens are for.
- **V3:** `latent` − `z_pool` is `reflects` in every protein at P = 10.

Per protein, V1, V2 and V2b of the three new ones (and the old ones for scale) are in the appendix.

## 5. (b): the rescue of a low-z hinge, as far as it can be read

Pair-level AUC: the chance that a between-state pair of ensembles has a larger mean shift than a same-state pair, 9 against 6.
1.0 means every between-state pair is above every same-state pair; the margin is the lowest between-state pair mean over the
highest same-state pair mean, minus one. This floor is between replicas that share one starting structure, not between
independent crystals as in experiment 04, so it is easier to clear than experiment 04's.

{{rescue}}

LIVBP and EF-Tu leave nothing to rescue for `latent` (1.0 at one frame), and neither does ARF6. In PGK `latent` is 0.85 at one
frame and 0.98 at ten; `flip` is 0.61 → 0.83 (`not`, and not consistent across frame choices); `jaccard` is rescued and
consistent (0.91 → 1.00, margin +0.079); `descriptor` is partly rescued and not consistent. **That is a partial rescue, by the
even choice, whose label the fps choice would call a rescue, so the rule's own consistency test fails and (b) is "could not
tell" in the strict reading; every choice of ten frames lifts PGK's `latent` above 0.95.** Experiment 05's (b) was about
two proteins that did not stay apart, and this is the first protein in the pool that has something to rescue.

## 6. Localisation and the rigid core

Excess AUC of the per-residue change against the hinge class (≥ 30°) versus the unchanged class (< 10°), the first and last
five residues left out, chance 0.5:

{{loc}}

- **LIVBP is not estimable**: its hinge class is 6 residues after the ends are left out (the rule needs 10), the same
  situation as LAO's. EF-Tu and PGK are estimable (47 and 18 hinge residues).
- `latent` is the best measure in ARF6 (0.88), level with `descriptor` in EF-Tu (0.83 each; the `angle` baseline, which is
  defined from the same angles as the classes, is 0.86), and **below `jaccard` in PGK (0.71 against 0.84)**. `latent` − `flip`
  is +0.11 (ARF6), +0.07 (EF-Tu) and +0.06 (PGK), AdK +0.20. Ten frames do not improve `latent`'s localisation in
  ARF6 (0.89 → 0.88) or EF-Tu (0.84 → 0.83), and raise it in PGK (0.63 → 0.71).

The rigid-core AUC (how well the per-residue change separates strictly rigid residues from the rest, chance 0.5; a value
above 0.5 is the tokenizer reporting change where the backbone does not move) at P = 1 → 10:

{{rigid}}

`latent`'s rises with ten frames in every protein: ARF6 0.53 → 0.65, EF-Tu 0.55 → 0.66, LIVBP 0.54 → 0.57, PGK 0.51 → 0.55
(AdK 0.54 → 0.61), and in each it is at least `jaccard`'s at ten frames.

## 7. Part C: the λ sweep, over the pool

Experiment 06's Part B, run again over every protein that stayed apart, with its procedure and its decision rules
unchanged except that "in both proteins" is read "in every protein of the sweep" (README, Part C). The checkpoints are
experiment 06's own files (the eleven published ones, λ from 0 to 500, and `nosftd`; the `lam10` file is checked against
the pinned `best.pt`, `f2023eb6…61d39b4`). The four contrasts at P = 10 are **Q**, held-out `latent` − held-out `flip`
(as a label); **W**, held-out `z_pool` − held-out `latent` (a label); **F**, the same-state mean of `flip` (the floor);
**G**, `latent`'s held-out gain from P = 1 to P = 10. A contrast **depends on λ** if at least 4 of the 7 checkpoints with
λ ≤ 5 differ from λ = 10 in every protein (a different label for Q and W, a difference of at least 0.05 in the same
direction for F and G), **does not depend on λ** if none of the other ten differs in any protein, and is **mixed**
otherwise. Gate 2, λ = 10 against the scores these frames already have (experiment 05's for AdK and ARF6, this
experiment's for the others): 525 numbers, largest difference 0.0; `jaccard`, `descriptor` and `angle`, which use no
checkpoint weights, are bit-identical under all twelve.

{{lam_verdicts}}

- **Q is mixed, and the reason is two edges.** Q is `adds` at λ = 10 in AdK, ARF6, LIVBP and EF-Tu and `reflects` in PGK,
  and at every checkpoint with λ ≤ 100, and at `nosftd`, every protein keeps its λ = 10 label except PGK at λ = 5
  (`adds`, +0.093 against +0.078, the 0.05 margin and "every triple above zero" being the whole difference). At λ = 500, which
  experiment 06 showed to be a collapsed model, LIVBP's `adds` becomes `reflects` (+0.036). No checkpoint with λ ≤ 5 differs in
  every protein (0 of 7), so the rule's "depends" is far from met; it is "mixed" and not "does not depend" because two
  checkpoints differ in one protein each. **The sign and rough size of `latent` − `flip` do not move with λ over
  0 to 100**: +0.08 to +0.22 at every such checkpoint in AdK, ARF6, LIVBP and EF-Tu, and +0.06 to +0.09 in PGK.
- **W does not depend on λ.** `z_pool` − `latent` is `reflects` in all five proteins at all twelve checkpoints, from −0.051 to
  +0.032; the set encoder does not beat its own mean at any λ. (`nosftd` is lowest, −0.02 to −0.05.)
- **F depends on λ, as in experiment 06.** The `flip` floor at P = 10 falls from 0.46 to 0.58 at λ = 0 through 0.32 to 0.47 at
  λ = 10 to 0.22 to 0.31 at λ = 100 and 0.000 at λ = 500, in all five proteins (Spearman with log λ −0.98 to −0.99). Five of
  the seven low-λ checkpoints differ from λ = 10 by 0.05 or more in the same direction in every protein (λ ≤ 0.5), one
  (λ = 1) in four of five, and λ = 5 in one: at λ = 5 the floors are within 0.05 of λ = 10's in four proteins. **So the 0.32 to
  0.47 floor of section 3 is a property of λ = 10; the authors' other published checkpoints give a floor of 0.4 to 0.6 at λ ≤ 1 and
  0.2 to 0.3 at λ = 100**, with `nosftd` at 0.47 to 0.57.
- **G is mixed.** `latent`'s gain from one to ten frames is +0.06 to +0.16 at every λ up to 100 in all five proteins, and 0.03 to
  0.07 at λ = 500; it differs from λ = 10's by 0.05 or more at λ = 500 (AdK, ARF6, EF-Tu) and at `nosftd` (ARF6 +0.208 against
  +0.118; EF-Tu +0.181 against +0.128), and at none of the seven low-λ checkpoints. The correlations with log λ (−0.88, −0.93,
  −0.90 in AdK, ARF6 and EF-Tu; −0.01 and −0.26 in LIVBP and PGK) are driven by λ = 500.
- **The pinned λ = 10 is at or near the top in absolute terms**: the held-out `latent` at P = 10 is highest at λ = 10 in AdK
  (0.753), ARF6 (0.830), LIVBP (0.655) and EF-Tu (0.785), and in PGK it is 0.615 at λ = 5 against 0.603 at λ = 10. λ = 500 is
  worst everywhere (0.53 to 0.61). A checkpoint that separates the states less well changes a contrast for a reason that is
  not the one being asked about, which is why these are shown.

Q, held-out `latent` − `flip` (label, mean gap):

{{lam_q}}

W, held-out `z_pool` − `latent`:

{{lam_w}}

F, the same-state mean of `flip` at P = 10:

{{lam_f}}

G, `latent`'s held-out gain from P = 1 to P = 10:

{{lam_g}}

The absolute held-out `latent` at P = 10, and how many of the five proteins differ from λ = 10 at each checkpoint (descriptive;
the rule above counts a checkpoint only if it differs in every protein):

{{lam_abs_latent}}

{{lam_differ_count}}

## 8. What this does not show

- **Anything about hinge proteins in general.** The pool is five proteins, chosen from experiment 04's 45 verified movers by
  a geometric rule written beforehand, and then **selected again by what the MD did**: a protein enters only if its two
  simulated states stay apart for 0.2 ns in implicit solvent without their ligands. ArgK, LAO and MBP (twice) did not.
  Whatever the tokenizer does on the five is conditioned on that.
- **That the states would stay apart for longer, or in water**, or that the open-to-closed motion happens: the closed states
  are simulated without the nucleotide and substrate that close them in the crystal.
- **That a built loop is right.** Two of the five (EF-Tu and PGK) have a built loop
  that is simulated and left out of the comparison, and LIVBP, AdK and ARF6 do not. With four proteins the pooled macro
  cannot separate that difference from any other between the proteins.
- **That the numbers are noise-free.** Each protein is six ensembles, one MD draw each; the 36 triples reuse them. A
  per-protein verdict is about those simulations, and a macro of four is about these four proteins.
- **Anything about the paper's other tasks, cross-protein vocabulary or function.**

## 9. How it was checked

- **Reproduction gate.** ARF6 at P = 1 and P = 10, from experiment 05's own runs, with this code: every held-out score,
  same-state and between-state mean and residue-level AUC of all seven measures equal experiment 05's stored scores
  (largest difference 0.0 over 28 numbers at each P; the limit was 1e-6).
- **A trial scoring of LIVBP** was made when it sealed, before the other runs existed, to test the code; the final scoring
  over all stay-apart proteins reproduces it exactly (15,122 numbers, largest difference 0.0). The README records that this
  was done and what was seen.
- **Inputs.** The clean files of EF-Tu, ArgK, PGK and MurD were checked by independent agents with their own parsers (two
  Sonnet agents and one Opus 5.0 agent, which was shown nothing of the others): hashes, content, residue numbers, every
  coordinate against the original chain (0.0000 Å), SEQRES, gaps, geometry. MurD's inputs were prepared and checked and
  its plan was not run.
- **The stay-apart numbers** (C1 and C2) were recomputed by an Opus 5.0 agent with its own Kabsch fit before it saw
  mine, for LIVBP, EF-Tu and ArgK, and by a second for PGK: all six `closer_to_own_start` equal 1.00 and the medians agree to 3e-8 Å (it also explained that the 3.74 Å of the README and the 3.78 Å here are the same quantity over 403 and 393 residues).
- **The platform and project checks**: `python3 tools/check_all.py` was run on 2026-12-25 after all of this experiment's code was in (the platform's every suite, and the project's 10 checks, including the new case for `backbone.load(..., numbers=...)`): all passed (137 s). `--slow` was not run, because no adapter was changed by this experiment.
- **Not checked**: that the built loops are right; that the starts match RCSB (no network; hashes only); the platform's
  verdict C3 by an independent route.

## Appendix: tables

### Residue classes of each start pair

{{classes}}

### V1, per protein

{{v1}}

### V2, the gain from one to ten frames

{{v2}}

### V2b, the gains of the level-0 tokens

{{v2b}}

### Between-state means, pair-level AUC and residue-level AUC

{{floor_between}}

{{pair_auc}}

{{residue_auc}}
