# Ensembits against what the geometry already says: baselines, a strain ablation and a hinge panel

Experiment `03-baselines-and-hinge-panel` of `projects/ensembits-eval`. Model:
Ensembits commit `99ce204`, checkpoint `bioemu_cath_misato_lam10`, CPU, run on
21 December 2026. The tables are generated from `adk-crystal.result.json`,
`adk-md.result.json` and `panel.result.json` in this folder by
`run.py report`; the sentences are written by hand against them. The question,
the definitions, the predictions and the decision rules were written before the
numbers existed (`experiments/03-…/README.md`); what was added afterwards is
marked *post hoc* where it appears. `summary.csv` is the one-row-per-data-set
table; `part1_ablation.csv` is the strain ablation in long form.

**What was checked.**

- *Reproduction.* Before any baseline was scored, the new code reproduced
  experiment 02's held-out latent and decoder scores and its same- and
  between-state flip rates for the crystals and for both MD sets, to 2.2e-16 at
  most, and AdK's global Cα RMSD (7.13 Å). The baselines are scored on exactly
  the triples and the test that experiment 02 used.
- *An independent recomputation.* A separate Opus 5 agent was given only the
  definitions in the README and recomputed 14 of the headline numbers with its
  own code (neighbour sets, Jaccard, the held-out test on the crystals and on
  the MD frames, the residue classes, the RMSDs, the T4L mapping and chain
  distances) before it saw this project's results. Thirteen agreed to the digits compared. One did not: the MD P=10 Jaccard score, because this code summed float32
  neighbour fractions and rounding turned about 220 exact ties of 7,704 into
  decisions. Neighbour counts are now integers; that score moved from 0.780 to
  0.782 and its decided share from 97% to 94%, and no verdict changed. Its
  review also led to table 5, to the "by construction" marks in table 7, to the
  per-reference scores for T4L and to the T4L regrouping, all of which are
  labelled.

## In short

- **By the rule written beforehand, Ensembits' latent beats neither no-network
  baseline in any way that holds up.** Against the raw descriptor loss it is
  *reflects* in all three data sets (per-triple mean difference −0.009, +0.058,
  +0.002; each range crosses zero). Against 16-nearest-neighbour Jaccard it is
  *adds* once, on the crystals (+0.052; worst triple +0.002), and *reflects* on
  MD frames (−0.031 and −0.029). **That one "adds" comes from ties, not from
  seeing more:** where Jaccard commits (71% of crystal cells) it scores 0.94
  against the latent's 0.91; the latent is ahead only on the 29% of cells where
  Jaccard ties and is scored ½, and the raw descriptor is ahead of the latent
  there (0.82 against 0.77). "Reflects" means the per-triple differences did not
  clearly favour either measure, not that they were shown equal.
- **Inside Ensembits the signal is in the continuous latent z, not in what
  follows it.** The level-0 token, its codeword and the decoded set all score
  lower than z (tables 1 and 3), and lower than the no-network baselines in 13
  of 18 per-triple comparisons (table 4; the other 5 are *reflects*, all on MD).
  The quantizer and decoder discard separation that z had.
- **The crystal score of 0.87 is not carried by the hinge.** Without the 28
  hinge residues it is 0.87; on those 28 alone it is 0.86. The 28 *strictly
  rigid* residues (same 16 neighbours in every cross-state chain pair, no turn
  of 30° or more) still separate the two crystals: latent 0.78, lowest triple
  0.64; raw descriptor 0.85, lowest triple 0.79. The latent keeps less of the
  rigid-core signal than the descriptor does. Two chains of one crystal cannot
  tell *the state* from *the crystal form* (4AKE and 1AKE are separate
  crystals, refined separately at 2.2 and 2.0 Å), so this is evidence that the
  difference is subtle and spread out, not that it is the state.
- **Token flips locate change worse than z or the raw descriptor do.** Across
  the five proteins where it can be estimated, z moves more at residues whose
  neighbourhood or backbone turned than at rigid ones (AUC 0.69–0.76; mean
  shift ×1.4–1.8), about as the raw descriptor does (0.68–0.76). Token flips
  are enriched less (0.52–0.65), and for the designed hinge hardly at all (0.52).
  Ties cap a discrete measure's AUC, so part of that gap is resolution.
- **Two panel rows are not the clean two states their labels suggest.** The four
  150L chains of T4 lysozyme are not one state: B, C and D are within 0.7 Å of
  each other and A is 1.8–2.2 Å from them and 1.1 Å from 148L. Regrouped that
  way (*post hoc*), the latent separates the two groups modestly (0.65; all 18
  triples above 0.5). The 25 apo calmodulin NMR models differ from each other
  by up to 11.8 Å and are NMR set against X-ray.
- **The designed hinge pair is at the size of a floor measured on other
  proteins.** Token flips 0.34 (AdK crystal copies 0.31, T4L chains 0.35),
  mean latent shift 1.88 (1.95 and 2.45). That is a cross-protein hint, not a
  measurement: the pair has no copies, so it has no floor of its own.

## Part 1: baselines on adenylate kinase

AdK 4AKE (open) and 1AKE (closed), chains A and B of each as four crystal
copies (P=1; 8 triples), and the 0.2 ns MD of `run_0118_4ake_sample` and
`run_0119_1ake_sample` (3 replicas per state, chain A, a frame every 2 ps; 6
ensembles, 36 triples) at one frame and at ten evenly spaced frames.

**Table 1: the held-out test** (chance 0.5; a tie counts ½; `decided` is the
share of residue decisions that were not ties, so a measure that ties a lot is
scored near ½ for not committing, which is a different failure from being wrong).

{{baselines_held_out}}

**Table 2: same-state against between-state**, mean per residue. The ratio
depends on where a measure's zero is (the raw loss is 5.6 even between two
crystal copies), so measures are compared by AUC and by table 1, not by ratio.
Level-0 codeword distance is 0 wherever the token did not flip.

{{baselines_ratios}}

**Table 3: the rule for "adds / reflects / loses", on the per-triple paired
difference of latent z and another measure.** *adds* if the difference is above
0 in every triple and its mean is at least 0.05; *loses* if below 0 in every
triple and the mean is at most −0.05; *reflects* otherwise. The strictness of
"every triple" differs between data sets: 8 crystal triples on 4 chains, 36 MD
triples on 6 ensembles.

{{verdicts}}

**Table 4 (*post hoc*): the same rule for the quantized outputs against the
no-network baselines.** The rules written beforehand compare only the latent;
this was added after table 1 was seen, to give per-triple differences to the
sentence "the quantizer and decoder lose signal".

{{quantized_vs_raw}}

**Table 5 (*post hoc, added after review*): where Jaccard commits and where it
ties.** Each score is over the (triple, residue) cells in that group. On the
tied cells Jaccard's score is ½ by definition.

{{jaccard_split}}

What this says, and does not:

- Raw descriptor loss, with no network, separates the states as well as the
  latent in every data set. The encoder has not made something that the
  descriptor, which is the encoder's input, lacked, for this question.
- Jaccard, the simplest measure here, is more often right than the latent on
  the cells where it commits, in all three data sets (0.94 against 0.91 on
  crystals, 0.73 against 0.66 and 0.80 against 0.76 on MD at one and ten
  frames); it commits on 71%, 67% and 94% of cells. The latent's edge over it
  on crystals is on cells where Jaccard has nothing to say.
- At one noisy MD frame the latent is nominally ahead of the raw descriptor
  (0.62 against 0.56; AUC 0.60 against 0.55). That is the one place a denoising
  effect would show. It does not clear the rule: the per-triple difference runs
  from −0.047 to +0.145, and Jaccard is ahead of both (0.65).
- Ten frames help every measure, and help the no-network ones as much as or
  more than the latent (P=1 to P=10: latent +0.13, Jaccard +0.13, raw
  descriptor +0.19). The encoder's design for pooling a set of frames does not
  show as an advantage here.
- These are one protein, one pair of states, six ensembles reused across
  triples, and 0.2 ns of implicit-solvent MD from one start per state. The
  ranges across triples are ranges, not confidence intervals.

## Part 1: the strain ablation (crystals)

Classes, made from the structures alone (never from Ensembits): **hinge** is a
median max(|Δφ|,|Δψ|) of at least 30° over the four cross-state chain pairs
(28 residues); **NN-changed** is a different 16-neighbour set in more than half
of those pairs (157); **NN-stable** is identical in all of them (30); the other
27 are mixed; **strictly rigid** is stable and not hinge (28). Two chains of
one state differ in φ/ψ by 30° or more at 7% (open) and 3% (closed) of
residues, and their 16-neighbour sets differ at 32% and 34% of residues, so 30°
sits at the edge of the same-state spread and "NN-changed" includes residues
whose 16th neighbour merely swapped. That is why the rigid class is the strict
one.

**Two things the classes do to the comparison.** The classes come from the same
four chains the held-out test scores, so every "only" row is selected on the
cross-state difference, for every measure alike. And on NN-stable residues the
neighbour set is identical to the other state by definition, so Jaccard is
exactly 0 there and cannot separate anything: its rows below are marked, and
its "adds" verdicts on those rows are guaranteed by the definition, not found.
On "NN-changed only" the selection favours Jaccard instead.

**Table 6: the held-out score on subsets of residues**, with what random
subsets of the same size give for the latent (200 draws, 2.5th to 97.5th
percentile).

{{ablation}}

**Table 7: latent z against the no-network measures on the same subsets.**

{{ablation_paired}}

**Table 8: the hinge threshold.**

{{sensitivity}}

**Table 9: the same masks (from the crystals) on the MD frames.**

{{ablation_md}}

- The hinge does not carry the score: dropping it changes nothing, and it does
  not carry it alone either.
- The **rigid cores leak**, by the rule written beforehand: the strictly rigid
  score is above 0.5 in every one of the 8 triples (latent lowest 0.64, raw
  descriptor lowest 0.79). Where the geometry is the same by neighbours and turns,
  the two crystals still differ measurably: same-state raw-descriptor loss 5.4,
  between-state 7.3. The comparison that is not circular is latent against raw
  descriptor, and there the latent is lower on the strictly rigid residues
  (−0.07 on average) but not in every triple.
- The latent keeps less of it than a random subset would (0.78 against 0.79–0.92
  for 28 residues; 0.73 against 0.83–0.91 for 54). The raw descriptor is inside
  its range for 28 residues and just below it for 54.
- What the leak is cannot be told from these data: refinement and resolution of
  two separate crystals, lattice packing, and ligand-induced strain all differ
  between 4AKE and 1AKE, and so does the state. The threshold does not matter to
  this (20°, 30°, 45° give 0.77, 0.78, 0.78).
- In MD with these masks the rigid residues sit at chance for one frame (0.52)
  and at 0.69 for ten. All replicas start from the crystal of their state, so a
  signal that survives in them can be memory of the start and not the state.

## Part 2: the hinge panel

Crystal and NMR structures, one frame per structure (P=1). Residues are paired
by residue number across every structure of both states; what was left out is in
the mapping table. Where a state has two or more structures they give the
same-state floor, and the held-out test is run (**one-sided** when only one state
has copies: the references come from that state alone). Where neither has,
there is no floor and no held-out test, and the comparison is the enrichment of
each measure at hinge-or-NN-changed residues against strictly rigid ones.
**Jaccard's enrichment is ≈1 by construction** (the class is defined by it) and
is left out of the table; the raw descriptor's is partly so (the descriptor
contains φ/ψ and the neighbour frames) and is shown, to be read with that in
mind.

**Table 10: the comparison across proteins** (between = the two states; same =
copies of one state; "—" where there are none).

{{panel}}

**Table 11: what was read and what was left out.**

{{panel_mapping}}

Caveats, by protein:

- **AdK.** Chains A and B of a file share a lattice and a ligand state, so
  copies cannot separate state from crystal form. Ap5A (1AKE) is not part of the
  backbone given to the tokenizer.
- **MBP, LAO.** One chain per state: no floor, no held-out test. In 1LST the
  bound lysine is a HETATM residue called LYS (residue 240). The project's
  earlier mdtraj-based loader counts a residue by its name, so it treats the
  ligand as protein: on this file it refuses ("2 protein chains called 'A'"), and
  on a file with no TER record between ligand and chain it would add the lysine
  to the chain without a word (a check builds that case). The panel is read with
  the strict reader (`backbone.read_pdb`, ATOM records only), which leaves the
  lysine out and says so; a check holds the two readers equal where they should
  agree.
- **Calmodulin.** 1CFC is a solution-NMR ensemble of 25 models, 1CLL an X-ray
  structure with four Ca²⁺ and ethanol (not in the backbone); the method and the
  state are confounded, and NMR models are restrained, not measured, coordinates.
  The apo models differ from each other by 0.9–11.8 Å in global Cα RMSD (the
  inter-lobe orientation of apo calmodulin is poorly defined) and from 1CLL by
  6.5–14.0 Å. 141 of 144 residues have a different neighbour set in more than
  half of the 25 model-to-X-ray pairs, so only one residue is strictly rigid and
  the enrichment cannot be estimated. The held-out score (0.95) is one-sided, over
  25 reference models sharing one "other" structure, and its 600 triples are not
  independent. Only residues 4–147 are in both files.
- **T4 lysozyme.** As labelled (150L's four chains against 148L chain E), the
  held-out score is 0.58 and its triples run from 0.36 to 0.69, and
  between-state flips (0.40) are 1.16 times the within-150L rate (0.35). The
  reason is in the per-reference scores: with 150L chain A as the reference the
  latent scores 0.41, and with chains B, C or D 0.63–0.64. Chain A is 1.10 Å
  from 148L chain E but 1.8–2.2 Å from its own crystal mates, which are 0.4–0.7 Å
  from each other. So "150L open, 148L closed" is not a two-state pair; the
  structures fall into {B, C, D} and {A, E}. The *post hoc* row regroups them so
  (3 against 2 copies, 18 triples, two-sided): latent 0.65, all triples above
  0.5; the grouping was chosen from these structures' own RMSDs, which favours
  measures that read global geometry. 148L differs from 150L by four
  substitutions (I6M, T26E, C54T, C97A) and carries a covalently bound
  substrate fragment (not in the backbone); residue 163 of chain E has no
  backbone and chain A of 150L has two extra C-terminal residues, so 1–162 are
  compared.
- **Designed hinge.** The "apo" is a re-sequenced design and the "holo" a
  predicted structure with a Zn²⁺ (not in the backbone); the sequences differ at
  62 of 146 residues, and neither is experimental, so apo against holo is
  confounded with redesign and with prediction. No copies: no floor, no
  held-out test. Hinge class: 4 residues; NN-changed: 57; rigid: 88.

## Where Ensembits adds, reflects or loses

Using the rules above, on this protein and these data:

- **Adds** over a no-network baseline: nothing that survives. The one formal
  "adds" (latent over Jaccard on crystals, +0.05) is the scoring of ties; the
  rows in the ablation where Jaccard is beaten are beaten by definition.
- **Reflects**: the raw descriptor, everywhere: held-out score, enrichment at
  hinge/NN-changed residues (similar in three of the five estimable proteins;
  more in AdK, less in the designed pair), and the way ten frames help. The
  latent follows the neighbourhood and turn changes that the descriptor, its
  input, is made of. Jaccard too, where it commits.
- **Loses** signal: from z to the quantized outputs (token, codeword, decoded
  set), and from the raw measures to those outputs in 13 of 18 comparisons.
  On residues where neighbours and turns did not change, the latent is also
  lower than the raw descriptor on average (−0.07 on the strictly rigid ones),
  though not in every triple.
- **For designed hinges, practically:** read z, not the level-0 token, to say
  *where* something changed; and quote a same-state floor measured on that
  design, because the floors seen here (AdK copies 0.31 token flips, T4L chains
  0.35, MD 0.47–0.62) are as large as the designed pair's apo-to-holo change (0.34).

## Predictions, scored

Written before anything ran (`README.md`).

| prediction | outcome |
|---|---|
| at P=1 on crystals the raw descriptor loss separates at least as well as the latent | **held**: 0.875 against 0.866, difference −0.009 (*reflects*) |
| Jaccard is mostly ties on the crystals and scores near 0.5 with a low decided share | **wrong**: 0.815, 71% decided, right on 94% of those |
| on the strictly rigid residues the latent score falls but stays above 0.5 | **held**: 0.78, above 0.5 in all 8 triples |
| at P=10 the latent might add over the raw measures, because it pools frames | **not supported**: 0.753 against 0.751 (descriptor) and 0.782 (Jaccard) |

## Not done, and limits

- **No MD for the panel.** The task allowed short replicas only under about 15
  minutes. Scaling the measured AdK wall times (18.5 and 22.5 minutes for 214
  residues, 3 × 0.2 ns) by residue count gives roughly 13–15 minutes per state for
  146 or 144 residues and 21–39 for LAO and MBP; these are estimates, not
  measurements. The only two that could fit, the designed pair and calmodulin,
  each hold an ion (Zn²⁺, Ca²⁺) that `openmm.sample` drops unless `keep_hetero`
  is set, which needs force-field templates and has not been tried for Zn here;
  a simulation of the "holo" without its zinc would not be holo. The designed
  pair belongs in its own experiment, with its own floor.
- **P=1 only for the panel**, and one pair of states per protein.
- **The class thresholds sit near the noise.** The 30° hinge threshold is about
  the same-state 95th percentile in AdK; the 16-neighbour set differs between
  copies of one state at 32–34% of residues in AdK and 52% in T4L and
  calmodulin, so "NN-changed" is noisy, most of all for the proteins whose
  copies are not alike.
- **Ties favour the continuous measures.** Counting a tie as ½ penalises the
  discrete ones (Jaccard at P=1, flip, codeword) and caps their enrichment
  AUCs; table 5 separates the two effects for Jaccard.
- **The classes use the same geometry the descriptor is made of**, so the
  descriptor and Jaccard are favoured wherever enrichment is read.
- **Cα RMSD is one global fit** and says little about where a hinge is.
- The raw descriptor loss was measured to be symmetric in the reference and the
  target (no difference at P=1, at most 2e-6 at P=10), so the order of a pair
  does not matter.

## Reproduce

```sh
cd projects/ensembits-eval
# structures: public PDB ids into data/03-hinge-panel/ (git-ignored); the AdK and designed pair are in data/inputs/
../../.venvs/ensembits-eval/bin/python -I experiments/03-baselines-and-hinge-panel/run.py adk --open-run run_0118_4ake_sample --closed-run run_0119_1ake_sample
../../.venvs/ensembits-eval/bin/python -I experiments/03-baselines-and-hinge-panel/run.py panel
../../.venvs/ensembits-eval/bin/python -I experiments/03-baselines-and-hinge-panel/run.py report
```

The two MD results cite `run_0118_4ake_sample` (spec `71b4bb8f…`) and
`run_0119_1ake_sample` (spec `8ad6d523…`), code revision `4a25171+dirty`.
