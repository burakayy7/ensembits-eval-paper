# ensembits-eval

**The question.** [Ensembits](https://arxiv.org/abs/2605.13789) (Shi and Oliver,
NeurIPS 2026) turns a set of backbone frames of one protein into one discrete
token per residue, meant to summarise how that residue moves across the frames.
It was trained on ensembles from two benchmark MD sets. What happens when it is
given ensembles made *here*, by this platform, from a protein somebody cares
about? Does the token say something stable about the protein, or about the run?

**What would count as an answer.** Written down before there is much to look at,
so it cannot be chosen afterwards.

- *Stable under resampling.* Tokens from independent replicas of the same protein
  under the same conditions agree with each other by clearly more than chance
  (`compare.chance`: what matching at random would give, not 1/2048). If they
  agree no better than chance, the token at this sampling length is noise.
- *Sensitive to a real difference.* Tokens from two conditions known to differ
  (a protein with and without its ion, a closed and an open state) differ by
  more than replicas of one condition do, with at least three replicas each. With
  three against three the repository's own `compare` can separate and can never
  reach p below 0.10, and this project says so rather than quoting a p-value.
- *Robust to the choices that are ours.* Which frames, how many, how long, which
  solvent model. A token that changes when only the choice of frames changes is a
  statement about the choice. Ensembits was trained on at most ten frames per
  ensemble, so a result outside that range says so.
- *Not an answer:* any one run, one replica, or a protein that does not move.

**What this project does not do.** It does not retrain or modify Ensembits, does
not reproduce the paper's RMSF, EC, GO or binding results, and does not decide
whether the tokens are *useful*. It asks whether they are *stable and
sensitive* on frames from this platform.

## How it works

```
platform                          this project
python3 -m assay run plans/…  →   assay.ensembles.load(run)      sealed frames, with provenance
openmm.sample (OpenMM, MD)        backbone.py                    N, CA, C of every residue, in Å
                                  choose_frames, fps_frames      which P frames: even, first, random, or the authors' farthest-point rule
                                  tokenizer.py                   the authors' own inference script: tokens
                                  model.py                       the same model, opened: encoder, codebooks, decoder
                                  compare.py                     agreement, and the chance level
                                  calibrate.py                   the same-state noise floor, the held-out own-vs-other test, jitter, neighbour change
                                  baselines.py                   the same test with no network: 16-neighbour Jaccard, raw descriptor loss; and the level-0 codeword distance
                                  pairs.py                       two states as structures: phi/psi turns, neighbour-set change, residue classes, enrichment
                                  backbone.read_pdb              a crystal or NMR file read strictly (ATOM records only), with residue numbers and a mapping between files
                                  domains.py                     a documented stand-in for DynDom: domain rotation, closure or twist, bending residues, between two conformations
                                  hingebench.py                  two chains aligned by sequence into a pair, per-protein summaries, bootstrap AUCs and the adds/reflects/loses rule
                                  benchmark.py                   the floors, separation, localization and type breakdown of a benchmark of pairs (experiment 04)
                                  multiframe.py                  one to ten frames per ensemble: the seven per-residue measures, the 36 held-out triples, floors, localization, the rigid-core leak, the stay-apart check, the decision rules (experiment 05)
                                  sweep.py                       from the scores of experiment 05 to its verdicts: the label that survives a change of frames, the blind macro, rescue, CSV rows
                                  model.Tokenizer(checkpoint=…)  another same-architecture checkpoint, loaded only if best.pt's SHA-256 is the one given (experiment 06's λ sweep)
                                  baselines.neighbour_sets(include_self, neighbours)   the neighbour lists with or without the residue itself (experiment 06's slot-0 test)
```

The tokenizer is the authors' code at commit `99ce204`, cloned into `vendor/`
(git-ignored), with their reported checkpoint (`bioemu_cath_misato_lam10`).
`ensembits_eval/vendor.py` pins the commit and the SHA-256 of `best.pt`, and
refuses anything else. There are two ways in, and a check holds them equal:
`tokenizer.py` runs their inference script in a process of its own (tokens only,
which is all the script writes), and `model.py` loads the same checkpoint with
their own `load_model` and reaches the rest of the model (below). What was read
of the script on 2026-12-19: it takes
`(P, L, 3, 3)` N/CA/C coordinates in Å or a multi-model PDB, treats the P frames
as a set, needs `L ≥ 16`, and writes `tokens_L0` (one of 2048 codes per residue)
and three residual levels. Its input handling is in
`vendor/Ensembits/inference/quantize_ensemble.py`.

Two facts read from the code (`ensembits/descriptor.py`,
`downstream/analyses/token_exemplars_lib.py`), not from the paper. The
256-number input descriptor of a frame is built from each residue's local frame
relative to its 16 nearest neighbours' frames (the list begins with the residue
itself, so fifteen others), plus dihedrals, so it does not change under
rotation or translation: frames from this platform need no alignment or
centring, whatever `imaging` says in the manifest. And the authors' training
ensembles were not evenly spaced: `data_prep/build_misato_real_bb.py` picks ten
frames by farthest-point sampling on CA RMSD after superposition, starting from
frame 0 (`--fps kabsch`, the default since 2026-10-15, and the rule the paper's
appendix is cited for in `kabsch_fps.py`, for both training sets). That is
`backbone.fps_frames`. The `even`, `first` and `random` schemes are this
project's own and are there to ask whether the choice matters; experiment 01
used `even`, which an earlier version of this file wrongly called the authors'
rule (that was the exemplar-drawing code, not the training data).

## Using the whole tokenizer

```python
from ensembits_eval import model

tok = model.Tokenizer()              # CPU; loads in about 0.2 s
enc = tok.encode(coords)             # coords: (P, L, 3, 3) N/CA/C in Å, L >= 16
enc.tokens                           # (L, 3)   one code per level: 2048, 128, 128
enc.z                                # (L, 128) the encoder's latent, before quantization
enc.q                                # (L, 128) the three codes summed: the decoder's input
enc.d_z, enc.error                   # distance to the primary code; error left after each level
tok.codebooks                        # three arrays: (2048, 128), (128, 128), (128, 128)
tok.decode(enc.tokens, levels=3)     # (L, 10, 256) descriptors, from tokens alone (levels=1: primary only)
tok.reconstruction_loss(tok.decode(enc.tokens), tok.descriptors(coords).transpose(1, 0, 2))   # (L,)
model.unpack(descriptors)            # a descriptor as rotation, translation, CA-CA distance, dihedrals
```

`tok.quantize(z)` and `tok.decode_latent(q)` take any vectors, not only the
encoder's, to probe the codebooks and the decoder directly. `tok.describe()` is
what a result says about the model it ran. Frames are a set: their order does
not matter, and the descriptor does not change under rotation or translation.

What to know before reading a number from it:

- **The decoder always returns ten descriptors per residue**, however many frames
  went in, and it returns a *set*: which output is which frame is a matching
  problem, so compare with `reconstruction_loss` (the paper's FAPE and dihedral
  loss with Hungarian matching), never output slot by slot.
- **It is a coarse reconstruction.** On crambin's MD frames the loss is about
  7.0 (ten frames, all three codes), against a validation loss of 7.23 recorded
  in the checkpoint's `config.json`, so about what the model does on its own
  data. Its set is closer to a residue's own frames than to another residue's
  for 98 to 100% of residues at P = 1, 2, 5 and 10 (8.7 to 8.8 for another
  residue's), so it carries residue-specific information, and it does not
  reproduce a descriptor closely: a decoded self-slot is at 3.3 Å from itself
  where the real one is 0. A decoded set is evidence about what the code keeps,
  not a structure. Measured 2026-12-20 on crambin and re-measured 2026-12-22
  from `data/01-smoke-crambin/`, by the same loss: the decoder's own-residue
  score is 7.0, a constant average descriptor scores 8.3, the decoder's set for
  a different residue 8.8 at P = 10 (8.7 at P = 1), and two real ten-frame
  ensembles of the same protein, from independent replicas, 5.9 -- so the
  decoder sits about halfway between guessing and two real runs of the same
  thing. (Until 2026-12-22 the 5.9 was described here as two real frames of one
  residue 50 ps apart. It is not: no pair of single frames scores near it, the
  closest of the 100 cross-replica pairs being 6.3. Exact values 7.01, 8.28,
  8.80, 5.91.) At P = 1 its nearest-neighbour distance is off by 1.1 Å, the 15
  neighbours' by 3.5 Å on average (they average 7.4 Å away), and a residue's
  own phi by 13° at the median. The authors' own `decode` and `decode_all` give
  the same output, so this is the model and not this module.
  **A decoded set could not tell the two hinge files apart.** Over the 146
  residues of `data/inputs/` apo and holo, their descriptors differ by 4.7 at the
  median (37 residues above the decoder's own 6.75), less than two crambin frames
  of one state differ. Decoding an apo-only, a holo-only and a 5-and-5 ensemble
  of those descriptors (copies, not MD), the nearest decoded slot was as close to
  the wrong state as to the right one (5.56 against 5.68, 5.50 against 5.71, and
  5.56 and 5.51 for the mixture). The encoder side did register it: the
  primary token differs at 49 of 146 residues between the apo-only and
  holo-only ensembles, and the mixture's latent is 1.2 from each while they are
  1.9 apart. One pair, a scratch script, no noise floor: a calibration of
  whether Test 3 can be decided on this hinge, and it says not yet.
- **P above ten is outside training.** It runs. On one protein, 30 frames against
  10 changed 13% of the primary tokens.
- **Devices.** CPU is the default because every result was made on it. MPS
  (the M4's GPU) gave identical tokens and latents within 2e-5 on both 146-residue
  hinge files; a latent that sits between two codes could fall the other way on a
  different device, so compare tokens across devices before mixing them.
- **Not the training objective's own data.** The authors' training corpora
  (BioEmu-CATH, MISATO, mdCATH) are not here; nothing in `model.py` needs them,
  and per-token statistics from them (the paper's motion amplitudes by token) are
  not available.

Measured on an Apple M4 with torch 2.16.0, 2026-12-20, CPU, on the 146-residue
hinge structures: model load 0.2 s; 296 MB of memory after loading and 348 MB at
the peak; encoding ten frames about 18 ms, one frame about 17 ms; decoding about
1 ms. A 600-residue chain of ten frames takes 0.10 s and 430 MB (copies of
crambin tiled together, so a timing and not a protein). The model is 3.89
million parameters, 3.59 million in the network and 0.29 million in the
codebooks, a 16 MB file. It runs on a laptop at a speed that is not what limits
an experiment; the molecular dynamics is.

What the project's own checks have shown (`checks/check_model.py` and
`check_tokenizer.py`, on crambin's backbone with noise): tokens made by
`model.py` are exactly the tokens the authors' script makes; the quantized
vector is the sum of the three codes and the primary code is the nearest one;
decoding matches the authors' own `decode` and `decode_all`; the descriptor's
translations are the nearest CA-CA distances, closest first, and the descriptor
does not change under a rotation and shift; the same input gives the same tokens,
reversing the frame order does not change them, one frame is a legal ensemble;
and ten residues, a NaN, a token outside its codebook and a checkpoint that is
not the pinned one are each refused with a sentence.

What has **not** been checked, and comes from a summary of the paper and not its
text: the training conditions (300 K for the BioEmu-CATH ensembles, ten
nanoseconds in explicit water with 100 saved frames for MISATO, five replicas at
320 K for the mdCATH evaluation). Matching ours to those is work for a later
experiment, and until it is done every result here is about
*these* frames and not about "multi-conformation proteins".

## Environment

```sh
python3.11 -m venv .venvs/ensembits-eval
.venvs/ensembits-eval/bin/pip install -r projects/ensembits-eval/env/requirements.txt
.venvs/ensembits-eval/bin/python -c "from ensembits_eval import vendor; vendor.ensure()"   # 37 MB, pinned
python3 tools/check_all.py --project ensembits-eval
```

Only numpy, mdtraj, torch and scipy are needed. Ensembits' own `requirements.txt`
lists more (esm, mini3di, biopython...) for the baselines and the training code,
none of which this project runs: the encoder, the codebooks and the decoder do not
need them. CPU is the default; MPS works and is described above.

## Experiments

| | | |
|---|---|---|
| `01-smoke-crambin` | does the pipeline run end to end | **ran, 19 December 2026**: yes. Two crambin replicas get the same token at 32 of 46 residues from ten frames each (35 in an earlier run of the same plan) and 27 from one, against about 1 in 60 by chance. It says nothing about dynamics, because crambin barely moves, and the two runs differing by three residues is the noise to beat. `results/01-smoke-crambin/result.json` |
| `02-adenylate-kinase-calibration` | a noise floor from same-state frames, and a larger known motion (adenylate kinase, 4AKE open against 1AKE closed), to see whether the encoder and decoder separate states when the motion is big | **crystal half ran, 21 December 2026**: two crystal copies of one state flip 31% of level-0 tokens, two different states 63%; the encoder puts a held-out frame nearer its own state than the other in 0.87 of residues (chance 0.5), the decoder in 0.65. The tokens follow how many of a residue's neighbours change better than how far it moved. **MD half ran, 21 December 2026** (3 replicas × 0.2 ns per state, chain A, `plans/adk.toml`): the closed replicas stayed closed, but the floor rose. Two replicas of one state flip 0.47 of tokens from ten frames each (0.62 from one frame), two states 0.64; the encoder still puts a held-out set nearer its own state in 0.75 of residues (lowest triple 0.66), the decoder in 0.61 (lowest triple 0.44, so it does not clear the criterion set beforehand). `results/02-adenylate-kinase-calibration/` |
| `03-baselines-and-hinge-panel` | the held-out test of 02 repeated with two measures that use no network (16-neighbour Jaccard, raw descriptor loss), a strain ablation of the 0.87 crystal score, and a panel of five more state pairs (MBP, LAO, calmodulin, T4 lysozyme, the designed hinge) | **ran, 21 December 2026**: it reproduces 02's numbers to 1e-16 first. On AdK the encoder's latent is no better than the raw descriptor loss in any data set (per-triple difference −0.009 on crystals, +0.058 and +0.002 on MD at one and ten frames, every range crossing zero) and is ahead of 16-neighbour Jaccard only on crystals (+0.052; −0.03 on MD); the token, its codeword and the decoded set all score below the latent. The 28 strictly rigid residues still separate the two crystals (latent 0.78, raw descriptor 0.85), so the 0.87 is not a hinge effect, but two chains of one crystal cannot tell state from crystal form. In the panel the T4L and calmodulin rows are not clean two-state pairs (the 'same-state' copies span the motion). No MD was run for the panel. `results/03-baselines-and-hinge-panel/report.md` |
| `04-single-chain-hinge-benchmark` | a one-frame (P = 1) benchmark: 45 single-chain open/closed pairs (32 X-ray, 13 cryo-EM, one per protein family) against 47 same-state controls from two separate entries of one protein (35 X-ray, 12 cryo-EM), on the latent shift, the token flip, the codeword shift, a 16-neighbour Jaccard and the raw descriptor | **ran, 22 December 2026** (CPU, 92 pairs, about 30 s; manifest frozen before scoring, and again after an alignment fault was corrected). The P = 1 floor between separate entries is large (X-ray median z 1.67, flip 26%; cryo-EM 2.50, 48%). Movers separate from controls (X-ray AUC of z 0.92, cryo-EM 0.94) but Jaccard separates them better (0.98, 0.98) and the raw descriptor equally (0.91, 0.89); the size of the shift follows how many residues changed neighbourhood (ρ +0.97) and the resolution, not the rotation angle (ρ +0.15 pooled). Within a protein z points at changed-torsion residues better than the token flip (AUC 0.85 against 0.65) and no better than the descriptor. Caveats in the report: the localization comparison is partly built in, movers are of worse resolution than controls, cryo-EM is confounded with membrane proteins. See `results/04-single-chain-hinge-benchmark/report.md` |
| `05-multiframe-hinge-benchmark` | one, five and ten frames per ensemble on molecular dynamics of both states of four soluble single-chain movers (AdK reused; LAO, MBP and ARF6 simulated for this, 3 replicas of 0.2 ns per state, the settings of experiment 02): does the set encoder gain more from ten frames than the no-network baselines or than averaging its own one-frame outputs, and is a low-z hinge rescued above its MD floor | **ran 2026-12-23** (README frozen by hash before any new frame was opened; an independent design review led to the changes the README lists, made before any new frame was scored). **Two of four proteins stayed two states** (AdK, ARF6); LAO and MBP are `incomplete — did not stay apart`, shown and not pooled, so the brief's (a), (b), (c) are "could not tell" by the pre-registered rule. In the two that stayed apart, ten frames lift every measure's held-out score: `latent` +0.133 and +0.118, `jaccard` +0.131 and +0.090, `descriptor` +0.189 and +0.178, `flip` +0.045 and +0.048; the `flip` same-state floor is still 0.47 and 0.39 at ten frames. See `results/05-multiframe-hinge-benchmark/report.md` |
| `06-paper-closure` | closing the evaluation for a paper: does the pooled-latent and flip-floor picture depend on the tokenizer's SFTD weight λ (the authors' other published checkpoints, AdK and ARF6 at 1, 5, 10 frames and ten of Experiment 04's pairs); does leaving the residue's own slot out of the neighbour lists change the Jaccard baseline or the rigid classes; an independent recomputation of the neural outputs; tables and figures for Experiments 02-06; and, if cheap enough, more stay-apart movers for P = 10 | **ran, 2026-12-23, on CPU; Part A (new movers) not done.** The authors' archive has twelve λ checkpoints (λ = 10 is byte-identical to the pinned one; λ = 0.1 is `e0`; no 192-D one). In AdK and ARF6 at P = 10 the latent-minus-flip gap does not depend on λ (`adds` at every checkpoint), the z_pool-minus-latent gap does not either (`reflects` at every checkpoint, |difference| ≤ 0.032 for the eleven λ), and the flip same-state floor **does**: it falls from 0.58 and 0.49 at λ = 0 to 0.47 and 0.39 at λ = 10 and 0.29 and 0.31 at λ = 100 (λ = 500 collapses to one token). The independent recomputation of LAO, MBP and ARF6 agrees to 6.9e-7. Leaving slot 0 out changes nothing under the pre-registered reading (15 others); under a post hoc reading (16 others) no label changes but the rigid classes do (AdK 39 → 25, ARF6 22 → 30). P = 10 still rests on two proteins; no public multi-frame MD gives a usable open/closed pair outside the training data, and the screening for new movers was not completed. `results/06-paper-closure/paper_tables.md` |
| `07-liganded-hinges` | experiment 05's MBP again, with the maltose that 1ANF holds kept in the closed state (GLYCAM from OpenMM's own files; both states simulated afresh, one shot, fresh seeds), under 05's stay-apart rules and questions unchanged; LAO is not run (its failure was its apo open state, and lysine has no template) | **ran 2026-12-24** (README frozen by hash before any new frame was opened). **MBP with its maltose did not stay apart: `incomplete — did not stay apart`**, so nothing was scored and P = 10 stays on AdK and ARF6. Platform verdict `pass` for both runs; C2 now holds (2.76 Å between against 1.61 Å within); C1 fails in one of six replicas (open copies 0.99, 1.00, 1.00 of frames closer to their own start; closed 1.00, 1.00 and 0.52, against 0.11, 0.53, 0.89 without the maltose, which at three replicas is not distinguishable from chance). Maltose stayed near its site. Recomputed independently by a second agent. LAO not run (its failure was its apo open state, and lysine has no template) |
| `08-more-movers` | experiments 05 and 06 rest on two proteins; this adds the four proteins that pass a written selection rule from experiment 04's verified list (LIVBP; EF-Tu, ArgK and PGK, which have an unresolved gap built from SEQRES and left out of the frames), simulated as experiment 05's were, scores the ones that stay apart, and re-runs experiment 06's λ sweep on the larger pool | **ran 2026-12-25** (README frozen by hash before any new frame was opened; 5.6 hours of GPU). **LIVBP, EF-Tu and PGK stayed apart, ArgK did not; MurD, held for the case of fewer than three, was not run.** The pool is five proteins and the blind macro four; `results/08-more-movers/report.md` |
| `09-arxiv-closure` | the last pass before the paper: (1) the three levels of the quantizer scored at each depth (does L0+L1+L2 close the `latent − token` gap? how far does a same-state level-0 flip go?), (2) the same 92 pairs through three other public structure tokenizers (DPLM-2, AminoAseed, ESM3), (3) an explicit-solvent floor from ATLAS, (4) Holm-Bonferroni over the headline contrasts, an overlap split, a motion split, a chain-gap note, an independent recomputation, and the tables rebuilt for experiments 01-09. No new MD | **ran 2026-12-25** (README frozen by hash before any depth-2/3 score, other-tokenizer token or p-value; adapters frozen by a second hash). **Part 3 was not done: the ATLAS host's `robots.txt` disallows the agent that was to fetch it, and no other route was tried.** Experiments 04's and 05/08's scores were reproduced to 0.0 first. `results/09-arxiv-closure/report.md` |
| `10-atlas-pgk-pilot` | one ATLAS chain, `2wzb_A` (the closed state of experiment 08's PGK pair), as a matched pilot for experiment 09's Part 3: is the same-state noise floor of the closed state different in three 100 ns explicit-solvent replicas than in experiment 08's 0.2 ns implicit-solvent ones? One chain, outside Part 3's rule (416 residues against a limit of 350) | **ran 2026-12-26** (README frozen by hash before any ATLAS frame was opened; the data and code frozen by a second hash after an independent recomputation of `frames.npz`; both reproduction gates passed). **The floor is lower in ATLAS at P = 5 and 10 (ratio about 0.8 for `flip`, `latent`, `z_pool` and `jaccard`) and about equal at P = 1; no cell is `above`.** Registered frames: level-0 `flip` and `latent` at P = 10 both `below`; the three ATLAS replicas share their frame 0 (the implicit ones do not), and without it `flip` is `overlapping`, so the answer is mixed. Three of six predictions right. **Part 3 of experiment 09 is still not done** (one chain, not fifteen). `results/10-atlas-pgk-pilot/report.md` |
| `11-apo-2wzb-explicit-pilot` | does apo 2WZB (chain A, no ligand, no ion) stay nearer the closed entry 2WZB than the open 2XE6 in explicit solvent, or does it open as ATLAS `2wzb_A` did (experiment 10)? Staged, with a cheap gate (one replica, 2 to 5 ns) before anything longer | **not run (a draft pilot, never frozen)**: only stage 0, a throughput benchmark of how fast apo 2WZB can run here, was done; no trajectory of apo 2WZB was made and no coordinate was compared with either crystal entry. Every threshold in its README is a proposal. It is listed so that the numbering has no gap, and it is not part of the paper's evidence |
| `12-adk-explicit-validation` | when the two crystal states of adenylate kinase (4AKE open, 1AKE closed with Ap5A removed) are each run three times for 70 ns in explicit solvent, do they stay two states, and what does the tokenizer say about the same-state floor and the held-out score against the same two structures in experiment 05's 0.2 ns of implicit solvent? | **ran 2026-12-27 on a rented GPU** (README frozen by hash, then the frames). At 0.2 ns both states are held and the latent leads the token in all 36 held-out triples; the level-0 same-state floor at P = 10 is lower than in implicit solvent but not gone. **Its 1AKE half is withdrawn**: the box was too small (closest approach to the protein's own periodic image 0.253, 0.633 and 0.264 nm, inside the 1.0 nm cutoff), so every 1AKE claim after about 5 to 15 ns tested the box. Its 4AKE half stands and is merged into experiment 12b. `results/12-adk-explicit-validation/report.md` |
| `13-adk-1ake-largebox` ("experiment 12b" in text; the folder number is a layout rule) | the 1AKE half of experiment 12 redone in a 9.00 nm box (3 x 70 ns, apo, no Ap5A), scored merged with experiment 12's 4AKE replicas | **ran 2026-12-28 on a rented GPU** (README frozen by hash immediately before launch; an agent's independent re-derivation of the stored frames and the gates agrees with the stored results on 1,419 comparisons, with 18 floating-point rows outside tolerance, each diagnosed and none changing a verdict; paper appendix E). Closest approach to the image is 1.229 to 1.453 nm for 4AKE and 2.532 to 2.734 nm for 1AKE, above the registered 1.2 nm line. The states stay two states for 10 ns; the apo closed state is not held at 25 and 70 ns (physics of apo AdK in this force field, not a tokenizer failure). Merged mean latent-minus-token gap at P = 10: +0.154 at 10 ns, +0.134 at 25 ns, +0.091 at 70 ns, verdict `reflects` from 10 ns on (one of 36 triples is -0.0023). `results/13-adk-1ake-largebox/report.md` |
| `14-structtokenbench-sensitivity` | where Ensembits lands on StructTokenBench's published sensitivity metric (Spearman ρ of an alignment score against TM-score) on its 74 fold-switching and 90 apo-holo pairs, as the continuous latent, the level-0 token and RVQ depths 2 and 3, against the paper's table (AminoAseed, ESM3, ProTokens, FoldSeek, ...) and against this experiment's own re-runs of AminoAseed and ESM3 | **ran, 28 December 2026**: the authors' own pipeline reproduces Table 3 to within 0.0005 and all gates held (`gates.json`). On the raw metric Ensembits scores ρ = 0.52 (fold switching) and 0.40 (apo-holo), lower than AminoAseed and ESM3 in all 16 protocol-matched contrasts (Holm); but its raw alignment score is almost entirely chain length (its cosines between residues of different chains average 94, sd 3; chain length alone gets ρ = 0.50 and 0.40). Mean-centred (a pre-declared secondary row, not the published metric) it rises to 0.62–0.63 and 0.48–0.49, within 0.03 of ESM3. One frame per chain (P = 1), outside what it was trained for; training-set overlap not tested. Findings and the order they were read in: `results/14-structtokenbench-sensitivity/report.md` |
| `10-…` | the designed hinge, apo against holo, from de novo designs, with the 02 noise floor, 03's numbers and 04's floors as the yardstick | **not started**; the first look (one frame each, 49 of 146 tokens differ; in 03, token flips are not enriched at the changed residues, AUC 0.52, where the latent shift is, 0.69) is to be redone here as an experiment of its own, with MD of both states and ion handling checked first |

## Status

What has run is in each experiment's README. Nothing here claims a property of
Ensembits that was not measured on the frames named in the result next to it.
