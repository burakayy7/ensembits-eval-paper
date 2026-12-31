# Experiment 09 — the arXiv closure pass

Written 2026-12-25 from the files in this directory. Every number below is filled in from a result file by `report.py` (a number that is not in a file stops the build), and
the rules it was scored by are in `experiments/09-arxiv-closure/README.md`, frozen by hash (`13f2bae7…`) before any depth-2 or depth-3 score, any other tokenizer's token or any p-value was
computed. No new molecular dynamics was run. Gates: experiment 04's numbers for all 92 pairs, and experiments 05 and 08's scores for all five proteins at all 29 frame choices, were reproduced
to **0.0** (limit 1e-6) before anything new was read.

## The answer

1. **Does adding level 1 and level 2 close the `latent − token` gap? For the summed codeword distance, partly; for the exact-match token, no — it makes the gap wider.**
   * *Exact-match flip* (any of the first *k* codes differs): at P = 10 in the four blind proteins the latent's lead over the token is `{{closing.blind.P10.flip.label}}` {{closing.blind.P10.flip.gap}} at depth 1,
     {{closing.blind.P10.flip2.gap}} at depth 2 and {{closing.blind.P10.flip3.gap}} at depth 3: **not closed** (its share of the level-0 gap grows to {{closing.blind.P10.flip2.share}} and {{closing.blind.P10.flip3.share}}). The flip saturates:
     its same-state floor at P = 10 is {{mdrange.P10.flip.floor}} at level 0, {{mdrange.P10.flip2.floor}} with two levels and {{mdrange.P10.flip3.floor}} with three, and only {{mdrange.P10.flip3.decided}} of the residue decisions of the held-out test are not ties (level 0: {{mdrange.P10.flip.decided}}).
     The deeper flips score *lower* than the level-0 flip on the held-out test (blind macro `flip2` − `flip` and `flip3` − `flip`: see the table of leads, both `reflects`, negative).
   * *Summed codeword distance*: the gap shrinks as levels are added but is not gone at P = 10: `latent` − c0 {{closing.blind.P10.codeword.gap}}, − (c0+c1) {{closing.blind.P10.cw2.gap}}, − (c0+c1+c2) {{closing.blind.P10.cw3.gap}}
     (`{{closing.blind.P10.cw3.label}}`, share of the level-0 gap {{closing.blind.P10.cw3.share}}: by the pre-registered rule, **{{closing.blind.P10.cw3.state}}**, by a hair — the rule asks for half). At P = 1 and P = 5 the label that survives a change of frames at depth 3 is `reflects`
     ({{closing.blind.P1.cw3.state}} at P = 1, {{closing.blind.P5.cw3.state}} at P = 5).
   * *Experiment 04* (92 pairs, one frame, X-ray): the AUC of c0+c1+c2 is {{e04.X-ray.cw3.auc}} against the latent's {{e04.X-ray.latent.auc}} (difference {{e04.X-ray.cw3.diff}}, `{{e04.X-ray.cw3.verdict}}`); the level-0 codeword was already within
     {{e04.X-ray.codeword.diff}} (`{{e04.X-ray.codeword.verdict}}`). The exact-match flips stay {{e04.X-ray.flip3.diff}} behind at depth 3 (`{{e04.X-ray.flip3.verdict}}`, interval touching 0) with a same-state X-ray control floor of {{e04.X-ray.flip3.floor}}.
   * **The two primary readings do not agree**, and by the README's rule no summary sentence is made beyond this: in the MD proteins at ten frames the codeword gap is halved but still there; in experiment 04's single frames the codeword was never clearly behind the latent (c0 {{e04.X-ray.codeword.diff}}, `{{e04.X-ray.codeword.verdict}}`), and at depth 3 it is level with it.
     (The `closed` status means *the latent does not clearly lead*, never *equal*.)
   * **The flip-family "closed" in experiment 04 is the margin, not a change in size.** The latent's lead over the token is {{e04.X-ray.flip.diff}} at depth 1, {{e04.X-ray.flip2.diff}} at depth 2 and {{e04.X-ray.flip3.diff}} at depth 3; the label goes from `adds` to `reflects`
     because the first is just over the +0.05 line and the others just under it (the intervals overlap almost entirely). Read the numbers, not the status: adding levels did not shrink the token's deficit in experiment 04 either.
2. **A same-state flip is mostly a step to a neighbouring code, not a jump.** Over the flipped residues only: in the 35 X-ray same-state controls the median distance between the two level-0 codewords is {{fd.X-ray.control.median}}
   (quartiles {{fd.X-ray.control.q1}} to {{fd.X-ray.control.q3}}) against {{fd.nearest}} for the nearest other code of a typical code and {{fd.midpoint}} for the midpoint rule; {{fd.X-ray.control.r10}} of them land in the 10 nearest of the 2,047 other codes (chance 0.005) and {{fd.X-ray.control.r1}} in the single nearest.
   cryo-EM controls: median {{fd.cryo-EM.control.median}}, {{fd.cryo-EM.control.r10}} in the ten nearest. In the five MD proteins at P = 10 the same-state median is {{fd.md.P10.same_median}} and {{fd.md.P10.same_r10}} land in the ten nearest.
   By the README's convention every one of these groups is **neighbour-code flips** ({{fd.md.P10.proteins_neighbour}} of 5 proteins at P = 10). These are the "synonym" crossings the question asked about: more than half of same-state flips land in the ten nearest codes, against a chance of 0.5%.
   **But movers' flips go farther:** the median distance is {{fd.X-ray.mover.median}} (X-ray movers) against {{fd.X-ray.control.median}}, the AUC of the per-pair medians {{fd.X-ray.exceeds.auc}} [{{fd.X-ray.exceeds.lo}}, {{fd.X-ray.exceeds.hi}}] (cryo-EM {{fd.cryo-EM.exceeds.auc}}).
   In the MD proteins at P = 10 the flips between states at the hinge residues are farther than at unchanged residues in {{fd.md.P10.n_hinge_farther}} of five proteins (median distance at the hinge: {{fd.md.P10.hinge_by_protein}}; at unchanged residues {{fd.md.P10.unchanged_median}} across the five; between replicas of one state {{fd.md.P10.same_median}}),
   and the share of hinge flips that land in the ten nearest codes is {{fd.md.P10.hinge_r10_by_protein}} (numbers of hinge flips: {{fd.md.P10.hinge_n_by_protein}}). The protein whose hinge flips are not farther is {{fd.md.P10.hinge_not_farther}}, and it has few of them.
   The README's convention still reads every group as neighbour-code flips, but for {{fd.md.P10.hinge_near_midpoint}} the hinge median is within 10% of the convention's own cut-off (the midpoint, {{fd.midpoint}}), so for those "minor" is the convention's word, not a finding.
   So a same-state flip is not evidence of a large change, a flip at a hinge is often larger, and a large share of the flips of a mover are the same small steps.
3. **Other tokenizers show the same floors and the same resolution dependence (Part 2).** Section 2 below: on the same 92 pairs, ESM3's structure tokenizer, AminoAseed and DPLM-2's structure tokenizer all have a non-zero same-state floor in X-ray
   controls and a floor that rises with worse resolution; the continuous vector is not worse than the token at separating movers from controls (for AminoAseed the gap is small: its token is already about as good as Ensembits' latent). Details, and what differs, in section 2.
4. **Explicit-solvent floors (Part 3): not done.** The ATLAS data host's `robots.txt` disallows the agent that was to fetch it, by name. Nothing was fetched by another route, no chain was chosen, no floor was computed, and no sentence here rests on it. The rule, the filter, the scripts and the scoring code are written, tested on synthetic data and frozen; a person can download the chains and the rest is local (section 3). The person running this said the restriction can be ignored; the file names Claude agents, so this agent did not fetch from the host (README, item 9).
5. **Statistics (Part 4).** Of the 15 headline contrasts, **{{holm.n_survivors}}** survive Holm over the family ({{holm.survivors}}). Experiment 04's `latent − flip` in X-ray (+0.051, raw p {{holm.E-xray-flip.p}}) does **not**: adjusted {{holm.E-xray-flip.adj}}; `jaccard` beating `latent` in X-ray does (adjusted {{holm.E-xray-jaccard.adj}}).
   In the MD proteins `latent − flip` at P = 10 (M1, {{holm.M1.effect}}) and the extra gain of the latent over the flip from one to ten frames (M4, {{holm.M4.effect}}) survive. So do two differences too small to pass the +0.05 margin, in the **other** direction: `z_pool` is ahead of `latent` at P = 10 in every protein (M7, {{holm.M7.effect}})
   and `descriptor` gains more from ten frames than `latent` does (M6, {{holm.M6.effect}}). Experiment 04 without the 8 overlapping pairs: `latent − flip` in X-ray goes from `adds` to `reflects` (the one label that changes); no AUC moves by more than {{split.X-ray.max_auc_change}}.
6. **Labels and audit (Part 4).** The `codeword` label is corrected to c0 everywhere it is printed in the rebuilt tables; the missing ARF6 token audit is closed (and LIVBP, EF-Tu and PGK checked): 504 required fields agree to at most 1.7e-7 and 23,094 tokens match the authors' script with 0 mismatches.

## 1. The three levels of the quantizer (Part 1)

### 1.1 Does a deeper token close the gap to the latent?

Rules: README Part 1.1. The primary reading is the **blind macro at P = 10** (ARF6, LIVBP, EF-Tu, PGK), label that survives a change of frames; P = 1 and P = 5 and the macro over all five beside it.

{{table:closing_blind}}

Over all five proteins (AdK included):

{{table:closing_all}}

The two primary readings side by side (experiment 04: X-ray whole-protein AUC, one frame):

{{table:closing_agree}}

Experiment 04, every depth, both methods (the label is experiment 04's: `adds` if the difference is at least +0.05 with an interval above 0):

{{table:e04}}

The **chance flip** is the probability that two residues drawn from the observed code usage differ; every floor is below it, so no flip is at chance, but the deeper flips' floors approach 1 (the chance of the three-level tuple in the MD proteins is {{mdrange.P10.chance_flip3}}).

The MD floors and held-out scores at each depth, and how many of the held-out decisions were not ties (a flip that is 0 for both candidates cannot decide):

{{table:md_depth}}

{{table:decided}}

Does a deeper level help *the token itself* (deeper against level 0, blind macro, P = 10, label that survives a change of frames)?

{{table:level_leads}}

Localisation (does the measure rank hinge residues above backbone-unchanged ones; per-mover AUC, experiment 04):

{{table:localisation}}

### 1.2 How far does a level-0 flip go?

Codebook scales, from the level-0 codebook alone: nearest {{fd.nearest}}, midpoint {{fd.midpoint}}, median distance between two codes {{fd.pair}} (all in the units of the codebook vectors, norm of a typical code about 41.6).

{{table:flipdist_04}}

The five MD proteins (flips between ensembles, pooled over the pairs; `reading` is the README's convention):

{{table:flipdist_md}}

What this says, and does not: a same-state flip lands on one of the ten nearest codes about {{fd.md.P10.same_r10}} of the time in the MD proteins (chance 0.5%), at a median distance of {{fd.md.P10.same_median}}, so most of the floor is boundary
crossing between neighbouring codes. This is consistent with adding levels helping the distance and not the exact match (an explanation, not a tested one): the codeword distance can register that a residue moved a little, so its held-out score rises with depth at P = 10
(c0 {{mdrange.P10.codeword.held}}, c0+c1+c2 {{mdrange.P10.cw3.held}}, over the five proteins), while an exact match can only fire more often as codes are added and its held-out score falls (L0 {{mdrange.P10.flip.held}}, L0+L1+L2 {{mdrange.P10.flip3.held}}); the latent is at {{mdrange.P10.latent.held}}.
What it does not say is that neighbouring codes mean the same thing to a downstream use; the distance is in codebook units, not in angstroms or in decoded geometry.

## 2. Other public structure tokenizers on experiment 04's pairs (Part 2)

Three tokenizers, each in its own environment with its authors' code unchanged at a pinned commit and their released weights (hashes in `tokenizers/tokenizers.json`, notes in `tokenizers/*.md`): the **DPLM-2 structure tokenizer** (13-bit lookup-free quantizer, one level, 8192 codes, a 13-D continuous vector before it),
**AminoAseed** (StructTokenBench, 512 codes, 1,024-D vector), and **ESM3's structure encoder** (4096 codes, 128-D vector). Anonymous downloads, no licence accepted, weights loaded with `weights_only=True`. All 184 structures were tokenized by all three (0 failures). They are given the same aligned N, CA, C arrays as Ensembits,
one frame each; none uses Ensembits' three levels (each has one codebook), so the depth analysis of Part 1 has no counterpart. Vocabularies differ, so floors are not on one scale; the chance flip is in the table.

{{table:tok}}

{{table:pattern}}

Per measure, with the resolution correlation and the rigid-domain and local movers (README Part 2):

{{table:tok_detail}}

Each tokenizer against Ensembits on the same pairs (differences of AUCs, same resamples; not a ranking):

{{table:tok_against}}

**Reading.** All three statements of "the same pattern as Ensembits" hold for all three tokenizers (X-ray; README Part 2):

* **A same-state floor that is not near zero.** The median X-ray control flips at {{tok.dplm2.floor_flip}} (DPLM-2), {{tok.esm3.floor_flip}} (ESM3) and {{tok.aminoaseed.floor_flip}} (AminoAseed), against {{e04.X-ray.flip.floor}} for Ensembits' level 0. AminoAseed's is only just above the 0.20 line, and is the closest to Ensembits'.
  The floors are not on one scale — vocabularies are 8,192, 4,096 and 512 codes, Ensembits' level 0 has 2,048, and the chance flips are {{tok.dplm2.chance_flip}}, {{tok.esm3.chance_flip}} and {{tok.aminoaseed.chance_flip}} — and the ordering means little beyond "none is near zero".
* **Worse structures move more.** The controls' whole-protein latent correlates with the worse of the two resolutions at {{tok.dplm2.rho_latent}} (DPLM-2), {{tok.esm3.rho_latent}} (ESM3) and {{tok.aminoaseed.rho_latent}} (AminoAseed), against {{ens.res_controls_latent}} for Ensembits (35 controls each, so the intervals are wide).
* **The continuous vector separates movers from controls at least as well as the token.** X-ray whole-protein AUC, `latent − flip`: DPLM-2 {{tok.dplm2.auc_latent}} against {{tok.dplm2.auc_flip}} ({{tok.dplm2.lmf}}, `{{tok.dplm2.lmf_verdict}}`), ESM3 {{tok.esm3.auc_latent}} against {{tok.esm3.auc_flip}} ({{tok.esm3.lmf}}, `{{tok.esm3.lmf_verdict}}`), AminoAseed {{tok.aminoaseed.auc_latent}} against {{tok.aminoaseed.auc_flip}} ({{tok.aminoaseed.lmf}}, `{{tok.aminoaseed.lmf_verdict}}`);
  Ensembits {{e04.X-ray.latent.auc}} against {{e04.X-ray.flip.auc}} (`{{e04.X-ray.flip.verdict}}`). In cryo-EM (13 movers, 12 controls) the same difference is {{tok.dplm2.em_lmf}} (`{{tok.dplm2.em_lmf_verdict}}`), {{tok.esm3.em_lmf}} (`{{tok.esm3.em_lmf_verdict}}`) and {{tok.aminoaseed.em_lmf}} (`{{tok.aminoaseed.em_lmf_verdict}}`).
  **AminoAseed is the exception to "the token is clearly behind":** its token is already at {{tok.aminoaseed.auc_flip}}, level with Ensembits' latent ({{tok.aminoaseed.vs_fl}}, `{{tok.aminoaseed.vs_fl_verdict}}`) and ahead of Ensembits' own token ({{tok.aminoaseed.vs_ff}}, `{{tok.aminoaseed.vs_ff_verdict}}`), with the latent only {{tok.aminoaseed.lmf}} above it.
  So how far a token trails its own continuous vector depends on the tokenizer: for a 512-code vocabulary with a 1,024-D vector the difference is {{tok.aminoaseed.lmf}}, under the +0.05 margin.

**Where it differs, and one thing against Ensembits.** In X-ray, DPLM-2's 13-D latent is behind Ensembits' latent on these pairs ({{tok.dplm2.vs_ll}}, `{{tok.dplm2.vs_ll_verdict}}`; its token {{tok.dplm2.vs_ff}}, `{{tok.dplm2.vs_ff_verdict}}`), though not in cryo-EM (13 and 12 pairs; difference small, interval across 0); ESM3's latent is level with it ({{tok.esm3.vs_ll}}, `{{tok.esm3.vs_ll_verdict}}`) and its token is behind Ensembits' latent ({{tok.esm3.vs_fl}}, `{{tok.esm3.vs_fl_verdict}}`).
By motion type, DPLM-2's and ESM3's tokens drop more than their latents when the motion is local rather than a rigid domain, and AminoAseed's do not (X-ray, rigid / local movers): DPLM-2 flip {{tok.dplm2.rigid_flip}} / {{tok.dplm2.local_flip}}, latent {{tok.dplm2.rigid_latent}} / {{tok.dplm2.local_latent}}; ESM3 flip {{tok.esm3.rigid_flip}} / {{tok.esm3.local_flip}}, latent {{tok.esm3.rigid_latent}} / {{tok.esm3.local_latent}};
AminoAseed flip {{tok.aminoaseed.rigid_flip}} / {{tok.aminoaseed.local_flip}}, latent {{tok.aminoaseed.rigid_latent}} / {{tok.aminoaseed.local_latent}} (10 local and 22 rigid X-ray movers: descriptive only).
These are single-frame comparisons on 92 pairs with 95% intervals that mostly overlap; none of this ranks tokenizers, and none of it says what any of them would do on molecular dynamics frames.

**Limits.** None of the three states a hold-out of the PDB entries behind these pairs, so the floors are floors on structures they may have trained on and say nothing about unseen proteins. Their adapters give no residue numbers or chain breaks, so a chain with a gap is read as continuous (Ensembits was given the same arrays). The latent of each is the vector before its own quantizer and
its scale is its own. DPLM-2's sign-bit quantizer flips a token whenever a latent coordinate crosses zero; the adapter's note counts about 0.3% of the residues it tried within 4e-4 of a boundary, a floor peculiar to that quantizer. **Licence.** The ESM3 encoder was run from the pinned `v3.1.3` code, whose release text designates the weights as non-commercial, strictly for non-commercial academic evaluation and with no weights redistributed; the project's current `main` branch and its model card state the MIT licence. No legal reading is chosen here (README, "Changes after this was frozen", item 8). AminoAseed is MIT and DPLM-2 is Apache-2.0, both as stated in their repositories.

**DPLM-2 as run.** Python 3.10 and torch 2.9 on CPU (the authors' environment is 3.9 and 2.2.0), the openfold CUDA kernel stubbed, and the ESM-IF1 file trimmed to its `args` and `model` entries (SHA-256 `3f8fb2a5…c31` against the upstream file's `be4ba36e…fd4`). The identity check is nine structures tokenized with both files: every token and every latent bitwise identical; the 92 pairs were tokenized with the trimmed file only. Full list in the README, item 7.

## 3. Explicit solvent (Part 3)

{{table:atlas}}

What exists, for whoever supplies the data (the tests are the helper's report; I did not re-run them): `atlas_prep/select_chains.py` (the rule, deterministic, tested on a 400-row synthetic list; byte-identical on two runs), `training_overlap_sets.py` (17,983 PDB ids of the MISATO and BioEmu-CATH caches to drop; the 2,275 mdCATH ids recorded and not filtered on),
`extract_frames.py` (trajectories to the N, CA, C of the frames `choose_frames` names and each replica's Cα RMSF over all frames; its RMSF agreed with mdtraj's to 2.4e-6 Å in a synthetic test), and `part3.py`. Two things the helper found that matter for the comparison: ATLAS builds every gap of up to ten residues before simulating, so its topologies are gapless and the gap filter
cannot separate chains with built loops (the same issue as experiment 08's EF-Tu and PGK); and the smallest package that holds ten frames at 10-ps spacing is estimated at about 350 MB a chain, 7 GB for 20 chains, so the 1,000-frame package (about 2 GB) is the likely choice and would be named on every number. The data's licence is unverified: the helper found "CC-BY-NC 4.0" only in a search result, not on the host's pages, which it did not fetch.
`atlas_frozen.json` does not exist because no frames do.

## 4. Statistics and table hygiene (Part 4)

### 4.1 Holm-Bonferroni over the 15 headline contrasts

{{table:holm}}

The MD rows use the blind macro and Fisher's combination over the four proteins' exact sign-flip tests across their six reference replicas (see the README for what is the unit and the limits). The across-protein exact test, which treats proteins as the units, cannot reach 0.05 with four of them:

{{table:holm_across}}

How to read the survivors. The Holm check is a check on rules that already decided, not a replacement for them: the labels `adds`/`reflects`/`loses` stand. Three survivors are in the **opposite direction from a lead of the latent**: `jaccard` ahead of `latent` in X-ray (experiment 04, −0.067), `z_pool` ahead of `latent` at ten frames (M7, {{holm.M7.effect}}, every protein negative) and `descriptor`'s gain exceeding `latent`'s (M6, {{holm.M6.effect}}, every protein negative).
M7 and M6 are small (under the +0.05 margin, which is why their labels are `reflects`) but consistent in sign across all five proteins — what the sign-flip test is sensitive to — and their p-values are anti-conservative (replicas share held-out replicas). Experiment 04's `latent − flip` in X-ray, the lead the earlier reports called `adds`, is the contrast that does not survive: its raw p is {{holm.E-xray-flip.p}}.

### 4.2 Experiment 04 without the pairs that share an entry with a training cache, and by motion type

{{table:splits}}

Largest AUC change when the 8 pairs (4 movers, 4 controls, all X-ray) are dropped: **{{split.X-ray.max_auc_change}}** (cryo-EM: none of its pairs overlaps). Labels changed: X-ray — {{split.X-ray.labels_changed}}; cryo-EM — {{split.cryo-EM.labels_changed}}.

By type of motion (the domain-fit of experiment 04, geometry only; descriptive, no labels):

{{table:motion}}

### 4.3 Experiment 08's chain gap

{{table:gap}}

### 4.4 Labels, audit, tables

* The `codeword` label: `label_correction.md`.
* The independent recomputation, which closes the ARF6 token-level gap and checks experiment 08's neural outputs (a second author's code; the agent's report was read against its files):

{{table:audit}}

* `paper_tables.md` and figures 1-3, 2b, 3b, 4, 5 (`.png` 300 dpi, `.svg`, `.csv`) were rebuilt by `paper_tables.py` from the stored results of experiments 01-09, with every sealed ensemble, input hash, README hash and git state listed.

## 5. The predictions, scored

Written before any of these numbers (README, "Predictions"); each scored against the result.

| # | prediction | result |
|---|---|---|
| 1 | `cw3` is not `adds` against `latent` in the blind macro at P = 10, robust label (65%); `cw2` is not (50%) | **wrong**: `cw3` is `{{closing.blind.P10.cw3.label}}` ({{closing.blind.P10.cw3.gap}}, share {{closing.blind.P10.cw3.share}}); `cw2` is `{{closing.blind.P10.cw2.label}}` ({{closing.blind.P10.cw2.gap}}). Right at P = 1 and P = 5 for `cw3` |
| 2 | `flip2` and `flip3` are `adds` against at P = 10 (80%); `flip3`'s floor is above 0.8 in at least four of five proteins (75%); `flip3`'s held-out score is not above `flip`'s (70%) | **right** on all three: `adds` {{closing.blind.P10.flip2.gap}} / {{closing.blind.P10.flip3.gap}}; floors {{mdrange.P10.flip3.floor}} (all five above 0.8); level leads `reflects`, negative |
| 3 | Experiment 04, X-ray: `latent − cw3` not `adds` (70%); `latent − flip3` `adds` or the AUC of `flip3` at most 0.80 (65%) | first **right** (`{{e04.X-ray.cw3.verdict}}`, {{e04.X-ray.cw3.diff}}); second **wrong** (`{{e04.X-ray.flip3.verdict}}` and an AUC of {{e04.X-ray.flip3.auc}}) |
| 4 | median same-state flip is minor (X-ray controls 80%, cryo-EM 75%, MD proteins at least four of five 75%); movers' flips go farther in X-ray (55%) | **right** on all: {{fd.X-ray.control.median}}, {{fd.cryo-EM.control.median}}, {{fd.md.P10.proteins_minor}} of 5 at P = 10 (median {{fd.md.P10.same_median}}); movers' AUC {{fd.X-ray.exceeds.auc}} (above 0.5 with its interval) |
| 5 | at least two tokenizers finish (85%); X-ray control floor above 0.2 (70%); resolution correlation of the latent above +0.3 (65%); the latent separates at least as well as the token (60%) | see section 2: all three finished; floors above 0.2 in all three (AminoAseed barely: {{tok.aminoaseed.floor_flip}}); resolution correlations above +0.3 in all three; the latent is not behind the token in any (`adds` for DPLM-2 and ESM3, `reflects` for AminoAseed). **Right** on every clause; the 0.2 clause for AminoAseed was close |
| 6 | ATLAS predictions | **not scored**: Part 3 not done |
| 7 | every across-protein test over four proteins at least 0.125 (certain); M1 survives (75%); neither M5 nor M6 survives (85%); at least five of the eight experiment-04 contrasts survive (60%) | first **right** (certain); M1 **right** (adjusted {{holm.M1.adj}}); M5 does not survive but **M6 does** (adjusted {{holm.M6.adj}}, in the direction of `descriptor`), so **wrong**; **wrong**: {{holm.n_e04_survivors}} of the eight survived, and it is `jaccard` beating `latent` |
| 8 | experiment 04 without the 8 pairs: no AUC moves by 0.02 or more (55%); no label changes (75%) | the largest AUC change is {{split.X-ray.max_auc_change}} (X-ray `flip`), so the first is **wrong**; one label changed (`latent − flip`, X-ray), so the second is **wrong** |

## 6. What this does not show

The MD proteins are the five whose two states stayed apart for 0.2 ns of implicit solvent without their ligands; nothing here is about hinge proteins in general. `flip3` is an exact match of a code tuple, a harder test than a single code's, and its floor of 0.86 to 0.94 says it cannot be passed, not that the tokenizer is noisy. The closing statuses (`closed`, `narrowed`, `not closed`) are conventions fixed beforehand; `closed` means the latent does not clearly lead,
not that it equals the codeword, and the half-gap threshold put `cw3` at P = 10 just on the wrong side (share {{closing.blind.P10.cw3.share}}). The conditional flip distances are in codebook units and say nothing about decoded geometry. The other tokenizers are run on the same N, CA, C arrays with the choices their adapters record; none states a hold-out; the comparison is across tokenizers with different vocabularies and does not rank them.
The ATLAS question is **open**. The Holm check treats six reference replicas as units that share held-out replicas, so its p-values are anti-conservative, and its family is the set of contrasts that were chosen to headline. Experiment 04's samples are small (X-ray 32 movers and 35 controls; cryo-EM 13 and 12).

## 7. How it was checked

* Gates G1 (experiment 04, 92 pairs) and G2 (experiments 05 and 08, five proteins × 29 frame choices × seven measures) at 1e-6: largest difference **0.0**; G3: `checks/check_rvq.py` (hand-worked tokens, codebook scales, ranks, `flip1` ≡ `flip`, `cw1` ≡ `codeword` bit for bit, `cw3` against `Encoded.q`, the extended analysis equals the default one on the seven measures), `checks/check_stats.py` (Holm textbook example, exact sign-flip by enumeration, Fisher closed form, bootstrap p).
* The independent recomputation (section 4.4), and a re-check by me of every hash and loading call the adapter agents reported (weights SHA-256, commits, `weights_only=True`).
* `python3 tools/check_all.py` on 2026-12-25 after the last change: **platform, every suite passed; projects, 12 passed, 0 skipped** (145 s). Its first run failed in `check_layout` (the chain-gap result had no `ensembles`) and its `check_project` skipped (the four adapter-only imports are not installed in the project's own interpreter); both were fixed, see the README's "Changes after this was frozen", items 4 and 6.
  The platform's own skips are as before and are skips, not passes: the engine suite's five cases that need `--slow` (three OpenMM trajectories) or PyRosetta (not installed on purpose). `--slow` was not run: nothing in `assay/` changed for this experiment.
* The frozen README hash is verified by every stage; the adapters' hashes by `tokenize` and `tokscore`.
