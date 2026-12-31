# 10-atlas-pgk-pilot

Written 2026-12-25 (UTC evening), **before any frame of the ATLAS trajectories was opened and before any Ensembits score of them**.
The frozen part of this README ends at the heading "Changes after this was frozen"; `run.py freeze` records its SHA-256 and every
later stage refuses to run if the part above that heading has changed.

## What it asks

**Is the same-state noise floor of the closed state of human phosphoglycerate kinase 1 (PGK1) different when three replicas are
100 ns of explicit-solvent molecular dynamics (ATLAS `2wzb_A`) than when they are 0.2 ns of implicit-solvent molecular dynamics
(experiment 08's `closed_r1`, `closed_r2`, `closed_r3`)?**

It is one chain. It exists because the person running this downloaded one ATLAS chain, `2wzb_A`, as a matched pilot for the question
experiment 09's Part 3 asks of twenty. It is **not** Part 3: that part needs at least 15 chains chosen by a rule that uses metadata
only, and this chain is outside the rule (416 residues, the rule's limit is 350). Part 3 stays "not done"; experiment 09's prediction 6
stays "not scored"; nothing here enters the median-over-chains reading that Part 3 froze.

## Why this chain, and what is the same and what is not

2WZB is the closed end of experiment 08's PGK pair (2XE6 open, 2WZB closed; "PGK stayed apart"). ATLAS starts its three replicas from
2WZB chain A. So the closed state of the same protein has an implicit-solvent floor already (three same-state pairs) and gets an
explicit-solvent one here. The chain is not in the MISATO or BioEmu-CATH id sets of the authors' archive (checked against
`data/09-arxiv-closure/atlas/training_overlap_ids.json`, 17,983 ids), and not in the mdCATH ids.

| | experiment 08, `closed_r1..3` | ATLAS `2wzb_A`, `R1..R3` |
|---|---|---|
| structure | 2WZB, chain A, no ligand, no ion, no water in the file | 2WZB, chain A, same entry |
| residues | 413 built (403 crystal-resolved + 10 built from SEQRES by PDBFixer); **the 10 built ones left out of the frames before tokenizing: 403 tokenized** | 416 (405 crystal-resolved + 11 modelled: residue 1 and residues 132-141, per the package's `corresp.tsv`; loop refinement is listed as AlphaFold2) |
| force field, solvent | amber14, GBn2 implicit solvent (0.15 M salt), 310 K, 2 fs (the platform's `openmm.sample`, `plans/hinge-pgk.toml`) | CHARMM36m, explicit water, per the package README (the water model is not named there) |
| length | 0.2 ns | 100 ns |
| frames kept | 100 per replica, 2 ps apart | 1,000 per replica, 100 ps apart, protein only |
| start | the platform's minimised, equilibrated structure | ATLAS's minimised, equilibrated structure (frame 0 is the start) |

**Everything in that table except the protein and the state differs.** The comparison is therefore across a settings change **on
purpose** (the question asked), it is described and it is **never subtracted into a verdict about the tokenizer**.

## What was looked at before this was written (said so, as every earlier README did)

The package's file names and sizes; its `README.txt`; the first lines of `2wzb_A.pdb`; the whole `2wzb_A_corresp.tsv` (the
modelled-residue flags above); and the first **three lines of `2wzb_A_RMSD.tsv`** (the header, t = 0.0 with 0.0 Å, and t = 0.1 ns
with 1.74, 1.71 and 1.45 Å for R1, R2, R3). No other ATLAS table was opened, no trajectory frame was read, no tokenizer was run on
anything from ATLAS. From experiment 09 the stored implicit-solvent PGK floors were seen (the `same_pair_means` at P = 10: flip
0.33, 0.355, 0.357 for the three open pairs and 0.35, 0.392, 0.457 for the three closed pairs, as read from
`results/09-arxiv-closure/rvq_md_scores.result.json`); the predictions below are informed by them.

## Inputs, and the one check that is made on them before they are frozen

* `2wzb_A_analysis.zip`, 93,109,263 bytes, SHA-256 `b3c2127e23cc16cd34adef9f16917bd239a4094edf19a0ccf4f9e77816ac7422`, downloaded
  by the person running this from ATLAS (licence as printed in the package's own `README.txt`: CC-BY-NC 4.0). Its files are in
  `data/09-arxiv-closure/atlas/2wzb_A_analysis/`, untouched; the topology `2wzb_A.pdb` and the three `.xtc` are copied to
  `data/09-arxiv-closure/atlas/2wzb_A/raw/` and hashed by `atlas_prep/hash_downloads.py`.
* The frames are made by `experiments/09-arxiv-closure/atlas_prep/extract_frames.py` (written and tested on synthetic trajectories
  before any ATLAS file existed; it checks three replicas, one chain, equal residue count and sequence, a full N/CA/C backbone, and
  consecutive residue numbers). It does not tokenize anything.
* Before the frames are frozen an independent recomputation (an Opus 5.0 agent that writes its own mdtraj code, never runs the tokenizer
  and never sees a score) checks `frames.npz` against the raw `.xtc`: the frame indices, the N/CA/C coordinates of every stored frame,
  the residue numbering and the RMSF. A disagreement is a bug to fix before freezing, not a result.

## Frames: the choice is a variable, and it is written down

Each replica has n = 1,000 frames. `backbone.choose_frames(n, P, "even")`: **P = 1** is frame 500; **P = 5** is frames 0, 250, 500,
749, 999; **P = 10** is frames 0, 111, 222, 333, 444, 555, 666, 777, 888, 999 (checked against the function, not computed by hand).
Each P is taken from the trajectory independently (P = 5 is not a subset of P = 10). The ten frames span the whole 100 ns. The
implicit-solvent reference uses the same function on its 100 frames per replica (frames 50; 0, 25, 50, 74, 99; 0, 11, ..., 99), so
the ten frames span the whole 0.2 ns. **No other frame choice is run**; there is no random-set stability check in this pilot and the
result says so.

## What is computed

`run.py score`, with the project's own functions (`model.Tokenizer`, `baselines.Measurer`, `multiframe.Preparer`, `rvq.between`),
on two residue sets, because experiment 08 left its built loop out of the frames **before** they reached the tokenizer
(`backbone.load(..., numbers=...)` keeps the crystal-resolved residues only; PGK's 403 had the gap simply closed up in the list):

* **primary: the 405 crystal-resolved residues of `2wzb_A`**, the modelled residue 1 and residues 132-141 left out of the arrays before
  tokenizing, which is the same handling as experiment 08's. Floors, labels and correlations below are read from this set.
* **secondary: the whole chain of 416**, which is Part 3's convention; written out beside the primary and never used for a label.

1. For P = 1, 5, 10 and each of the three same-state pairs R1-R2, R1-R3, R2-R3, the per-residue distance of each measure:
   `flip` (level 0), `flip3` (levels 0+1+2), `latent`, `z_pool`, `jaccard`, and beside them `codeword`, `cw3` and `descriptor`
   (the eight experiment 09's Part 3 froze). The **floor of a pair** is the mean over residues; the **floor** is the mean over the three pairs.
2. The residue sets are the two above; the mask is the `gap` column of `2wzb_A_corresp.tsv` (row i is topology residue i; held equal to
   the topology's residue numbers 1..416 and to the `UnP_seq` letters before it is used).
3. The chance level of the level-0 flip from the token usage in these frames (Part 3's formula).
4. The Spearman correlation, over the tokenized residues without the first and last five **of that set** (the 405 for the primary
   figure, the 416 for the secondary one, which is Part 3's rule), between each measure's per-residue floor (mean of the three
   pairs) and the mean over replicas of the C-alpha RMSF over all 1,000 frames of each replica. For the five labelled measures.
5. The **reference**: the same three numbers for the closed state in implicit solvent, **recomputed from experiment 08's sealed
   ensembles** with the same functions (`closed_r1..3`, even frames, 403 resolved residues), and held equal to the stored
   `same_pair_means[3:6]` of `rvq_md_scores.result.json` to 1e-6 first. That gate also confirms which three of the six stored
   same-state pairs are the closed ones. The three open pairs are written out beside them for context and are never the reference.
6. **A reproduction gate on the new code:** the whole-chain (416) floors, chance levels and RMSF correlations are held equal to those of
   `part3.floors_for_chain` (experiment 09's frozen Part 3 function, which had only ever run on synthetic frames) to 1e-9. The
   resolved-only (primary) numbers come from the same functions on the masked arrays.

## The reading, said before the numbers

For each of the five labelled measures (`flip`, `flip3`, `latent`, `z_pool`, `jaccard`) and each P, the **three pair floors in ATLAS
against the three closed-state pair floors in implicit solvent**:

* **`above`**: every one of the three ATLAS pair floors is larger than every one of the three implicit pair floors;
* **`below`**: every one is smaller;
* **`overlapping`**: otherwise. This says the two could not be told apart with three pairs each. It does **not** say they are equal.

The label is a statement about nine comparisons, not a test: the three pairs of one state share replicas and are not independent,
so **no p-value is claimed anywhere in this experiment**. (Were the six pairs exchangeable, complete separation in a given direction
would happen by chance in 1 of 20 arrangements; it is mentioned as a scale, not used.) The ratio of the two floors (ATLAS mean over
implicit closed mean) is written beside every label and is never thresholded.

**The two cells that answer the question** are level-0 `flip` at P = 10 and `latent` at P = 10. The other 13 labelled cells and the
three extra measures are read beside them and cannot overturn them. A mixed answer between those two is reported as mixed.

Secondary readings, each yes or no with its number:

* **The floor falls with P** for a measure if it is lower at P = 10 than at P = 1 (and, separately, at P = 5 than at P = 1).
* **The floor tracks flexibility** for a measure if the RMSF correlation at P = 10 is at least +0.3 (the cut Part 3 used), over the
  residues listed above. With one chain there is no sign test across chains; the residues of one chain are not independent, so the
  number is descriptive and no p-value is claimed.
* **Replica drift, as context only:** ATLAS's own RMSD table is summarised per replica (last-frame RMSD, mean RMSD) after scoring.
  **No replica is dropped or reweighted whatever it did**; a replica that wandered raises the floor, which is part of what is measured,
  and the README of the result says so if one did.

## Predictions, with confidences, written before any score

1. Level-0 `flip` floor at P = 10: **`above` 50%, `overlapping` 40%, `below` 10%.** (Over a hundred times as long and in water the
   replicas should decorrelate more; but a set of ten frames from a longer run is also a more varied set, and both ensembles' codes
   then differ less from each other's.)
2. `latent` floor at P = 10: **`above` 55%, `overlapping` 35%, `below` 10%.**
3. In ATLAS the floor is **lower at P = 10 than at P = 1 for all five labelled measures: 85%.** (It was in every implicit protein.)
4. The RMSF correlation at P = 10 is at least +0.3 for **at least three of the five** labelled measures: **50%.**
5. The whole-chain (416) and resolved-only (405) floors of level-0 `flip` at P = 10 differ by less than 0.03: **70%.** (Leaving
   the modelled residues out changes the neighbour lists of the residues around the loop, and the tokens of those.)
6. The chain-level chance level of the level-0 flip is above 0.8 at every P: **70%.** (Experiment 09's own chance levels were of that
   order; this is a guess about one chain's token usage.)

Scored right or wrong in the report, not adjusted.

## What this cannot show

* One chain, one protein, three replicas of one start structure, one tokenizer checkpoint (the pinned λ = 10, 256-D one). It says
  nothing about other chains and is not the explicit-solvent survey that Part 3 would be.
* Everything differs between the two sets of replicas except the protein and the state (table above). A difference cannot be assigned
  to the water, to the 500-fold longer run, to the force field, or to how the loop and the start structure were prepared; an
  `overlapping` result does not show they match.
* Both are same-state pairs, so this says how much the tokens move between replicas of **one** state, not whether 2XE6 and 2WZB can still
  be told apart in explicit solvent. ATLAS has no open-state trajectory of this protein.
* Nothing here changes a label, a Holm p-value, or any sentence of the paper about the five implicit-solvent proteins.

## How it is run

```sh
cd projects/ensembits-eval
.venvs/ensembits-eval/bin/python -I experiments/10-atlas-pgk-pilot/run.py freeze      # README hash, once
.venvs/ensembits-eval/bin/python -I experiments/10-atlas-pgk-pilot/run.py extract     # copy, hash, frames.npz (no tokenizer)
# independent recomputation of frames.npz, then:
.venvs/ensembits-eval/bin/python -I experiments/10-atlas-pgk-pilot/run.py freezedata  # hashes of frames.npz and the code
.venvs/ensembits-eval/bin/python -I experiments/10-atlas-pgk-pilot/run.py score       # floors, reference, gates, reading
```

## What it found

Not in this file, which is frozen above its last heading: `results/10-atlas-pgk-pilot/report.md`, written after `score`, and the
dated notes under the last heading.

## Changes after this was frozen

Dated notes, in order; nothing above this heading has been edited since `preregistered.json` was written.

1. **Clock.** The README says "Written 2026-12-25 (UTC evening)"; that was the person's local evening. `preregistered.json` records the
   freeze as **2026-12-26T03:43:43Z** (SHA-256 of the frozen part `480fe341b7f6e64a...`). Nothing was opened between the writing and the freeze.
2. **Each replica has 1,001 frames, not 1,000** (found by `run.py extract`, before `freezedata` and before any tokenizer output existed).
   The package README's "1,000 frames in total" leaves out frame 0, the start structure (t = 0.0 to 100.0 ns inclusive, 100 ps apart).
   The frozen text's frame indices were worked out for n = 1,000. **The rule is unchanged, `backbone.choose_frames(n, P, "even")` of
   the n frames the replica has; only n changes**, so the frames are: **P = 1** frame 500; **P = 5** frames 0, 250, 500, 750, 1000;
   **P = 10** frames 0, 111, 222, 333, 444, 556, 667, 778, 889, 1000 (as written by `extract_frames.py` into `frame_indices` of
   `frames.npz` and into `data/10-atlas-pgk-pilot/extract_report.json`; that script holds its copy of `choose_frames` equal to the project's
   on every run). The ten frames still span the whole 100 ns, and the first of them is the start structure.
3. **What was seen at extraction, before the independent check:** the per-replica minimum, mean and maximum of the C-alpha RMSF over
   all 416 residues, printed into `extract_report.json` (R1 0.469 / 1.074 / 3.421 A, R2 0.476 / 1.107 / 3.223 A, R3 0.469 / 1.231 / 3.481 A).
   No tokenizer output and no floor existed.
4. **The independent recomputation (an Opus 5.0 agent, its own mdtraj and Kabsch code, no tokenizer, no `results/`) passed all six checks**
   on `frames.npz`: 1,001 frames in each `.xtc`, the stored indices as the rule gives for n = 1,001; 416 residues numbered 1..416 and the
   sequence equal to the topology's and to `corresp.tsv`'s; all nine coordinate arrays **bit-identical** to its own extraction (difference
   exactly 0); the RMSF of each replica within 1.2e-7 A of its own Kabsch RMSF (tolerance 1e-3); the modelled residues exactly 1 and 132-141
   (405 resolved); no non-finite value, no peptide bond longer than 1.453 A in any stored frame (the chain is not split by the box).
   Report: `scratchpad/atlaspick/check_frames_report.md` of this session (not kept in the repository).
5. **A finding of that check, made before any score, which the frozen text does not cover: frame 0 of the three ATLAS replicas is the same
   structure, bit for bit** (ATLAS starts the three replicas from one equilibrated structure and gives them different velocities; from
   frame 1 they differ, e.g. CA RMSD between R1 and R2 0.89 A at frame 1 and 2.7 A at frame 500). The registered rule takes frame 0 into both the P = 5
   and the P = 10 sets, so one frame in five and one in ten is identical in the replicas that are being compared, which can only lower
   the ATLAS floor at P = 5 and P = 10 (P = 1 is frame 500 and is not touched). Experiment 08's implicit replicas do **not** share a
   frame 0 (checked on the sealed ensembles, `closed_r1..3` and `open_r1..3`: the largest per-atom difference between replicas at frame 0 is 3.6 to 5.8 A),
   so the registered comparison is not like for like at P = 5 and 10.
   **What is done about it, written before `freezedata` and before any score: nothing in the registered reading is changed**, and
   it stays the primary reading, labels and predictions included. **A sensitivity variant is added beside it: the same rule applied to
   frames 1..1000 (`choose_frames(1000, P, "even")` plus one): P = 1 frame 501; P = 5 frames 1, 251, 501, 750, 1000; P = 10 frames 1, 112,
   223, 334, 445, 556, 667, 778, 889, 1000** (`run.py nostart` writes `frames_nostart.npz`; the 21 frames it shares with `frames.npz`
   are held bit-equal to it). The same five measures, the same residues, the same implicit reference and the same three-against-three
   labels. **How the two are read together, fixed now:** if the registered and the sensitivity label of a headline cell (level-0 `flip`
   at P = 10; `latent` at P = 10) are the same, that is the label; if they differ, the cell is reported as **not settled by this chain**,
   with both labels and both ratios shown, and the registered label is still printed as the registered one. The sensitivity cannot
   be used to rescue a prediction: predictions 1 to 6 are scored on the registered set only.
6. **The Part 3 gate stopped `score`, at a tolerance that was wrong, before any floor was read or any label made.** The registered gate
   (whole-chain floors, chance levels and correlations equal to `part3.floors_for_chain`) said 1e-9. `score` stopped there with a worst
   difference of 4.77e-07 and wrote no result. A diagnostic that printed differences and no floor (`scratchpad/atlaspick/gate_diag.py` of this
   session) shows every float64 quantity agrees to 4.4e-16 or better and **only `cw3`, the one float32 measure, differs, by 4.8e-7, 8e-8 and 8e-8 at
   P = 1, 5, 10: float32 rounding of the order of one unit in the last place at that size** (the pilot averages per-pair float64 means; Part 3 averages
   one float32 stack). So the tolerance is changed from 1e-9 to **1e-6, the gate the project uses everywhere else**; nothing else is changed.
   The first `data_frozen.json` (written 2026-12-26T03:49:15Z, `run.py` SHA-256 `7af42bc4482ff8e8...`) is kept as `data_frozen_superseded_1.json`
   and `run.py` is frozen again, with only that constant changed, before the scores are read.
7. **Scored** (`run.py score`, second run, after note 6; the first run stopped at the gate and wrote nothing). Both gates passed: the recomputed
   implicit closed-state pair floors equal the stored ones with a worst difference of 0.0 (all 11 measures, P = 1, 5, 10), and the whole-chain
   numbers equal `part3.floors_for_chain` to 4.8e-7. Results: `results/10-atlas-pgk-pilot/atlas_pgk_pilot.result.json`, `.csv` and `report.md`
   (built by `report.py`, whose prose is held to the numbers by asserts). The registered headline cells are both `below` (level-0 `flip`
   at P = 10, ratio 0.80; `latent`, ratio 0.79); without the start frame `flip` is `overlapping` and `latent` stays `below`, so by note 5 the
   answer is **mixed: `latent` below, `flip` not settled by this chain.** Predictions: three of six right (1, 2 and 4 wrong).

8. **Correction, 2026-12-26: the chain does not start in the closed state (found after the scores, by a second look at the start structure; nothing above this heading is edited).**
   The frozen text calls the chain "2WZB chain A, same entry", "the closed state of PGK1", and the table row for residues says "loop refinement is listed as AlphaFold2". The id `2wzb_A` names the entry the system was prepared from;
   what ATLAS launched the replicas from is "the structure used to launch the molecular dynamics (after energy minimisation and equilibrations)" (the package's own `README.txt`). `start_check.py` (new, this note) compares it with the
   raw RCSB files of 2WZB and 2XE6 on the 396 C-alpha atoms present in the topology and in both entries with the same letter, less the first and last five residues and the 11 modelled ones:
   **frame 0 (one structure, bit for bit in the three replicas) is 4.30 A from 2WZB and 0.97 A from 2XE6; the two entries are 3.77 A apart; radius of gyration 23.10 A against 21.65 (2WZB) and 22.89 (2XE6);**
   its displacement from 2WZB has cosine 0.979 with the displacement of 2XE6 and is 1.12 times as long; **none of the 3,003 frames of the three replicas is nearer 2WZB than 2XE6** (the closest is frame 0; the median frame is 6.1 to 6.5 A from 2WZB and 3.0 to 3.4 A from 2XE6;
   radius of gyration at the median 24.0 to 24.4 A). The sequence agrees with both entries at all 396 positions and the numbering is the entry's. The topology PDB has no HETATM record and the `.tpr` (GROMACS 2019.6) names no ligand
   (a `strings` search, not a parse), so 2WZB's ADP, 3-phosphoglycerate, trifluoromagnesate, Mg2+ and Cl- were not simulated. **Why the start is open-like is not established**: removal of the ligands, minimisation and equilibration are all consistent with it,
   and the equilibration parameters are in `ATLAS_parameters.zip` (URL in the package README), which has not been read. Result: `results/10-atlas-pgk-pilot/start_check_2wzb_A.json`.
   **Withdrawn:** (a) "the closed state" as a description of this chain's conformation (the registered comparison was an open-like explicit-solvent ensemble against experiment 08's implicit CLOSED replicas); (b) "loop refinement is listed as AlphaFold2" (the package holds an AlphaFold2 pLDDT
   table that it describes as a per-residue confidence metric; nothing in it says AlphaFold2 modelled any residue, and how residue 1 and residues 132 to 141 were modelled is not stated in the files read); (c) "ATLAS has no open-state PGK trajectory" in the report (this chain, as launched, is open-like;
   it is not 2XE6 and not matched in ligand or force field). **Not changed:** every registered number, label and prediction score (note 5's rule: nothing is rescued afterwards), `run.py`, `preregistered.json` and `data_frozen.json`.
9. **The reading added, 2026-12-26: every frame, against the implicit OPEN replicas as well as the closed ones** (`all_frames.py`; results `all_frames_floors.json` and `.csv`). Written after the scores and after note 8; it is a second reading beside the registered one and rescues nothing.
   ATLAS frames 1 to 1000 (the start frame left out, so the shared start frame cannot lower the floor) in disjoint, evenly spread sets that use every frame once (P = 10: 100 sets of k, k + 100, ..., k + 900; P = 5: 200 sets; P = 1: 1,000 sets); the implicit replicas of experiment 08 the same way over their 100 frames, open and closed
   (10, 20, 100 sets). The code is this experiment's own (`run.py`'s `pair_set`, the same `Preparer` and `Measurer`, the pinned lambda = 10 checkpoint, CPU). **Gates, both exact (0.0 against a limit of 1e-6):** the registered ATLAS frames, scored again, equal the stored resolved pair floors; the registered implicit frames equal experiment 09's stored pair floors, open and closed.
   Findings at P = 10 (medians over sets; ratio = ATLAS over implicit): against implicit OPEN `flip` 0.346 against 0.354 (0.98, `overlapping`), `latent` 0.95 (`overlapping`), `z_pool` 0.96 (`overlapping`), `jaccard` 0.89 (`below`), `flip3` 0.97 (`below`);
   against implicit CLOSED 0.81 to 0.85 for four measures and 0.94 for `flip3`, every ATLAS set below every closed set. **The implicit open floor is 14% (13.6%) below the implicit closed one at P = 10 `flip`** (0.354 against 0.409). The registered `flip` cell, set against the open pairs, would have been `below` by 0.007 only (0.323 against 0.330).
   The ATLAS P = 1 `flip` floor is 0.53 to 0.55 in every tenth of the 100 ns. No p-value: sets share replicas and frames; the implicit side has 10 sets at P = 10 and spans 0.2 ns where ATLAS's sets span 100 ns.
   The report (`report.py`, now reading both result files) was rebuilt with its asserts. The six predictions stay scored on the registered frames, against the implicit closed state they named.
10. **A gate for every future ATLAS chain (Part 3 of experiment 09 included), required before any floor of the chain is read: `start_check.py`.** Give it every crystal entry known for the protein and the entry the id names; its output is stored with the chain's results.
   **The rule:** a chain is labelled by the entry its frame 0 is nearest, not by its id; if that is not the entry the id names, the chain's label and the reference state of every table follow the frame, and the id's entry is written as where the system was prepared from. For a protein with a single entry the
   frame-0 RMSD and radius of gyration are reported with the chain and a frame 0 further from its entry than the replicas' own spread (ATLAS's `_RMSD.tsv`) is said so in the text; no threshold is fixed for that case. So far the gate has been run on one chain, `2wzb_A`. It is not a check on the tokenizer.
