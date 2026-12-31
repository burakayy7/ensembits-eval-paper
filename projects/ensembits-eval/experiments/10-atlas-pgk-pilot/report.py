"""Experiment 10: build results/10-atlas-pgk-pilot/report.md from atlas_pgk_pilot.result.json.

    python -I report.py

Tables are written from the stored result; the prose states what the result says and is held to it by the asserts below, so the
report cannot say something the numbers do not.

Corrected 2026-12-26 (README note 8): the chain's start structure is open-like, not the closed crystal. The registered numbers are
unchanged; `start_check_2wzb_A.json` (start_check.py) and `all_frames_floors.json` (all_frames.py) are read as well, and the report says
what each shows.
"""

from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
OUT = PROJECT / "results" / "10-atlas-pgk-pilot"
d = json.loads((OUT / "atlas_pgk_pilot.result.json").read_text())
S = json.loads((OUT / "start_check_2wzb_A.json").read_text())
A = json.loads((OUT / "all_frames_floors.json").read_text())
AC = A["cells"]

R, N = d["reading"], d["reading_without_start_frame"]
MEASURES = ("flip", "flip3", "latent", "z_pool", "jaccard")
CELLS = [f"{p}:{m}" for p in ("P1", "P5", "P10") for m in MEASURES]
P = d["predictions"]

# ---- what the prose below says, held to the numbers ----
assert d["gates"]["implicit_closed_pairs_worst_difference"] == 0.0 and d["gates"]["part3_function_worst_difference"] < 1e-6
assert R["P10:flip"]["label"] == "below" and N["P10:flip"]["label"] == "overlapping"
assert R["P10:latent"]["label"] == "below" and N["P10:latent"]["label"] == "below"
assert sum(R[c]["label"] == "above" for c in CELLS) == 0 and sum(N[c]["label"] == "above" for c in CELLS) == 0
below_r, below_n = sum(R[c]["label"] == "below" for c in CELLS), sum(N[c]["label"] == "below" for c in CELLS)
differ = [c for c in CELLS if R[c]["label"] != N[c]["label"]]
assert (below_r, below_n, len(differ)) == (11, 10, 5)
assert all(R[f"{p}:{m}"]["ratio_atlas_over_implicit"] < 0.95 for p in ("P5", "P10") for m in MEASURES)
assert all(0.9 <= R[f"P1:{m}"]["ratio_atlas_over_implicit"] <= 1.01 for m in MEASURES)
assert all(R[f"{p}:{m}"]["ratio_atlas_over_implicit"] < 0.81 for p in ("P5", "P10") for m in ("flip", "latent", "z_pool", "jaccard"))
assert all(v["P10_below_P1"] and v["P5_below_P1"] for v in d["falls_with_P"].values())
assert max(abs(v["rho"]) for v in d["rmsf_rho_resolved"].values() if v) < 0.2
right = [k for k, v in P.items() if (v["observed"] is True) or (k.startswith(("1_", "2_")) and False)]
assert P["1_flip_P10"]["observed"] == "below" and P["2_latent_P10"]["observed"] == "below"
assert P["3_falls_with_P_all_five"]["observed"] is True and P["4_rmsf_rho_at_least_0.3_for_three_or_more"]["observed"] is False
assert P["5_whole_vs_resolved_flip_P10_within_0.03"]["observed"] is True and P["6_chance_flip_above_0.8_at_every_P"]["observed"] is True

# ---- the correction, held to its own result files ----
assert S["frame0"]["nearest_entry"] == "2XE6" and S["frame0"]["id_names_the_nearest_entry"] is False and S["frame0"]["identical_in_the_three_replicas"]
assert S["frames_nearest_entry_all_replicas"] == {"2WZB": 0, "2XE6": 3003, "of": 3003}
assert all(v["rmsd_to_entry_A"]["2WZB"]["min"] == S["frame0"]["rmsd_to_entry_A"]["2WZB"] and v["rmsd_to_entry_A"]["2WZB"]["frame_of_min"] == 0 for v in S["replicas"].values())
assert A["gates"]["atlas_registered_frames_worst_difference"] == 0.0 and A["gates"]["implicit_registered_frames_worst_difference"] == 0.0
assert [AC[f"P10:{m}"]["label_vs_open"] for m in ("flip", "latent", "z_pool", "jaccard", "flip3")] == ["overlapping", "overlapping", "overlapping", "below", "below"]
assert all(AC[f"P10:{m}"]["label_vs_closed"] == "below" and AC[f"P10:{m}"]["share_of_atlas_sets_below_lowest_closed_set"] == 1.0 for m in MEASURES)
assert all(0.88 <= AC[f"P10:{m}"]["ratio_atlas_over_open"] <= 0.98 for m in MEASURES) and all(0.81 <= AC[f"P10:{m}"]["ratio_atlas_over_closed"] <= 0.94 for m in MEASURES)
assert abs(min(d["implicit_closed"]["P10"]["stored_open_pair_floors"]["flip"]) - max(R["P10:flip"]["atlas_pairs"]) - 0.007) < 0.0005
assert round((1 - AC["P10:flip"]["ratio_open_over_closed_implicit"]) * 100) == 14      # 13.6%; the rounded medians 0.354 and 0.409 would say 13
assert all(0.52 <= x <= 0.56 for x in A["atlas_P1_floor_by_100ns_decile"]["flip"])
assert all(len(AC[c]["atlas"]["pair_means"]) == 3 for c in AC)


def f(x, n=3):
    return f"{x:.{n}f}"


rows = []
for c in CELLS:
    a, i = R[c]["atlas_pairs"], R[c]["implicit_closed_pairs"]
    rows.append(f"| {c.replace(':', ' ')} | {f(R[c]['atlas_floor'])} | {f(R[c]['implicit_closed_floor'])} | "
                f"{f(R[c]['ratio_atlas_over_implicit'], 2)} | **{R[c]['label']}** | {f(N[c]['atlas_floor'])} | "
                f"{f(N[c]['ratio_atlas_over_implicit'], 2)} | {N[c]['label']}{'' if R[c]['label'] == N[c]['label'] else ' (differs)'} |")
corrected_rows = []
for c in (f"{p}:{m}" for p in ("P10", "P5", "P1") for m in MEASURES):
    x = AC[c]
    n = 2 if "latent" in c or "z_pool" in c else 3
    corrected_rows.append(f"| {c.replace(':', ' ')} | {x['atlas']['median']:.{n}f} [{x['atlas']['min']:.{n}f}, {x['atlas']['max']:.{n}f}] ({x['atlas']['sets']}) | {x['implicit_open']['median']:.{n}f} | {x['implicit_closed']['median']:.{n}f} | "
                          f"{x['ratio_atlas_over_open']:.2f} | {x['ratio_atlas_over_closed']:.2f} | {x['label_vs_open']} | {x['label_vs_closed']} |")
pairs = lambda c: "; ".join(f"{x:.3f}" for x in R[c]["atlas_pairs"]) + "  against  " + "; ".join(f"{x:.3f}" for x in R[c]["implicit_closed_pairs"])
rho = d["rmsf_rho_resolved"]
rmsd = d["atlas_rmsd_context"]
extra = lambda p, m: (d["atlas"]["resolved"][p]["floor"][m], d["implicit_closed"][p]["floor"][m])

text = f"""# Experiment 10 - one ATLAS chain (2wzb_A) against the implicit-solvent same-state floors of PGK1, closed and open

Written 2026-12-26 from `atlas_pgk_pilot.result.json`; the README (`experiments/10-atlas-pgk-pilot/README.md`) is the pre-registration,
frozen by hash (`preregistered.json`) before any ATLAS frame was opened. Its dated notes under the last heading record what changed
afterwards (the clock; 1,001 frames; the independent check; the shared start frame and the sensitivity variant added because of it;
the gate tolerance, and the correction of 2026-12-26). **One chain, three replicas, one tokenizer checkpoint. It is not Part 3 of experiment 09, which is still not done.**

## Correction, 2026-12-26 (read this first)

The chain is called "PGK1 closed" in the first version of this report and in the README because its id, `2wzb_A`, names 2WZB, the closed
crystal entry it was prepared from. **The structure ATLAS launched the replicas from is not the closed crystal structure.** `start_check.py`
(written for this correction; README note 8) puts frame 0 of the three replicas (one structure, bit for bit in the three; the package README calls it
the structure "after energy minimisation and equilibrations") **{f(S['frame0']['rmsd_to_entry_A']['2WZB'], 2)} A from 2WZB and {f(S['frame0']['rmsd_to_entry_A']['2XE6'], 2)} A from 2XE6**, the open entry of the
same protein (396 C-alpha atoms in common; the two entries are {f(S['entry_to_entry_rmsd_A']['2WZB vs 2XE6'], 2)} A apart). Its radius of gyration is {f(S['frame0']['radius_of_gyration_A'], 2)} A
(2WZB {f(S['entries']['2WZB']['radius_of_gyration_A'], 2)}, 2XE6 {f(S['entries']['2XE6']['radius_of_gyration_A'], 2)}). Its displacement from 2WZB points the way 2XE6's does (cosine {f(S['frame0']['displacement_from_named_entry']['2XE6']['cosine'], 3)}) and is
{f(S['frame0']['displacement_from_named_entry']['2XE6']['length_ratio_frame0_over_entry'], 2)} times as long. **None of the {S['frames_nearest_entry_all_replicas']['of']:,} frames of the three replicas is nearer 2WZB than 2XE6**: the closest any frame comes to
2WZB is frame 0, and the median frame is {f(min(v['rmsd_to_entry_A']['2WZB']['median'] for v in S['replicas'].values()), 1)} to {f(max(v['rmsd_to_entry_A']['2WZB']['median'] for v in S['replicas'].values()), 1)} A from it
(radius of gyration {f(min(v['radius_of_gyration_A']['median'] for v in S['replicas'].values()), 1)} to {f(max(v['radius_of_gyration_A']['median'] for v in S['replicas'].values()), 1)} A).

**Why the start is open-like is not established.** The topology PDB has no HETATM record and the `.tpr` (GROMACS 2019.6) names no ligand
(a `strings` search, not a parse), so the ligands of 2WZB (ADP, 3-phosphoglycerate, trifluoromagnesate, Mg2+, Cl-) were not simulated;
ligand removal, minimisation and equilibration are all consistent with what is seen, and the package does not say what the equilibration
restrained or how long it ran (that is in `ATLAS_parameters.zip`, which was not read).

What this changes, and what it does not:

* **The registered reading is unchanged and its six predictions stay scored as registered** (README note 5: nothing is rescued afterwards). It compared
  an open-like ensemble with experiment 08's implicit CLOSED replicas.
* **The like-for-like reference is the implicit OPEN replicas.** That reading is added below, over every frame (`all_frames.py`) rather than
  ten per replica, beside the closed one.
* **Two statements of the first version are withdrawn.** "ATLAS has no open-state PGK trajectory": this chain, as launched, is open-like (it is not 2XE6, and
  not matched in ligand or force field). And, in the README's table, "loop refinement is listed as AlphaFold2": the package holds an AlphaFold2 pLDDT table, which it
  calls a per-residue confidence metric, and nothing that says AlphaFold2 modelled any residue; how residue 1 and residues 132-141 were modelled is not stated in the files read.
* **A gate for every future ATLAS chain**, Part 3 included: `start_check.py` before any floor is read (rule in its docstring and in README note 8). A chain is labelled by the entry
  its frame 0 is nearest, not by its id.

## The answer

**Registered reading (ten frames per replica, the start frame included, against implicit CLOSED; unchanged):** ATLAS's floor is lower, at ratios
{f(min(R[f'{p}:{m}']['ratio_atlas_over_implicit'] for p in ('P5','P10') for m in ('flip','latent','z_pool','jaccard')), 2)} to {f(max(R[f'{p}:{m}']['ratio_atlas_over_implicit'] for p in ('P5','P10') for m in ('flip','latent','z_pool','jaccard')), 2)} for `flip`, `latent`, `z_pool` and `jaccard` at P = 5 and 10 ({f(R['P10:flip3']['ratio_atlas_over_implicit'], 2)} to {f(R['P5:flip3']['ratio_atlas_over_implicit'], 2)} for `flip3`),
about the same at P = 1. At P = 10 the level-0 flip floor is {f(R['P10:flip']['atlas_floor'])} against {f(R['P10:flip']['implicit_closed_floor'])}, and the latent floor {f(R['P10:latent']['atlas_floor'], 2)} against {f(R['P10:latent']['implicit_closed_floor'], 2)}.

**Corrected, like-for-like reading (every post-start frame, in {AC['P10:flip']['atlas']['sets']} disjoint sets at P = 10, against implicit OPEN):** at P = 10 the floors are **about equal** for
`flip` (ATLAS median {f(AC['P10:flip']['atlas']['median'])}, open {f(AC['P10:flip']['implicit_open']['median'])}, ratio {f(AC['P10:flip']['ratio_atlas_over_open'], 2)}, `{AC['P10:flip']['label_vs_open']}`), `latent` (ratio {f(AC['P10:latent']['ratio_atlas_over_open'], 2)}, `{AC['P10:latent']['label_vs_open']}`) and
`z_pool` (ratio {f(AC['P10:z_pool']['ratio_atlas_over_open'], 2)}, `{AC['P10:z_pool']['label_vs_open']}`), and lower for `jaccard` ({f(AC['P10:jaccard']['ratio_atlas_over_open'], 2)}, `{AC['P10:jaccard']['label_vs_open']}`) and `flip3` ({f(AC['P10:flip3']['ratio_atlas_over_open'], 2)}, `{AC['P10:flip3']['label_vs_open']}`).
Set against the implicit open pairs on the registered frames the `flip` cell would have been `below` by only {f(min(d['implicit_closed']['P10']['stored_open_pair_floors']['flip']) - max(R['P10:flip']['atlas_pairs']), 3)} (the largest ATLAS pair floor {f(max(R['P10:flip']['atlas_pairs']))}, the smallest open one {f(min(d['implicit_closed']['P10']['stored_open_pair_floors']['flip']))}); with every frame the three pair means are {'; '.join(f'{x:.3f}' for x in AC['P10:flip']['atlas']['pair_means'])} against {'; '.join(f'{x:.3f}' for x in AC['P10:flip']['implicit_open']['pair_means'])}, which overlap.

**Against the implicit CLOSED state the same all-frame sets are lower** ({f(min(AC[f'P10:{m}']['ratio_atlas_over_closed'] for m in ('flip','latent','z_pool','jaccard')), 2)} to {f(max(AC[f'P10:{m}']['ratio_atlas_over_closed'] for m in ('flip','latent','z_pool','jaccard')), 2)} at P = 10 for four measures, `flip3` {f(AC['P10:flip3']['ratio_atlas_over_closed'], 2)}),
every one of the {AC['P10:flip']['atlas']['sets']} ATLAS sets below every implicit closed set, for all five measures. **Part of what the registered reading read as an explicit-solvent effect is a
difference between the two implicit states: the implicit OPEN floor is {round((1 - AC['P10:flip']['ratio_open_over_closed_implicit']) * 100)}% below the implicit CLOSED one at P = 10 `flip`** ({f(AC['P10:flip']['implicit_open']['median'])} against {f(AC['P10:flip']['implicit_closed']['median'])}; `latent` {f(AC['P10:latent']['implicit_open']['median'], 2)} against {f(AC['P10:latent']['implicit_closed']['median'], 2)}).
**The ATLAS floor does not fall away with time:** its P = 1 `flip` floor is {f(min(A['atlas_P1_floor_by_100ns_decile']['flip']), 2)} to {f(max(A['atlas_P1_floor_by_100ns_decile']['flip']), 2)} in every tenth of the 100 ns, while the replicas move to a median of 6 A from 2WZB.
No cell, in either reading, is `above`.

The two cells the README says answer the question, as registered (against implicit closed), with the corrected reading beside them:

| cell | registered frames (frame 0 included), vs closed | frames 1 to 1000 (start frame left out), vs closed | read together, as registered | all frames, vs implicit open (added) |
|---|---|---|---|---|
| level-0 `flip`, P = 10 | **below** (ratio {f(R['P10:flip']['ratio_atlas_over_implicit'], 2)}) | overlapping (ratio {f(N['P10:flip']['ratio_atlas_over_implicit'], 2)}) | **not settled by this chain** (the two readings disagree; the registered one is `below`) | **{AC['P10:flip']['label_vs_open']}** (ratio {f(AC['P10:flip']['ratio_atlas_over_open'], 2)}) |
| `latent`, P = 10 | **below** (ratio {f(R['P10:latent']['ratio_atlas_over_implicit'], 2)}) | below (ratio {f(N['P10:latent']['ratio_atlas_over_implicit'], 2)}) | **below** | **{AC['P10:latent']['label_vs_open']}** (ratio {f(AC['P10:latent']['ratio_atlas_over_open'], 2)}) |

So the README's rule, applied as registered, gives a **mixed** answer: `latent` is lower than the implicit closed state however the frames are chosen; the level-0 `flip` is
lower on the registered frames and the two cannot be told apart once the start structure is left out. Pair floors, ATLAS against
implicit closed: flip P = 10 {pairs('P10:flip')}; latent P = 10 {pairs('P10:latent')}. **Against the like-for-like open state neither cell is `below`.**

## What ran

* ATLAS `2wzb_A`: `2wzb_A_analysis.zip` (SHA-256 `b3c2127e...`), three replicas of 100 ns, **1,001 frames each** (frame 0 is the start), 416
  residues, of which **405 are crystal-resolved** and 11 modelled (residue 1 and 132-141). `frames.npz` was checked by an independent
  recomputation (bit-identical coordinates, RMSF within 1.2e-7 A) before it was frozen.
* The tokenizer is the pinned lambda = 10 checkpoint, CPU, on the 405 resolved residues (experiment 08 also tokenized resolved residues
  only); the 416-residue figures are written beside them in `atlas_pgk_pilot.result.json` and are within 0.01 of them at P = 10 for the flip (prediction 5).
* The registered reference is experiment 08's PGK `closed_r1..3` (403 resolved residues, 0.2 ns implicit solvent), **recomputed** from the sealed
  ensemble; the corrected reading adds `open_r1..3` from the same ensembles. **Gates, both passed:** the recomputed pair floors equal the stored `same_pair_means[3:6]` of
  `rvq_md_scores.result.json` with a worst difference of **0.0** (all 11 measures, P = 1, 5, 10); the pilot's whole-chain floors, chance levels
  and RMSF correlations equal experiment 09's `part3.floors_for_chain` with a worst difference of **{d['gates']['part3_function_worst_difference']:.1e}** (the one float32
  measure, `cw3`, at float32 rounding; every float64 quantity agrees to 4e-16; README note 6). The two scripts of the correction have their own gates, both exact to 1e-6 and
  both **0.0**: the ATLAS registered frames, scored again, equal this experiment's stored resolved pair floors, and the implicit registered frames equal experiment 09's stored pair floors, open and closed.
* Frames: P = 1 frame 500; P = 5 frames 0, 250, 500, 750, 1000; P = 10 frames 0, 111, 222, ..., 1000 (registered); the variant without
  the start structure uses frames 501; 1, 251, 501, 750, 1000; 1, 112, 223, 334, 445, 556, 667, 778, 889, 1000. Implicit: the same rule on 100 frames.
* The corrected reading (`all_frames.py`): frames 1 to 1000 of each ATLAS replica in disjoint, evenly spread sets that use every frame once (P = 10: 100 sets of frames k, k + 100, ..., k + 900;
  P = 5: 200 sets; P = 1: 1,000 sets); the implicit replicas the same way over their 100 frames (10, 20 and 100 sets), open and closed. A set's floor is the mean of its three pair floors; a cell is the median and range over sets, and the
  README's three-against-three label is applied to the per-pair means (mean over sets). Every set is in `all_frames_floors.csv`.

## All fifteen cells, as registered (against implicit closed)

Floors are means over the three same-state pairs; `ratio` is ATLAS over implicit closed; the label compares the three ATLAS pair floors
with the three implicit pair floors (`below` = all three smaller than all three; `overlapping` = otherwise). **No p-value is claimed.**

| cell | ATLAS floor | implicit closed floor | ratio | **registered label** | ATLAS floor without start frame | ratio | label without start frame |
|---|---|---|---|---|---|---|---|
{chr(10).join(rows)}

{below_r} of 15 registered cells are `below`, none `above`; without the start frame {below_n} are `below`. **{len(differ)} cells change their label** between the two readings:
{', '.join(c.replace(':', ' ') for c in differ)}. **Three of those ({', '.join(c.replace(':', ' ') for c in differ if c.startswith('P1:'))}) are P = 1 cells, where the start frame
was never in the set: the two readings use frame 500 and frame 501, so those three show how far a label moves when the single frame is
one step along the trajectory, not an effect of the start structure.** The two that are about the start frame are {', '.join(c.replace(':', ' ') for c in differ if not c.startswith('P1:'))}. At P = 5 and 10 the registered ratios are {f(min(R[f'{p}:{m}']['ratio_atlas_over_implicit'] for p in ('P5','P10') for m in ('flip','latent','z_pool','jaccard')), 2)} to {f(max(R[f'{p}:{m}']['ratio_atlas_over_implicit'] for p in ('P5','P10') for m in ('flip','latent','z_pool','jaccard')), 2)} for `flip`, `latent`, `z_pool` and `jaccard`
and {f(R['P10:flip3']['ratio_atlas_over_implicit'], 2)} to {f(R['P5:flip3']['ratio_atlas_over_implicit'], 2)} for `flip3`; without the start frame {f(min(N[f'{p}:{m}']['ratio_atlas_over_implicit'] for p in ('P5','P10') for m in MEASURES), 2)} to {f(max(N[f'{p}:{m}']['ratio_atlas_over_implicit'] for p in ('P5','P10') for m in MEASURES), 2)}; at P = 1 (registered) they are {f(min(R[f'P1:{m}']['ratio_atlas_over_implicit'] for m in MEASURES), 2)} to {f(max(R[f'P1:{m}']['ratio_atlas_over_implicit'] for m in MEASURES), 2)}.

The start frame is part of the explanation but not all of it: leaving it out moves the P = 10 ratios from {f(R['P10:flip']['ratio_atlas_over_implicit'], 2)} to {f(N['P10:flip']['ratio_atlas_over_implicit'], 2)} (flip) and
from {f(R['P10:latent']['ratio_atlas_over_implicit'], 2)} to {f(N['P10:latent']['ratio_atlas_over_implicit'], 2)} (latent); the rest is a real difference between the two sets of replicas of whatever cause.

## All fifteen cells, every frame, against implicit open and closed (added 2026-12-26)

Median over sets (range in brackets); `ratio` is the ATLAS median over the implicit median; the labels are the README's three-against-three rule on per-pair means. **No p-value is claimed:** sets share replicas and frames, the implicit
side has 10 sets at P = 10 and 20 at P = 5, and its sets span 0.2 ns where ATLAS's span 100 ns.

| cell | ATLAS (sets) | implicit open | implicit closed | ratio vs open | ratio vs closed | label vs open | label vs closed |
|---|---|---|---|---|---|---|---|
{chr(10).join(corrected_rows)}

## The other readings

* **The floor falls with P** in ATLAS for all five measures (P = 10 below P = 1, and P = 5 below P = 1), as it does in the implicit closed state.
* **The floor tracks flexibility: no.** The RMSF correlation at P = 10 is {f(rho['P10:flip']['rho'], 2)} (flip), {f(rho['P10:flip3']['rho'], 2)} (flip3), {f(rho['P10:latent']['rho'], 2)} (latent),
  {f(rho['P10:z_pool']['rho'], 2)} (z_pool), {f(rho['P10:jaccard']['rho'], 2)} (jaccard); none reaches +0.3 and none is below -0.2 or above +0.2 in any of the 15 cells. Descriptive, one chain, no p-value.
* **Chance level of the level-0 flip:** {f(d['atlas']['resolved']['P10']['chance_flip'])} in ATLAS at P = 10 ({f(d['implicit_closed']['P10']['chance_flip'])} implicit): a replica pair that
  matched at random would almost never share a level-0 code, so the same-state floor of about 0.3 to 0.6 is far from chance in both.
* **The three extra measures** (resolved, ATLAS / implicit closed; registered frames): at P = 10 `codeword` {extra('P10', 'codeword')[0]:.2f} / {extra('P10', 'codeword')[1]:.2f}, `cw3` {extra('P10', 'cw3')[0]:.2f} / {extra('P10', 'cw3')[1]:.2f},
  `descriptor` {extra('P10', 'descriptor')[0]:.2f} / {extra('P10', 'descriptor')[1]:.2f}; the same direction (lower in ATLAS), no labels made.
* **Replica drift (context only, read after scoring, none dropped):** ATLAS's own RMSD table gives a mean of {rmsd['R1']['mean_A']:.2f}, {rmsd['R2']['mean_A']:.2f} and {rmsd['R3']['mean_A']:.2f} A
  for R1, R2, R3 and a maximum of {rmsd['R1']['max_A']:.2f}, {rmsd['R2']['max_A']:.2f}, {rmsd['R3']['max_A']:.2f} A (from the open-like start, not from the crystal): the replicas move a good deal away from the start, and the floor does not fall as they do
  (see the corrected reading above).

## Predictions, scored as written (registered frames, against implicit closed)

The predictions named the closed state and the registered frames; they are scored on those and not re-scored after the correction.

| | what I wrote | observed | right? |
|---|---|---|---|
| 1 | flip P = 10: above 50%, overlapping 40%, below 10% | below | **wrong** (I gave it 10%) |
| 2 | latent P = 10: above 55%, overlapping 35%, below 10% | below | **wrong** (10%) |
| 3 | the floor is lower at P = 10 than P = 1 for all five measures: 85% | yes, all five | right |
| 4 | at least three of five RMSF correlations at P = 10 reach +0.3: 50% | none does | **wrong** |
| 5 | whole-chain and resolved flip floors at P = 10 within 0.03: 70% | {P['5_whole_vs_resolved_flip_P10_within_0.03']['difference']:+.3f} | right |
| 6 | chance level of the flip above 0.8 at every P: 70% | {min(P['6_chance_flip_above_0.8_at_every_P']['chance_flip'].values()):.3f} or more | right |

Three of six. The two I was most wrong about were the direction of the floor: I expected a hundred times as much time in water to
decorrelate the replicas more. My guess for why it did not (ten frames spread over 100 ns of the same basin may make two replicas'
ensembles look more alike than ten frames from 0.2 ns do) was not tested here.

## What this does and does not show

* It shows that for this chain the floor does not shrink toward zero in explicit solvent over 100 ns: at P = 10 the `flip` floor is {f(AC['P10:flip']['atlas']['median'])} (all {AC['P10:flip']['atlas']['sets']} sets between {f(AC['P10:flip']['atlas']['min'])} and {f(AC['P10:flip']['atlas']['max'])}), against {f(AC['P10:flip']['implicit_open']['median'])} in the implicit open replicas.
  So the implicit-solvent same-state floor of experiments 05 and 08 is not an artefact that disappears with longer, explicit-solvent runs, for this PGK1 chain.
* At a matched state it shows **no clear lower floor for `flip`, `latent` and `z_pool`**: at P = 10 their ratios to the implicit open replicas are {f(AC['P10:latent']['ratio_atlas_over_open'], 2)} to {f(AC['P10:flip']['ratio_atlas_over_open'], 2)} and the cells overlap. `jaccard` ({f(AC['P10:jaccard']['ratio_atlas_over_open'], 2)}) and `flip3` ({f(AC['P10:flip3']['ratio_atlas_over_open'], 2)}) are `below`.
  The lower floor of the registered reading is in large part the difference between the two implicit states, which is {round((1 - AC['P10:flip']['ratio_open_over_closed_implicit']) * 100)}% at P = 10 `flip`.
* It does **not** show why the floors differ where they do: the force field, the water, the length, the way the loop and the start were built, the frame spacing, the ligands (none in either) and
  the equilibration all differ (README, table). Pairs share replicas; no test.
* "The open state" here is not 2XE6: the chain starts {f(S['frame0']['rmsd_to_entry_A']['2XE6'], 2)} A from it, is about 3 A from it at the median frame, and the implicit open replicas were started from 2XE6 without its 3-phosphoglycerate.
* It says nothing about other chains; Part 3 asked for at least 15 and has one, so the start-frame gate has been run on one chain. Prediction 6 of experiment 09 stays not scored.
* Whether the open and the closed state of PGK could still be told apart in explicit solvent is **not shown**, and this chain cannot show it: none of its frames is nearer the closed entry.
  That needs a closed-state trajectory of 2WZB in explicit solvent (a pilot is being prepared; nothing has been run on it).
* The frame choice matters here more than usual: the shared start frame lowers the registered P = 5 and P = 10 floors by construction, and
  experiment 08's implicit replicas do not share one. That is why the registered headline `flip` cell is "not settled".
"""
(OUT / "report.md").write_text(text)
print(f"wrote {(OUT / 'report.md').relative_to(PROJECT.parents[1])} ({len(text)} bytes)")
