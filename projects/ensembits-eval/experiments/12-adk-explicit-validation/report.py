"""Experiment 12's report: tables, the eight predictions scored, two figures. Run after `run.py score`:

    .venvs/ensembits-eval/bin/python -I experiments/12-adk-explicit-validation/report.py

It only reads `results/12-adk-explicit-validation/physical.result.json`, `scores.result.json`, `traces_1ns.csv`, `bench.json` (a copy of the one in the dataset) and, when it exists,
`image_check.result.json`, and experiment 09's stored AdK numbers and experiment 05's stored verdicts (the implicit-solvent side of the solvent-effect comparison), and writes
`report.md`, `predictions.json`, `fig1_traces.*`, `fig2_floors.*`. The readings of the predictions it applies are items 6 to 9 under "Changes after this was frozen" in README.md.
It was part of the code frozen by `run.py freezedata`; it has been edited since, for the reasons and on the dates listed under that heading ("report.py, corrected"): text and
columns only, no score and no prediction changed (`scores.result.json`, `physical.result.json` and `predictions.json` are byte-identical before and after). The last edit
(2026-12-27, late) added the "Corrections after the scores" section, which restates the six corrected points with the numbers read back out of the result files.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
OUT = PROJECT / "results" / "12-adk-explicit-validation"
E05 = PROJECT / "results" / "05-multiframe-hinge-benchmark"
E09 = PROJECT / "results" / "09-arxiv-closure"
IMPLICIT_FLIP_FLOOR = 0.471183800623053                      # experiment 05, AdK, P = 10, level-0 flip same-state mean (rvq_md_scores.result.json)
SPEARMAN_LIMIT = 0.786                                      # 5% two-sided, seven points
HORIZONS = ("H0.2", "H10", "H25", "H70")
BLOCKS = tuple(f"B{k}" for k in range(1, 8))
REPLICAS = ("4AKE_r1", "4AKE_r2", "4AKE_r3", "1AKE_r1", "1AKE_r2", "1AKE_r3")
OPEN_COLOUR, CLOSED_COLOUR = "#0072B2", "#D55E00"           # validated: ALL CHECKS PASS, 2 slots, light surface


def f(x, n=3) -> str:
    return "n/a" if x is None else f"{x:.{n}f}"


def read(path: Path):
    return json.loads(path.read_text())


def spearman(x, y) -> float:
    rx, ry = np.argsort(np.argsort(x)).astype(float), np.argsort(np.argsort(y)).astype(float)
    return float(np.corrcoef(rx, ry)[0, 1])


def implicit_reference() -> dict:
    stored = read(E09 / "rvq_md_scores.result.json")["proteins"]["adk"]["choices"]
    out = {}
    for name in ("P1", "P5", "P10"):
        fl, ho = stored[name]["floors"], stored[name]["held_out"]
        pair = fl["flip"]["same_pair_means"]
        out[name] = {"flip_same_mean": fl["flip"]["same_mean"], "flip_same_open": float(np.mean(pair[:3])), "flip_same_closed": float(np.mean(pair[3:])),
                     "flip_between": fl["flip"]["between_mean"], "latent_same_mean": fl["latent"]["same_mean"], "latent_between": fl["latent"]["between_mean"],
                     "held_latent": ho["latent"]["score"], "held_flip": ho["flip"]["score"]}
    return out


def implicit_verdicts() -> dict:
    """Experiment 05's own verdict of `latent` against `flip` for AdK on the evenly spaced frames, from its stored verdicts.csv (what the paper's Table 14 calls Q at P = 10)."""
    out = {}
    with open(E05 / "verdicts.csv", newline="") as handle:
        for row in csv.DictReader(handle):
            if (row["protein"], row["lead"], row["test"], row["comparator"], row["basis"]) == ("adk", "latent", "level", "flip", "even") and row["at"] in ("P1", "P5", "P10"):
                out[row["at"]] = f"{row['verdict']} ({float(row['mean_gap']):+.3f})"
    if sorted(out) != ["P1", "P10", "P5"]:
        raise SystemExit("experiment 05's verdicts.csv has no even-frame latent-against-flip row for AdK at each of P1, P5, P10")
    return out


MEASURES_P10 = (("flip", "level-0 flip (L0)"), ("flip2", "flip, L0 + L1"), ("flip3", "flip, L0 + L1 + L2"), ("codeword", "c0 (level-0 codeword distance)"), ("cw2", "c0 + c1"),
                ("cw3", "c0 + c1 + c2"), ("latent", "latent"), ("z_pool", "z_pool (mean of single-frame latents)"), ("jaccard", "16-NN Jaccard"), ("descriptor", "descriptor"), ("angle", "torsion angle"))


def main() -> int:
    physical, scores = read(OUT / "physical.result.json"), read(OUT / "scores.result.json")
    layer, g0 = physical["layer_a"], physical["g0"]
    W = scores["windows"]
    implicit = implicit_reference()
    implicit_verdict = implicit_verdicts()
    lines = []
    out = lines.append

    def held_text(h: str) -> str:
        v = layer["horizons"][h]["state_held"]
        return f"4AKE {'held' if v['4AKE'] else 'NOT held'}, 1AKE {'held' if v['1AKE'] else 'NOT held'}"

    out("# Experiment 12: AdK in explicit solvent, 3 x 70 ns per state\n")
    out(f"Frames: not a platform ensemble ({physical['no_frames_because']}). Tokenizer: `bioemu_cath_misato_lam10` at the pinned commit (`model` in `scores.result.json`). "
        f"README frozen above SHA-256 `{physical['readme_sha256_above_the_changes_heading'][:16]}...`; reproduction gate against experiment 09's stored AdK numbers: "
        f"largest difference {scores['reproduction_gate']['largest_difference']:.1e} (limit {scores['reproduction_gate']['limit']:g}).\n")

    out("## Layer A: do the two states stay two states\n")
    start_rmsd = layer["horizons"]["H70"]["start_rmsd_A"]
    out(f"The two crystals are {f(physical['crystal_ca_rmsd_A'], 2)} A apart over all 214 Calpha (G0 uses these) and {f(start_rmsd, 2)} A apart over the 204 Calpha that C1, C2 and the drift labels use "
        f"(five residues left out at each end, as in experiment 05; the paper's Table 10 has this one). The \"crystal gap\" of the C2 columns below is the second. "
        f"Rg {f(physical['crystal_rg_A']['4AKE'], 2)} (4AKE) and {f(physical['crystal_rg_A']['1AKE'], 2)} A (1AKE).\n")
    out("**G0** (frame 0 of production nearer its own crystal and within 2.0 A):\n")
    out("| replica | RMSD to 4AKE (A) | RMSD to 1AKE (A) | Rg (A) | G0 |\n|---|---|---|---|---|")
    for n in REPLICAS:
        v = g0[n]
        out(f"| {n} | {f(v['rmsd_4AKE_A'], 2)} | {f(v['rmsd_1AKE_A'], 2)} | {f(v['rg_A'], 2)} | {'pass' if v['passes'] else 'FAIL'} |")
    out("\n**C1, C2 and the drift labels per horizon** (C1: every replica at least 90% of its frames nearer its own crystal; C2: between-state median RMSD at least 1.25 x within-state and at least half the crystal gap; "
        "labels: h = holds, c = crosses, m = mixed):\n")
    out("| horizon | C1 | C2 | between / within | between / crystal gap | " + " | ".join(REPLICAS) + " | states held |\n|---|---|---|---|---|" + "---|" * 6 + "---|")
    for h, v in layer["horizons"].items():
        out(f"| {h} | {'yes' if v['c1_own_side'] else 'no'} | {'yes' if v['c2_gap_kept'] else 'no'} | {f(v['between_over_within'], 3)} | {f(v['between_over_start'], 3)} | "
            + " | ".join(f"{v['replicas'][n]['label']} ({f(v['replicas'][n]['closer_to_own_start'], 2)})" for n in REPLICAS) + f" | {held_text(h)} |")
    out("\nIn brackets: the share of the window's frames nearer the replica's own crystal.\n")
    out("**R3** (completed, mean T within 310 +/- 2 K, nothing non-finite, mean box volume of 60-70 ns within 3% of 10-20 ns):\n")
    out("| replica | mean T (K) | volume change | R3 |\n|---|---|---|---|")
    for n in REPLICAS:
        v = layer["r3"][n]
        out(f"| {n} | {f(v['mean_T_K'], 2)} | {100 * v['volume_change']:+.2f}% | {'pass' if v['passes'] else 'FAIL'} |")
    means = [layer["r3"][n]["mean_T_K"] for n in REPLICAS]
    bench = read(OUT / "bench.json")["states"]
    out(f"\nThe six mean temperatures run from {min(means):.2f} to {max(means):.2f} K, on average {np.mean(means) - 310.0:+.2f} K from the 310 K target: inside the registered limit, and the same in both states, "
        f"so it is a steady offset and not noise or drift. The cause is not established. The 2 fs against 4 fs check of the gate (`bench.json`, one 20 ps window of 20 samples for each step) does not account for it: "
        f"1AKE read {bench['1AKE']['windows_20ps']['2fs']['mean_T_K']:.2f} K at 2 fs and {bench['1AKE']['windows_20ps']['4fs']['mean_T_K']:.2f} K at 4 fs; "
        f"4AKE read {bench['4AKE']['windows_20ps']['2fs']['mean_T_K']:.2f} K at 2 fs and {bench['4AKE']['windows_20ps']['4fs']['mean_T_K']:.2f} K at 4 fs. "
        f"A window of 20 samples cannot tell a difference of about 1 K from noise.\n")

    image_path = OUT / "image_check.result.json"
    image = read(image_path)["replicas"] if image_path.exists() else None
    if image is not None:
        out("\n**Distance of the protein to its own periodic image** (`image_check.py`; *not registered, run after the scores*; protein heavy atoms; nonbonded cutoff 1.0 nm; "
            "closest approach in the window, then the share of the window's frames under 1.0 nm):\n")
        out("| replica | box edge (nm) | H0.2 | H10 | H25 | H70 | first frame under 1.0 nm (ns) | first frame nearer the other crystal (ns) | frames given at H0.2 / H10, P = 10 (closest, nm) |\n|---|---|---|---|---|---|---|---|---|")
        for n in REPLICAS:
            v = image[n]
            cells = [f"{v['windows'][h]['min_nm']:.2f} ({100 * v['windows'][h]['share_within_cutoff']:.0f}%)" for h in ("H0.2", "H10", "H25", "H70")]
            first = lambda x: "-" if x is None else f"{x:.2f}"
            given = v["frames_given_to_the_tokenizer"]
            out(f"| {n} | {v['lattice_vector_mean_nm']:.2f} | " + " | ".join(cells) + f" | {first(v['first_frame_within_cutoff_ns'])} | {first(v['first_frame_nearer_other_crystal_ns'])} | "
                f"{given['H0.2']['P10']['min_nm']:.2f} / {given['H10']['P10']['min_nm']:.2f} |")
        out(f"\nThe boxes were sized per structure, 1.0 nm of water around the start structure, and the closed state's box is smaller (Rg {physical['crystal_rg_A']['1AKE']:.2f} A against {physical['crystal_rg_A']['4AKE']:.2f} A). Once apo 1AKE opens "
            "(r1 and r3), it is within the cutoff of its own image for much of the run, and r1 is already there before it is nearer the open crystal. 4AKE never is. "
            "**This was not checked before the launch.** What it does and does not change: the frames of H0.2 are all farther than 1.0 nm from an image; at H10 one frame of the 60 that P = 10 gives "
            "(1AKE_r1, 0.98 nm) is not; the 1AKE windows H25 and H70 and blocks B2 to B7 are not clean, so the drift labels there describe this box and not only the protein, and whether the closed "
            "state would stay closed longer in a larger box is **not known**. No score above changes.\n")

    out("\n## Layer B: what Ensembits says\n")
    out("Level-0 `flip` and `latent`, same-state floor (three replica pairs per state), between-state distance, pair AUC, and the held-out score over the 36 triples with the verdict of `latent` against `flip`. "
        "`chance` is the chance level of a flip (matching at random at the ensembles' token usage). **A horizon at which a state is not held is labelled; its numbers are not read as the tokenizer's behaviour on two separate states.**\n")
    for choice in ("P1", "P5", "P10"):
        out(f"### {choice} (even)\n")
        out("| horizon | states | flip floor open / closed / mean | flip between | flip pair AUC | latent floor mean | latent between | held-out latent / flip | latent vs flip | chance |\n|---|---|---|---|---|---|---|---|---|---|")
        iv = implicit[choice]
        out(f"| *0.2 ns implicit (exp 05)* | both held (exp 05) | {f(iv['flip_same_open'])} / {f(iv['flip_same_closed'])} / {f(iv['flip_same_mean'])} | {f(iv['flip_between'])} | - | {f(iv['latent_same_mean'])} | {f(iv['latent_between'])} | "
            f"{f(iv['held_latent'])} / {f(iv['held_flip'])} | {implicit_verdict[choice]} | - |")
        for h in HORIZONS:
            c = W[h]["choices"][choice]
            fl, la, ho = c["floors"]["flip"], c["floors"]["latent"], c["held_out"]
            label = "both held" if layer["horizons"][h]["both_states_held"] else "**" + held_text(h) + " (mixed)**"
            out(f"| {h} | {label} | {f(fl['same_mean_open'])} / {f(fl['same_mean_closed'])} / {f(fl['same_mean'])} | {f(fl['between_mean'])} | {f(fl['pair_auc'], 2)} | {f(la['same_mean'])} | {f(la['between_mean'])} | "
                f"{f(ho['latent']['score'])} / {f(ho['flip']['score'])} | {c['verdicts']['latent_vs_flip']['verdict']} ({c['verdicts']['latent_vs_flip']['mean']:+.3f}) | {f(c['chance_flip'], 3)} |")
        out("")
    out("### Every measure at P = 10 (even): same-state floor and held-out score, at H0.2 and H10 beside experiment 05's implicit-solvent run\n")
    out("Floor = mean over the six same-state replica pairs; held-out = the score over the 36 triples. Distances are in each measure's own units, so read across a row and not down a column. "
        "L0, L1, L2 are the three levels of the quantizer; `flip` is the share of residues whose code differs, `c0..c2` the distance between summed codewords.\n")
    out("| measure | floor, implicit | floor, H0.2 | floor, H10 | held-out, implicit | held-out, H0.2 | held-out, H10 |\n|---|---|---|---|---|---|---|")
    stored10 = read(E09 / "rvq_md_scores.result.json")["proteins"]["adk"]["choices"]["P10"]
    for key, label in MEASURES_P10:
        cells = [(stored10["floors"][key]["same_mean"], stored10["held_out"][key]["score"])]
        cells += [(W[h]["choices"]["P10"]["floors"][key]["same_mean"], W[h]["choices"]["P10"]["held_out"][key]["score"]) for h in ("H0.2", "H10")]
        out(f"| {label} | " + " | ".join(f(c[0]) for c in cells) + " | " + " | ".join(f(c[1]) for c in cells) + " |")
    out("")
    out("### The P = 1 floor in seven 10 ns blocks (single middle frame per replica; level-0 `flip`)\n")
    out("| block | 4AKE floor | 1AKE floor | labels (4AKE r1-3 / 1AKE r1-3) |\n|---|---|---|---|")
    trend = {"4AKE": [], "1AKE": []}
    for b in BLOCKS:
        fl = W[b]["choices"]["P1"]["floors"]["flip"]
        trend["4AKE"].append(fl["same_mean_open"])
        trend["1AKE"].append(fl["same_mean_closed"])
        labs = "".join(layer["horizons"][b]["replicas"][n]["label"][0] for n in REPLICAS)
        out(f"| {b} | {f(fl['same_mean_open'])} | {f(fl['same_mean_closed'])} | {labs[:3]} / {labs[3:]} |")

    # ---- predictions, by the readings registered in the README ----
    held_at = {h: layer["horizons"][h]["state_held"] for h in layer["horizons"]}
    h70 = layer["horizons"]["H70"]["replicas"]
    flip_p10 = {h: W[h]["choices"]["P10"]["floors"]["flip"] for h in HORIZONS}
    holds_both = [s for s in ("4AKE", "1AKE") if held_at["H0.2"][s] and held_at["H70"][s]]
    rises = {s: bool(flip_p10["H70"]["same_mean_open" if s == "4AKE" else "same_mean_closed"] > flip_p10["H0.2"]["same_mean_open" if s == "4AKE" else "same_mean_closed"]) for s in holds_both}
    throughout = {s: all(layer["horizons"][b]["replicas"][f"{s}_r{k}"]["label"] == "holds" for b in BLOCKS for k in (1, 2, 3)) for s in ("4AKE", "1AKE")}
    rho = {s: spearman(list(range(1, 8)), trend[s]) for s in trend}
    notrend = {s: bool(abs(rho[s]) < SPEARMAN_LIMIT) for s in trend}
    evaluable8 = [s for s in trend if throughout[s]]
    predictions = {
        "1_G0_all_six": {"observed": all(g0[n]["passes"] for n in REPLICAS), "p": 0.90},
        "2_all_4AKE_hold_at_H70": {"observed": held_at["H70"]["4AKE"], "labels": {n: h70[n]["label"] for n in REPLICAS[:3]}, "p": 0.80},
        "3a_all_1AKE_hold_at_H70": {"observed": held_at["H70"]["1AKE"], "labels": {n: h70[n]["label"] for n in REPLICAS[3:]}, "p": 0.35},
        "3b_at_least_one_1AKE_crosses_at_H70": {"observed": any(h70[n]["label"] == "crosses" for n in REPLICAS[3:]), "p": 0.45},
        "4_H0.2_all_hold_and_C2": {"observed": bool(all(layer["horizons"]["H0.2"]["replicas"][n]["label"] == "holds" for n in REPLICAS) and layer["horizons"]["H0.2"]["c2_gap_kept"]), "p": 0.90},
        "5_flip_floor_H0.2_P10_below_0.471": {"observed": bool(flip_p10["H0.2"]["same_mean"] < IMPLICIT_FLIP_FLOOR), "value": flip_p10["H0.2"]["same_mean"], "implicit": IMPLICIT_FLIP_FLOOR, "p": 0.70},
        "6_floor_H70_above_H0.2_for_states_holding_both": ({"observed": all(rises.values()), "states": holds_both, "rises": rises, "p": 0.75} if holds_both
                                                          else {"observed": None, "not_evaluable": "no state holds at both H0.2 and H70", "p": 0.75}),
        "7_latent_adds_over_flip_at_H0.2_P10": {"observed": W["H0.2"]["choices"]["P10"]["verdicts"]["latent_vs_flip"]["verdict"] == "adds",
                                                "verdict": W["H0.2"]["choices"]["P10"]["verdicts"]["latent_vs_flip"], "p": 0.75},
        "8_P1_floor_no_trend_over_B1_B7": ({"observed": all(notrend[s] for s in evaluable8), "states_scored": evaluable8, "spearman": rho, "p": 0.60} if evaluable8
                                           else {"observed": None, "not_evaluable": "no state holds in every block", "shown_not_scored": {"spearman": rho, "no_trend_by_the_limit": notrend}, "holds_throughout": throughout, "p": 0.60}),
    }
    out(f"\nEach block value is the mean of three same-state pairs, so it is noisy; read it as a description. 4AKE's floor goes from {trend['4AKE'][0]:.3f} (B1) to {trend['4AKE'][3]:.3f} (B4) and stays between "
        f"{min(trend['4AKE'][3:]):.3f} and {max(trend['4AKE'][3:]):.3f} after that; 1AKE's stays between {min(trend['1AKE']):.3f} and {max(trend['1AKE']):.3f} throughout. The rank correlation with the block number "
        f"is {rho['4AKE']:+.2f} (4AKE) and {rho['1AKE']:+.2f} (1AKE), both under the limit of {SPEARMAN_LIMIT} for seven points, and neither is scored (prediction 8). 4AKE_r2 is mixed in B5, "
        f"and from B2 on the 1AKE blocks have both the drift and the image contacts above.")
    out("\n## The predictions, scored (eight, prediction 3 in two parts, so nine rows)\n")
    out("| # | prediction (confidence) | observed |\n|---|---|---|")
    for key, v in predictions.items():
        text = "not evaluable: " + v["not_evaluable"] if v["observed"] is None else ("true" if v["observed"] else "false")
        out(f"| {key} | ({int(100 * v['p'])}%) | **{text}** |")
    out("\n## How to read this (limits)\n")
    out("* **AdK is the calibration protein**, not an unseen one: nothing here enters the blind macro or its P = 10 reading.")
    out("* **The comparison with experiment 05 is across a settings change** (solvent, time step, thermostat, barostat, box) and is described, not subtracted into a verdict about the tokenizer. "
        "The frame spacing at H0.2 is **not** one of the differences that matters: the explicit window has 20 frames 10 ps apart (10 to 200 ps) and experiment 05's has 100 frames 2 ps apart, "
        "but the evenly spaced P = 10 spreads over the whole window in both (`backbone.choose_frames`, `np.linspace`), so it picks frames 10, 30, 50, 70, 90, 120, 140, 160, 180 and 200 ps here, "
        "about 21 ps apart, and 0, 22, 44 ... 198 ps there, 22 ps apart. (An earlier version of this line said about 10 ps apart here; that was wrong.)")
    p1 = {h: W[h]["choices"]["P1"]["floors"]["flip"]["same_mean"] for h in ("H0.2", "H10")}
    lat10 = {h: W[h]["choices"]["P10"]["held_out"]["latent"]["score"] for h in ("H0.2", "H10")}
    out("* **H0.2 is the window that looks cleanest, and it is not a trend.** Its same-state floor is lower and its held-out scores higher than at H10 and than experiment 05's "
        f"(level-0 flip floor at P = 1: {p1['H0.2']:.3f} against {p1['H10']:.3f} and {implicit['P1']['flip_same_mean']:.3f}; held-out latent at P = 10: {lat10['H0.2']:.3f} against {lat10['H10']:.3f} and {implicit['P10']['held_latent']:.3f}), "
        "while H10 and experiment 05 are close to each other. "
        "So the step is between the first 0.2 ns and the rest, not between water models, and H0.2 against H10 is not the tokenizer getting worse with time. These frames are 10 to 200 ps after the restraint "
        "was released, of replicas that started from one structure and had little time to differ. That is a reading, not a test; it was not tested here.")
    out("* **The box of 1AKE is too small once the protein opens**, see the image table in Layer A. It was not checked before the launch. H0.2 and H10 (bar one frame) are clean; H25, H70 and B2 to B7 of 1AKE are not, "
        "and the reading that the apo closed state is **not held beyond about 10 ns in this model** is **withdrawn**: the box contact and the opening cannot be separated here (correction 2 below).")
    out(f"* **Mean kinetic temperature is {np.mean(means):.2f} K in the six replicas** ({min(means):.2f} to {max(means):.2f} K), {100 * (np.mean(means) / 310.0 - 1):+.1f}% off the 310 K target and inside R3's registered 310 +/- 2 K (R3 table). "
        "The cause is **not isolated**; two candidates, neither of them tested here, are named in correction 3 below, and the 4 fs step alone is not blamed.")
    out("* **Where a state is not held** (1AKE from H25, the blocks B2 to B7), the Layer B numbers are labelled mixed; a between-state distance that falls to the same-state floor there is what two states that have merged would give, and is not read as a tokenizer failure.")
    out("* **One solvated start per state**, three replicas that differ by velocities and thermostat noise; 70 ns samples neither the whole open-closed transition nor an equilibrium; the closed state is **apo** (Ap5A, which holds 1AKE closed in the crystal, is not here); TIP3P and ff14SB.")
    out("* **Prediction 8 is not evaluable under the registered reading** (no state holds in every block, because 4AKE_r2 is mixed in B5); the Spearman correlations of the P = 1 floor with the block number are shown in `predictions.json` and do not score it.")

    # ---- the corrections made after the scores, restated here from the result files ----
    out("\n## Corrections after the scores (dated 2026-12-27)\n")
    out("Six points were put right after the scores existed. README.md carries them dated and in full under \"Changes after this was frozen\" (the notes of 2026-12-27 evening and late); this section "
        "restates them with the numbers read back out of the result files, so that the report does not have to be read beside the README. **No score and no prediction changed**: `physical.result.json`, "
        "`scores.result.json`, `predictions.json`, `scores.csv`, `layer_a.csv`, `g0.csv`, `traces_1ns.csv`, `bench.json` and `image_check.result.json` are byte-identical before and after each of them "
        "(checked with `cmp`); this file and the two figures are the only outputs that changed.\n")
    chosen = W["H0.2"]["choices"]["P10"]["frames"]["open_r1"]
    ps = [(i + 1) * 10 for i in chosen]
    out(f"1. **Frame spacing at H0.2.** The evenly spaced P = 10 of H0.2 is frames {', '.join(str(i) for i in chosen)} (`windows.H0.2.choices.P10.frames` in `scores.result.json`), that is "
        f"{', '.join(str(t) for t in ps)} ps of production: a mean gap of {np.diff(ps).mean():.1f} ps over {ps[-1] - ps[0]} ps. Experiment 05's 100 frames 2 ps apart give 0, 22 ... 198 ps under the same rule "
        "(`backbone.choose_frames`, `np.linspace` over the whole window), a gap of 22.0 ps over 198 ps.")
    out("   An earlier version of this report said the explicit frames were \"about 10 ps apart\" and named the spacing as a confound of prediction 5. The two spacings agree to within a picosecond, so "
        "there is no such confound; prediction 5 compares floors and is unaffected either way.")
    if image is not None:
        r1, r2, r3 = (image[f"1AKE_r{k}"] for k in (1, 2, 3))
        mins = " / ".join(f"{v['min_nm']:.3f}" for v in (r1, r2, r3))
        at = " / ".join(f"{v['min_at_ns']:.2f}" for v in (r1, r2, r3))
        firsts = " / ".join(f"{v['first_frame_within_cutoff_ns']:.2f}" for v in (r1, r2, r3))
        shares = " / ".join(f"{100 * v['windows']['H70']['share_within_cutoff']:.1f}%" for v in (r1, r2, r3))
        open_mins = " / ".join(f"{image[f'4AKE_r{k}']['min_nm']:.3f}" for k in (1, 2, 3))
        h02_closest = min(image[n]["windows"]["H0.2"]["min_nm"] for n in REPLICAS)
        h10_given = sorted(image[n]["frames_given_to_the_tokenizer"]["H10"]["P10"]["min_nm"] for n in REPLICAS)
        out(f"2. **Withdrawn: \"the apo closed state is not held beyond about 10 ns in this model\".** All three 1AKE replicas reach their own periodic image: closest approach {mins} nm "
            f"(r1 / r2 / r3) at {at} ns, first frame under the 1.0 nm nonbonded cutoff at {firsts} ns, and {shares} of the 70 ns under it (`image_check.result.json`). r1 is under the cutoff at "
            f"{r1['first_frame_within_cutoff_ns']:.2f} ns, before it is nearer the open crystal at {r1['first_frame_nearer_other_crystal_ns']:.2f} ns, so an opening that shrinks the clearance and a contact that "
            "may push the opening cannot be separated in this box. The sentence stays in the README's results note of 2026-12-27 with a pointer beside it, and is not read as a finding about AdK.")
        out(f"   What stays: 4AKE never comes closer than {open_mins} nm and is clean at every horizon; H0.2 is clean in all six replicas (closest {h02_closest:.3f} nm); of the 60 frames that P = 10 gives at H10, "
            f"one is under the cutoff ({h10_given[0]:.3f} nm, 1AKE_r1) and the next closest is {h10_given[1]:.3f} nm. What is confounded: 1AKE at H25, H70 and B2 to B7, the Layer B numbers at those windows "
            "(already labelled mixed), predictions 3a and 3b, which are kept in the table as registered but no longer test the model, and the `adds` to `reflects` change at H70.")
    out(f"3. **Temperature, with the cause left open.** The six mean kinetic temperatures are {np.mean(means):.2f} K ({min(means):.2f} to {max(means):.2f} K, `r3` in `physical.result.json`) against the 310 K "
        f"target, {100 * (np.mean(means) / 310.0 - 1):+.1f}%, inside R3's registered 310 +/- 2 K. Two candidates, **neither tested here**: OpenMM's `LangevinMiddleIntegrator` uses the LFMiddle "
        "discretization, which \"returns half step (leapfrog) velocities\" (its own documentation, read 2026-12-27; what that does to the kinetic temperature a reporter prints is not stated there), "
        "and the 4 fs step with hydrogen mass repartitioning.")
    out(f"   The gate's windows do not separate them: one 20 ps window per state and step gave 1AKE {bench['1AKE']['windows_20ps']['2fs']['mean_T_K']:.2f} K at 2 fs and "
        f"{bench['1AKE']['windows_20ps']['4fs']['mean_T_K']:.2f} K at 4 fs, 4AKE {bench['4AKE']['windows_20ps']['2fs']['mean_T_K']:.2f} and {bench['4AKE']['windows_20ps']['4fs']['mean_T_K']:.2f} K "
        "(`bench.json`), so the 4 fs step alone is not blamed and the offset is not isolated.")
    out(f"4. **{f(physical['crystal_ca_rmsd_A'], 4)} A against {f(start_rmsd, 4)} A.** The first is the Calpha RMSD of the two crystals over all 214 Calpha (`crystal_ca_rmsd_A`), which G0 uses; the second is the same "
        f"two structures over the 204 Calpha left after five residues are dropped at each end (`start_rmsd_A`), which C1, C2, the drift labels and experiment 05's Table 10 use. Both are in `physical.result.json`.")
    out("   Neither corrects the other: they differ by the trimming alone, and the \"crystal gap\" column of the C2 table above is the second.")
    h70w = layer["horizons"]["H70"]
    out(f"5. **The H70 C2 ratios, unrounded.** between / within is {h70w['between_over_within']:.4f} against the registered 1.25 and between / crystal gap {h70w['between_over_start']:.4f} against 0.5: "
        "C2 fails at H70 on the first clause alone, and it fails narrowly.")
    out("   An earlier version of this report printed that ratio as 1.25 beside a \"no\"; the table above now prints three decimals and this line four.")
    out("6. **The heading over the prediction table** reads eight predictions and nine rows, because prediction 3 was registered in two parts and each part is scored on its own (3a, 3b).")
    out("   The README's results note of 2026-12-27 still heads the same nine rows \"The eight predictions\"; that note is below the freeze heading and the correction is dated under it rather than rewritten over it.")
    json.dump(predictions, open(OUT / "predictions.json", "w"), indent=1, default=float)
    (OUT / "report.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {(OUT / 'report.md').relative_to(PROJECT.parents[1])}")

    # ---- figures ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = list(csv.DictReader(open(OUT / "traces_1ns.csv", newline="")))
    fig, axes = plt.subplots(2, 3, figsize=(11, 5.6), sharex=True, sharey=True)
    for ax, n in zip(axes.flat, REPLICAS):
        r = [x for x in rows if x["replica"] == n]
        t = [float(x["block_end_ns"]) for x in r]
        ax.plot(t, [float(x["rmsd_4AKE_A"]) for x in r], color=OPEN_COLOUR, lw=1.4, label="to 4AKE (open)")
        ax.plot(t, [float(x["rmsd_1AKE_A"]) for x in r], color=CLOSED_COLOUR, lw=1.4, label="to 1AKE (closed)")
        ax.set_title(n, fontsize=10, loc="left")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#e6e6e6", lw=0.6)
    for ax in axes[:, 0]:
        ax.set_ylabel("C-alpha RMSD (A), 1 ns means")
    for ax in axes[1]:
        ax.set_xlabel("time (ns)")
    handles, names = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, names, frameon=False, fontsize=9, loc="upper right", ncol=2)
    fig.suptitle("AdK in explicit solvent: distance of each replica from the two crystals", fontsize=11, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"fig1_traces.{ext}", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    x = np.arange(len(HORIZONS))
    ax.plot(x, [flip_p10[h]["same_mean_open"] for h in HORIZONS], "-o", color=OPEN_COLOUR, lw=1.6, label="4AKE (open)")
    ax.plot(x, [flip_p10[h]["same_mean_closed"] for h in HORIZONS], "-o", color=CLOSED_COLOUR, lw=1.6, label="1AKE (closed)")
    ax.axhline(IMPLICIT_FLIP_FLOOR, color="#555555", lw=1, ls="--")
    ax.text(len(HORIZONS) - 1, IMPLICIT_FLIP_FLOOR, "  0.2 ns implicit (exp 05, both states)", va="bottom", ha="right", fontsize=8, color="#444444")
    for i, h in enumerate(HORIZONS):
        for s, key, colour in (("4AKE", "same_mean_open", OPEN_COLOUR), ("1AKE", "same_mean_closed", CLOSED_COLOUR)):
            if not held_at[h][s]:
                ax.plot(i, flip_p10[h][key], "o", mfc="white", mec=colour, ms=9, mew=1.6)
    ax.set_xticks(x, HORIZONS)
    ax.set_ylabel("level-0 flip, same-state floor (P = 10)")
    ax.set_title("Same-state floor against how long the window is\n(open ring: that state is not held in the window)", fontsize=10, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"fig2_floors.{ext}", dpi=160)
    plt.close(fig)
    print("wrote fig1_traces and fig2_floors")
    return 0


if __name__ == "__main__":
    sys.exit(main())
