"""Experiment 12b's report (folder `13-adk-1ake-largebox`): the merged Layer A table, the clearance table, one compact P = 10 table, the appendix
tables, the nine-row prediction ledger and two figures. Run after `run.py score`:

    .venvs/ensembits-eval/bin/python -I experiments/13-adk-1ake-largebox/report.py [--out DIR] [--test-only]

**This file is a copy of `experiments/12-adk-explicit-validation/report.py`, not an import of it.** What differs, and nothing else does:

1. This docstring; `main(out=..., test_only=...)` takes the output directory, so `run.py report` and `standin_test.py` can point it at a scratch
   directory. Experiment 12's `main()` wrote to a fixed path.
2. **The clearance table and the clearance columns**, read from `clearance.result.json`: experiment 12's image check was post-hoc and had no rule, so
   its report had a paragraph; here the rule is registered and a window can be `incomplete`, which every table and both figures say.
3. **One compact P = 10 table** (`compact_p10.csv` beside `report.md`) in place of experiment 12's three per-choice tables, with the implicit column
   from experiment 09's stored AdK numbers, a `latent - flip` row carrying the verdict, and the floors and pair AUCs under it. The three per-choice
   tables and the blocks moved to the appendix section, for the paper's Appendix F.
4. **The nine-row prediction ledger** is read from `predictions_registered.json` (schema and fallback: `predictions_template.json`), so the confidences
   are the registered ones and not this file's. Experiment 12 held them in this file.
5. `source` columns everywhere: the 4AKE replicas are experiment 12's frames (8.24 nm box) and the 1AKE ones are this run's (9.00 nm as built).
6. Figure 1 carries a clearance strip and Figure 2 the chance level; both are sized to sit side by side at a page width.

Every number in `report.md` comes from a result file: `physical.result.json`, `scores.result.json`, `clearance.result.json`, `traces_1ns.csv`, and
experiment 09's stored AdK numbers with experiment 05's stored verdicts (the implicit-solvent side). None is typed in.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
NAME = "13-adk-1ake-largebox"
DEFAULT_OUT = PROJECT / "results" / NAME
E05 = PROJECT / "results" / "05-multiframe-hinge-benchmark"
E09 = PROJECT / "results" / "09-arxiv-closure"
IMPLICIT_FLIP_FLOOR = 0.471183800623053                      # experiment 05, AdK, P = 10, level-0 flip same-state mean (rvq_md_scores.result.json)
SPEARMAN_LIMIT = 0.786                                      # 5% two-sided, seven points
HORIZONS = ("H0.2", "H10", "H25", "H70")
BLOCKS = tuple(f"B{k}" for k in range(1, 8))
REPLICAS = ("4AKE_r1", "4AKE_r2", "4AKE_r3", "1AKE_r1", "1AKE_r2", "1AKE_r3")
OPEN_COLOUR, CLOSED_COLOUR = "#0072B2", "#D55E00"           # validated: ALL CHECKS PASS, 2 slots, light surface (experiment 12's palette, unchanged)
GREY, RULE_GREY = "#666666", "#AAAAAA"
IMPLICIT = "exp 05 (0.2 ns implicit)"
# difference 3: the rows of the compact table. `None` is the latent-minus-flip row, which exists only among the held-out scores.
COMPACT = (("flip", "level-0 flip (L0)"), ("latent", "latent"), (None, "latent - flip (verdict)"), ("z_pool", "z_pool"), ("jaccard", "16-NN Jaccard"),
           ("descriptor", "descriptor"), ("codeword", "c0"), ("cw3", "c0 + c1 + c2"), ("flip3", "L0 + L1 + L2 flip"))
CSV_MEASURES = ("flip", "latent", "z_pool", "jaccard", "descriptor", "codeword", "cw3", "flip3")


def f(x, n=3) -> str:
    return "n/a" if x is None else f"{x:.{n}f}"


def read(path: Path):
    return json.loads(Path(path).read_text())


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
                     "held_latent": ho["latent"]["score"], "held_flip": ho["flip"]["score"],
                     "floors": {m: fl[m]["same_mean"] for m in CSV_MEASURES}, "pair_auc": {m: fl[m]["pair_auc"] for m in CSV_MEASURES},
                     "held_out": {m: ho[m]["score"] for m in CSV_MEASURES}}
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


def registered_predictions() -> tuple:
    """Difference 4: the confidences and the words come from the registered ledger, never from this file."""
    live = HERE / "predictions_registered.json"
    path = live if live.exists() else HERE / "predictions_template.json"
    return read(path)["predictions"], path.name


def scored(window: dict) -> bool:
    """A window the clearance gate let through, with choices in it."""
    return bool(window.get("choices")) and window.get("layer_b", "").startswith("scored")


def score_predictions(physical: dict, W: dict, trend: dict, blocks_scored: dict) -> dict:
    """The nine readings, on the merged set. A prediction that needs a window the clearance rule made `incomplete` is `not evaluable`, with the reason."""
    layer, g0 = physical["layer_a"], physical["g0"]
    held_at = {h: layer["horizons"][h]["state_held"] for h in layer["horizons"]}
    h70 = layer["horizons"]["H70"]["replicas"]
    h02 = layer["horizons"]["H0.2"]["replicas"]
    out = {}
    out["1_G0_all_six"] = {"observed": all(g0[n]["passes"] for n in REPLICAS),
                           "per_replica": {n: g0[n]["passes"] for n in REPLICAS}}
    out["2_all_4AKE_hold_at_H70"] = {"observed": held_at["H70"]["4AKE"], "labels": {n: h70[n]["label"] for n in REPLICAS[:3]}}
    out["3a_all_1AKE_hold_at_H70"] = {"observed": held_at["H70"]["1AKE"], "labels": {n: h70[n]["label"] for n in REPLICAS[3:]}}
    out["3b_at_least_one_1AKE_crosses_at_H70"] = {"observed": any(h70[n]["label"] == "crosses" for n in REPLICAS[3:]),
                                                  "labels": {n: h70[n]["label"] for n in REPLICAS[3:]}}
    out["4_H0.2_all_hold_and_C2"] = {"observed": bool(all(h02[n]["label"] == "holds" for n in REPLICAS) and layer["horizons"]["H0.2"]["c2_gap_kept"]),
                                     "labels": {n: h02[n]["label"] for n in REPLICAS}, "c2_gap_kept": layer["horizons"]["H0.2"]["c2_gap_kept"]}

    if scored(W.get("H0.2", {})):
        floor02 = W["H0.2"]["choices"]["P10"]["floors"]["flip"]
        out["5_flip_floor_H0.2_P10_below_0.471"] = {"observed": bool(floor02["same_mean"] < IMPLICIT_FLIP_FLOOR), "value": floor02["same_mean"],
                                                    "implicit": IMPLICIT_FLIP_FLOOR}
        out["7_latent_adds_over_flip_at_H0.2_P10"] = {"observed": W["H0.2"]["choices"]["P10"]["verdicts"]["latent_vs_flip"]["verdict"] == "adds",
                                                     "verdict": W["H0.2"]["choices"]["P10"]["verdicts"]["latent_vs_flip"]}
    else:
        because = f"H0.2 is {W.get('H0.2', {}).get('layer_b', 'missing')} under the registered clearance rule"
        out["5_flip_floor_H0.2_P10_below_0.471"] = {"observed": None, "not_evaluable": because}
        out["7_latent_adds_over_flip_at_H0.2_P10"] = {"observed": None, "not_evaluable": because}

    if scored(W.get("H0.2", {})) and scored(W.get("H70", {})):
        flip_p10 = {h: W[h]["choices"]["P10"]["floors"]["flip"] for h in ("H0.2", "H70")}
        holds_both = [s for s in ("4AKE", "1AKE") if held_at["H0.2"][s] and held_at["H70"][s]]
        key = {"4AKE": "same_mean_open", "1AKE": "same_mean_closed"}
        rises = {s: bool(flip_p10["H70"][key[s]] > flip_p10["H0.2"][key[s]]) for s in holds_both}
        out["6_floor_H70_above_H0.2_for_states_holding_both"] = ({"observed": all(rises.values()), "states": holds_both, "rises": rises,
                                                                  "floors": {s: {h: flip_p10[h][key[s]] for h in ("H0.2", "H70")} for s in holds_both}} if holds_both
                                                                 else {"observed": None, "not_evaluable": "no state holds at both H0.2 and H70"})
    else:
        out["6_floor_H70_above_H0.2_for_states_holding_both"] = {"observed": None,
                                                                 "not_evaluable": "H0.2 or H70 is incomplete under the registered clearance rule"}

    throughout = {s: all(physical["layer_a"]["horizons"][b]["replicas"][f"{s}_r{k}"]["label"] == "holds" for b in BLOCKS for k in (1, 2, 3)) for s in ("4AKE", "1AKE")}
    if all(blocks_scored.values()):
        rho = {s: spearman(list(range(1, 8)), trend[s]) for s in trend}
        notrend = {s: bool(abs(rho[s]) < SPEARMAN_LIMIT) for s in trend}
        evaluable = [s for s in trend if throughout[s]]
        out["8_P1_floor_no_trend"] = ({"observed": all(notrend[s] for s in evaluable), "states_scored": evaluable, "spearman": rho,
                                       "holds_throughout": throughout} if evaluable
                                      else {"observed": None, "not_evaluable": "no state holds in every block",
                                            "shown_not_scored": {"spearman": rho, "no_trend_by_the_limit": notrend}, "holds_throughout": throughout})
    else:
        missing = sorted(b for b, ok in blocks_scored.items() if not ok)
        out["8_P1_floor_no_trend"] = {"observed": None, "not_evaluable": f"{', '.join(missing)} are incomplete under the registered clearance rule",
                                      "holds_throughout": throughout}
    return {key: out[key] for key in ORDER}                      # the ledger's own order, whatever order the branches above filled it in


ORDER = ("1_G0_all_six", "2_all_4AKE_hold_at_H70", "3a_all_1AKE_hold_at_H70", "3b_at_least_one_1AKE_crosses_at_H70", "4_H0.2_all_hold_and_C2",
         "5_flip_floor_H0.2_P10_below_0.471", "6_floor_H70_above_H0.2_for_states_holding_both", "7_latent_adds_over_flip_at_H0.2_P10", "8_P1_floor_no_trend")


def compact_rows(W: dict, implicit: dict, implicit_verdict: dict, choice: str) -> list:
    """Difference 3: the compact table as rows, in the order `(quantity, window) -> per measure`, which is also what `compact_p10.csv` holds."""
    rows = []
    for quantity in ("held_out", "floor", "pair_auc"):
        for window in (IMPLICIT,) + HORIZONS:
            if window == IMPLICIT:
                source = {"held_out": implicit[choice]["held_out"], "floor": implicit[choice]["floors"], "pair_auc": implicit[choice]["pair_auc"]}[quantity]
                cells = {m: source[m] for m in CSV_MEASURES}
                gap = implicit_verdict[choice]
            elif scored(W.get(window, {})) and choice in W[window]["choices"]:
                c = W[window]["choices"][choice]
                field = {"held_out": None, "floor": "same_mean", "pair_auc": "pair_auc"}[quantity]
                cells = {m: (c["held_out"][m]["score"] if field is None else c["floors"][m][field]) for m in CSV_MEASURES}
                v = c["verdicts"]["latent_vs_flip"]
                gap = f"{v['verdict']} ({v['mean']:+.3f})"
            else:
                cells, gap = {m: None for m in CSV_MEASURES}, "incomplete"
            rows.append({"P": choice, "window": window, "quantity": quantity, "latent_minus_flip": gap, **cells})
    return rows


def main(out: Path | str = DEFAULT_OUT, test_only: bool = False) -> int:
    out = Path(out)
    physical, scores = read(out / "physical.result.json"), read(out / "scores.result.json")
    clear = read(out / "clearance.result.json")
    layer, g0 = physical["layer_a"], physical["g0"]
    W = scores["windows"]
    implicit = implicit_reference()
    implicit_verdict = implicit_verdicts()
    ledger, ledger_from = registered_predictions()
    source_of = physical["provenance"]["source_of_replica"]
    lines = []
    add = lines.append

    def held_text(h: str) -> str:
        v = layer["horizons"][h]["state_held"]
        return f"4AKE {'held' if v['4AKE'] else 'NOT held'}, 1AKE {'held' if v['1AKE'] else 'NOT held'}"

    def cell(window: str, quantity: str, measure: str, digits: int = 3) -> str:
        if window == IMPLICIT:
            return f(implicit["P10"][{"held_out": "held_out", "floor": "floors", "pair_auc": "pair_auc"}[quantity]][measure], digits)
        if not (scored(W.get(window, {})) and "P10" in W[window]["choices"]):
            return "incomplete"
        c = W[window]["choices"]["P10"]
        if quantity == "held_out":
            return f(c["held_out"][measure]["score"], digits)
        return f(c["floors"][measure]["same_mean" if quantity == "floor" else "pair_auc"], digits)

    add("# Experiment 12b: apo AdK (1AKE) in a larger box, merged with experiment 12's 4AKE\n")
    if test_only:
        add("> **TEST ONLY.** This report was written from a stand-in dataset by `standin_test.py`, not from experiment 12b's frames. "
            "No number in it is a result of this experiment.\n")
    if not scores.get("clearance_gate", {}).get("applied", True):
        add("> **The clearance gate was switched off for this run** (`--no-clearance-gate`, a test switch). Every window is scored and its clearance "
            "status is printed beside it; a real run withholds every window whose status is `incomplete` and prints `incomplete` in its place.\n")
    box = physical["provenance"]["1AKE_box_edge_nm"]
    edges = ", ".join(f"{n} {v:.3f}" for n, v in sorted(box["production_mean"].items())) or "not recorded"
    add(f"Folder `{NAME}`; everywhere in text this experiment is called **12b**. {physical['provenance']['merged']}.\n")
    add(f"Measured box edges: 1AKE built {box['built'] if box['built'] is not None else 'not recorded'} nm, mean production lattice edge {edges} nm "
        f"(registered range {box['registered_production_range'][0]} to {box['registered_production_range'][1]} nm); 4AKE built "
        f"{physical['provenance']['4AKE_box_edge_nm']['built']} nm, {physical['provenance']['4AKE_box_edge_nm']['production_mean']} nm in production.\n")
    add(f"Frames: not a platform ensemble ({physical['no_frames_because']}). Tokenizer: `bioemu_cath_misato_lam10` at the pinned commit (`model` in "
        f"`scores.result.json`). Reproduction gate against experiment 09's stored AdK numbers: largest difference "
        f"{scores['reproduction_gate']['largest_difference']:.1e} (limit {scores['reproduction_gate']['limit']:g}).\n")
    add("**AdK is the calibration protein.** It is reported on its own, apart from the four-protein blind macro, and nothing here enters that macro or "
        "its P = 10 reading. Where the two states merge, the Layer B numbers describe two ensembles that have become one; **that is physics of apo AdK "
        "in this force field and is not a tokenizer failure** (the 1AKE crystal is held closed by Ap5A, which is not in the system).\n")
    add(f"**Why this experiment exists.** Experiment 12 ran 1AKE in a 6.775 nm box (6.54 nm after NPT), and all three of its 1AKE replicas came within "
        f"0.25 to 0.63 nm of their own periodic image, under the 1.0 nm nonbonded cutoff from 4.97 to 15.13 ns on. Its reading \"the apo closed state is "
        f"not held beyond about 10 ns in this model\" tested the box as much as the protein and **was withdrawn**. 1AKE is re-run here in a box sized for "
        f"the open state, with every other setting of experiment 12's 4AKE runs unchanged; experiment 12's own 1AKE replicas are **not** part of this "
        f"merge. The clearance rule below is registered this time, not post-hoc.\n")

    add("## Layer A: do the two states stay two states\n")
    start_rmsd = layer["horizons"]["H70"]["start_rmsd_A"]
    add(f"The two crystals are {f(physical['crystal_ca_rmsd_A'], 2)} A apart over all 214 Calpha (G0 uses these) and {f(start_rmsd, 2)} A apart over the "
        f"204 Calpha that C1, C2 and the drift labels use (five residues left out at each end, as in experiment 05). Rg "
        f"{f(physical['crystal_rg_A']['4AKE'], 2)} (4AKE) and {f(physical['crystal_rg_A']['1AKE'], 2)} A (1AKE). Both halves of the merge use one and the "
        f"same crystal reference (`load_arrays` refuses otherwise).\n")
    add("**G0** (frame 0 of production nearer its own crystal and within 2.0 A):\n")
    add("| replica | source | RMSD to 4AKE (A) | RMSD to 1AKE (A) | Rg (A) | G0 |\n|---|---|---|---|---|---|")
    for n in REPLICAS:
        v = g0[n]
        add(f"| {n} | {source_of[n]} | {f(v['rmsd_4AKE_A'], 2)} | {f(v['rmsd_1AKE_A'], 2)} | {f(v['rg_A'], 2)} | {'pass' if v['passes'] else 'FAIL'} |")
    add("\n**C1, C2, the drift labels and the clearance label, per horizon** (C1: every replica at least 90% of its frames nearer its own crystal; C2: "
        "between-state median RMSD at least 1.25 x within-state and at least half the crystal gap; labels: h = holds, c = crosses, m = mixed; the "
        "clearance label is the registered rule on the minimum over **all** saved frames of the window):\n")
    add("| horizon | C1 | C2 | between / within | between / crystal gap | " + " | ".join(REPLICAS) + " | states held | Layer B |\n|---|---|---|---|---|"
        + "---|" * 6 + "---|---|")
    for h, v in layer["horizons"].items():
        cells = []
        for n in REPLICAS:
            r = v["replicas"][n]
            mark = {"clean": "", "contact_warning": " !", "incomplete": " **X**", "not_measured": " ?"}[r["clearance"]]
            cells.append(f"{r['label'][0]} ({f(r['closer_to_own_start'], 2)}){mark}")
        add(f"| {h} | {'yes' if v['c1_own_side'] else 'no'} | {'yes' if v['c2_gap_kept'] else 'no'} | {f(v['between_over_within'], 3)} | "
            f"{f(v['between_over_start'], 3)} | " + " | ".join(cells) + f" | {held_text(h)} | {v['layer_b_status']} |")
    add("\nIn brackets: the share of the window's frames nearer the replica's own crystal. `!` = `contact_warning` (closest approach between 1.0 and "
        "1.2 nm, scored and labelled), `X` = `incomplete` (a frame under the 1.0 nm cutoff, **not scored and not zero**), `?` = clearance not measured.\n")
    add("**R3** (completed, mean T within 310 +/- 2 K, nothing non-finite, mean box volume of 60-70 ns within 3% of 10-20 ns):\n")
    add("| replica | source | mean T (K) | volume change | R3 |\n|---|---|---|---|---|")
    for n in REPLICAS:
        v = layer["r3"][n]
        add(f"| {n} | {source_of[n]} | {f(v['mean_T_K'], 2)} | {100 * v['volume_change']:+.2f}% | {'pass' if v['passes'] else 'FAIL'} |")
    means = [layer["r3"][n]["mean_T_K"] for n in REPLICAS]
    add(f"\nThe six mean temperatures run from {min(means):.2f} to {max(means):.2f} K, on average {np.mean(means) - 310.0:+.2f} K from the 310 K target. "
        "The cause is not isolated: both the half-step velocity reporting of `LangevinMiddleIntegrator` and the 4 fs step with hydrogen mass "
        "repartitioning are candidates, and experiment 12's 20 ps 2 fs check read the same offset, so the step alone does not account for it.\n")

    # ---- the clearance table (difference 2) ----
    add("\n## Image clearance (registered)\n")
    add(f"Shortest distance between any protein heavy atom and any heavy atom of one of the 26 first-neighbour periodic images of the frame's own box, "
        f"for **every** saved frame. Rule: at or above {clear['clean_at_or_above_nm']} nm `clean`; between {clear['incomplete_below_nm']} and "
        f"{clear['clean_at_or_above_nm']} nm `contact_warning`, scored and labelled; below {clear['incomplete_below_nm']} nm (the nonbonded cutoff) the "
        f"window is **`incomplete`** for Layer B. 4AKE's numbers are experiment 12's stored measurement of the same frames.\n")
    add("| replica | source | mean box edge (nm) | closest (nm) | at (ns) | first < 1.2 nm (ns) | first < 1.0 nm (ns) | share < 1.2 nm | share < 1.0 nm | "
        + " | ".join(HORIZONS) + " |\n|---|---|---|---|---|---|---|---|---|" + "---|" * len(HORIZONS))
    for n in REPLICAS:
        v, h70 = clear["replicas"][n], clear["replicas"][n]["windows"]["H70"]
        shares = [h70.get("share_below_1.2_nm"), h70.get("share_below_1.0_nm")]
        add(f"| {n} | {v['source']} | {v['lattice_vector_mean_nm']:.2f} | {v['min_nm']:.3f} | {v['min_at_ns']} | "
            f"{v.get('first_frame_below_1.2_nm_ns') if v.get('first_frame_below_1.2_nm_ns') is not None else '-'} | "
            f"{v['first_frame_within_cutoff_ns'] if v['first_frame_within_cutoff_ns'] is not None else '-'} | "
            + " | ".join("incomplete" if s is None else f"{100 * s:.0f}%" for s in shares) + " | "
            + " | ".join(f"{v['windows'][h]['min_nm']:.2f} ({clear['labels'][n][h][:5]})" for h in HORIZONS) + " |")
    add("\n`-` means no frame of the run is below that distance. A share printed `incomplete` is one experiment 12's stored result does not hold; it is "
        "not a zero.\n")

    # ---- the compact P = 10 table (difference 3) ----
    add("\n## Layer B at P = 10 (even): one table\n")
    add("Held-out score over the 36 triples, then the same-state floor (mean of the six same-state replica pairs, three per state), then the pair AUC. "
        "Distances are in each measure's own units, so read across a row and not down a column. `latent - flip` is the held-out difference with "
        "`multiframe.verdict` on the 36 per-triple gaps (`adds`: every gap above 0 and mean at least +0.05; `loses`: every gap below 0 and mean at most "
        "-0.05; otherwise `reflects`). A column headed `incomplete` is a window the clearance rule did not let through.\n")
    columns = (IMPLICIT,) + HORIZONS
    for quantity, title in (("held_out", "held-out score (36 triples)"), ("floor", "same-state floor"), ("pair_auc", "pair AUC")):
        add(f"**{title}**\n")
        add("| measure | " + " | ".join(columns) + " |\n|---|" + "---|" * len(columns))
        for key, label in COMPACT:
            if key is None:
                if quantity != "held_out":
                    continue
                cells = [implicit_verdict["P10"]] + [(f"{W[h]['choices']['P10']['verdicts']['latent_vs_flip']['verdict']} "
                                                      f"({W[h]['choices']['P10']['verdicts']['latent_vs_flip']['mean']:+.3f})"
                                                      if scored(W.get(h, {})) and "P10" in W[h]["choices"] else "incomplete") for h in HORIZONS]
            else:
                cells = [cell(w, quantity, key, 2 if quantity == "pair_auc" else 3) for w in columns]
            add(f"| {label} | " + " | ".join(cells) + " |")
        add("")
    rows = compact_rows(W, implicit, implicit_verdict, "P10") + compact_rows(W, implicit, implicit_verdict, "P1")
    with open(out / "compact_p10.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["P", "window", "quantity", "latent_minus_flip"] + list(CSV_MEASURES))
        writer.writeheader()
        for row in rows:
            writer.writerow({k: ("" if v is None else v) for k, v in row.items()})
    add(f"Every cell of this table, and the same table at P = 1, is in `compact_p10.csv` ({len(rows)} rows) at full precision.\n")

    # ---- the appendix tables (difference 3) ----
    add("\n## Appendix: P = 1 and P = 5, and the seven 10 ns blocks\n")
    for choice in ("P1", "P5"):
        add(f"### {choice} (even)\n")
        add("| horizon | states | clearance | flip floor open / closed / mean | flip between | flip pair AUC | latent floor mean | held-out latent / flip | "
            "latent vs flip | chance |\n|---|---|---|---|---|---|---|---|---|---|")
        iv = implicit[choice]
        add(f"| *{IMPLICIT}* | both held (exp 05) | implicit, no box | {f(iv['flip_same_open'])} / {f(iv['flip_same_closed'])} / {f(iv['flip_same_mean'])} | "
            f"{f(iv['flip_between'])} | - | {f(iv['latent_same_mean'])} | {f(iv['held_latent'])} / {f(iv['held_flip'])} | {implicit_verdict[choice]} | - |")
        for h in HORIZONS:
            status = W.get(h, {}).get("clearance", {}).get("status", "unknown")
            label = "both held" if layer["horizons"][h]["both_states_held"] else "**" + held_text(h) + " (mixed)**"
            if not (scored(W.get(h, {})) and choice in W[h]["choices"]):
                add(f"| {h} | {label} | **{status}** | " + " | ".join(["incomplete"] * 6) + " | incomplete |")
                continue
            c = W[h]["choices"][choice]
            fl, la, ho = c["floors"]["flip"], c["floors"]["latent"], c["held_out"]
            add(f"| {h} | {label} | {status} | {f(fl['same_mean_open'])} / {f(fl['same_mean_closed'])} / {f(fl['same_mean'])} | {f(fl['between_mean'])} | "
                f"{f(fl['pair_auc'], 2)} | {f(la['same_mean'])} | {f(ho['latent']['score'])} / {f(ho['flip']['score'])} | "
                f"{c['verdicts']['latent_vs_flip']['verdict']} ({c['verdicts']['latent_vs_flip']['mean']:+.3f}) | {f(c['chance_flip'], 3)} |")
        add("")
    add("### The P = 1 floor in seven 10 ns blocks (single middle frame per replica; level-0 `flip`)\n")
    add("| block | clearance | 4AKE floor | 1AKE floor | labels (4AKE r1-3 / 1AKE r1-3) |\n|---|---|---|---|---|")
    trend, blocks_scored = {"4AKE": [], "1AKE": []}, {}
    for b in BLOCKS:
        status = W.get(b, {}).get("clearance", {}).get("status", "unknown")
        labs = "".join(layer["horizons"][b]["replicas"][n]["label"][0] for n in REPLICAS)
        ok = scored(W.get(b, {})) and "P1" in W[b]["choices"]
        blocks_scored[b] = bool(ok)
        if not ok:
            add(f"| {b} | **{status}** | incomplete | incomplete | {labs[:3]} / {labs[3:]} |")
            continue
        fl = W[b]["choices"]["P1"]["floors"]["flip"]
        trend["4AKE"].append(fl["same_mean_open"])
        trend["1AKE"].append(fl["same_mean_closed"])
        add(f"| {b} | {status} | {f(fl['same_mean_open'])} | {f(fl['same_mean_closed'])} | {labs[:3]} / {labs[3:]} |")
    if all(blocks_scored.values()):
        rho = {s: spearman(list(range(1, 8)), trend[s]) for s in trend}
        add(f"\nEach block value is the mean of three same-state pairs, so it is noisy; read it as a description. 4AKE's seven values lie between "
            f"{min(trend['4AKE']):.3f} and {max(trend['4AKE']):.3f}, 1AKE's between {min(trend['1AKE']):.3f} and {max(trend['1AKE']):.3f}. The rank "
            f"correlation with the block number is {rho['4AKE']:+.2f} (4AKE) and {rho['1AKE']:+.2f} (1AKE), against a limit of {SPEARMAN_LIMIT} for seven "
            f"points (prediction 8).\n")
    else:
        add(f"\nNot every block was scored ({', '.join(b for b, ok in blocks_scored.items() if not ok)} are incomplete under the clearance rule), so "
            f"prediction 8 is not evaluable.\n")

    # ---- the nine-row ledger (difference 4) ----
    predictions = score_predictions(physical, W, trend, blocks_scored)
    add(f"\n## The predictions, scored (nine rows; prediction 3 is in two parts)\n")
    add(f"Confidences and wording from `{ledger_from}`" + ("" if ledger_from == "predictions_registered.json" else
        " -- **the template, so the confidences are not registered yet**") + ". A row flagged `observed in experiment 12` was already settled by the "
        "4AKE half, which is experiment 12's own frames; it is in the ledger for completeness and is not evidence from this run.\n")
    add("| # | prediction | confidence | known before this run | observed |\n|---|---|---|---|---|")
    for key, v in predictions.items():
        entry = ledger.get(key, {})
        v["text"] = entry.get("text")
        v["confidence"] = entry.get("confidence")
        v["rule"] = entry.get("rule")
        v["known_before_run"] = bool(entry.get("known_before_run"))
        v["known_note"] = entry.get("known_note")
        v["observed_in_exp12"] = entry.get("observed_in_exp12")
        text = "not evaluable: " + v["not_evaluable"] if v["observed"] is None else ("true" if v["observed"] else "false")
        confidence = "not registered" if v["confidence"] is None else f"{int(100 * v['confidence'])}%"
        known = "**observed in experiment 12**" if v["known_before_run"] else "no"
        add(f"| {key} | {(v['text'] or '')[:150]} | {confidence} | {known} | **{text}** |")
    json.dump({"experiment": NAME, "test_only": test_only, "ledger_read_from": ledger_from, "predictions": predictions},
              open(out / "predictions.json", "w"), indent=1, default=float)

    # ---- limits ----
    add("\n## How to read this (limits)\n")
    add("* **AdK is the calibration protein**, not an unseen one: nothing here enters the blind macro or its P = 10 reading, and it is reported apart "
        "from the four-protein macro.")
    add("* **The merged set is two runs.** 4AKE_r1-r3 are experiment 12's frames in its 8.24 nm box; 1AKE_r1-r3 are 12b's, in a box of 9.00 nm as built (about 8.90 nm in production). "
        "Every simulation setting other than the box is identical, and the box is the one thing this experiment changes, so the two halves are the same "
        "question. They are still two runs on two days, and a difference between the states carries that.")
    add("* **The comparison with experiment 05 is across a settings change** (solvent, time step, thermostat, barostat, box) and is described, not "
        "subtracted into a verdict about the tokenizer. The frame spacing at H0.2 is **not** one of the differences: `backbone.choose_frames(n, 10, "
        "\"even\")` spreads over the whole window, so it picks frames 0, 2, 4, 6, 8, 11, 13, 15, 17, 19 here (10 to 200 ps, mean gap 21.1 ps) and "
        "0, 22, ... 198 ps in experiment 05 (22.0 ps).")
    add("* **Where a state is not held**, the Layer B numbers are labelled mixed: a between-state distance that falls to the same-state floor there is "
        "what two states that have merged would give. It is physics of apo AdK without Ap5A, **not a tokenizer failure**.")
    add("* **A window the clearance rule marks `incomplete` has no Layer B number at all** -- not a zero, not a pass. The rule is registered in "
        "README.md and applied by `run.py score` before anything is scored.")
    add("* **One solvated start per state**, three replicas that differ by velocities and thermostat noise; 70 ns samples neither the whole open-closed "
        "transition nor an equilibrium; the closed state is **apo** (Ap5A, which holds 1AKE closed in the crystal, is not here); TIP3P and ff14SB.")
    add(f"* **The 7.13 A against 7.25 A of the crystals**: {f(physical['crystal_ca_rmsd_A'], 2)} A is over all 214 Calpha (G0 uses it) and "
        f"{f(start_rmsd, 2)} A over the 204 left after five residues at each end are dropped, which is what C1, C2, the drift labels and experiment 05's "
        f"Table 10 use.")
    (out / "report.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {out / 'report.md'} and {out / 'compact_p10.csv'}")

    # ---- figures (difference 6) ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    traces = list(csv.DictReader(open(out / "traces_1ns.csv", newline="")))
    edge = [10 * k for k in range(8)]                                   # the 10 ns block boundaries the clearance strip steps over
    clean_nm, cut_nm = clear["clean_at_or_above_nm"], clear["incomplete_below_nm"]
    top_nm = max(2.0, 1.1 * max(clear["replicas"][n]["windows"][f"B{k}"]["min_nm"] for n in REPLICAS for k in range(1, 8)))
    fig = plt.figure(figsize=(6.9, 5.6))
    outer = fig.add_gridspec(3, 2, hspace=0.42, wspace=0.09, left=0.115, right=0.985, top=0.915, bottom=0.145)
    first = None
    for column, state in enumerate(("4AKE", "1AKE")):
        for block in range(3):
            n = f"{state}_r{block + 1}"
            grid = outer[block, column].subgridspec(2, 1, height_ratios=[3, 1.15], hspace=0.06)
            ax = fig.add_subplot(grid[0], sharex=first, sharey=first)
            first = first or ax
            r = [x for x in traces if x["replica"] == n]
            t = [float(x["block_end_ns"]) for x in r]
            ax.plot(t, [float(x["rmsd_4AKE_A"]) for x in r], color=OPEN_COLOUR, lw=1.1, label="to 4AKE (open)")
            ax.plot(t, [float(x["rmsd_1AKE_A"]) for x in r], color=CLOSED_COLOUR, lw=1.1, label="to 1AKE (closed)")
            ax.set_title(f"{n}  ({source_of[n]})", fontsize=8, loc="left", pad=2)
            ax.spines[["top", "right", "bottom"]].set_visible(False)
            ax.grid(axis="y", color="#ececec", lw=0.5)
            ax.tick_params(labelsize=7, bottom=False, labelbottom=False)
            if column:
                ax.tick_params(labelleft=False)
            else:
                ax.set_ylabel("Calpha RMSD (A)", fontsize=7.5)

            strip = fig.add_subplot(grid[1], sharex=ax)   # its own axis under the trace: a clearance in nm is not an RMSD in A
            mins = [clear["replicas"][n]["windows"][f"B{k}"]["min_nm"] for k in range(1, 8)]
            y = mins + [mins[-1]]
            strip.step(edge, y, where="post", color=GREY, lw=1.0)
            strip.fill_between(edge, 0, y, step="post", where=[v < cut_nm for v in y], color=CLOSED_COLOUR, alpha=0.18, lw=0)
            strip.axhline(clean_nm, color=RULE_GREY, lw=0.7, ls=":")
            strip.axhline(cut_nm, color=RULE_GREY, lw=0.7, ls="--")
            strip.set_ylim(0, top_nm)
            strip.set_xlim(0, 70)
            strip.set_yticks([0, 1, 2])
            strip.tick_params(labelsize=6, colors=GREY, labelleft=not column)
            strip.spines[["top", "right"]].set_visible(False)
            for side in ("left", "bottom"):
                strip.spines[side].set_color(RULE_GREY)
            if not column:
                strip.set_ylabel("nm", fontsize=6.5, color=GREY, labelpad=2)
            if block == 2:
                strip.set_xlabel("time (ns)", fontsize=7.5)
            else:
                strip.tick_params(labelbottom=False)
    handles, names = first.get_legend_handles_labels()
    handles += [plt.Line2D([], [], color=GREY, lw=1.0), plt.Line2D([], [], color=RULE_GREY, lw=0.7, ls="--")]
    names += ["distance to the nearest periodic image (nm), 10 ns block minimum", "1.0 nm cutoff (dotted: the 1.2 nm `clean` rule)"]
    fig.legend(handles, names, frameon=False, fontsize=7, loc="lower center", ncol=2, bbox_to_anchor=(0.54, 0.005))
    fig.suptitle("AdK in explicit solvent: distance from the two crystals (1 ns means), with the distance to the periodic image",
                 fontsize=8.5, x=0.012, y=0.975, ha="left")
    for ext in ("png", "svg", "pdf"):
        fig.savefig(out / f"fig1_traces.{ext}", dpi=200)
    plt.close(fig)

    # The chance level of a flip is about 0.996 and the floors are near 0.45, so the axis is broken: a continuous one would be nine tenths white.
    fig = plt.figure(figsize=(4.1, 5.6))
    panes = fig.add_gridspec(2, 1, height_ratios=[1, 9], hspace=0.07, left=0.175, right=0.97, top=0.885, bottom=0.085)
    top, ax = fig.add_subplot(panes[0]), fig.add_subplot(panes[1])
    x = np.arange(len(HORIZONS))
    held_at = {h: layer["horizons"][h]["state_held"] for h in layer["horizons"]}
    chance = [W[h]["choices"]["P10"]["chance_flip"] for h in HORIZONS if scored(W.get(h, {})) and "P10" in W[h]["choices"]]
    seen = []
    for state, key, colour in (("4AKE", "same_mean_open", OPEN_COLOUR), ("1AKE", "same_mean_closed", CLOSED_COLOUR)):
        y = [W[h]["choices"]["P10"]["floors"]["flip"][key] if (scored(W.get(h, {})) and "P10" in W[h]["choices"]) else np.nan for h in HORIZONS]
        seen += [v for v in y if not np.isnan(v)]
        ax.plot(x, y, "-o", color=colour, lw=1.4, ms=5, label=f"{state} ({'open' if state == '4AKE' else 'closed'})")
        for i, h in enumerate(HORIZONS):
            if not np.isnan(y[i]) and not held_at[h][state]:
                ax.plot(i, y[i], "o", mfc="white", mec=colour, ms=9, mew=1.5)
            if np.isnan(y[i]) and state == "4AKE":
                ax.annotate("incomplete\n(clearance rule)", (i, 0.5), xycoords=("data", "axes fraction"), fontsize=6.5, ha="center", color=GREY,
                            rotation=90, va="center")
    ax.axhline(IMPLICIT_FLIP_FLOOR, color=GREY, lw=1, ls="--")
    # the label sits ABOVE the line at the right-hand end, where no series has a point above 0.471 (it used to sit below the line at the left and ran through the 1AKE H10 to H25 segment)
    ax.text(len(HORIZONS) - 0.58, IMPLICIT_FLIP_FLOOR + 0.002, f"0.2 ns implicit, exp 05,\nboth states ({IMPLICIT_FLIP_FLOOR:.3f})", va="bottom", ha="right", fontsize=6.5,
            color=GREY, linespacing=1.15)
    low, high = min(seen + [IMPLICIT_FLIP_FLOOR]), max(seen + [IMPLICIT_FLIP_FLOOR])
    ax.set_ylim(low - 0.03, high + 0.045)
    ax.set_xlim(-0.45, len(HORIZONS) - 0.55)
    ax.set_xticks(x, HORIZONS, fontsize=8)
    ax.tick_params(labelsize=7.5)
    ax.set_ylabel("level-0 flip, same-state floor (P = 10)", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")
    if chance:
        mean_chance = float(np.mean(chance))
        top.axhline(mean_chance, color=GREY, lw=1, ls=":")
        top.text(-0.42, mean_chance, f"chance ({mean_chance:.3f})", va="bottom", ha="left", fontsize=6.5, color=GREY)
        top.set_ylim(mean_chance - 0.004, mean_chance + 0.006)
        top.set_yticks([round(mean_chance, 3)])
    else:
        top.set_yticks([])
    top.set_xlim(*ax.get_xlim())
    top.tick_params(labelsize=7.5, bottom=False, labelbottom=False)
    top.spines[["top", "right", "bottom"]].set_visible(False)
    for pane, where in ((top, 0.0), (ax, 1.0)):                     # the break marks on the left spine, so the gap is not read as a gap in the data
        pane.plot([-0.015, 0.015], [where - 0.02, where + 0.02], transform=pane.transAxes, color="black", lw=0.9, clip_on=False)
    fig.suptitle("Same-state floor against window length\n(open ring: that state is not held in the window)", fontsize=8.5, x=0.012, y=0.982, ha="left")
    for ext in ("png", "svg", "pdf"):
        fig.savefig(out / f"fig2_floors.{ext}", dpi=200)
    plt.close(fig)
    print("wrote fig1_traces and fig2_floors")
    return 0


if __name__ == "__main__":
    argv = sys.argv[1:]
    where = Path(argv[argv.index("--out") + 1]) if "--out" in argv else DEFAULT_OUT
    sys.exit(main(where, "--test-only" in argv))
