"""Appendix H tables that describe the explicit-solvent AdK runs themselves: the start-frame gate, the run gate, the
drift labels, the periodic-image clearance and the registered prediction ledger.

Sources (stored result files only):
    results/13-adk-1ake-largebox/g0.csv              the start-frame gate, six replicas
    results/13-adk-1ake-largebox/physical.result.json  R3 (mean temperature, volume), the drift labels per window
    results/13-adk-1ake-largebox/layer_a.csv         the same labels with their shares, flat
    results/13-adk-1ake-largebox/clearance.csv       the registered image-clearance measurement
    results/13-adk-1ake-largebox/scores.result.json  the built and production box edges (provenance)
    results/13-adk-1ake-largebox/predictions.json    the nine registered predictions, scored
    results/12-adk-explicit-validation/physical.result.json, image_check.result.json   the withdrawn 1AKE runs
"""
from __future__ import annotations
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import re

import importlib.util as _ilu  # the paper's helper module is loaded by path (as experiments/09 does), not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
RESULTS, esc, f, pct, read_csv, read_json, write_table = _common.RESULTS, _common.esc, _common.f, _common.pct, _common.read_csv, _common.read_json, _common.write_table
TIGHT = "scriptsize\\setlength{\\tabcolsep}{3.5pt}"


def hh(*lines, align="r"):
    """A two-line table heading, so that a wide table still fits the text block."""
    return "\\shortstack[" + align + "]{" + r"\\".join(lines) + "}"


def spct(x, nd=3):
    """A signed percentage with a real minus sign."""
    s = f"{100 * x:.{nd}f}"
    return ("$+$" + s if x >= 0 else "$-$" + s.lstrip("-")) + r"\%"


def prose(text):
    """A registered prediction's wording, made readable: drop the parenthetical file references, mark the code spans."""
    text = re.sub(r"\s*\([^()]*(?:\.json|results/)[^()]*\)", "", text).strip()
    parts, out = text.split("`"), []
    for i, p in enumerate(parts):
        out.append(esc(p) if i % 2 == 0 else r"\code{" + p + "}")
    s = "".join(out).replace("2.0 A", "2.0~\\AA{}").replace("P = ", "$P=$~")
    return s

E12 = RESULTS / "12-adk-explicit-validation"
E12B = RESULTS / "13-adk-1ake-largebox"
REPS = ["4AKE_r1", "4AKE_r2", "4AKE_r3", "1AKE_r1", "1AKE_r2", "1AKE_r3"]
WINDOWS = ["H0.2", "H10", "H25", "H70", "B1", "B2", "B3", "B4", "B5", "B6", "B7"]
SHORT = {"holds": "h", "crosses": "c", "mixed": "m"}
SRC = {"exp12": "exp.\\ 12", "12b": "12b"}


def _rep(r):
    return r"\code{" + r + "}"


def main():
    g0 = read_csv(E12B / "g0.csv")
    phys = read_json(E12B / "physical.result.json")
    clear = read_csv(E12B / "clearance.csv")
    scores = read_json(E12B / "scores.result.json")
    preds = read_json(E12B / "predictions.json")["predictions"]
    prov = scores["provenance"]

    # ------------------------------------------------- G0 and R3, the two registered gates, in one table
    r3 = phys["layer_a"]["r3"]
    g0_by = {r["replica"]: r for r in g0}
    edge = {c["replica"]: c["box_edge_nm"] for c in clear}
    built = {"4AKE": prov["4AKE_box_edge_nm"]["built"], "1AKE": prov["1AKE_box_edge_nm"]["built"]}
    prodmean = prov["1AKE_box_edge_nm"]["production_mean"]
    # the per-replica equilibrated edge is in the run's own record, copied into results/ beside the scores
    runrec = read_json(E12B / "run_records" / "summary.json")
    equil = {k: v["meta"]["box_gate"]["equilibrated_box_edge_nm"] for k, v in runrec["replicas"].items()}
    rows = []
    for r in REPS:
        v, gr, state = r3[r], g0_by[r], r.split("_")[0]
        e = prodmean.get(r)
        rows.append([_rep(r), SRC["exp12" if state == "4AKE" else "12b"], gr["rmsd_4AKE_A"], gr["rmsd_1AKE_A"],
                     gr["rg_A"], r"\textbf{pass}" if gr["G0"] == "True" else r"\textbf{fail}",
                     f(built[state], 4), f(equil[r], 4) if r in equil else "--",
                     f(e, 4) if e is not None else f(float(edge[r]), 3),
                     f(v["mean_T_K"], 2), spct(v["volume_change"]),
                     r"\textbf{pass}" if v["passes"] else r"\textbf{fail}"])
    mean_T = sum(r3[r]["mean_T_K"] for r in REPS) / len(REPS)
    write_table(
        "explicit_gates",
        "The two registered gates of the merged set, with each replica's box. G0: frame~0 of production must be nearer its "
        "own crystal than the other and within 2.0~\\AA{} of it (all 214 C$\\alpha$, one Kabsch superposition). R3: the run "
        "completed, its mean temperature is within $310 \\pm 2$~K, nothing is non-finite, and the mean box volume over "
        "60--70~ns is within 3\\% of the one over 10--20~ns. Both pass for all six replicas. Edges are the edge of the "
        "rhombic dodecahedron.",
        "explicit-gates",
        ["replica", "from", hh("RMSD to", "4AKE (\\AA)"), hh("RMSD to", "1AKE (\\AA)"), hh("$R_g$", "(\\AA)"), "G0",
         hh("built", "edge (nm)"), hh("equilibrated", "edge (nm)"), hh("production", "edge (nm)"),
         hh("mean $T$", "(K)"), hh("$V$", "change"), "R3"],
        rows, colspec="llrrrcrrrrrc", size=TIGHT,
        note="The two crystals are " + f(phys["crystal_ca_rmsd_A"], 2) + "~\\AA{} apart over all 214 C$\\alpha$ (and "
             + f(phys["layer_a"]["horizons"]["H70"]["start_rmsd_A"], 2) + "~\\AA{} over the 204 that C1, C2 and the drift "
             "labels use, five residues dropped at each end, as in experiment 05); their C$\\alpha$ radii of gyration are "
             + f(phys["crystal_rg_A"]["4AKE"], 2) + " and " + f(phys["crystal_rg_A"]["1AKE"], 2) + "~\\AA. The six mean "
             "temperatures run from " + f(min(r3[r]["mean_T_K"] for r in REPS), 2) + " to "
             + f(max(r3[r]["mean_T_K"] for r in REPS), 2) + "~K, on average $+" + f"{mean_T - 310.0:.2f}" + "$~K from the "
             "310~K target and inside the registered band; the cause is not isolated and is disclosed rather than explained. "
             "$V$ change is the mean box volume over 60--70~ns against the one over 10--20~ns. Experiment 12 recorded one "
             "production edge for its three 4AKE replicas and no per-replica equilibrated edge; "
             "1AKE's production edge is each replica's own mean over its 7,000 frames.")

    # ---------------------------------------------------------------- Layer A, eleven windows
    la = read_csv(E12B / "layer_a.csv")
    by_w = {}
    for r in la:
        by_w.setdefault(r["horizon"], {})[r["replica"]] = r
    rows = []
    for w in WINDOWS:
        d = by_w[w]
        any_r = d[REPS[0]]
        held = [s for s in ("4AKE", "1AKE") if all(d[f"{s}_r{i}"]["label"] == "holds" for i in (1, 2, 3))]
        rows.append([w, "yes" if any_r["C1_all_replicas"] == "True" else "no",
                     "yes" if any_r["C2"] == "True" else "no", any_r["between_over_within"], any_r["between_over_start"]]
                    + [f"{SHORT[d[r]['label']]} ({float(d[r]['closer_to_own_start']):.2f})" for r in REPS]
                    + [", ".join(held) if held else "neither"])
    own = f"{phys['layer_a']['constants']['STAY_OWN']:.2f}"
    tails = {r: (f"{float(by_w['H70'][r]['closer_to_own_start']):.2f}",
                 f"{float(by_w['H70'][r]['tail_closer_to_other']):.2f}") for r in REPS}
    write_table(
        "explicit_layera",
        "Do the two states stay two states? C1 (every replica keeps at least 0.90 of its frames nearer its own crystal), "
        "C2 (the between-state median C$\\alpha$ RMSD is at least $1.25\\times$ the within-state one and at least half the "
        "crystal gap) and the drift label of each replica, for the four horizons and the seven 10~ns blocks of the merged set.",
        "explicit-layera",
        ["window", "C1", "C2", hh("betw./", "within"), hh("betw./", "gap"), hh("4AKE", "r1", align="c"), "r2", "r3",
         hh("1AKE", "r1", align="c"), "r2", "r3", hh("states", "held", align="l")],
        rows, colspec="lccrrccccccl", size=TIGHT,
        note="Labels, by the rule registered before the run: \\textbf{h}olds = at least " + own + " of the window's frames "
             "are nearer the replica's own crystal; \\textbf{c}rosses = at least " + own + " of the frames of the window's "
             "\\emph{last 10~ns} are nearer the other crystal; \\textbf{m}ixed = anything else. The number in brackets is "
             "the share of the \\emph{whole} window nearer the own crystal, which is given for context and is not the "
             "criterion that separates \\textbf{c} from \\textbf{m}: at H70, 1AKE r1 has " + tails["1AKE_r1"][0] + " of the "
             "whole window on its own side but only " + tails["1AKE_r1"][1] + " of its last 10~ns on the other, just under "
             + own + ", so it is \\textbf{m}ixed, while r2 (" + tails["1AKE_r2"][0] + ") and r3 (" + tails["1AKE_r3"][0]
             + ") have " + tails["1AKE_r2"][1] + " of their last 10~ns on the other side and \\textbf{c}ross.")

    # ---------------------------------------------------------------- image clearance
    rows = []
    for c in clear:
        rows.append([_rep(c["replica"]), SRC[c["source"]], f(float(c["box_edge_nm"]), 3), f(float(c["min_nm"]), 3),
                     f(float(c["min_at_ns"]), 2),
                     pct(float(c["share_below_1.2_nm"]), 1), pct(float(c["share_below_1.0_nm"]), 1)]
                    + [f(float(c[f"{w}_min_nm"]), 3) for w in ("H0.2", "H10", "H25", "H70")]
                    + [r"\code{" + c["H70_label"] + "}"])
    write_table(
        "explicit_clearance",
        "The registered periodic-image check of the merged set: the shortest distance between any protein heavy atom and any "
        "heavy atom of one of the 26 first-neighbour images of the frame's own box, over every one of the 7,000 saved frames "
        "of each replica. At or above 1.2~nm the window is \\code{clean}; between 1.0 and 1.2~nm \\code{contact_warning} "
        "(scored and labelled); below the 1.0~nm nonbonded cutoff the window is \\code{incomplete} and gets no held-out "
        "score at all --- not a zero and not a pass.",
        "explicit-clearance",
        ["replica", "from", hh("mean", "edge (nm)"), hh("closest", "(nm)"), hh("at", "(ns)"),
         hh("share", "$<1.2$"), hh("share", "$<1.0$"), "H0.2", "H10", "H25", "H70", "label"],
        rows, colspec="llrrrrrrrrrc", size=TIGHT,
        note="The four window columns are the minimum over all saved frames of that window, in nm. No window of the merged "
             "set comes under 1.2~nm. 4AKE's figures are experiment 12's own measurement of the same frames, made on the "
             "packaged XTC (a 0.001~nm coordinate grid); see the audit note in the text.")

    # ---------------------------------------------------------------- the registered prediction ledger
    rows = []
    for key, p in preds.items():
        conf = "--" if p.get("confidence") is None else f"{100 * p['confidence']:.0f}\\%"
        if p.get("not_evaluable"):
            out = r"\textit{not evaluable}"
        else:
            out = r"\textbf{true}" if p["observed"] else r"\textbf{false}"
        text = prose(p["text"])
        rows.append([esc(key.split("_")[0]), text, conf,
                     "yes" if p.get("known_before_run") else "no", out])
    write_table(
        "explicit_predictions",
        "The nine registered predictions of experiment 12b (prediction~3 has two parts), with the confidence each was given "
        "before the run. Wording from the frozen \\code{predictions_registered.json}; outcomes from "
        "\\code{predictions.json}.",
        "explicit-predictions",
        ["\\#", "prediction", hh("confi-", "dence", align="c"), hh("settled", "beforehand", align="c"), "outcome"],
        rows, colspec="l>{\\raggedright\\arraybackslash}p{0.56\\textwidth}ccl", size=TIGHT, long=True,
        note="Row 2 was already settled by experiment 12's 4AKE frames, which the merge reuses unchanged; it is listed so "
             "that the ledger is complete and it is not evidence from this run. Row 8 could not be scored because no state "
             "is held in all seven blocks. Rows 3a and 3b are not complements: \\code{holds}, \\code{crosses} and "
             "\\code{mixed} are three labels, so both can come out false.")

    # ---------------------------------------------------------------- the withdrawn 1AKE runs of experiment 12
    img12 = read_json(E12 / "image_check.result.json")["replicas"]
    la12 = read_json(E12 / "physical.result.json")["layer_a"]["horizons"]["H70"]["replicas"]
    worst_4ake_12 = min(img12[r]["min_nm"] for r in ("4AKE_r1", "4AKE_r2", "4AKE_r3"))
    worst_1ake_12b = min(float(c["min_nm"]) for c in clear if c["replica"].startswith("1AKE"))
    worst_h02_12 = min(img12[r]["windows"]["H0.2"]["min_nm"] for r in img12)
    worst_h10_p10_12 = min(v["frames_given_to_the_tokenizer"]["H10"]["P10"]["min_nm"] for v in img12.values())
    rows = []
    for r in ("1AKE_r1", "1AKE_r2", "1AKE_r3"):
        v = img12[r]
        rows.append([_rep(r), f(v["lattice_vector_mean_nm"], 3), f(v["min_nm"], 3), f(v["min_at_ns"], 2),
                     f(v["first_frame_within_cutoff_ns"], 2), pct(v["windows"]["H70"]["share_within_cutoff"], 1),
                     f(v["windows"]["H10"]["min_nm"], 3), f(v["windows"]["H70"]["min_nm"], 3),
                     la12[r]["label"], f(la12[r]["closer_to_own_start"], 2)])
    write_table(
        "explicit_withdrawn",
        "The three 1AKE replicas of experiment 12, which the merge replaces and which are reported here only as the reason "
        "it exists. Their box was built around the closed structure with the same 1.0~nm padding, so it was the smaller of "
        "the two; once the protein opened it met its own periodic image well inside the 1.0~nm nonbonded cutoff.",
        "explicit-withdrawn",
        ["replica", hh("mean", "edge (nm)"), hh("closest", "(nm)"), hh("at", "(ns)"), hh("first", "$<1.0$ (ns)"),
         hh("share", "$<1.0$"), hh("H10 min", "(nm)"), hh("H70 min", "(nm)"), hh("H70", "label", align="l"),
         hh("share", "own")],
        rows, colspec="lrrrrrrrlr", size=TIGHT,
        note="For comparison, 4AKE in experiment 12 never came within " + f(worst_4ake_12, 3) + "~nm of its own image, and "
             "1AKE in the 9.00~nm box of experiment 12b never within " + f(worst_1ake_12b, 3) + "~nm. The H0.2 window of "
             "experiment 12 was clean in all six of its replicas (closest " + f(worst_h02_12, 3) + "~nm); at H10 one of the "
             "sixty frames its tokenizer was given was under the 1.0~nm cutoff (" + f(worst_h10_p10_12, 3) + "~nm). "
             "\\emph{share own} is the share of the 70~ns window nearer the 1AKE crystal.")
    print("explicit_phys tables written; mean T", mean_T)


if __name__ == "__main__":
    main()
