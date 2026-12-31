"""Tables for the ATLAS half of section 4.8 and of appendix H (experiment 10, chain 2wzb_A).

Sources (stored result files only):
    results/10-atlas-pgk-pilot/all_frames_floors.json  the corrected, like-for-like reading: every post-start frame in
                                                       disjoint sets, against the implicit open and closed replicas
    results/10-atlas-pgk-pilot/report.md               the fifteen registered cells, with and without the start frame
    results/10-atlas-pgk-pilot/start_check_2wzb_A.json the start structure against the two crystal entries
"""
from __future__ import annotations
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import importlib.util as _ilu  # the paper's helper module is loaded by path (as experiments/09 does), not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
RESULTS, f, md_tables, read_json, write_table = _common.RESULTS, _common.f, _common.md_tables, _common.read_json, _common.write_table
E10 = RESULTS / "10-atlas-pgk-pilot"
MEASURES = [("flip", r"level-0 \M{flip}", 3), ("flip3", r"\M{flip3} (L0$+$L1$+$L2)", 3),
            ("latent", r"\M{latent}", 2), ("z_pool", r"\M{z_pool}", 2), ("jaccard", r"16-NN \M{jaccard}", 3)]
LAB = {"below": r"\textsc{below}", "overlapping": r"\textsc{overlapping}", "above": r"\textsc{above}"}
SHORT = {"flip": r"\M{flip}", "flip3": r"\M{flip3}", "latent": r"\M{latent}", "z_pool": r"\M{z_pool}",
         "jaccard": r"\M{jaccard}"}
TIGHT = "scriptsize\\setlength{\\tabcolsep}{3.5pt}"


def hh(*lines, align="r"):
    """A two-line table heading, so that a wide table still fits the text block."""
    return "\\shortstack[" + align + "]{" + r"\\".join(lines) + "}"


def _row(cell, lab, nd):
    a = cell["atlas"]
    return [lab, f"{f(a['median'], nd)} [{f(a['min'], nd)}, {f(a['max'], nd)}]",
            f(cell["implicit_open"]["median"], nd), f(cell["implicit_closed"]["median"], nd),
            f(cell["ratio_atlas_over_open"], 2), f(cell["ratio_atlas_over_closed"], 2),
            LAB[cell["label_vs_open"]], LAB[cell["label_vs_closed"]]]


def main():
    d = read_json(E10 / "all_frames_floors.json")
    cells, start = d["cells"], read_json(E10 / "start_check_2wzb_A.json")
    head = ["measure", hh("ATLAS,", "median [range]", align="l"), hh("implicit", "open"), hh("implicit", "closed"),
            hh("ratio", "vs open"), hh("ratio", "vs closed"), hh("label", "vs open", align="l"),
            hh("label", "vs closed", align="l")]

    # ---------------------------------------------------------------- main text: P = 10 only
    sets10 = cells["P10:flip"]["atlas"]["sets"]
    rows = [_row(cells[f"P10:{k}"], lab, nd) for k, lab, nd in MEASURES]
    oc = cells["P10:flip"]["ratio_open_over_closed_implicit"]
    oc_lat = cells["P10:latent"]["ratio_open_over_closed_implicit"]
    write_table(
        "explicit_atlas_p10",
        "One ATLAS chain in explicit solvent against this work's implicit-solvent replicas of the same protein, at ten "
        "frames. The same-state floor of \\code{2wzb_A} (three replicas of 100~ns; every frame after the start, in "
        + str(sets10) + " disjoint sets of ten that use each frame once) beside the floor of experiment 08's "
        "implicit-solvent PGK replicas (0.2~ns, the same scheme on their 100 frames), open and closed. The start structure "
        "of the ATLAS chain is open-like, so the open replicas are the like-for-like reference.",
        "explicit-atlas-p10", head, rows, colspec="llrrrrll", size=TIGHT,
        note="Each cell is the median over sets, with the range over sets in brackets; a floor is the mean of the three "
             "same-state replica-pair floors of that set. The label compares the three ATLAS replica-pair means with the "
             "three implicit ones: \\textsc{below} means all three are smaller than all three, \\textsc{overlapping} "
             "otherwise. \\textbf{No $p$-value is claimed}: the sets share replicas and frames, the implicit side has ten "
             "sets to ATLAS's " + str(sets10) + ", and the implicit sets span 0.2~ns where ATLAS's span 100~ns. Part of the "
             "gap to the closed state is a difference between the two implicit states and not the water: the implicit open "
             "floor is " + f(100 * (1 - oc), 1) + "\\% below the implicit closed one for the level-0 \\M{flip} and "
             + f(100 * (1 - oc_lat), 1) + "\\% below it for the \\M{latent}.")

    # ---------------------------------------------------------------- appendix: all fifteen cells
    rows = []
    for p in ("P1", "P5", "P10"):
        for k, lab, nd in MEASURES:
            c = cells[f"{p}:{k}"]
            rows.append([p.replace("P", "$P=$~"), *_row(c, SHORT[k], nd)])
    write_table(
        "explicit_atlas_all",
        "All fifteen cells of the corrected, like-for-like reading of experiment 10: the same-state floor of the ATLAS "
        "chain in disjoint sets of one, five and ten frames over the 100~ns, against the implicit-solvent open and closed "
        "replicas of the same protein.",
        "explicit-atlas-all", ["$P$"] + head, rows, colspec="lllrrrrll", size=TIGHT,
        note="Sets: " + ", ".join(f"$P={p[1:]}$ {cells[p + ':flip']['atlas']['sets']} ATLAS sets" for p in ("P1", "P5", "P10"))
             + "; implicit sets: " + ", ".join(f"$P={p[1:]}$ {cells[p + ':flip']['implicit_open']['sets'] if isinstance(cells[p + ':flip']['implicit_open'], dict) else cells[p + ':flip']['implicit_open']}" for p in ("P1", "P5", "P10"))
             + " per state. Labels and the no-$p$-value caveat as in the main text.")

    # ---------------------------------------------------------------- appendix: the registered reading
    t = next(x for x in md_tables(E10 / "report.md") if x["header"][0] == "cell"
             and "registered label" in " ".join(x["header"]))
    hdr = ["cell", hh("ATLAS", "floor"), hh("implicit", "closed floor"), "ratio", hh("registered", "label", align="l"),
           hh("ATLAS floor,", "no start frame"), "ratio", hh("label,", "no start frame", align="l")]
    name = {k: lab for k, lab, _ in MEASURES}
    body = []
    for r in t["rows"]:
        p, meas = r[0].split()
        cells = [f"$P={p[1:]}$, {SHORT[meas]}"]
        for c in r[1:]:
            cells.append(c.replace("**", "").replace(" (differs)", "$^{*}$")
                          .replace("below", r"\textsc{below}").replace("overlapping", r"\textsc{overlapping}"))
        body.append(cells)
    write_table(
        "explicit_atlas_registered",
        "The fifteen cells as registered, before the correction: the same ATLAS chain read on the ten registered frames "
        "per replica against experiment 08's implicit \\emph{closed} replicas, with and without the start structure the "
        "three ATLAS replicas share. The predictions were scored on the left-hand reading and were not re-scored after the "
        "chain was found to start open-like.",
        "explicit-atlas-registered", hdr, body, colspec="lrrrlrrl", size=TIGHT,
        note="$^{*}$ this label differs from the registered one. Five cells change their label when the shared start "
             "frame is left out. Three of those five are $P=1$ cells, "
             "where the start frame was never in the set (the two readings use frame 500 and frame 501), so they show how "
             "far a label moves when the single frame takes one step along the trajectory.")

    # ---------------------------------------------------------------- appendix: the P = 1 floor by decile
    dec = d["atlas_P1_floor_by_100ns_decile"]
    rows = [[r"level-0 \M{flip}"] + [f(x, 3) for x in dec["flip"]],
            [r"\M{latent}"] + [f(x, 2) for x in dec["latent"]]]
    write_table(
        "explicit_atlas_deciles",
        "The ATLAS chain's same-state floor at one frame, in each tenth of the 100~ns. It does not fall as the replicas "
        "move away from the structure they started from.",
        "explicit-atlas-deciles", ["measure"] + [f"{10 * i}--{10 * (i + 1)}" for i in range(10)], rows,
        colspec="l" + "r" * 10, size=TIGHT,
        note="Columns are nanoseconds. Over the ten tenths the level-0 \\M{flip} floor runs from "
             + f(min(dec["flip"]), 3) + " to " + f(max(dec["flip"]), 3) + ", while the median frame moves to about "
             + f(start["replicas"]["r1"]["rmsd_to_entry_A"]["2WZB"]["median"], 1) + "--"
             + f(start["replicas"]["r2"]["rmsd_to_entry_A"]["2WZB"]["median"], 1) + "~\\AA{} from the closed entry.")
    print("atlas tables: open/closed implicit ratio at P10 flip", oc, "latent", oc_lat)


if __name__ == "__main__":
    main()
