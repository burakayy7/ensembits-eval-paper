"""Tables for section 4.8 and appendix H that read the Ensembits scores of the merged AdK set (experiment 12's 4AKE
plus experiment 12b's 1AKE) and of experiment 12's own 1AKE runs, which the merge replaces.

Sources (stored result files only):
    results/13-adk-1ake-largebox/compact_p10.csv      the P = 10 and P = 1 grids at full precision
    results/13-adk-1ake-largebox/scores.result.json   per-triple held-out scores, floors per state, pair AUCs, chance
    results/12-adk-explicit-validation/scores.result.json   the same for experiment 12 (for the comparison table only)
    results/09-arxiv-closure/rvq_md_scores.result.json      experiment 05's AdK column (0.2 ns implicit solvent)
    results/13-adk-1ake-largebox/report.md            the P = 1 floor in the seven 10 ns blocks
"""
from __future__ import annotations
import statistics as st
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import importlib.util as _ilu  # the paper's helper module is loaded by path (as experiments/09 does), not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
RESULTS, f, md_tables, read_csv, read_json, signed, write_table = _common.RESULTS, _common.f, _common.md_tables, _common.read_csv, _common.read_json, _common.signed, _common.write_table
E12 = RESULTS / "12-adk-explicit-validation"
E12B = RESULTS / "13-adk-1ake-largebox"
E09 = RESULTS / "09-arxiv-closure"
HOR = ["H0.2", "H10", "H25", "H70"]
EXP05 = "exp 05 (0.2 ns implicit)"
TIGHT = "scriptsize\\setlength{\\tabcolsep}{3.5pt}"


def hh(*lines, align="r"):
    """A two-line table heading, so that a wide table still fits the text block."""
    return "\\shortstack[" + align + "]{" + r"\\".join(lines) + "}"

# (row label, the key compact_p10.csv uses)
MEASURES = [
    (r"level-0 \M{flip} (L0)", "flip"),
    (r"\M{latent}", "latent"),
    (r"\M{z_pool}", "z_pool"),
    (r"16-NN \M{jaccard}", "jaccard"),
    (r"\M{descriptor}", "descriptor"),
    (r"\M{codeword} ($c_0$)", "codeword"),
    (r"\M{cw3} ($c_0{+}c_1{+}c_2$)", "cw3"),
    (r"\M{flip3} (L0$+$L1$+$L2 \M{flip})", "flip3"),
]
ND = {"flip": 3, "latent": 3, "z_pool": 3, "jaccard": 3, "descriptor": 3, "codeword": 3, "cw3": 3, "flip3": 3}


def _compact(rows, quantity):
    return {r["window"]: r for r in rows if r["P"] == "P10" and r["quantity"] == quantity}


def gaps(path, window):
    """The 36 per-triple `latent` minus level-0 `flip` gaps at P = 10, and the stored verdict."""
    d = read_json(path)
    c = (d["windows"][window]["choices"]["P10"] if "windows" in d
         else d["proteins"]["adk"]["choices"]["P10"])
    ho = c["held_out"]
    g = [a - b for a, b in zip(ho["latent"]["per_triple"], ho["flip"]["per_triple"])]
    v = c.get("verdicts", {}).get("latent_vs_flip", {})
    return g, v, c


def _gap_stats(path, window):
    g, v, c = gaps(path, window)
    verdict = v.get("verdict")
    if verdict is None:                                   # experiment 05 stores no verdict; apply the same rule
        verdict = "adds" if (min(g) > 0 and st.mean(g) >= 0.05) else (
            "loses" if (max(g) < 0 and st.mean(g) <= -0.05) else "reflects")
    return {"n": len(g), "mean": st.mean(g), "median": st.median(g), "min": min(g),
            "nle0": sum(1 for x in g if x <= 0), "verdict": verdict,
            "flip": c["held_out"]["flip"]["score"], "latent": c["held_out"]["latent"]["score"],
            "floor": c["floors"]["flip"]["same_mean"],
            "auc_flip": c["floors"]["flip"]["pair_auc"], "auc_latent": c["floors"]["latent"]["pair_auc"]}


def main():
    compact = read_csv(E12B / "compact_p10.csv")
    held, floor, auc = _compact(compact, "held_out"), _compact(compact, "floor"), _compact(compact, "pair_auc")
    scores12b = read_json(E12B / "scores.result.json")
    chance = scores12b["windows"]["H10"]["choices"]["P10"]["chance_flip"]

    cols = [EXP05] + HOR
    stats = {w: _gap_stats(E12B / "scores.result.json", w) for w in HOR}
    stats[EXP05] = _gap_stats(E09 / "rvq_md_scores.result.json", "-")

    # ---------------------------------------------------------------- main text: the compact P = 10 grid
    head = ["measure", "exp.\\ 05, implicit", "H0.2", "H10", r"H25$^{\dagger}$", r"H70$^{\dagger}$"]
    rows = [[r"\textit{held-out score over the 36 triples}"] + [""] * 5]
    for lab, key in MEASURES[:2]:
        rows.append([lab] + [f(float(held[c][key]), ND[key]) for c in cols])
    rows.append([r"\quad \M{latent} $-$ \M{flip}, mean"] + [signed(stats[c]["mean"]) for c in cols])
    rows.append([r"\quad minimum over the triples"] + [signed(stats[c]["min"]) for c in cols])
    rows.append([r"\quad verdict"] + [r"\textsc{" + stats[c]["verdict"] + "}" for c in cols])
    for lab, key in MEASURES[2:]:
        rows.append([lab] + [f(float(held[c][key]), ND[key]) for c in cols])
    rows.append([r"\midrule \textit{same-state floor (mean of the two states)}"] + [""] * 5)
    for lab, key in MEASURES:
        rows.append([lab] + [f(float(floor[c][key]), ND[key]) for c in cols])
    rows.append([r"\midrule \textit{pair AUC}"] + [""] * 5)
    for lab, key in MEASURES:
        rows.append([lab] + [f(float(auc[c][key]), 2) for c in cols])
    write_table(
        "explicit_adk_p10",
        "Adenylate kinase in explicit solvent, ten evenly spaced frames per replica (merged set: experiment 12's 4AKE and "
        "experiment 12b's 1AKE). Held-out score over the 36 triples, the same-state floor (the mean over the six same-state "
        "replica pairs, three per state, in each measure's own units, so read across a row and not down a column) and the pair "
        "AUC over the nine between-state against six same-state pairs. The first column is experiment 05's AdK, 0.2 ns of "
        "implicit solvent, for comparison and not for subtraction.",
        "explicit-adk-p10", head, rows, colspec="l" + "r" * 5, size="scriptsize",
        note=r"$^{\dagger}$ the apo closed state (1AKE) is not held in this window: its held-out scores describe two ensembles "
             r"that have merged, which is physics of apo AdK in this force field and not a tokenizer failure. "
             r"\M{latent} $-$ \M{flip} is the held-out difference with \M{multiframe.verdict} on the 36 per-triple gaps "
             r"(\textsc{adds}: every gap above 0 and the mean at least $+0.05$; \textsc{loses}: every gap below 0 and the mean "
             r"at most $-0.05$; otherwise \textsc{reflects}). Chance level of the level-0 \M{flip} at $P=10$: "
             + f"{chance:.3f}" + r" (two sequences agreeing at random); chance for a pair AUC and for a held-out score is 0.5. Every window of the merged set passed the registered image-clearance rule.")

    # ---------------------------------------------------------------- appendix: P = 1 and P = 5 in one grid
    tabs = md_tables(E12B / "report.md")
    keep = ["horizon", "states", "flip floor open / closed / mean", "flip between", "flip pair AUC",
            "latent floor mean", "held-out latent / flip", "latent vs flip"]
    hdr = ["$P$", "window", hh("states", "held", align="c"),
           hh(r"\M{flip} floor", "open / closed / mean"), hh(r"\M{flip}", "between"), hh(r"\M{flip}", "AUC"),
           hh(r"\M{latent}", "floor"), hh("held-out", r"\M{latent} / \M{flip}"), hh(r"\M{latent}", r"vs \M{flip}", align="l")]
    body, chances = [], {}
    for name, p in (("P1 (even)", "1"), ("P5 (even)", "5")):
        t = next(x for x in tabs if x["heading"] == name)
        idx = [t["header"].index(k) for k in keep]
        ic = t["header"].index("chance")
        chances[p] = sorted({r[ic] for r in t["rows"] if r[ic] != "-"})
        for r in t["rows"]:
            cells = [r[i].replace("**", "").replace("*", "") for i in idx]
            cells[0] = "exp.\\ 05" if cells[0].startswith("exp 05") else cells[0]
            cells[1] = ("both" if cells[1].startswith("both") else "4AKE only$^{\\dagger}$")
            cells[-1] = (cells[-1].replace("adds", r"\textsc{adds}").replace("reflects", r"\textsc{reflects}")
                         .replace("(+", "($+$").replace("(-", "($-$"))
            cells = [c if c != "-" else "--" for c in cells]
            body.append([p] + cells)
    write_table(
        "explicit_adk_p1p5",
        "The same windows of the merged set at $P=1$ (one frame per replica) and $P=5$, beside experiment 05's "
        "implicit-solvent AdK. \\M{flip} floors are given per state and as the mean of the two.",
        "explicit-adk-p1p5", hdr, body, colspec="llcrrrrrl", size=TIGHT,
        note="$^{\\dagger}$ 1AKE is not held in this window. Every window of the merged set is \\code{clean} under the "
             "registered image-clearance rule; experiment 05 is implicit solvent and has no box. The chance level of the "
             "level-0 \\M{flip} is " + " to ".join(chances["1"]) + " at $P=1$ and " + " to ".join(chances["5"])
             + " at $P=5$.")

    # ---------------------------------------------------------------- appendix: the seven 10 ns blocks
    t = next(x for x in tabs if x["heading"].startswith("The P = 1 floor in seven"))
    write_table(
        "explicit_adk_blocks",
        "The level-0 \\M{flip} same-state floor at $P=1$ (one middle frame per replica) in the seven 10 ns blocks of the "
        "merged set. Each value is the mean of three same-state pairs, so it is a description and not a test.",
        "explicit-adk-blocks", [c.replace("4AKE floor", "4AKE floor").replace("1AKE floor", "1AKE floor") for c in t["header"]],
        [[c.replace("**", "") for c in r] for r in t["rows"]], colspec="llrrl", size="small",
        note="Labels: h = holds, c = crosses, m = mixed, by the registered drift rule. Registered prediction 8 (no trend in "
             "the seven block values) is not evaluable, because no state is held in every block.")

    # ---------------------------------------------------------------- appendix: the per-triple gaps, 12 against 12b
    head = ["window", "set", r"\M{flip}", r"\M{latent}", hh("mean", "gap"), hh("median", "gap"), hh("minimum", "gap"),
            hh("triples", r"$\le 0$"), "verdict", "floor", hh("AUC", r"\M{flip}"), hh("AUC", r"\M{latent}")]
    rows = []
    s05 = stats[EXP05]
    rows.append(["exp.\\ 05", "implicit", f(s05["flip"]), f(s05["latent"]), signed(s05["mean"]), signed(s05["median"]),
                 signed(s05["min"]), "0 of 36", r"\textsc{" + s05["verdict"] + "}", f(s05["floor"]),
                 f(s05["auc_flip"], 2), f(s05["auc_latent"], 2)])
    for w in HOR:
        for tag, path in (("exp.\\ 12", E12 / "scores.result.json"), ("12b (merged)", E12B / "scores.result.json")):
            s = _gap_stats(path, w)
            rows.append([w, tag, f(s["flip"]), f(s["latent"]), signed(s["mean"]), signed(s["median"]), signed(s["min"], 4),
                         f"{s['nle0']} of {s['n']}", r"\textsc{" + s["verdict"] + "}", f(s["floor"]),
                         f(s["auc_flip"], 2), f(s["auc_latent"], 2)])
    write_table(
        "explicit_adk_gaps",
        "Why two sets with almost the same mean gap get different verdicts. The held-out level-0 \\M{flip} and \\M{latent} "
        "scores at $P=10$, and the 36 per-triple \\M{latent}-minus-\\M{flip} gaps, for experiment 12 (its own 1AKE runs, "
        "withdrawn) and for the merged set of experiment 12b. \\textsc{adds} needs every one of the 36 gaps above 0 and a mean "
        "of at least $+0.05$, so a single near-zero triple changes the verdict while the mean and the median do not move.",
        "explicit-adk-gaps", head, rows, colspec="llrrrrrrlrrr", size=TIGHT,
        note="The floor is the level-0 \\M{flip} same-state floor, the mean of the two states. The AUC columns are the pair "
             "AUCs of the same two measures. Experiment 12's 1AKE replicas are shown here only to explain the verdict rule; "
             "they are not part of the merged set and every claim that rested on them is withdrawn.")
    print("explicit_adk tables: chance", chance)


if __name__ == "__main__":
    main()
