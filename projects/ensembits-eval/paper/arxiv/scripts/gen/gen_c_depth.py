"""Tables and the figure of section 4.4 (does going deeper in the RVQ close the gap).

Stored sources, all under results/09-arxiv-closure/:
  rvq_md_verdicts_macro.csv      the blind-macro labels and gaps at each depth (basis `robust` = the label that survives a change of frames)
  rvq_md_scores.result.json      per-protein same-state floors, held-out scores and the share of decided (non-tie) residue decisions
  rvq04_analysis_all.result.json experiment 04 at every depth: AUC, the latent's lead, the control floor, the localisation medians
  rvq_chance.result.json         the chance flip of each depth
  fig4_exp09_depth.csv           the figure's data
The computed share of the level-0 gap and the closing status are checked against the stored table of record (paper_tables.md, section 10.1).
"""
from __future__ import annotations
import sys
from pathlib import Path

A = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(A))
import importlib.util as _ilu  # the paper's helper module is loaded by path (as experiments/09 does), not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
RESULTS, FIGS, T, f, signed, write_table, read_csv, read_json, md_tables = _common.RESULTS, _common.FIGS, _common.T, _common.f, _common.signed, _common.write_table, _common.read_csv, _common.read_json, _common.md_tables

R9 = RESULTS / "09-arxiv-closure"
PROTEINS = [("adk", "AdK"), ("arf6", "ARF6"), ("livbp", "LIVBP"), ("eftu", "EF-Tu"), ("pgk", "PGK")]
# the six depths, in the two families, with the name used in the paper
DEPTHS = [("flip", "L0 flip"), ("flip2", "L0+L1 flip"), ("flip3", "L0+L1+L2 flip"),
          ("codeword", r"\M{c0}"), ("cw2", r"\M{c0+c1}"), ("cw3", r"\M{c0+c1+c2}")]
BASE = {"flip": "flip", "flip2": "flip", "flip3": "flip", "codeword": "codeword", "cw2": "codeword", "cw3": "codeword"}
ALL_MEASURES = [("flip", "L0"), ("flip2", "L0+L1"), ("flip3", "L0+L1+L2"), ("codeword", "c0"), ("cw2", "c0+c1"),
                ("cw3", "c0+c1+c2"), ("latent", "latent")]


def _macro():
    """{(comparator, at): row} for the blind macro, label that survives a change of frames (basis `robust`), latent as the lead."""
    out = {}
    for r in read_csv(R9 / "rvq_md_verdicts_macro.csv"):
        if r["scope"] == "blind" and r["basis"] == "robust" and r["lead"] == "latent" and r["test"] == "level":
            out[(r["comparator"], r["at"])] = r
    return out


def _status(verdict: str, share: float) -> str:
    """The pre-registered closing rule: closed if the label is no longer `adds`, narrowed if `adds` and at most half the level-0 gap."""
    if verdict != "adds":
        return "closed"
    return "narrowed" if share <= 0.5 else "not closed"


def _cell(r, share):
    return f"\\M{{{r['verdict']}}} {signed(float(r['macro_gap']))} ({share:.2f})"


def depth_macro(macro, x):
    """Main text: the depth table, the two primary readings in one."""
    rows, check = [], []
    for comp, name in DEPTHS:
        cells = []
        for at in ("P1", "P5", "P10"):
            r, base = macro[(comp, at)], macro[(BASE[comp], at)]
            share = float(r["macro_gap"]) / float(base["macro_gap"])
            cells.append(_cell(r, share))
            check.append((comp, at, r["verdict"], float(r["macro_gap"]), share, _status(r["verdict"], share)))
        d = x["difference"][comp]
        agree = "agree" if (_status(macro[(comp, "P10")]["verdict"], 1.0) == "not closed") == (d["verdict"] == "adds") else "differ"
        rows.append([name] + cells + [f"\\M{{{d['verdict']}}} {signed(d['difference'])}", agree])
    write_table(
        "c_depth_macro",
        "Reading the quantizer one level deeper. Columns 2--4: the latent's lead over that depth in the blind macro (ARF6, LIVBP, "
        "EF-Tu, PGK), as the label that survives a change of frames, the macro gap in held-out score (chance 0.5), and that gap as a "
        "share of the level-0 gap. Column 5: the same contrast as a difference of whole-protein AUCs on experiment 04's X-ray pairs "
        "(32 movers, 35 controls). Every \\M{adds} cell is \\emph{not closed} by the pre-registered rule, every other cell \\emph{closed}.",
        "depth-macro",
        ["depth", "$P=1$", "$P=5$", "$P=10$ (primary)", "exp.\\ 04 X-ray", "agree?"],
        rows, colspec="l" + "l" * 5, size="scriptsize", placement="!htbp",
        note="Sources: \\code{rvq_md_verdicts_macro.csv} (basis \\code{robust}) and \\code{rvq04_analysis_all.result.json}.")
    return check


def depth_md(scores):
    """Appendix: the per-protein floor, held-out score and decided share at each depth."""
    rows = []
    for key, name in PROTEINS:
        ch = scores["proteins"][key]["choices"]
        for at, lab in (("P1", "$P=1$"), ("P10", "$P=10$")):
            cells = []
            for m, _ in ALL_MEASURES:
                fl = ch[at]["floors"][m]["same_mean"]
                ho = ch[at]["held_out"][m]["score"]
                cells.append(f"{fl:.3f}/{ho:.3f}")
            rows.append([f"{name}, {lab}"] + cells)
    write_table(
        "c_depth_md_floors",
        "Same-state floor and held-out score at each depth, per protein, even frames. Each cell is floor/held-out score. For the "
        "exact-match flips the floor is the mean share of residues whose code tuple differs between two replicas of one state; for the "
        "codeword distances and the latent it is the mean distance between replicas of one state, in codebook units. The held-out score "
        "is the share of the 36 triples in which the same-state replica is the closer one (chance 0.5).",
        "depth-md-floors",
        ["protein, frames"] + [n for _, n in ALL_MEASURES],
        rows, colspec="l" + "r" * len(ALL_MEASURES), size="scriptsize", long=True,
        note="Source: \\code{rvq_md_scores.result.json}.")

    rows = []
    for key, name in PROTEINS:
        ho = scores["proteins"][key]["choices"]["P10"]["held_out"]
        rows.append([name] + [f(ho[m]["decided"], 2) for m, _ in ALL_MEASURES])
    write_table(
        "c_depth_decided",
        "The share of residue-level decisions in the held-out test at $P=10$ that were not ties. A flip that is $0$ for both candidates, "
        "or $1$ for both, cannot decide, and the deeper the flip the more often it is $1$ for both.",
        "depth-decided",
        ["protein"] + [n for _, n in ALL_MEASURES],
        rows, size="scriptsize", long=True, note="Source: \\code{rvq_md_scores.result.json}.")


def depth_exp04(x, chance):
    """Appendix: experiment 04 at every depth, both methods, with the control floor and the chance flip."""
    order = [("latent", "latent"), ("flip", "L0 flip"), ("flip2", "L0+L1 flip"), ("flip3", "L0+L1+L2 flip"),
             ("codeword", "c0"), ("cw2", "c0+c1"), ("cw3", "c0+c1+c2"), ("jaccard", "Jaccard"), ("descriptor", "descriptor")]
    rows = []
    for group in ("X-ray", "cryo-EM"):
        g = x["groups"][group]
        for m, name in order:
            a = g["auc"][m]
            auc = f"{f(a['auc'])} [{f(a['interval'][0])}, {f(a['interval'][1])}]"
            if m == "latent":
                diff, lab = "--", "--"
            else:
                d = g["difference"][m]
                diff = f"{signed(d['difference'])} [{signed(d['difference_interval'][0])}, {signed(d['difference_interval'][1])}]"
                lab = f"\\M{{{d['verdict']}}}"
            cf = chance["experiment_04"][group].get(m)
            rows.append([f"{group}, {name}", auc, diff, lab, f(g["floor"][m]["median"]),
                         f(cf["chance_flip"]) if cf else "--"])
    write_table(
        "c_depth_exp04",
        "Experiment 04 at every depth, one frame per structure. Whole-protein AUC of movers against controls (chance 0.5) with its "
        "95\\% interval, the latent's lead with its interval and the pre-registered label (margin 0.05 with an interval above zero), "
        "the median control floor, and the chance flip: the probability that two residues drawn from the observed code usage differ. "
        "X-ray: 32 movers, 35 controls. Cryo-EM: 13 movers, 12 controls.",
        "depth-exp04",
        ["data, measure", "AUC [95\\% interval]", "latent $-$ measure [interval]", "label", "control floor", "chance flip"],
        rows, colspec="lllllr", size="scriptsize", long=True,
        note="Sources: \\code{rvq04_analysis_all.result.json}, \\code{rvq_chance.result.json}.")


def depth_localisation(x):
    """Appendix: does the measure rank hinge residues above backbone-unchanged ones (experiment 04)."""
    order = [("latent", "latent"), ("flip", "L0 flip"), ("flip2", "L0+L1 flip"), ("flip3", "L0+L1+L2 flip"),
             ("codeword", "c0"), ("cw2", "c0+c1"), ("cw3", "c0+c1+c2"), ("jaccard", "Jaccard"), ("descriptor", "descriptor")]
    rows = []
    for group in ("X-ray", "cryo-EM"):
        loc = x["groups"][group]["localisation"]
        for m, name in order:
            if m == "latent":
                lead = "--"
            else:
                d = loc["difference"][m]
                lead = f"{signed(d['mean'])} [{signed(d['interval'][0])}, {signed(d['interval'][1])}] \\M{{{d['verdict']}}}"
            rows.append([f"{group}, {name}", f(loc["median_auc"][m]), lead])
    write_table(
        "c_depth_localisation",
        "Localisation in experiment 04: the median per-mover AUC for ranking hinge residues above backbone-unchanged ones (chance 0.5), "
        "and the latent's lead over each measure as a mean over movers with its 95\\% interval and label. Only movers with both classes "
        "of residue are read (29 X-ray, 13 cryo-EM).",
        "depth-localisation",
        ["data, measure", "median per-mover AUC", "latent $-$ measure, mean [interval]"],
        rows, colspec="lrl", size="scriptsize", note="Source: \\code{rvq04_analysis_all.result.json}.")


def figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5, "legend.fontsize": 8,
                         "xtick.labelsize": 8, "ytick.labelsize": 8, "pdf.fonttype": 42})
    rows = read_csv(R9 / "fig4_exp09_depth.csv")
    labels = [n for _, n in ALL_MEASURES]
    xs = list(range(len(ALL_MEASURES)))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.3, 2.15))

    marks = ["o", "s", "^", "D", "v"]
    for (key, name), mk in zip(PROTEINS, marks):
        ys = []
        for m, _ in ALL_MEASURES:
            v = [r for r in rows if r["panel"] == "held-out at P10" and r["protein"] == key and r["measure"] == m]
            ys.append(float(v[0]["value"]))
        ax1.plot(xs, ys, marker=mk, markersize=3.4, linewidth=1.0, label=name)
    ax1.axhline(0.5, linestyle="--", linewidth=0.8, color="0.4")
    ax1.set_xticks(xs); ax1.set_xticklabels(labels, rotation=35, ha="right")
    ax1.set_ylabel("held-out score ($P=10$)")
    ax1.set_title("Five MD proteins, ten frames")
    ax1.legend(ncol=2, frameon=False, loc="upper left")
    ax1.set_ylim(0.48, 0.88)

    for group, off, mk in (("X-ray", -0.13, "o"), ("cryo-EM", 0.13, "s")):
        ys, lo, hi = [], [], []
        for m, _ in ALL_MEASURES:
            v = [r for r in rows if r["panel"] == "experiment 04 AUC" and r["group"] == group and r["measure"] == m][0]
            ys.append(float(v["auc"])); lo.append(float(v["auc"]) - float(v["low"])); hi.append(float(v["high"]) - float(v["auc"]))
        ax2.errorbar([v + off for v in xs], ys, yerr=[lo, hi], marker=mk, markersize=3.4, linewidth=0,
                     elinewidth=0.8, capsize=2, label=group)
    ax2.axhline(0.5, linestyle="--", linewidth=0.8, color="0.4")
    ax2.set_xticks(xs); ax2.set_xticklabels(labels, rotation=35, ha="right")
    ax2.set_ylabel("whole-protein AUC (one frame)")
    ax2.set_title("Experiment 04's 92 pairs")
    ax2.legend(frameon=True, framealpha=1.0, edgecolor="none", loc="lower center", ncol=2)
    ax2.set_ylim(0.40, 1.02)
    for ax in (ax1, ax2):
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    fig.tight_layout(pad=0.4)
    fig.savefig(FIGS / "c_fig_depth.pdf", format="pdf", bbox_inches="tight")
    plt.close(fig)


def _check(check):
    """The computed share and status against the stored table of record (paper_tables.md section 10.1)."""
    stored = {}
    for t in md_tables(R9 / "paper_tables.md"):
        if t["heading"].startswith("10.1"):
            for row in t["rows"]:
                stored[row[0]] = row[1:]
    names = {"flip": "L0 flip", "flip2": "L0+L1 flip", "flip3": "L0+L1+L2 flip", "codeword": "c0", "cw2": "c0+c1", "cw3": "c0+c1+c2"}
    cols = {"P1": 0, "P5": 1, "P10": 2}
    bad = []
    for comp, at, verdict, gap, share, status in check:
        want = stored[names[comp]][cols[at]]
        mine = f"`{verdict}` {gap:+.3f} ({share:.2f}) **{status}**"
        if want.replace("−", "-") != mine:
            bad.append((want, mine))
    for w, m in bad:
        print("  MISMATCH stored:", w, "| computed:", m)
    print(f"  depth macro: {len(check) - len(bad)}/{len(check)} cells match paper_tables.md 10.1")
    return not bad


def main():
    macro = _macro()
    x = read_json(R9 / "rvq04_analysis_all.result.json")
    scores = read_json(R9 / "rvq_md_scores.result.json")
    chance = read_json(R9 / "rvq_chance.result.json")
    check = depth_macro(macro, x["groups"]["X-ray"])
    depth_md(scores)
    depth_exp04(x, chance)
    depth_localisation(x)
    figure()
    assert _check(check), "computed depth table disagrees with the stored table of record"


if __name__ == "__main__":
    main()
