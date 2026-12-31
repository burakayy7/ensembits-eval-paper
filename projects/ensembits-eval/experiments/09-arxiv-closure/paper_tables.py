"""Experiment 09, Part 4: the paper's tables and figures, rebuilt from the stored results of experiments 01-09.

Run:  .venvs/ensembits-eval/bin/python -I experiments/09-arxiv-closure/paper_tables.py

Presentation only. Nothing here scores, fits or re-measures anything: every number is read from a result file named beside it, differences are
the only arithmetic, and a number that is not in a file is printed as "-" (never as zero). It reuses experiment 06's builder
(`experiments/06-paper-closure/paper_tables.py`, loaded by path), with three changes made on purpose:

* the label of `codeword` is **"c0 (level-0 codeword distance)"**, not "codeword (sum of codes)": the measure is the distance between the two
  level-0 codebook vectors (`baselines.py`: `book0[tokens0]`), never a sum of the three levels. Experiments 04 and 05 are unchanged by this: the number was
  right and the name was wrong; `results/09-arxiv-closure/label_correction.md` lists every place the old name was printed.
* sections 7 and 8 and the scope list of experiment 06 (written when P = 10 rested on two proteins and the neural audit covered three) are replaced by
  their experiment 07, 08 and 09 versions;
* sections 8-10 are new: experiments 07 and 08 (the proteins, the five-protein P sweep and lambda sweep) and experiment 09 (the three levels of the
  quantizer, other tokenizers, the Holm check, the audit).

Writes, into results/09-arxiv-closure/: paper_tables.md and fig2b_five_protein_p_sweep, fig3b_five_protein_lambda_sweep, fig4_exp09_depth, fig5_exp09_tokenizers
(each .png at 300 dpi, .svg, and the numbers plotted in .csv). Figures 1-3 of experiment 06 are not redrawn: they are unchanged and stay where they are.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import re
import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                                  # noqa: E402
from matplotlib.lines import Line2D                                              # noqa: E402

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
REPO = PROJECT.parents[1]
RESULTS = PROJECT / "results"
OUT = RESULTS / "09-arxiv-closure"
sys.path.insert(0, str(PROJECT))


def sibling(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


p6 = sibling("paper_tables_06", PROJECT / "experiments" / "06-paper-closure" / "paper_tables.py")
C = sibling("common_09", HERE / "common.py")
R = sibling("report_09", HERE / "report.py")

EXPERIMENTS = p6.EXPERIMENTS + ["07-liganded-hinges", "08-more-movers", "09-arxiv-closure"]
p6.EXPERIMENTS = EXPERIMENTS
p6.LABELS["codeword"] = "c0 (level-0 codeword distance)"
SLOT, INK, INK2, GRID = p6.SLOT, p6.INK, p6.INK2, p6.GRID
MARKERS, STYLES, MEASURES7, LABELS = p6.MARKERS, p6.STYLES, p6.MEASURES7, p6.LABELS
PROTEINS = [("adk", "AdK"), ("arf6", "ARF6"), ("livbp", "LIVBP"), ("eftu", "EF-Tu"), ("pgk", "PGK")]
table, f, csv_rows, sha256, git_state, style_axes = p6.table, p6.f, p6.csv_rows, p6.sha256, p6.git_state, p6.style_axes
plt.rcParams.update({"svg.hashsalt": "ensembits-eval-09"})


def save(fig, stem: str, rows: list):
    for ext in ("png", "svg"):
        extra = {"metadata": {"Date": None}} if ext == "svg" else {}
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, facecolor="white", bbox_inches="tight", **extra)
    plt.close(fig)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT / f"{stem}.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {stem}.png, .svg, .csv")


p6.save = save                                                                    # experiment 06's figure functions write here


# ---------------------------------------------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------------------------------------------

def figure_2b():
    """Experiments 05 and 08: held-out score against frames per ensemble, the five proteins whose states stayed apart."""
    rows = [r for r in csv_rows(RESULTS / "08-more-movers" / "per_protein_p_sweep.csv") if r["choice"] == "even" and r["status"] == "stayed apart"]
    fig, axes = plt.subplots(2, 3, figsize=(9.2, 6.0), sharey=True)
    plotted = []
    for ax, (key, title) in zip(axes.ravel(), PROTEINS):
        style_axes(ax)
        ends = []
        for i, m in enumerate(MEASURES7):
            pts = sorted(((int(r["P"]), float(r["heldout_score"])) for r in rows if r["protein"] == key and r["measure"] == m))
            xs, ys = [p for p, _ in pts], [v for _, v in pts]
            ax.plot(xs, ys, color=SLOT[i], linestyle=STYLES[i], marker=MARKERS[i], markersize=4.5, linewidth=1.3, markeredgecolor="white", markeredgewidth=0.7, zorder=3)
            ends.append((ys[-1], m, i))
            plotted += [{"protein": key, "P": p, "measure": m, "held_out_score": v} for p, v in pts]
        ax.axhline(0.5, color=INK2, linewidth=0.9, linestyle=(0, (4, 3)))
        ax.set_xticks([1, 5, 10])
        ax.set_xlim(0.6, 11)
        ax.set_xlabel("frames per ensemble (P)", fontsize=8)
        ax.set_title(title, fontsize=9.5, loc="left")
    axes[0, 0].set_ylabel("held-out score", fontsize=8.5)
    axes[1, 0].set_ylabel("held-out score", fontsize=8.5)
    axes[0, 0].set_ylim(0.45, 1.0)
    legend_ax = axes[1, 2]
    legend_ax.axis("off")
    handles = [Line2D([0], [0], color=SLOT[i], linestyle=STYLES[i], marker=MARKERS[i], markersize=5, linewidth=1.3, markeredgecolor="white", label=LABELS[m]) for i, m in enumerate(MEASURES7)]
    handles.append(Line2D([0], [0], color=INK2, linestyle=(0, (4, 3)), linewidth=0.9, label="chance (0.5)"))
    legend_ax.legend(handles=handles, loc="center left", fontsize=8, frameon=False)
    fig.suptitle("Experiments 05 and 08: held-out score against P, five proteins whose two states stayed apart (0.2 ns, implicit solvent)", fontsize=9.5, x=0.01, ha="left", y=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    save(fig, "fig2b_five_protein_p_sweep", plotted)


def figure_3b():
    """Experiment 08, Part C: the four lambda contrasts over the five proteins."""
    rows = csv_rows(RESULTS / "08-more-movers" / "lambda_contrasts.csv")
    tags = ["lam0", "lam0p05", "e0", "lam0p25", "lam0p5", "lam1", "lam5", "lam10", "lam50", "lam100", "lam500", "nosftd"]
    shown = {"lam0": "0", "lam0p05": "0.05", "e0": "0.1", "lam0p25": "0.25", "lam0p5": "0.5", "lam1": "1", "lam5": "5", "lam10": "10", "lam50": "50", "lam100": "100",
             "lam500": "500", "nosftd": "no\nSFTD"}
    panels = [("Q_latent_minus_flip", "Q: held-out latent − flip", 0.05), ("W_zpool_minus_latent", "W: held-out z_pool − latent", 0.05),
              ("F_flip_floor_P10", "F: flip same-state floor", None), ("G_latent_gain_P1_to_P10", "G: latent held-out, P10 − P1", None)]
    fig, axes = plt.subplots(2, 2, figsize=(7.6, 5.6), sharex=True)
    plotted = []
    for ax, (col, title, margin) in zip(axes.ravel(), panels):
        style_axes(ax)
        ax.axvspan(tags.index("lam10") - 0.4, tags.index("lam10") + 0.4, color="#f0f0f0", zorder=0)
        for i, (key, name) in enumerate(PROTEINS):
            ys = [float(next(r[col] for r in rows if r["checkpoint"] == t and r["protein"] == key)) for t in tags]
            xs = list(range(len(tags)))
            ax.plot(xs[:-1], ys[:-1], color=SLOT[i], marker=MARKERS[i], markersize=4.5, linewidth=1.3, markeredgecolor="white", markeredgewidth=0.7, zorder=3)
            ax.plot(xs[-1:], ys[-1:], color=SLOT[i], marker=MARKERS[i], markersize=5.5, markerfacecolor="white", markeredgewidth=1.3, linestyle="none", zorder=3)
            plotted += [{"panel": col, "protein": key, "checkpoint": t, "lambda": shown[t].replace("\n", " "), "value": y} for t, y in zip(tags, ys)]
        if margin is not None:
            ax.axhline(margin, color=INK2, linewidth=0.9, linestyle=(0, (4, 3)))
            ax.axhline(0, color="#9c9c9c", linewidth=0.8)
        ax.set_title(title, fontsize=9, loc="left")
        ax.set_xticks(range(len(tags)))
        ax.set_xticklabels([shown[t] for t in tags], fontsize=7)
    fig.supxlabel("SFTD consistency weight λ (shaded: λ = 10, the checkpoint used in experiments 02-09; dashed: decision margin +0.05)", fontsize=8, color=INK2, y=0.07)
    handles = [Line2D([0], [0], marker=MARKERS[i], color=SLOT[i], linewidth=1.3, markersize=5, markeredgecolor="white", label=name) for i, (_, name) in enumerate(PROTEINS)]
    handles.append(Line2D([0], [0], marker="o", color=INK2, markerfacecolor="white", markeredgewidth=1.3, linestyle="none", markersize=5.5, label="trained without SFTD"))
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle("Experiment 08: what changes when the tokenizer is trained with another λ (five proteins, P = 10, even frames)", fontsize=9.5, x=0.01, ha="left", y=0.995)
    fig.tight_layout(rect=(0, 0.1, 1, 0.97))
    save(fig, "fig3b_five_protein_lambda_sweep", plotted)


def figure_4(data, V):
    """Experiment 09, Part 1: the held-out score of each depth at P = 10 (five proteins) and the whole-protein AUC of each depth (experiment 04, X-ray)."""
    order = ["flip", "flip2", "flip3", "codeword", "cw2", "cw3", "latent"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.0, 3.8), gridspec_kw={"width_ratios": [1.15, 1]})
    plotted = []
    for ax in (a, b):
        style_axes(ax)
        ax.grid(axis="y", visible=False)
        ax.grid(axis="x", color=GRID, linewidth=0.6)
    for j, (key, name) in enumerate(PROTEINS):
        held = data["md"]["proteins"][key]["choices"]["P10"]["held_out"]
        for i, m in enumerate(order):
            y = i + (j - 2) * 0.12
            a.plot([held[m]["score"]], [y], marker=MARKERS[j], markersize=5.5, color=SLOT[j], markeredgecolor="white", markeredgewidth=0.7, linestyle="none", zorder=3)
            plotted.append({"panel": "held-out at P10", "protein": key, "measure": m, "value": held[m]["score"]})
    a.axvline(0.5, color=INK2, linewidth=0.9, linestyle=(0, (4, 3)))
    a.set_yticks(range(len(order)))
    a.set_yticklabels([R.NAMES[m] for m in order], fontsize=8.5)
    a.set_ylim(len(order) - 0.4, -0.6)
    a.set_xlabel("held-out score at P = 10 (same-state replica is the closer one)", fontsize=8)
    a.set_title("five MD proteins", fontsize=9.5, loc="left")
    a.legend(handles=[Line2D([0], [0], marker=MARKERS[j], color=SLOT[j], linestyle="none", markersize=5.5, markeredgecolor="white", label=name) for j, (_, name) in enumerate(PROTEINS)],
             fontsize=7.5, frameon=False, loc="upper right")
    for gi, (group, colour, marker) in enumerate((("X-ray", SLOT[0], "o"), ("cryo-EM", SLOT[1], "s"))):
        for i, m in enumerate(order):
            e = data["all"][group]["auc"][m]
            y = i + (-0.14 if gi == 0 else 0.14)
            b.plot(e["interval"], [y, y], color=colour, linewidth=1.5, solid_capstyle="round", zorder=2)
            b.plot([e["auc"]], [y], marker=marker, markersize=5.5, color=colour, markeredgecolor="white", markeredgewidth=0.8, zorder=3)
            plotted.append({"panel": "experiment 04 AUC", "group": group, "measure": m, "auc": e["auc"], "low": e["interval"][0], "high": e["interval"][1]})
    b.axvline(0.5, color=INK2, linewidth=0.9, linestyle=(0, (4, 3)))
    b.set_yticks(range(len(order)))
    b.set_yticklabels([])
    b.set_ylim(len(order) - 0.4, -0.6)
    b.set_xlim(0.6, 1.0)
    b.set_xlabel("whole-protein AUC, movers vs controls (95% interval)", fontsize=8)
    b.set_title("experiment 04, one frame", fontsize=9.5, loc="left")
    b.legend(handles=[Line2D([0], [0], marker=m, color=c, linewidth=1.5, markersize=5.5, markeredgecolor="white", label=g) for g, c, m in (("X-ray", SLOT[0], "o"), ("cryo-EM", SLOT[1], "s"))],
             fontsize=7.5, frameon=False, loc="lower left")
    fig.suptitle("Experiment 09: the three levels of the quantizer, scored at each depth against the latent", fontsize=9.5, x=0.01, ha="left", y=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    save(fig, "fig4_exp09_depth", plotted)


def figure_5(data):
    """Experiment 09, Part 2: the X-ray same-state floors and the AUCs of the tokens and the continuous vectors, per tokenizer."""
    names = [("Ensembits (L0)", None)] + [(n, n) for n, t in data["tok"].items() if t.get("status") == "scored"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 3.0 + 0.25 * len(names)), sharey=True)
    plotted = []
    for ax in (a, b):
        style_axes(ax)
        ax.grid(axis="y", visible=False)
        ax.grid(axis="x", color=GRID, linewidth=0.6)
    for i, (label, key) in enumerate(names):
        if key is None:
            fl = data["all"]["X-ray"]["floor"]["flip"]
            auc = {"flip": data["all"]["X-ray"]["auc"]["flip"], "latent": data["all"]["X-ray"]["auc"]["latent"]}
        else:
            g = data["tok"][key]["groups"]["X-ray"]
            fl = g["floor"]["flip"]
            auc = g["auc"]
        a.plot([fl["q1"], fl["q3"]], [i, i], color=SLOT[0], linewidth=1.8, solid_capstyle="round", zorder=2)
        a.plot([fl["median"]], [i], marker="o", markersize=6, color=SLOT[0], markeredgecolor="white", markeredgewidth=0.8, zorder=3)
        plotted.append({"tokenizer": label, "panel": "control flip floor", "median": fl["median"], "q1": fl["q1"], "q3": fl["q3"]})
        for kind, colour, marker, off in (("flip", SLOT[0], "o", -0.13), ("latent", SLOT[1], "s", 0.13)):
            if kind in auc:
                e = auc[kind]
                b.plot(e["interval"], [i + off] * 2, color=colour, linewidth=1.5, solid_capstyle="round", zorder=2)
                b.plot([e["auc"]], [i + off], marker=marker, markersize=5.5, color=colour, markeredgecolor="white", markeredgewidth=0.8, zorder=3)
                plotted.append({"tokenizer": label, "panel": "AUC", "kind": kind, "auc": e["auc"], "low": e["interval"][0], "high": e["interval"][1]})
    a.set_yticks(range(len(names)))
    a.set_yticklabels([n for n, _ in names], fontsize=8.5)
    a.set_ylim(len(names) - 0.4, -0.6)
    a.set_xlim(0, 1)
    a.set_xlabel("same-state flip floor, X-ray controls (median, quartiles)", fontsize=8)
    a.set_title("how often a token changes with nothing changing", fontsize=9, loc="left")
    b.axvline(0.5, color=INK2, linewidth=0.9, linestyle=(0, (4, 3)))
    b.set_xlim(0.6, 1.0)
    b.set_xlabel("whole-protein AUC, X-ray movers vs controls (95% interval)", fontsize=8)
    b.set_title("separating movers from controls", fontsize=9, loc="left")
    b.legend(handles=[Line2D([0], [0], marker=m, color=c, linewidth=1.5, markersize=5.5, markeredgecolor="white", label=l) for l, c, m in (("discrete token flip", SLOT[0], "o"), ("continuous latent", SLOT[1], "s"))],
             fontsize=7.5, frameon=False, loc="lower left")
    fig.suptitle("Experiment 09, Part 2: other public structure tokenizers on experiment 04's 92 pairs (one frame)", fontsize=9.5, x=0.01, ha="left", y=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save(fig, "fig5_exp09_tokenizers", plotted)


# ---------------------------------------------------------------------------------------------------------------
# sections
# ---------------------------------------------------------------------------------------------------------------

def status_table() -> str:
    rows = []
    for exp, path in (("07", RESULTS / "07-liganded-hinges" / "manifest.csv"), ("08", RESULTS / "08-more-movers" / "manifest.csv")):
        seen = {}
        for r in csv_rows(path):
            seen.setdefault(r["protein"], []).append(r)
        for protein, pair in seen.items():
            o = next(r for r in pair if r["state"] == "open")
            c = next(r for r in pair if r["state"] == "closed")
            rows.append([exp, {"eftu": "EF-Tu", "argk": "ArgK"}.get(protein, protein.upper()), f"{o['entry']} / {c['entry']}", o["residues"], o["stay_apart_status"],
                         f(float(o["between_median_A"]), 2), f(float(o["within_median_A"]), 2), f(float(o["start_rmsd_A"]), 2),
                         "yes" if o["c1_own_side"] == "True" else "no", "yes" if o["c2_gap_kept"] == "True" else "no"])
    return table(["experiment", "protein", "open / closed entries", "residues", "status", "between (median Å)", "within (median Å)", "start RMSD (Å)", "C1 own side", "C2 gap kept"], rows,
                 ["l", "l", "l", "r", "l", "r", "r", "r", "l", "l"])


def exp07() -> str:
    d = json.loads((RESULTS / "07-liganded-hinges" / "separation.result.json").read_text())
    p = d["protein"]
    out = ["## 8. Experiment 07: maltose-bound MBP, to make LAO and MBP stay apart\n"]
    out.append("Source: `results/07-liganded-hinges/separation.result.json`, `manifest.csv`, `report.md`.\n")
    out.append(f"The ligand-bound MBP pair (1OMP open, 1ANF closed, maltose kept) did **not** stay two states in 0.2 ns of implicit solvent: C1 (every replica at least 90% of its frames "
               f"nearer its own start) was **{p['c1_own_side']}**, C2 (between-state RMSD at least 1.25 × within and 0.5 × the start RMSD) **{p['c2_gap_kept']}** "
               f"(between {f(p['between_median_A'], 2)} Å, within {f(p['within_median_A'], 2)} Å, start {f(p['start_rmsd_A'], 2)} Å, ratio to start {f(p['between_over_start'], 2)}). "
               f"Its status is `{p['status']}`; it is shown and **never pooled**. What this does not show: " + "; ".join(d["not_shown"]) + ".\n")
    return "\n".join(out)


def exp08() -> str:
    out = ["## 9. Experiment 08: more movers, five stay-apart proteins\n"]
    out.append("Source: `results/08-more-movers/` (`manifest.csv`, `per_protein_p_sweep.csv`, `verdicts_macro.csv`, `macro_summary.csv`, `lambda_contrasts.csv`, `report.md`).\n")
    out.append("### Which proteins stayed two states (experiments 07 and 08, one rule)\n")
    out.append(status_table())
    out.append("MurD was not run (the rule written beforehand: only if fewer than three of the four new proteins stayed apart; three did). ArgK and MBP + maltose are shown and not pooled.\n")
    out.append("### Held-out score by P, the seven measures, even frames\n")
    rows = [r for r in csv_rows(RESULTS / "08-more-movers" / "per_protein_p_sweep.csv") if r["choice"] == "even" and r["status"] == "stayed apart"]
    body = []
    for key, name in PROTEINS:
        for m in MEASURES7:
            vals = {int(r["P"]): r for r in rows if r["protein"] == key and r["measure"] == m}
            body.append([name, LABELS[m]] + [f(float(vals[P]["heldout_score"])) for P in (1, 5, 10)] + [f(float(vals[10]["same_state_mean"])), f(float(vals[10]["pair_level_auc"]), 2)])
    out.append(table(["protein", "measure", "held-out, P = 1", "P = 5", "P = 10", "same-state floor, P = 10", "pair-level AUC, P = 10"], body, ["l", "l", "r", "r", "r", "r", "r"]))
    out.append("### The pre-registered contrasts, blind macro (ARF6, LIVBP, EF-Tu, PGK) and the macro over all five\n")
    body = []
    for r in csv_rows(RESULTS / "08-more-movers" / "verdicts_macro.csv"):
        if r["basis"] == "even" and r["at"] in ("P10", "1->10") and r["lead"] == "latent" and r["comparator"] in ("flip", "jaccard", "descriptor", "z_pool", "codeword"):
            body.append([r["scope"], f"{r['lead']} − {r['comparator']}", "held-out at P = 10" if r["test"] == "level" else "gain from 1 to 10 frames", f"`{r['verdict']}`", f(float(r["macro_gap"]), 3, True), r["per_protein_mean_gap"]])
    out.append(table(["macro over", "contrast", "quantity", "label (even frames)", "macro gap", "per protein"], body, ["l", "l", "l", "l", "r", "l"]))
    out.append("Whether a label survives a change of frames (the farthest-point set and the random sets) is in `verdicts_macro.csv` (`downgraded`, `other_bases`) and in section 3 of experiment 08's report.\n")
    out.append("### The λ sweep over five proteins: Q (latent − flip, held-out, P = 10) and F (flip floor)\n")
    rows = csv_rows(RESULTS / "08-more-movers" / "lambda_contrasts.csv")
    tags = ["lam0", "lam0p05", "e0", "lam0p25", "lam0p5", "lam1", "lam5", "lam10", "lam50", "lam100", "lam500", "nosftd"]
    body = []
    for t in tags:
        cells = [t]
        for col in ("Q_latent_minus_flip", "F_flip_floor_P10"):
            for key, _ in PROTEINS:
                r = next(x for x in rows if x["checkpoint"] == t and x["protein"] == key)
                cells.append(f(float(r[col]), 3, col.startswith("Q")))
        body.append(cells)
    out.append(table(["checkpoint"] + [f"Q {n}" for _, n in PROTEINS] + [f"F {n}" for _, n in PROTEINS], body))
    return "\n".join(out)


def exp09(data, V) -> str:
    out = ["## 10. Experiment 09: the three levels, other tokenizers, the statistics\n"]
    out.append("Source: `results/09-arxiv-closure/` (`report.md` is the full report; the tables below are the ones a paper would quote). Rules frozen before scoring: "
               f"`experiments/09-arxiv-closure/preregistered.json`, README hash `{C.sha(C.frozen_text())}`.\n")
    out.append("### 10.1 Does a deeper token close the gap to the latent? (blind macro over ARF6, LIVBP, EF-Tu, PGK; label that survives a change of frames)\n")
    out.append(R.TABLES["closing_blind"](C, data, V))
    out.append("### 10.2 The two primary readings side by side\n")
    out.append(R.TABLES["closing_agree"](C, data, V))
    out.append("### 10.3 Experiment 04 at every depth\n")
    out.append(R.TABLES["e04"](C, data, V))
    out.append("### 10.4 How far a level-0 flip goes\n")
    out.append(R.TABLES["flipdist_04"](C, data, V))
    out.append("### 10.5 Other public structure tokenizers on the 92 pairs\n")
    out.append(R.TABLES["tok"](C, data, V))
    out.append(R.TABLES["tok_detail"](C, data, V))
    out.append("### 10.6 Holm-Bonferroni over the 15 headline contrasts\n")
    out.append(R.TABLES["holm"](C, data, V))
    out.append(R.TABLES["holm_across"](C, data, V))
    out.append("### 10.7 Experiment 04 without the 8 pairs that share an entry with a training cache, and by type of motion\n")
    out.append(R.TABLES["splits"](C, data, V))
    out.append(R.TABLES["motion"](C, data, V))
    out.append("### 10.8 Experiment 08's chain gap\n")
    out.append(R.TABLES["gap"](C, data, V))
    out.append("### 10.9 Explicit-solvent floors (ATLAS)\n")
    out.append(R.TABLES["atlas"](C, data, V))
    return "\n".join(out)


def audit09() -> str:
    out = ["## 7. Independent recomputation of the neural outputs (experiment 06, C1; experiment 09, 4.4b)\n"]
    out.append("Experiment 06 recomputed the seven measures for LAO, MBP and ARF6 with a second author's code and checked every token against the authors' inference script for **LAO and MBP only** "
               "(10,944 tokens, 0 mismatches); ARF6's token check was not kept, and experiment 08's proteins were never recomputed. Experiment 09 closes both: a second author "
               "(an Opus 5.0 agent, own code, the authors' library, `results/09-arxiv-closure/audit/recompute.py.txt`) recomputed ARF6, LIVBP, EF-Tu and PGK at P = 1, 5, 10 "
               "against the stored scores of experiments 05 and 08, and ran the authors' own `inference/quantize_ensemble.py` on every ensemble of those four proteins. "
               "Its summary, as left in `comparison_summary.txt` (read, not taken on trust; the figures below are copied from that file):\n")
    out.append(R.t_audit(C))
    out.append("The agent also found one residue (PGK, closed replica 1, P = 10, residue 126, 0-based) whose best and second-best level-0 codewords differ by 6.4e-5 in distance: a float32 search and an exact "
               "float64 search disagree on its token (814 against 1343). Both the stored pipeline and the recomputation, and the authors' script, run in float32 and agree on 814, so no compared field moves; "
               "it is one residue in 23,094.\n"
               "**What this does not cover:** localisation and rigid-core numbers, the P10 farthest-point, ten-draw and random frame choices, AdK, LAO, MBP, the decoder, "
               "and the step that wrote the arrays the agent read (`dump_inputs.py audit`; only shape, dtype, finiteness, length and peptide-break count were checked).\n")
    return "\n".join(out)


def label_note() -> str:
    return ("## Label correction (experiment 09)\n\n"
            "Experiment 06's `paper_tables.py` printed `codeword` as **\"codeword (sum of codes)\"**. It is the distance between the two **level-0** codebook vectors "
            "(`ensembits_eval/baselines.py`: `book0[tokens0]`), never a sum over the three levels; the sum is `cw3`, scored for the first time in experiment 09. "
            "The number in every table was right and its name was wrong. Everywhere this file says c0 it means the old `codeword`. "
            "`results/09-arxiv-closure/label_correction.md` lists the lines that carried the old name.\n")


def scope09(data, V) -> str:
    text = p6.scope()
    items = re.split(r"\n(?=\d+\. )", text)
    head, body = items[0].replace("## 9. Scope", "## 11. Scope"), {int(m.group(1)): it for it in items[1:] if (m := re.match(r"(\d+)\. ", it))}
    five = "AdK, ARF6, LIVBP, EF-Tu and PGK"
    body[5] = ("5. **Explicit solvent and long sampling.** All MD is GBn2 implicit solvent, amber14, 310 K, 3 replicas × 0.2 ns per state (a frame every 2 ps). "
               "The planned check against explicit-solvent replicas of 100 ns (ATLAS, experiment 09 Part 3) was **not done**: the data host's `robots.txt` disallows the agent that was to download it, "
               "so nothing was fetched and no floor was scored (`atlas_prep/README.md`). Whether the same-state floor survives explicit solvent is therefore **untested**. Experiment 05 dropped waters and organic ligands "
               "the force field has no template for (the \"ligand handling\" column of §4 says what was left out of each structure); experiment 07's maltose was kept and did not stay apart.")
    body[6] = (f"6. **How many proteins.** P = 10 conclusions now rest on **five** proteins whose two states stayed apart ({five}; experiments 05 and 08), the macro that answers a question blind being the four without AdK. "
               "Three have an intact chain; EF-Tu and PGK have a gap built from SEQRES that was simulated and left out of the analysis (§9 and `exp08_chain_gap_note.csv`). "
               "LAO, MBP (with and without maltose) and ArgK did not stay apart and are `incomplete`, never pooled; MurD was not run. Experiment 04's 92 pairs are single-frame and say nothing about frame sampling.")
    body[9] = ("9. **Proteins for the λ sweep.** The statements about which effects depend on λ are statements about the five proteins at P = 10, even frames (experiment 08, Part C). "
               "The same-state flip floor depends strongly on λ; Q (latent − flip) moved from `does not depend on λ` to `mixed` when three proteins were added; W (z_pool − latent) does not depend on λ.")
    body[12] = ("12. **The neural-output audits** cover the seven measures, at P = 1, 5, 10 and even frames, for LAO, MBP and ARF6 (experiment 06) and for ARF6, LIVBP, EF-Tu and PGK (experiment 09, §7). "
                "Token-by-token agreement with the authors' inference script was checked for LAO and MBP (10,944 tokens) and ARF6, LIVBP, EF-Tu and PGK (23,094 tokens): no mismatch. "
                "AdK's recomputation and the localisation / rigid-core numbers were not independently recomputed.")
    body[13] = ("13. **The three levels.** Experiments 02-08 scored only the level-0 token, so `flip` and `codeword` (now c0) are level-0 measures. Experiment 09 scored the deeper levels (§10): "
                "whether a deeper token closes the gap to the latent depends on which data are asked (see §10.2), and a deeper exact-match flip is saturated (its same-state floor is "
                f"{V['mdrange']['P10']['flip3']['floor']} at P = 10) and cannot lead.")
    body[14] = ("14. **Other tokenizers.** DPLM-2's structure tokenizer, AminoAseed and ESM3's structure encoder were run, with the authors' code unchanged, on the 92 pairs' backbones at one frame (§10.5). "
                "Their floors are floors on structures they may have been trained on (none states a hold-out); vocabularies differ, so floors are not on one scale. "
                "The ESM3 encoder was run from the pinned v3.1.3 code, whose release text designates the weights as non-commercial, strictly for non-commercial academic evaluation with no weights redistributed; the project's current main branch and model card state MIT, and no legal reading is chosen here. "
                "DPLM-2 ran on Python 3.10 with a trimmed ESM-IF1 file (nine structures bitwise identical with the full file; README of experiment 09, item 7). "
                "It does not rank tokenizers and says nothing about MD frames.")
    body[15] = ("15. **Multiplicity.** The Holm check (§10.6) is over 15 contrasts that were chosen as the headline ones; its p-values are approximations (a bootstrap tail for experiment 04; a sign-flip over reference replicas "
                "that share held-out replicas, combined by Fisher's method, for the MD contrasts) and an across-protein exact test over four proteins cannot go below p = 0.125.")
    body = [body[k] for k in sorted(body)]
    return "\n".join([head] + body) + "\n"


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    for needed in ("rvq_md_contrasts.result.json", "holm.result.json", "rvq04_analysis_all.result.json", "tokenizers.result.json", "atlas_floors.result.json"):
        if not (OUT / needed).is_file():
            print(f"missing {needed}: run experiments/09-arxiv-closure/run.py first")
            return 2
    data = R.load(C)
    data["_level_rows"] = R.level_rows(C, data)
    V = R.values(C, data)
    V["_n"] = {g: f"{data['all'][g]['movers']} movers, {data['all'][g]['controls']} controls" for g in ("X-ray", "cryo-EM")}
    p6.figure_1()
    p6.figure_2()
    p6.figure_3()
    figure_2b()
    figure_3b()
    figure_4(data, V)
    figure_5(data)
    inputs = ["### Input structures of experiments 07 and 08\n", table(["protein", "state", "entry", "file", "SHA-256"], [
        [r["protein"], r["state"], r["entry"], r["input_file"], f"`{sha256(REPO / r['input_file'])}`" if (REPO / r["input_file"]).is_file() else "-"]
        for exp in ("07-liganded-hinges", "08-more-movers") for r in csv_rows(RESULTS / exp / "manifest.csv")], ["l", "l", "l", "l", "l"])]
    parts = ["# Ensembits evaluation: tables for the paper (experiments 01-09)\n",
             "Made by `experiments/09-arxiv-closure/paper_tables.py` (which reuses experiment 06's builder with three changes: the `codeword` label, the audit and scope sections, and new sections for experiments 07-09) "
             "from the result files of experiments 01-09. Nothing in this file was typed in by hand except the prose between the tables; every number is read from the file named under its table. "
             "A `-` is a number that is not in the file, not a zero. Where an experiment's files are not committed, the git column says so.\n",
             "Figures: `fig1_exp04_whole_protein_auc`, `fig2_exp05_p_sweep`, `fig3_exp06_lambda_sweep` (as in experiment 06, redrawn with the corrected label), `fig2b_five_protein_p_sweep`, "
             "`fig3b_five_protein_lambda_sweep`, `fig4_exp09_depth`, `fig5_exp09_tokenizers` (each `.png` at 300 dpi, `.svg`, and the numbers plotted in `.csv`).\n",
             label_note(), p6.provenance(), "\n".join(inputs), p6.exp02(), p6.exp03(), p6.exp04(), p6.exp05(), p6.exp06(), p6.slot0(), audit09(), exp07(), exp08(), exp09(data, V), scope09(data, V)]
    appendix = p6.appendix_hashes().replace("experiments 01-06", "experiments 01-09")
    (OUT / "paper_tables.md").write_text("\n".join(parts) + "\n" + appendix)
    print(f"wrote {(OUT / 'paper_tables.md').relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
