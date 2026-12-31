"""Figures for sections 4.1-4.3 (writer B), redrawn as vector PDFs from the stored figure CSVs.

Each figure keeps the series and the axes of the stored SVG in results/09-arxiv-closure/ and only changes the page
geometry (6.3 inch column width, every font at 8 pt or more). Run through gen_all.py, or:
    .venvs/ensembits-eval/bin/python -I paper/arxiv/scripts/gen/gen_b_figs.py
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
A = HERE.parent
sys.path.insert(0, str(A))

import matplotlib                                                                 # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                                   # noqa: E402
from matplotlib.lines import Line2D                                               # noqa: E402

import importlib.util as _ilu  # the paper's helper module is loaded by path (as experiments/09 does), not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
FIGS, RESULTS, read_csv = _common.FIGS, _common.RESULTS, _common.read_csv

EXP09 = RESULTS / "09-arxiv-closure"
# the palette, markers and line styles of the stored figures
SLOT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
INK2, GRID = "#666666", "#e6e6e6"
MARKERS = ["o", "s", "^", "D", "v", "P", "X"]
STYLES = ["-", "--", "-.", ":", "-", "--", "-."]
LABELS = {"flip": "flip (level-0 token)", "latent": "latent", "z_pool": "z_pool (mean of latents)",
          "codeword": "c0 (level-0 codeword)", "jaccard": "Jaccard (neighbour sets)",
          "descriptor": "descriptor (geometry)", "angle": "angle (backbone torsions)", "rmsd": "C\u03b1 RMSD"}
MEASURES7 = ["flip", "latent", "z_pool", "codeword", "jaccard", "descriptor", "angle"]
PROTEINS = [("adk", "AdK"), ("arf6", "ARF6"), ("livbp", "LIVBP"), ("eftu", "EF-Tu"), ("pgk", "PGK")]
TOKNAME = {"Ensembits (L0)": "Ensembits (level 0)", "dplm2": "DPLM-2", "aminoaseed": "AminoAseed", "esm3": "ESM3"}

plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 9, "axes.labelsize": 8.5, "legend.fontsize": 8,
                     "xtick.labelsize": 8, "ytick.labelsize": 8, "pdf.fonttype": 42, "svg.fonttype": "none",
                     "figure.facecolor": "white", "axes.facecolor": "white"})


def style_axes(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#9c9c9c")
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors=INK2, length=3)
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def save(fig, stem):
    fig.savefig(FIGS / f"{stem}.pdf", format="pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def fig_auc_single():
    """Whole-protein AUC of mover pairs against control pairs, six measures, X-ray and cryo-EM (experiment 04)."""
    rows = read_csv(EXP09 / "fig1_exp04_whole_protein_auc.csv")
    order = ["flip", "latent", "codeword", "descriptor", "jaccard", "rmsd"]
    fig, ax = plt.subplots(figsize=(6.3, 2.9))
    style_axes(ax)
    ax.grid(axis="y", visible=False)
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    n = {}
    for gi, (group, colour, marker) in enumerate((("X-ray", SLOT[0], "o"), ("cryo-EM", SLOT[1], "s"))):
        for mi, measure in enumerate(order):
            r = next(x for x in rows if x["group"] == group and x["measure"] == measure)
            y = mi + (-0.17 if gi == 0 else 0.17)
            lo, hi, v = float(r["ci_low"]), float(r["ci_high"]), float(r["auc"])
            ax.plot([lo, hi], [y, y], color=colour, linewidth=1.6, solid_capstyle="round", zorder=2)
            ax.plot([v], [y], marker=marker, markersize=6.0, color=colour, markeredgecolor="white",
                    markeredgewidth=0.9, zorder=3)
            n[group] = (r["n_movers"], r["n_controls"])
    ax.axvline(0.5, color=INK2, linewidth=0.9, linestyle=(0, (4, 3)))
    ax.text(0.505, -0.5, "chance", fontsize=8, color=INK2, va="top")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([LABELS[m] for m in order])
    ax.set_ylim(len(order) - 0.4, -0.6)
    ax.set_xlim(0.45, 1.0)
    ax.set_xlabel("whole-protein AUC: does the measure rank a hinge-mover pair above a same-state control pair?")
    ax.legend(handles=[Line2D([0], [0], marker=mk, color=c, linewidth=1.6, markersize=6, markeredgecolor="white",
                              label=f"{g}: {n[g][0]} movers, {n[g][1]} controls")
                       for g, c, mk in (("X-ray", SLOT[0], "o"), ("cryo-EM", SLOT[1], "s"))],
              loc="center left", frameon=False, bbox_to_anchor=(0.01, 0.42))
    save(fig, "b_auc_single")


def fig_tokenizers():
    """Four tokenizers: the same-state flip floor of X-ray controls, and the AUC of token and latent."""
    rows = read_csv(EXP09 / "fig5_exp09_tokenizers.csv")
    names = list(dict.fromkeys(r["tokenizer"] for r in rows))
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.3, 2.4), sharey=True)
    for ax in (a, b):
        style_axes(ax)
        ax.grid(axis="y", visible=False)
        ax.grid(axis="x", color=GRID, linewidth=0.6)
    for i, name in enumerate(names):
        fl = next(r for r in rows if r["tokenizer"] == name and r["panel"] == "control flip floor")
        a.plot([float(fl["q1"]), float(fl["q3"])], [i, i], color=SLOT[0], linewidth=1.8, solid_capstyle="round", zorder=2)
        a.plot([float(fl["median"])], [i], marker="o", markersize=6, color=SLOT[0], markeredgecolor="white",
               markeredgewidth=0.8, zorder=3)
        for kind, colour, marker, off in (("flip", SLOT[0], "o", -0.14), ("latent", SLOT[1], "s", 0.14)):
            e = next((r for r in rows if r["tokenizer"] == name and r["panel"] == "AUC" and r["kind"] == kind), None)
            if e is None:
                continue
            b.plot([float(e["low"]), float(e["high"])], [i + off] * 2, color=colour, linewidth=1.5,
                   solid_capstyle="round", zorder=2)
            b.plot([float(e["auc"])], [i + off], marker=marker, markersize=5.5, color=colour,
                   markeredgecolor="white", markeredgewidth=0.8, zorder=3)
    a.set_yticks(range(len(names)))
    a.set_yticklabels([TOKNAME.get(n, n) for n in names])
    a.set_ylim(len(names) - 0.4, -0.6)
    a.set_xlim(0, 1)
    a.set_xlabel("same-state flip floor,\nX-ray controls (median, quartiles)")
    a.set_title("a token changes with nothing changing", loc="left")
    b.set_xlim(0.6, 1.0)
    b.set_xlabel("whole-protein AUC, X-ray movers vs\ncontrols (95% interval)")
    b.set_title("separating movers from controls", loc="left")
    fig.tight_layout()
    fig.legend(handles=[Line2D([0], [0], marker=m, color=c, linewidth=1.5, markersize=5.5, markeredgecolor="white",
                               label=l) for l, c, m in (("discrete token flip (left panel, and right)", SLOT[0], "o"),
                                                        ("continuous latent (right panel)", SLOT[1], "s"))],
               frameon=False, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.10))
    save(fig, "b_tokenizers")


def fig_psweep():
    """Held-out score against frames per ensemble, five proteins, seven measures."""
    rows = read_csv(EXP09 / "fig2b_five_protein_p_sweep.csv")
    fig, axes = plt.subplots(1, 5, figsize=(6.4, 1.95), sharey=True)
    for ax, (key, title) in zip(axes, PROTEINS):
        style_axes(ax)
        for i, m in enumerate(MEASURES7):
            pts = sorted((int(r["P"]), float(r["held_out_score"])) for r in rows
                         if r["protein"] == key and r["measure"] == m)
            ax.plot([p for p, _ in pts], [v for _, v in pts], color=SLOT[i], linestyle=STYLES[i], marker=MARKERS[i],
                    markersize=3.6, linewidth=1.1, markeredgecolor="white", markeredgewidth=0.6, zorder=3)
        ax.axhline(0.5, color=INK2, linewidth=0.9, linestyle=(0, (4, 3)))
        ax.set_xticks([1, 5, 10])
        ax.set_xlim(0.4, 10.6)
        ax.set_title(title, loc="left")
    axes[0].set_ylabel("held-out score")
    axes[0].set_ylim(0.47, 0.88)
    axes[2].set_xlabel("frames per ensemble (P)")
    handles = [Line2D([0], [0], color=SLOT[i], linestyle=STYLES[i], marker=MARKERS[i], markersize=4, linewidth=1.1,
                      markeredgecolor="white", label=LABELS[m]) for i, m in enumerate(MEASURES7)]
    fig.tight_layout()
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.30), fontsize=8)
    save(fig, "b_psweep")


def main():
    fig_auc_single()
    fig_tokenizers()
    fig_psweep()


if __name__ == "__main__":
    main()
