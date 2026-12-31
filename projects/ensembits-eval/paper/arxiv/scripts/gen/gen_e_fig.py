"""Figure for section 4.8: (a) the six AdK replicas' distance from the two crystals over 70 ns, with the periodic-image
clearance under each, and (b) the level-0 `flip` same-state floor at P = 10 against the window length, per state.

Sources (stored result files only):
    results/13-adk-1ake-largebox/traces_1ns.csv      per-nanosecond mean Calpha RMSD to each crystal, six replicas
    results/13-adk-1ake-largebox/clearance.csv       per-replica minimum image distance, whole run and per 10 ns block
    results/13-adk-1ake-largebox/scores.result.json  P = 10 floors per state (floors.flip.same_mean_open / _closed)
    results/13-adk-1ake-largebox/compact_p10.csv     experiment 05's implicit floor (the dashed reference line)
    results/13-adk-1ake-largebox/physical.result.json  which state is held in which window (open rings)
"""
from __future__ import annotations
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

import importlib.util as _ilu  # the paper's helper module is loaded by path (as experiments/09 does), not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
FIGS, RESULTS, read_csv, read_json = _common.FIGS, _common.RESULTS, _common.read_csv, _common.read_json
E12B = RESULTS / "13-adk-1ake-largebox"
# Okabe-Ito: safe under the three common kinds of colour blindness and in greyscale (different line styles too).
BLUE, VERM, GREY = "#0072B2", "#D55E00", "#555555"
HOR = ["H0.2", "H10", "H25", "H70"]


def _state_held(phys):
    """{window: {'4AKE': bool, '1AKE': bool}} from the stored drift labels (a state is held when all three replicas hold)."""
    out = {}
    for w, h in phys["layer_a"]["horizons"].items():
        held = {}
        for state in ("4AKE", "1AKE"):
            labs = [v["label"] for r, v in h["replicas"].items() if r.startswith(state)]
            held[state] = all(x == "holds" for x in labs)
        out[w] = held
    return out


def main():
    traces = read_csv(E12B / "traces_1ns.csv")
    clear = {r["replica"]: r for r in read_csv(E12B / "clearance.csv")}
    scores = read_json(E12B / "scores.result.json")
    phys = read_json(E12B / "physical.result.json")
    compact = read_csv(E12B / "compact_p10.csv")

    held = _state_held(phys)
    implicit = [r for r in compact if r["P"] == "P10" and r["quantity"] == "floor" and r["window"].startswith("exp 05")]
    exp05_floor = float(implicit[0]["flip"])
    chance = scores["windows"]["H70"]["choices"]["P10"]["chance_flip"]

    by_rep = {}
    for row in traces:
        by_rep.setdefault(row["replica"], []).append(row)

    plt.rcParams.update({
        "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 8,
        "ytick.labelsize": 8, "legend.fontsize": 8, "axes.linewidth": 0.6,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42,
    })
    fig = plt.figure(figsize=(6.5, 4.6))
    gs = GridSpec(4, 2, figure=fig, width_ratios=[1.5, 1.0], height_ratios=[3.0, 1.1, 3.0, 1.1],
                  left=0.085, right=0.995, top=0.900, bottom=0.195, hspace=0.30, wspace=0.30)
    ax_open, ax_openc = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0])
    ax_cl, ax_clc = fig.add_subplot(gs[2, 0]), fig.add_subplot(gs[3, 0])
    ax_b = fig.add_subplot(gs[0:4, 1])

    srcs = {"4AKE": "experiment 12", "1AKE": "experiment 12b"}
    for state, ax, axc in (("4AKE", ax_open, ax_openc), ("1AKE", ax_cl, ax_clc)):
        for i in (1, 2, 3):
            rep = f"{state}_r{i}"
            rows = by_rep[rep]
            t = [float(r["block_end_ns"]) for r in rows]
            ax.plot(t, [float(r["rmsd_4AKE_A"]) for r in rows], color=BLUE, lw=0.7, alpha=0.85)
            ax.plot(t, [float(r["rmsd_1AKE_A"]) for r in rows], color=VERM, lw=0.7, alpha=0.85)
            c = clear[rep]
            blocks = [float(c[f"B{b}_min_nm"]) for b in range(1, 8)]
            axc.step([0] + [10 * b for b in range(1, 8)], [blocks[0]] + blocks, where="pre",
                     color=GREY, lw=0.7, alpha=0.9)
        ax.set_xlim(0, 70); ax.set_ylim(0, 9.5); ax.set_yticks([0, 2.5, 5.0, 7.5])
        ax.set_ylabel(r"C$\alpha$ RMSD ($\mathrm{\AA}$)", labelpad=2)
        ax.set_xticklabels([]); ax.tick_params(length=2.5)
        ax.set_title(f"{state} r1--r3 ({srcs[state]})", fontsize=8, loc="left", pad=3)
        axc.axhline(1.2, color=GREY, lw=0.5, ls=":")
        axc.axhline(1.0, color=GREY, lw=0.5, ls="--")
        axc.set_xlim(0, 70); axc.set_ylim(0, 4.0); axc.set_yticks([0, 2, 4])
        axc.set_ylabel("nm", labelpad=2); axc.tick_params(length=2.5)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False); axc.spines[s].set_visible(False)
    ax_openc.set_xticklabels([])
    ax_clc.set_xlabel("time (ns)", labelpad=1)
    fig.text(0.085, 0.965, "(a) distance from the two crystals (1 ns means)", fontsize=8, va="top", ha="left")
    fig.text(0.665, 0.965, "(b) same-state floor by window", fontsize=8, va="top", ha="left")

    x = range(len(HOR))
    for state, lab, col in (("4AKE", "4AKE (open)", BLUE), ("1AKE", "1AKE (apo closed)", VERM)):
        key = "same_mean_open" if state == "4AKE" else "same_mean_closed"
        y = [scores["windows"][w]["choices"]["P10"]["floors"]["flip"][key] for w in HOR]
        ax_b.plot(list(x), y, color=col, lw=1.0, zorder=3,
                  ls="-" if state == "4AKE" else "--", label=lab)
        for xi, w, yi in zip(x, HOR, y):
            filled = held[w][state]
            ax_b.plot([xi], [yi], marker="o", ms=4.5, zorder=4, color=col,
                      mfc=col if filled else "white", mew=1.0)
    ax_b.axhline(exp05_floor, color=GREY, lw=0.8, ls=(0, (5, 3)), zorder=2,
                 label=f"exp.\u00a005, implicit: {exp05_floor:.3f}")
    ax_b.set_xticks(list(x)); ax_b.set_xticklabels(HOR)
    ax_b.set_xlim(-0.35, len(HOR) - 0.65); ax_b.set_ylim(0.34, 0.50)
    ax_b.set_ylabel("level-0 flip same-state floor, $P=10$", labelpad=2)
    ax_b.set_xlabel("window", labelpad=1)
    ax_b.tick_params(length=2.5)
    for s in ("top", "right"):
        ax_b.spines[s].set_visible(False)
    hb, lb = ax_b.get_legend_handles_labels()
    fig.legend(hb, lb, loc="upper left", bbox_to_anchor=(0.665, 0.135), frameon=False,
               handlelength=2.4, borderpad=0.0, labelspacing=0.3)

    handles = [plt.Line2D([], [], color=BLUE, lw=1.0), plt.Line2D([], [], color=VERM, lw=1.0),
               plt.Line2D([], [], color=GREY, lw=0.8)]
    labels = ["to the 4AKE crystal", "to the 1AKE crystal",
              "nearest periodic image (nm), 10 ns block minimum"]
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.085, 0.135), frameon=False,
               handlelength=2.0, labelspacing=0.3)
    fig.savefig(FIGS / "fig_explicit.pdf", format="pdf")
    plt.close(fig)
    print("fig_explicit.pdf: exp05 floor", exp05_floor, "chance", chance)


if __name__ == "__main__":
    main()
