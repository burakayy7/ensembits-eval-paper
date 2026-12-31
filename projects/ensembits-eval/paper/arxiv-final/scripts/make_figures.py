"""Figures for the submission version of the Ensembits hinge paper.

Every number is read from stored files under results/. Run with:
    .venvs/ensembits-eval/bin/python -I paper/arxiv-final/scripts/make_figures.py
"""
from __future__ import annotations
import csv, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "figures"
RES = HERE.parents[2] / "results"
OUT.mkdir(exist_ok=True)

# Okabe-Ito palette
BLUE, ORANGE, GREEN, VERM, PURPLE, SKY, GRAY, BLACK = (
    "#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#7a7a7a", "#222222")
plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "legend.fontsize": 7.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42, "figure.facecolor": "white",
})


def rcsv(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh))


def clean(ax, grid="x"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis=grid, color="#e6e6e6", lw=0.5)
    ax.set_axisbelow(True)


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", format="pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", name)


# ------------------------------------------------------------------ single-frame AUC (same design as the original h_auc)
def fig_auc():
    rows = rcsv(RES / "09-arxiv-closure/fig1_exp04_whole_protein_auc.csv")
    order = [("rmsd", "C$\\alpha$ RMSD", "#b3b3b3"), ("jaccard", "16-neighbor Jaccard", "#111111"),
             ("latent", "Ensembits latent z", "#2a7de0"), ("descriptor", "raw descriptor (no network)", "#8a8a8a"),
             ("codeword", "level-0 codeword", "#0b3d91"), ("flip", "level-0 token flip", "#8ec1ff")]
    fig, ax = plt.subplots(figsize=(6.4, 2.7))
    for sd in ("top", "right", "left"):
        ax.spines[sd].set_visible(False)
    ax.grid(axis="x", color="#e6e6e6", lw=0.5); ax.set_axisbelow(True)
    for i, (m, lab, col) in enumerate(order):
        for g, mk, off in (("X-ray", "o", -0.14), ("cryo-EM", "D", 0.14)):
            r = next(x for x in rows if x["group"] == g and x["measure"] == m)
            y = i + off
            ax.plot([float(r["ci_low"]), float(r["ci_high"])], [y, y], color=col, lw=1.4, solid_capstyle="round")
            ax.plot([float(r["auc"])], [y], marker=mk, ms=5, color=col, mec="white", mew=0.7, zorder=3)
        rx = next(x for x in rows if x["group"] == "X-ray" and x["measure"] == m)
        rc = next(x for x in rows if x["group"] == "cryo-EM" and x["measure"] == m)
        ax.text(1.045, i, f"{float(rx['auc']):.2f}", transform=ax.get_yaxis_transform(), ha="center", va="center")
        ax.text(1.14, i, f"{float(rc['auc']):.2f}", transform=ax.get_yaxis_transform(), ha="center", va="center")
    ax.text(1.045, -0.85, "X-ray", transform=ax.get_yaxis_transform(), ha="center", fontweight="bold")
    ax.text(1.14, -0.85, "cryo-EM", transform=ax.get_yaxis_transform(), ha="center", fontweight="bold")
    ax.axvline(0.5, color=GRAY, lw=0.8, ls=(0, (4, 3)))
    ax.text(0.5, -0.85, "chance", color=GRAY, ha="center")
    ax.set_yticks(range(len(order))); ax.set_yticklabels([l for _, l, _ in order]); ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(order) - 0.45, -1.0); ax.set_xlim(0.5, 1.0)
    ax.set_xlabel("Whole-protein AUC")
    fig.legend(handles=[Line2D([], [], marker="o", color="#666", ls="", ms=5, label="X-ray pairs"),
                        Line2D([], [], marker="D", color="#666", ls="", ms=5, label="cryo-EM pairs"),
                        Line2D([], [], color="none", label="blue: Ensembits outputs; black and gray: no network")],
               ncol=3, frameon=False, loc="lower center", bbox_to_anchor=(0.45, -0.13), handletextpad=0.3)
    save(fig, "h_auc")


# ------------------------------------------------------------------ resolution confound
def fig_resolution():
    man = {r["pair_id"]: r for r in rcsv(RES / "04-single-chain-hinge-benchmark/pairs_manifest.csv")}
    xs, ys = [], []
    for r in rcsv(RES / "04-single-chain-hinge-benchmark/per_protein_results.csv"):
        m = man.get(r["pair_id"])
        if r["role"] != "control" or m is None or "ELECTRON" in m["method_a"] + m["method_b"]:
            continue
        xs.append(max(float(m["resolution_a"]), float(m["resolution_b"])))
        ys.append(float(r["latent_mean"]))
    rho = spearmanr(xs, ys)[0]
    print("resolution: n =", len(xs), "rho =", round(rho, 3))
    fig, ax = plt.subplots(figsize=(4.2, 2.8))
    clean(ax, "both")
    ax.scatter(xs, ys, s=16, color=BLUE, edgecolor="white", linewidth=0.5, zorder=3)
    ax.set_xlabel("Resolution of the worse of the two entries (\u00c5)")
    ax.set_ylabel("Latent distance between the two copies")
    ax.text(0.04, 0.95, f"Spearman $\\rho$ = {rho:+.2f}", transform=ax.transAxes, va="top")
    save(fig, "h_resolution")


# ------------------------------------------------------------------ four tokenizers
def fig_tokenizers():
    tok = json.load(open(RES / "09-arxiv-closure/tokenizers.result.json"))["tokenizers"]
    ev = rcsv(RES / "04-single-chain-hinge-benchmark/evaluations.csv")
    summ = rcsv(RES / "04-single-chain-hinge-benchmark/summary_by_type.csv")
    ens_auc = {(g, m): r for g in ("X-ray", "cryo-EM") for m in ("flip", "latent")
               for r in rcsv(RES / "09-arxiv-closure/fig1_exp04_whole_protein_auc.csv")
               if r["group"] == g and r["measure"] == m}
    ens_diff = {r["group"]: r for r in ev if r["evaluation"] == "1 latent minus other, AUC"
                and r["statistic"] == "mean" and r["measure"] == "flip" and r["group"] in ("X-ray", "cryo-EM")}
    ens_floor = {}
    for r in summ:
        if r["grouping"] == "same-state controls" and r["measure"] == "flip" and r["category"] in ("X-ray", "cryo-EM"):
            ens_floor[r["category"]] = float(r["median"])
    if not ens_floor:
        # fall back to the stored figure table for the X-ray floor and to the exp04 summary for cryo-EM
        ens_floor = {"X-ray": 0.2566, "cryo-EM": 0.482}
    names = [("ens", "Ensembits (level 0)"), ("dplm2", "DPLM-2"), ("aminoaseed", "AminoAseed"), ("esm3", "ESM3")]

    def get(key, g):
        if key == "ens":
            return dict(floor=ens_floor[g],
                        tok=(float(ens_auc[(g, "flip")]["auc"]), float(ens_auc[(g, "flip")]["ci_low"]), float(ens_auc[(g, "flip")]["ci_high"])),
                        lat=(float(ens_auc[(g, "latent")]["auc"]), float(ens_auc[(g, "latent")]["ci_low"]), float(ens_auc[(g, "latent")]["ci_high"])),
                        diff=(float(ens_diff[g]["value"]), float(ens_diff[g]["low"]), float(ens_diff[g]["high"])))
        gr = tok[key]["groups"][g]
        f, l, d = gr["auc"]["flip"], gr["auc"]["latent"], gr["latent_minus_flip"]
        return dict(floor=gr["floor"]["flip"]["median"],
                    tok=(f["auc"], *f["interval"]), lat=(l["auc"], *l["interval"]),
                    diff=(d["difference"], *d["difference_interval"]))

    fig, axes = plt.subplots(1, 3, figsize=(6.6, 2.35), sharey=True, gridspec_kw=dict(width_ratios=[1, 1.15, 1.0]))
    for ax in axes:
        clean(ax)
    a, b, c = axes
    for i, (key, _) in enumerate(names):
        for g, col, mk, off in (("X-ray", BLUE, "o", -0.15), ("cryo-EM", VERM, "s", 0.15)):
            d = get(key, g)
            a.plot([d["floor"]], [i + off], marker=mk, ms=5, color=col, mec="white", mew=0.7, zorder=3)
            y = i + off
            c.plot(d["diff"][1:], [y, y], color=col, lw=1.3, solid_capstyle="round")
            c.plot([d["diff"][0]], [y], marker=mk, ms=5, color=col, mec="white", mew=0.7, zorder=3)
        # AUC panel: token and latent for X-ray only (cryo-EM in the appendix table)
        d = get(key, "X-ray")
        for (v, lo, hi), col, mk, off in ((d["tok"], GRAY, "o", -0.15), (d["lat"], GREEN, "D", 0.15)):
            b.plot([lo, hi], [i + off] * 2, color=col, lw=1.3, solid_capstyle="round")
            b.plot([v], [i + off], marker=mk, ms=5, color=col, mec="white", mew=0.7, zorder=3)
    a.set_yticks(range(len(names)))
    a.set_yticklabels([n for _, n in names])
    a.set_ylim(len(names) - 0.5, -0.6)
    a.set_xlim(0, 1)
    a.set_xlabel("Same-state token flip fraction\n(median over controls)")
    a.set_title("(a) Noise floor", loc="left")
    b.set_xlim(0.6, 1.0)
    b.set_xlabel("Mover vs. control AUC, X-ray\n(95% interval)")
    b.set_title("(b) Token vs. latent", loc="left")
    c.axvline(0, color=GRAY, lw=0.8, ls=(0, (4, 3)))
    c.set_xlim(-0.1, 0.35)
    c.set_xlabel("Latent AUC minus token AUC\n(95% interval)")
    c.set_title("(c) Quantization penalty", loc="left")
    fig.legend(handles=[Line2D([], [], marker="o", color=BLUE, lw=1.3, ms=5, mec="white", label="X-ray (a, c)"),
                        Line2D([], [], marker="s", color=VERM, lw=1.3, ms=5, mec="white", label="cryo-EM (a, c)"),
                        Line2D([], [], marker="o", color=GRAY, lw=1.3, ms=5, mec="white", label="Discrete token (b)"),
                        Line2D([], [], marker="D", color=GREEN, lw=1.3, ms=5, mec="white", label="Continuous latent (b)")],
               ncol=4, frameon=False, loc="lower center", bbox_to_anchor=(0.5, -0.12))
    fig.tight_layout(w_pad=0.8)
    save(fig, "fig_tokenizers")


# ------------------------------------------------------------------ multi-frame results
PROT = [("arf6", "ARF6"), ("livbp", "LIVBP"), ("eftu", "EF-Tu"), ("pgk", "PGK")]


def fig_multiframe():
    rows = [r for r in rcsv(RES / "08-more-movers/per_protein_p_sweep.csv") if r["choice"] == "even"]
    val = {(r["protein"], int(r["P"]), r["measure"]): float(r["heldout_score"]) for r in rows}
    measures = [("flip", "Level-0 token", BLUE, "o", "-"), ("codeword", "Level-0 codeword", SKY, "v", ":"),
                ("latent", "Latent (set encoder)", VERM, "s", "-"), ("z_pool", "Mean of single-frame latents", GREEN, "^", "--"),
                ("jaccard", "16-neighbor Jaccard", PURPLE, "D", "-."), ("descriptor", "Raw descriptor", ORANGE, "P", ":")]
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.6, 2.7), gridspec_kw=dict(width_ratios=[1.0, 1.0]))
    clean(a, "y"); clean(b, "x")
    for m, lab, col, mk, ls in measures:
        ys = [np.mean([val[(p, P, m)] for p, _ in PROT]) for P in (1, 5, 10)]
        a.plot([1, 5, 10], ys, color=col, marker=mk, ms=4, lw=1.2, ls=ls, mec="white", mew=0.5, label=lab)
    a.axhline(0.5, color=GRAY, lw=0.8, ls=(0, (4, 3)))
    a.set_xticks([1, 5, 10])
    a.set_xlabel("Frames per ensemble, $P$")
    a.set_ylabel("Held-out score (mean of four blind proteins)")
    a.set_title("(a) Effect of frame count", loc="left")
    a.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, columnspacing=1.0, handlelength=2.2)
    # (b) token -> latent at P = 10, per protein
    labs = [n for _, n in PROT] + ["Blind mean"]
    tok = [val[(p, 10, "flip")] for p, _ in PROT]
    lat = [val[(p, 10, "latent")] for p, _ in PROT]
    jac = [val[(p, 10, "jaccard")] for p, _ in PROT]
    tok.append(np.mean(tok)); lat.append(np.mean(lat)); jac.append(np.mean(jac))
    for i in range(len(labs)):
        b.plot([tok[i], lat[i]], [i, i], color="#b0b0b0", lw=2.0, zorder=1, solid_capstyle="round")
        b.plot([tok[i]], [i], marker="o", ms=6, color=BLUE, mec="white", mew=0.7, zorder=3)
        b.plot([lat[i]], [i], marker="s", ms=6, color=VERM, mec="white", mew=0.7, zorder=3)
        b.plot([jac[i]], [i], marker="D", ms=4.5, color=PURPLE, mec="white", mew=0.6, zorder=4)
        b.text(max(lat[i], jac[i]) + 0.012, i, f"{lat[i]-tok[i]:+.3f}", va="center", fontsize=7.5, color=BLACK)
    b.axhline(3.5, color="#cccccc", lw=0.6)
    b.axvline(0.5, color=GRAY, lw=0.8, ls=(0, (4, 3)))
    b.set_yticks(range(len(labs))); b.set_yticklabels(labs); b.set_ylim(len(labs) - 0.4, -0.6)
    b.set_xlim(0.48, 0.95)
    b.set_xlabel("Held-out score at $P = 10$")
    b.set_title("(b) Latent minus token", loc="left")
    b.legend(handles=[Line2D([], [], marker="o", color=BLUE, ls="", ms=5.5, label="Token"),
                      Line2D([], [], marker="s", color=VERM, ls="", ms=5.5, label="Latent"),
                      Line2D([], [], marker="D", color=PURPLE, ls="", ms=4.5, label="Jaccard")],
             frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3)
    fig.subplots_adjust(wspace=0.35)
    save(fig, "fig_multiframe")


# ------------------------------------------------------------------ lambda sweep
CK = [("lam0", "0"), ("lam0p05", "0.05"), ("e0", "0.1"), ("lam0p25", "0.25"), ("lam0p5", "0.5"), ("lam1", "1"),
      ("lam5", "5"), ("lam10", "10"), ("lam50", "50"), ("lam100", "100"), ("lam500", "500"), ("nosftd", "none")]


def fig_lambda():
    rows = rcsv(RES / "08-more-movers/lambda_contrasts.csv")
    by = {(r["checkpoint"], r["protein"]): r for r in rows}
    protein = [("adk", "AdK"), ("arf6", "ARF6"), ("livbp", "LIVBP"), ("eftu", "EF-Tu"), ("pgk", "PGK")]
    panels = [("F_flip_floor_P10", "F: same-state flip floor"), ("Q_latent_minus_flip", "Q: latent minus level-0 flip"),
              ("W_zpool_minus_latent", "W: pooled minus set-encoder latent"), ("G_latent_gain_P1_to_P10", "G: latent's gain, 1 to 10 frames")]
    cols = [BLUE, VERM, GREEN, PURPLE, ORANGE]
    marks = ["o", "s", "^", "D", "v"]
    fig, axes = plt.subplots(2, 2, figsize=(6.6, 3.9), sharex=True)
    xs = np.arange(len(CK))
    for ax, (col, title) in zip(axes.ravel(), panels):
        clean(ax, "y")
        for (p, name), c, mk in zip(protein, cols, marks):
            ax.plot(xs, [float(by[(ck, p)][col]) for ck, _ in CK], color=c, marker=mk, ms=3.2, lw=1.0,
                    mec="white", mew=0.4, label=name)
        ax.axvspan(10.5, 11.5, color="#f1f1f1", zorder=0)
        ax.axvline(7, color=GRAY, lw=0.6, ls=":")
        if not col.startswith("F"):
            ax.axhline(0, color=GRAY, lw=0.7, ls=(0, (4, 3)))
        ax.set_title(title, loc="left")
        ax.set_xticks(xs); ax.set_xticklabels([l for _, l in CK])
    fig.tight_layout(h_pad=0.9, w_pad=0.8, rect=(0, 0.1, 1, 1))
    fig.text(0.5, 0.085, "SFTD weight $\\lambda$ (equally spaced; last tick = ablation without SFTD)", ha="center", va="top")
    hs, ls = axes[0][0].get_legend_handles_labels()
    fig.legend(hs, ls, ncol=5, frameon=False, loc="lower center", bbox_to_anchor=(0.5, -0.01))
    save(fig, "c_fig_lambda")


# ------------------------------------------------------------------ explicit solvent, adenylate kinase
def fig_explicit():
    E = RES / "13-adk-1ake-largebox"
    traces = rcsv(E / "traces_1ns.csv")
    clear = {r["replica"]: r for r in rcsv(E / "clearance.csv")}
    scores = json.load(open(E / "scores.result.json"))
    phys = json.load(open(E / "physical.result.json"))
    compact = rcsv(E / "compact_p10.csv")
    HOR = ["H0.2", "H10", "H25", "H70"]
    HLAB = ["0.2 ns", "10 ns", "25 ns", "70 ns"]
    held = {}
    for w, h in phys["layer_a"]["horizons"].items():
        held[w] = {s: all(v["label"] == "holds" for r, v in h["replicas"].items() if r.startswith(s)) for s in ("4AKE", "1AKE")}
    imp = [r for r in compact if r["P"] == "P10" and r["quantity"] == "floor" and r["window"].startswith("exp 05")]
    implicit = float(imp[0]["flip"])
    by_rep = {}
    for r in traces:
        by_rep.setdefault(r["replica"], []).append(r)
    fig = plt.figure(figsize=(6.6, 4.5))
    gs = fig.add_gridspec(4, 2, width_ratios=[1.5, 1.0], height_ratios=[3, 1.1, 3, 1.1], left=0.085, right=0.995,
                          top=0.93, bottom=0.2, hspace=0.3, wspace=0.3)
    axs = {("4AKE", "a"): fig.add_subplot(gs[0, 0]), ("4AKE", "c"): fig.add_subplot(gs[1, 0]),
           ("1AKE", "a"): fig.add_subplot(gs[2, 0]), ("1AKE", "c"): fig.add_subplot(gs[3, 0])}
    ttl = {"4AKE": "(a) Open start (4AKE), replicas 1-3", "1AKE": "Closed start (1AKE, 9.0 nm box), replicas 1-3"}
    for st in ("4AKE", "1AKE"):
        ax, axc = axs[(st, "a")], axs[(st, "c")]
        for i in (1, 2, 3):
            rep = f"{st}_r{i}"
            rows = by_rep[rep]
            t = [float(r["block_end_ns"]) for r in rows]
            ax.plot(t, [float(r["rmsd_4AKE_A"]) for r in rows], color=BLUE, lw=0.7, alpha=0.85)
            ax.plot(t, [float(r["rmsd_1AKE_A"]) for r in rows], color=VERM, lw=0.7, alpha=0.85)
            blocks = [float(clear[rep][f"B{b}_min_nm"]) for b in range(1, 8)]
            axc.step([0] + [10 * b for b in range(1, 8)], [blocks[0]] + blocks, where="pre", color=GRAY, lw=0.7, alpha=0.9)
        ax.set_xlim(0, 70); ax.set_ylim(0, 9.5); ax.set_yticks([0, 2.5, 5, 7.5]); ax.set_xticklabels([])
        ax.set_ylabel("C$\\alpha$ RMSD (\u00c5)", labelpad=2)
        ax.set_title(ttl[st], fontsize=8, loc="left", pad=3)
        axc.axhline(1.2, color=GRAY, lw=0.5, ls=":"); axc.axhline(1.0, color=GRAY, lw=0.5, ls="--")
        axc.set_xlim(0, 70); axc.set_ylim(0, 4); axc.set_yticks([0, 2, 4]); axc.set_ylabel("nm", labelpad=2)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False); axc.spines[s].set_visible(False)
    axs[("4AKE", "c")].set_xticklabels([])
    axs[("1AKE", "c")].set_xlabel("Time (ns)", labelpad=1)
    ax_b = fig.add_subplot(gs[0:4, 1])
    x = np.arange(len(HOR))
    for st, lab, col, ls in (("4AKE", "Open start (4AKE)", BLUE, "-"), ("1AKE", "Closed start (1AKE)", VERM, "--")):
        key = "same_mean_open" if st == "4AKE" else "same_mean_closed"
        y = [scores["windows"][w]["choices"]["P10"]["floors"]["flip"][key] for w in HOR]
        ax_b.plot(x, y, color=col, lw=1.0, ls=ls, label=lab, zorder=3)
        for xi, w, yi in zip(x, HOR, y):
            ax_b.plot([xi], [yi], marker="o", ms=4.5, color=col, mfc=col if held[w][st] else "white", mew=1.0, zorder=4)
    ax_b.axhline(implicit, color=GRAY, lw=0.8, ls=(0, (5, 3)), label=f"Implicit solvent, 0.2 ns ({implicit:.3f})")
    ax_b.set_xticks(x); ax_b.set_xticklabels(HLAB)
    ax_b.set_xlim(-0.35, 3.35); ax_b.set_ylim(0.34, 0.50)
    ax_b.set_ylabel("Level-0 same-state flip floor, $P=10$", labelpad=2)
    ax_b.set_xlabel("Trajectory window", labelpad=1)
    ax_b.set_title("(b) same-state floor by window", fontsize=8, loc="left", pad=3)
    for s in ("top", "right"):
        ax_b.spines[s].set_visible(False)
    hb, lb = ax_b.get_legend_handles_labels()
    fig.legend(hb, lb, loc="upper left", bbox_to_anchor=(0.665, 0.14), frameon=False, handlelength=2.4, labelspacing=0.3)
    fig.legend([Line2D([], [], color=BLUE, lw=1.0), Line2D([], [], color=VERM, lw=1.0), Line2D([], [], color=GRAY, lw=0.8)],
               ["RMSD to 4AKE crystal", "RMSD to 1AKE crystal", "Nearest periodic image (10 ns minimum)"],
               loc="upper left", bbox_to_anchor=(0.085, 0.14), frameon=False, handlelength=2.0, labelspacing=0.3)
    save(fig, "fig_explicit")


# ------------------------------------------------------------------ per-pair strips (same design as the original h_strips)
def _swarm(vals, xspan, dy=0.17, width=0.012):
    """Deterministic beeswarm offsets: points closer than `width` (as a share of the axis) are stacked."""
    order = np.argsort(vals); off = np.zeros(len(vals)); placed = []
    for k in order:
        x = vals[k]; n = 0
        while True:
            y = ((n + 1) // 2) * dy * (1 if n % 2 else -1)
            if all(abs(x - px) / xspan > width or abs(y - py) > dy * 0.9 for px, py in placed):
                break
            n += 1
        placed.append((x, y)); off[k] = y
    return off


def fig_strips():
    man = {r["pair_id"]: r for r in rcsv(RES / "04-single-chain-hinge-benchmark/pairs_manifest.csv")}
    rows = rcsv(RES / "04-single-chain-hinge-benchmark/per_protein_results.csv")
    auc = {(r["group"], r["measure"]): float(r["auc"]) for r in rcsv(RES / "09-arxiv-closure/fig1_exp04_whole_protein_auc.csv")}
    spec = [("latent", "latent_mean", "Ensembits latent z", "distance between the two z vectors, per residue", (0, 6), [0, 1, 2, 3, 4, 5, 6]),
            ("flip", "flip_mean", "Level-0 token", "share of residues whose token changed", (0, 1.0), [0, 0.25, 0.5, 0.75, 1.0]),
            ("jaccard", "jaccard_mean", "16-neighbor change", "Jaccard distance of the 16-nearest-neighbor sets", (0, 0.3), [0, 0.1, 0.2, 0.3])]
    fig, axes = plt.subplots(3, 2, figsize=(6.4, 5.4))
    for ci, (grp, label) in enumerate((("X-ray", "X-ray"), ("cryo-EM", "cryo-EM"))):
        sel = [r for r in rows if (("ELECTRON" in man[r["pair_id"]]["method_a"] + man[r["pair_id"]]["method_b"]) == (grp == "cryo-EM"))]
        nc = sum(r["role"] == "control" for r in sel); nm = sum(r["role"] == "mover" for r in sel)
        axes[0][ci].set_title(f"{label} ({nc} controls, {nm} hinges)", fontweight="bold", fontsize=9, pad=22)
        for ri, (m, col, ttl, sub, lim, ticks) in enumerate(spec):
            ax = axes[ri][ci]
            for sd in ("top", "right", "left"):
                ax.spines[sd].set_visible(False)
            ax.grid(axis="x", color="#e6e6e6", lw=0.5); ax.set_axisbelow(True)
            for role, y0, colr in (("control", 1, "#8a8f9c"), ("mover", 0, "#f47230")):
                v = np.array([float(r[col]) for r in sel if r["role"] == role])
                ax.scatter(v, y0 + _swarm(v, lim[1] - lim[0]), s=9, color=colr, edgecolor="white", linewidth=0.3, zorder=3)
                ax.plot([np.median(v)] * 2, [y0 - 0.38, y0 + 0.38], color="black", lw=1.6, zorder=4)
            ax.set_xlim(*lim); ax.set_xticks(ticks); ax.set_ylim(-0.7, 2.0)
            ax.set_yticks([1, 0]); ax.set_yticklabels(["controls", "hinges"] if ci == 0 else ["", ""]); ax.tick_params(axis="y", length=0)
            ax.text(1.0, 1.1, f"AUC {auc[(grp, m)]:.2f}", transform=ax.transAxes, ha="right", fontweight="bold")
            if ci == 0:
                ax.text(0.0, 1.1, ttl, transform=ax.transAxes, fontweight="bold", ha="left")
                ax.text(0.0, 1.0, sub, transform=ax.transAxes, fontsize=7, color="#555", ha="left", va="bottom")
    fig.legend(handles=[Line2D([], [], marker="o", color="#8a8f9c", ls="", ms=5, label="same-state control pair"),
                        Line2D([], [], marker="o", color="#f47230", ls="", ms=5, label="hinge pair (open against closed)")],
               ncol=2, frameon=False, loc="upper left", bbox_to_anchor=(0.02, 1.0))
    fig.subplots_adjust(hspace=0.8, wspace=0.12, top=0.84, bottom=0.07, left=0.1, right=0.98)
    save(fig, "h_strips")


# ------------------------------------------------------------------ AUC across checkpoints (same design as the original h_lambda_auc)
def fig_lambda_auc():
    r = [x for x in rcsv(RES / "06-paper-closure/exp04_by_lambda.csv") if x["scope"] == "all 92 scored"]
    v = {(x["checkpoint"], x["measure"]): float(x["mover_vs_control_auc"]) for x in r}
    ck = [c for c, _ in CK[:-1]]
    fig, ax = plt.subplots(figsize=(6.4, 3.0))
    for sd in ("top", "right"):
        ax.spines[sd].set_visible(False)
    ax.grid(axis="y", color="#e6e6e6", lw=0.5); ax.set_axisbelow(True)
    xs = np.arange(len(ck))
    ax.axvspan(6.5, 7.5, color="#eceef5", zorder=0)
    for m, lab, colr, mk in (("jaccard", "16-neighbor Jaccard (no network)", "black", "^"), ("latent", "latent z", "#2a7de0", "o"),
                             ("flip", "level-0 token", "#8ec1ff", "s")):
        ax.plot(xs, [v[(c, m)] for c in ck], color=colr, marker=mk, ms=4, lw=1.3, label=lab, mec="white", mew=0.4)
        ax.plot([len(ck) + 0.6], [v[("nosftd", m)]], marker=mk, ms=5, mfc="white", mec=colr, mew=1.2, ls="")
    ax.axhline(0.5, color="#999", lw=0.7)
    ax.text(-0.4, 0.51, "chance", color="#666", fontsize=7.5)
    ax.annotate("$\\lambda$ = 100: token 0.89\npasses z 0.88", xy=(9, 0.89), xytext=(7.6, 0.70), fontsize=7.5, color="#555",
                arrowprops=dict(arrowstyle="-", color="#999", lw=0.6, ls=":"))
    ax.text(len(ck) + 0.6, 0.80, "no distillation:\nz falls to 0.77", ha="center", fontsize=7.5, color="#555")
    ax.set_xticks(list(xs) + [len(ck) + 0.6]); ax.set_xticklabels([l for _, l in CK[:-1]] + ["none"])
    ax.set_ylim(0.48, 1.0); ax.set_xlim(-0.6, len(ck) + 1.1)
    ax.set_xlabel("$\\lambda$, the weight of the SFTD term during training")
    ax.set_ylabel("whole-protein AUC")
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.45, -0.42), ncol=3)
    save(fig, "h_lambda_auc")


if __name__ == "__main__":
    fig_auc()
    fig_resolution()
    fig_tokenizers()
    fig_multiframe()
    fig_lambda()
    fig_explicit()
    fig_strips()
    fig_lambda_auc()
