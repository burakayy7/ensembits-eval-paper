"""Tables and the figure of section 4.6 (the SFTD weight lambda).

Stored sources:
  results/08-more-movers/contrasts.result.json  the five-protein verdicts by the pre-registered rule, and the Spearman correlations
  results/06-paper-closure/contrasts.result.json  the same rule on two proteins (experiment 06)
  results/08-more-movers/lambda_contrasts.csv   Q, W, F and G per checkpoint and protein, with the labels
  results/08-more-movers/lambda_sweep.csv       the absolute held-out score of every measure at every checkpoint
  results/06-paper-closure/exp04_by_lambda.csv  the 92 single-frame pairs at every checkpoint
  results/09-arxiv-closure/fig3b_five_protein_lambda_sweep.csv  the figure's data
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
RESULTS, FIGS, f, signed, write_table, read_csv, read_json = _common.RESULTS, _common.FIGS, _common.f, _common.signed, _common.write_table, _common.read_csv, _common.read_json

R6 = RESULTS / "06-paper-closure"
R8 = RESULTS / "08-more-movers"
R9 = RESULTS / "09-arxiv-closure"
PROTEINS = [("adk", "AdK"), ("arf6", "ARF6"), ("livbp", "LIVBP"), ("eftu", "EF-Tu"), ("pgk", "PGK")]
# the twelve checkpoints, in the order of the sweep, with the label used in the paper
CKPT = [("lam0", "0"), ("lam0p05", "0.05"), ("e0", "0.1 (\\code{e0})"), ("lam0p25", "0.25"), ("lam0p5", "0.5"),
        ("lam1", "1"), ("lam5", "5"), ("lam10", "10"), ("lam50", "50"), ("lam100", "100"), ("lam500", "500"),
        ("nosftd", "none (\\code{nosftd})")]
WHAT = {"Q": "Q", "W": "W", "F": "F", "G": "G"}
COL = {"Q": "Q_latent_minus_flip", "W": "W_zpool_minus_latent", "F": "F_flip_floor_P10", "G": "G_latent_gain_P1_to_P10"}


def verdicts(five, two):
    rows = []
    for k in ("Q", "W", "F", "G"):
        a, b = five["contrasts"][k], two["contrasts"][k]
        n5 = a["low_lambda_different_in_every_protein"]
        n2 = b["low_lambda_different_in_both"]
        d5 = [name for key, name in PROTEINS if a["nosftd_different"][key]]
        diff5 = "all five" if len(d5) == len(PROTEINS) else (", ".join(d5) if d5 else "no protein")
        rho = [a["spearman_with_log_lambda"][key] for key, _ in PROTEINS]
        rows.append([WHAT[k], a["verdict"].replace("lambda", "$\\lambda$"), f"{n5} of {a['of']}",
                     diff5,
                     f"{f(min(rho), 2)} to {f(max(rho), 2)}",
                     b["verdict"].replace("lambda", "$\\lambda$") + f" ({n2} of {b['of']})"])
    write_table(
        "c_lambda_verdicts",
        "Which of the four quantities depend on the SFTD weight $\\lambda$, by the rule fixed before any checkpoint was scored: a "
        "quantity \\emph{depends on} $\\lambda$ if at least 4 of the 7 checkpoints with $\\lambda \\le 5$ differ from $\\lambda = 10$ in "
        "every protein (a different label for Q and W, a difference of at least 0.05 in the same direction for F and G), \\emph{does "
        "not depend} on it if none of the other checkpoints (the registered rule says ten; eleven were compared) differs in any protein, and is \\emph{mixed} otherwise. All four are read at $P=10$ "
        "with even frames. Q is the held-out latent minus the held-out level-0 flip; W is the held-out \\M{z_pool} minus the held-out "
        "latent; F is the same-state level-0 flip floor; G is the latent's held-out gain from $P=1$ to $P=10$. The third column counts "
        "the 7 checkpoints with $\\lambda \\le 5$ that differ from $\\lambda = 10$ in every protein, the fifth gives the range of the "
        "per-protein Spearman correlations with $\\log \\lambda$ over $\\lambda > 0$, and the last applies the same rule to AdK and ARF6 "
        "alone (experiment 06), where it reads ``in both proteins''.",
        "lambda-verdicts",
        ["", "verdict, five proteins", "low-$\\lambda$ differing", "\\code{nosftd} differs in",
         "$\\rho$ with $\\log \\lambda$", "verdict, two proteins"],
        rows, colspec="llllll", size="scriptsize", long=True,
        note="Sources: \\code{contrasts.result.json} of experiments 08 and 06.")


def per_checkpoint():
    rows_qf, rows_wg = [], []
    by = {(r["checkpoint"], r["protein"]): r for r in read_csv(R8 / "lambda_contrasts.csv")}
    for key, lab in CKPT:
        q = [by[(key, p)] for p, _ in PROTEINS]
        rows_qf.append([lab] + [signed(float(r["Q_latent_minus_flip"])) for r in q] + [f(float(r["F_flip_floor_P10"])) for r in q])
        rows_wg.append([lab] + [signed(float(r["W_zpool_minus_latent"])) for r in q] + [signed(float(r["G_latent_gain_P1_to_P10"])) for r in q])
    names = [n for _, n in PROTEINS]
    sub = [""] + names + names
    sub[-1] = sub[-1]
    rows_qf = [sub] + [["\\midrule " + r[0]] + r[1:] if i == 0 else r for i, r in enumerate(rows_qf)]
    rows_wg = [sub] + [["\\midrule " + r[0]] + r[1:] if i == 0 else r for i, r in enumerate(rows_wg)]
    write_table(
        "c_lambda_qf",
        "Q (the held-out latent minus the held-out level-0 flip) and F (the same-state level-0 flip floor) at $P=10$, even frames, at "
        "every checkpoint and in every protein. $\\lambda = 500$ is a collapsed model: it stamps every residue with the same token, so "
        "its floor is exactly zero. Chance for a held-out score is 0.5, so a gap of zero is no lead.",
        "lambda-qf",
        ["$\\lambda$", "\\multicolumn{5}{c}{Q: latent $-$ level-0 flip}", "\\multicolumn{5}{c}{F: same-state flip floor}"],
        rows_qf, colspec="l" + "r" * 10, size="scriptsize", note="Source: \\code{lambda_contrasts.csv} (experiment 08).")
    write_table(
        "c_lambda_wg",
        "W (the held-out \\M{z_pool} minus the held-out latent) and G (the latent's held-out gain from one frame to ten) at every "
        "checkpoint and in every protein. W is \\M{reflects} in every cell of this table; G is read against the 0.05 margin.",
        "lambda-wg",
        ["$\\lambda$", "\\multicolumn{5}{c}{W: \\M{z_pool} $-$ latent}", "\\multicolumn{5}{c}{G: the latent's gain, 1 to 10 frames}"],
        rows_wg, colspec="l" + "r" * 10, size="scriptsize", note="Source: \\code{lambda_contrasts.csv} (experiment 08).")


def absolutes():
    sweep = {(r["checkpoint"], r["protein"]): r for r in read_csv(R8 / "lambda_sweep.csv")
             if r["P"] == "P10" and r["measure"] == "latent"}
    ex04 = {}
    for r in read_csv(R6 / "exp04_by_lambda.csv"):
        if r["scope"] == "all 92 scored":
            ex04[(r["checkpoint"], r["measure"])] = r["mover_vs_control_auc"]
    rows = []
    for key, lab in CKPT:
        row = [lab] + [f(float(sweep[(key, p)]["held_out"])) for p, _ in PROTEINS]
        row += [f(float(ex04[(key, m)])) if (key, m) in ex04 else "--" for m in ("flip", "latent", "jaccard")]
        rows.append(row)
    rows = [[""] + [n for _, n in PROTEINS] + ["flip", "latent", "Jaccard"]] + \
           [["\\midrule " + r[0]] + r[1:] if i == 0 else r for i, r in enumerate(rows)]
    write_table(
        "c_lambda_absolute",
        "The level of each checkpoint, so that a contrast is not read as a change when the checkpoint itself separates the states less "
        "well. Left: the absolute held-out score of the latent at $P=10$ in each protein (chance 0.5). Right: whole-protein AUC of "
        "movers against controls on all 92 single-frame pairs of experiment 04 pooled (45 movers, 47 controls; chance 0.5), for the "
        "level-0 flip, the latent and the 16-neighbour Jaccard baseline, which uses no network and is therefore flat. The pinned "
        "$\\lambda = 10$ reproduces experiments 04 and 05 exactly.",
        "lambda-absolute",
        ["$\\lambda$", "\\multicolumn{5}{c}{held-out latent, $P=10$}", "\\multicolumn{3}{c}{exp.\\ 04, 92 pairs}"],
        rows, colspec="l" + "r" * 8, size="scriptsize", long=True,
        note="Sources: \\code{lambda_sweep.csv} (experiment 08), \\code{exp04_by_lambda.csv} (experiment 06).")
    return sweep, ex04


def figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5, "legend.fontsize": 8,
                         "xtick.labelsize": 8, "ytick.labelsize": 8, "pdf.fonttype": 42})
    rows = read_csv(R9 / "fig3b_five_protein_lambda_sweep.csv")
    xlab = ["0", "0.05", "0.1", "0.25", "0.5", "1", "5", "10", "50", "100", "500", "none"]
    xs = list(range(len(CKPT)))
    titles = {"F": "F: same-state flip floor", "Q": "Q: latent minus level-0 flip",
              "W": "W: pooled minus set-encoder latent", "G": "G: latent's gain, 1 to 10 frames"}
    fig, axes = plt.subplots(2, 2, figsize=(6.3, 3.0), sharex=True)
    marks = ["o", "s", "^", "D", "v"]
    for ax, k in zip(axes.ravel(), ("F", "Q", "W", "G")):
        for (key, name), mk in zip(PROTEINS, marks):
            ys = []
            for ck, _ in CKPT:
                v = [r for r in rows if r["panel"] == COL[k] and r["protein"] == key and r["checkpoint"] == ck]
                ys.append(float(v[0]["value"]))
            ax.plot(xs, ys, marker=mk, markersize=3.0, linewidth=1.0, label=name)
        ax.set_title(titles[k])
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        if k in ("Q", "W", "G"):
            ax.axhline(0.0, linestyle="--", linewidth=0.8, color="0.4")
        ax.set_xticks(xs); ax.set_xticklabels(xlab, rotation=60)
    for ax in axes[1]:
        ax.set_xlabel("$\\lambda$ (categorical; none = no SFTD)")
    axes[0][0].legend(ncol=2, frameon=False, fontsize=8, loc="lower left")
    fig.tight_layout(pad=0.4)
    fig.savefig(FIGS / "c_fig_lambda.pdf", format="pdf", bbox_inches="tight")
    plt.close(fig)


def main():
    five = read_json(R8 / "contrasts.result.json")
    two = read_json(R6 / "contrasts.result.json")
    verdicts(five, two)
    per_checkpoint()
    sweep, ex04 = absolutes()
    figure()
    # prose numbers
    by = {(r["checkpoint"], r["protein"]): r for r in read_csv(R8 / "lambda_contrasts.csv")}
    for k, col in (("F", "F_flip_floor_P10"), ("Q", "Q_latent_minus_flip"), ("W", "W_zpool_minus_latent"), ("G", "G_latent_gain_P1_to_P10")):
        for ck in ("lam0", "lam10", "lam100", "lam500", "nosftd"):
            v = [float(by[(ck, p)][col]) for p, _ in PROTEINS]
            print(f"  {k} {ck}: {min(v):+.3f} to {max(v):+.3f}")
    allq = [float(by[(ck, p)]["Q_latent_minus_flip"]) for ck, _ in CKPT if ck != "lam500" for p, _ in PROTEINS]
    print(f"  Q over every checkpoint but 500: {min(allq):+.3f} to {max(allq):+.3f}")
    allw = [float(by[(ck, p)]["W_zpool_minus_latent"]) for ck, _ in CKPT for p, _ in PROTEINS]
    print(f"  W over all twelve: {min(allw):+.3f} to {max(allw):+.3f}")
    print("  held-out latent at lam10:", {n: f(float(sweep[(ck, p)]['held_out'])) for ck in ['lam10'] for p, n in PROTEINS})
    print("  held-out latent at lam5 pgk:", f(float(sweep[('lam5', 'pgk')]['held_out'])),
          " lam500 range:", f(min(float(sweep[('lam500', p)]['held_out']) for p, _ in PROTEINS)),
          f(max(float(sweep[('lam500', p)]['held_out']) for p, _ in PROTEINS)))
    print("  exp04 pooled at lam100:", ex04[("lam100", "flip")], ex04[("lam100", "latent")], ex04[("lam100", "jaccard")])
    print("  exp04 pooled at nosftd latent:", ex04[("nosftd", "latent")], " lam10 latent:", ex04[("lam10", "latent")])


if __name__ == "__main__":
    main()
