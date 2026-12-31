"""Experiment 14's figure: Spearman rho of every row, per split, against the published table. Reads the CSVs `run.py analyse` wrote.

    .venvs/ensembits-eval/bin/python -I figure.py

Writes results/14-structtokenbench-sensitivity/fig_sensitivity.png and .svg. Nothing is computed here: every number is a cell of
`rho_table.csv` or `published_table.csv`. Measured rows are filled marks with their 95 % bootstrap interval; published rows are open
marks without one, because the paper gives none. The same data are in the CSVs, which stand in for a table view.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                    # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "results" / "14-structtokenbench-sensitivity"

INK, MUTED, GRID, SURFACE = "#191919", "#666666", "#e6e6e6", "#ffffff"
BLUE, ORANGE = "#257de0", "#f47230"                               # the validated categorical slots 1 and 2 (light surface)
NEUTRAL = "#4d4d4d"
SPLITS = (("fold_switching", "Fold switching (n = 74 pairs)"), ("apo_holo", "Apo-holo (n = 90 pairs)"))

NICE = {"E-latent": "latent z (continuous)", "E-L0": "level-0 token (discrete)", "E-RVQ2": "RVQ depth 2: c0 + c1",
        "E-RVQ3": "RVQ depth 3: c0 + c1 + c2",
        "AminoAseed-discrete": "AminoAseed, tokens", "ESM3-discrete": "ESM3, tokens",
        "AminoAseed-continuous": "AminoAseed, continuous", "ESM3-continuous": "ESM3, continuous",
        "S2-length": "chain lengths alone", "Cheap (CHEAP)": "CHEAP"}


def read(name: str) -> list:
    with open(OUT / name, newline="") as handle:
        return list(csv.DictReader(handle))


def main() -> None:
    rho = {(r["row"], r["split"]): r for r in read("rho_table.csv")}
    published = {(r["tokenizer"], r["split"]): float(r["published_rho"]) for r in read("published_table.csv")}
    order = [t for _, t in sorted(((published[t, "fold_switching"], t) for t in {k[0] for k in published}), reverse=True)]

    ensembits = ["E-latent", "E-L0", "E-RVQ2", "E-RVQ3"]
    groups = [
        ("Published (not re-run, no interval)", [("pub", t) for t in order], NEUTRAL),
        ("Re-run here, authors' pipeline", [("row", r) for r in ("AminoAseed-discrete", "ESM3-discrete", "AminoAseed-continuous", "ESM3-continuous")], NEUTRAL),
        ("Ensembits, the benchmark's raw score", [("row", r) for r in ensembits], BLUE),
        ("Ensembits, mean-centred (S1, not published)", [("row", r + "+S1") for r in ensembits], ORANGE),
        ("No representation", [("row", "S2-length")], NEUTRAL),
    ]
    rows, y = [], 0
    for title, items, colour in groups:                            # a header row, then the group's rows
        rows.append(("header", title, y, None, colour))
        y += 1
        for kind, key in items:
            label = NICE.get(key.replace("+S1", ""), key) if kind == "row" else NICE.get(key, key)
            rows.append((kind, key, y, label, colour))
            y += 1

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 8.6), sharey=True, sharex=True, facecolor=SURFACE)
    for ax, (split, title) in zip(axes, SPLITS):
        ax.set_facecolor(SURFACE)
        length = float(rho["S2-length", split]["rho"])
        ax.axvline(length, color="#9c9c9c", lw=1, ls=(0, (2, 3)), zorder=1)
        ax.text(length, -0.9, f"length only {length:.2f}", ha="center", va="bottom", fontsize=8, color=MUTED,
                bbox={"fc": SURFACE, "ec": "none", "pad": 1.5}, zorder=5)
        for kind, key, row_y, label, colour in rows:
            if kind == "header":
                ax.text(0.152, row_y, key, ha="left", va="center", fontsize=8.5, color=INK, fontweight="bold") if ax is axes[0] else None
                continue
            if kind == "pub":
                ax.plot(published[key, split], row_y, marker="o", ms=8, mfc=SURFACE, mec=NEUTRAL, mew=1.6, ls="none", zorder=3)
                continue
            record = rho[key, split]
            low, high, value = float(record["ci_low"]), float(record["ci_high"]), float(record["rho"])
            marker = "D" if key == "S2-length" else "o"
            ax.hlines(row_y, low, high, color=colour, lw=2, zorder=2)
            ax.plot(value, row_y, marker=marker, ms=8, mfc=colour, mec=SURFACE, mew=1.2, ls="none", zorder=4)
        ax.set_title(title, loc="left", fontsize=10.5, color=INK, pad=22)
        ax.set_xlim(0.15, 0.92)
        ax.set_xticks([0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
        ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)
        ax.set_axisbelow(True)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color("#bdbdbd")
        ax.tick_params(axis="x", colors=MUTED, labelsize=8.5, length=0)
        ax.tick_params(axis="y", length=0)
        ax.set_xlabel("Spearman \u03c1 of alignment score against TM-score", fontsize=9, color=MUTED, labelpad=8)
    ticks = [(row_y, label) for kind, _, row_y, label, _ in rows if kind != "header"]
    axes[0].set_yticks([t[0] for t in ticks])
    axes[0].set_yticklabels([t[1] for t in ticks], fontsize=9, color=INK)
    axes[0].set_ylim(y - 0.4, -1.2)                                # top row first

    rises = [float(rho[e + "+S1", s]["rho"]) - float(rho[e, s]["rho"]) for e in ensembits for s, _ in SPLITS]
    fig.text(0.012, 0.980, f"Ensembits on StructTokenBench: the raw score tracks length; mean-centred (not published), \u03c1 rises {min(rises):.2f}\u2013{max(rises):.2f}",
             fontsize=12.0, color=INK, fontweight="bold", ha="left", va="top")
    fig.text(0.012, 0.953, "One deposited frame per chain (P = 1). Filled marks and bars: this experiment, with 95 % bootstrap intervals over pairs\n"
             "(10 000 resamples, the same draws for every row). Open marks: published values, which come with no interval.",
             fontsize=8.8, color=MUTED, ha="left", va="top", linespacing=1.5)
    fig.text(0.012, 0.010, "Published values: StructTokenBench Table 3 (Table 12 for AIDO.st and CHEAP); rows ordered by the published fold-switching value. "
             "ProteinMPNN, MIF and CHEAP have no codebook and\nwere scored continuously; the other published rows are discrete tokens. "
             "\u03c1 = 0 would be no relation (the axis starts at 0.15). Numbers: rho_table.csv, published_table.csv.",
             fontsize=7.8, color=MUTED, ha="left", va="bottom", linespacing=1.5)
    fig.subplots_adjust(left=0.205, right=0.985, top=0.865, bottom=0.095, wspace=0.05)
    for extension in ("png", "svg"):
        fig.savefig(OUT / f"fig_sensitivity.{extension}", dpi=170, facecolor=SURFACE)
    print(f"wrote {OUT / 'fig_sensitivity.png'}")


if __name__ == "__main__":
    main()
