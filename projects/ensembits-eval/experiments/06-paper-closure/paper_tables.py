"""Experiment 06, Part C3: the paper's tables and figures, from the stored results of experiments 01-06.

Run:  .venvs/ensembits-eval/bin/python -I experiments/06-paper-closure/paper_tables.py

Presentation only. Nothing here scores, fits or re-measures anything: every number is read from a result file
named beside it, differences are the only arithmetic, and a number that is not in a file is printed as "-"
(never as zero). Writes, into results/06-paper-closure/:

    paper_tables.md                      the tables, the hashes and the scope list
    fig1_exp04_whole_protein_auc.{png,svg,csv}
    fig2_exp05_p_sweep.{png,svg,csv}
    fig3_exp06_lambda_sweep.{png,svg,csv}

Figures are static, light-mode, one palette (the dataviz skill's validated categorical order), each mark also
carries a marker shape or a line style so no figure is read by colour alone, and every figure has its numbers
in a CSV beside it. matplotlib is the only package this file needs beyond numpy (env/requirements.txt).
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.util
import json
import re
import subprocess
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
OUT = RESULTS / "06-paper-closure"
sys.path.insert(0, str(PROJECT))

EXPERIMENTS = ["01-smoke-crambin", "02-adenylate-kinase-calibration", "03-baselines-and-hinge-panel",
               "04-single-chain-hinge-benchmark", "05-multiframe-hinge-benchmark", "06-paper-closure"]
MEASURES7 = ["flip", "latent", "z_pool", "codeword", "jaccard", "descriptor", "angle"]
LABELS = {"flip": "flip (level-0 token)", "latent": "latent", "z_pool": "z_pool (mean of latents)",
          "codeword": "codeword (sum of codes)", "jaccard": "Jaccard (neighbour sets)",
          "descriptor": "descriptor (geometry)", "angle": "angle (backbone torsions)", "rmsd": "Cα RMSD"}
# the dataviz skill's categorical order, validated (light): blue, orange, aqua, yellow, magenta, green, violet
SLOT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
MARKERS = ["o", "s", "^", "D", "v", "P", "X"]
STYLES = ["-", "--", "-.", ":", "-", "--", "-."]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def csv_rows(path: Path) -> list:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def num(x):
    """A number from a csv cell, or None when the cell is empty. Never a zero in its place."""
    if x is None or x == "":
        return None
    try:
        return float(x)
    except ValueError:
        return None


def f(x, nd=3, sign=False):
    if x is None:
        return "-"
    if isinstance(x, str):
        return x
    return f"{x:+.{nd}f}" if sign else f"{x:.{nd}f}"


def get(d, path, default=None):
    for key in path.split("."):
        if isinstance(d, dict) and key in d:
            d = d[key]
        else:
            return default
    return d


def table(headers, rows, align=None):
    align = align or ["l"] + ["r"] * (len(headers) - 1)
    rule = ["|" + ("---:" if a == "r" else ":---") for a in align]
    out = ["| " + " | ".join(headers) + " |", "".join(rule) + "|"]
    out += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(out) + "\n"


def git(*args) -> str:
    return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True).stdout.strip()


def git_state(relative: str) -> str:
    """The last commit that touched a path, and whether anything under it is not committed."""
    last = git("log", "-1", "--format=%h %cs", "--", relative)
    dirty = git("status", "--porcelain", "--", relative)
    if not last:
        return "not committed"
    return f"{last}" + (" + uncommitted changes" if dirty else "")


def style_axes(ax):
    ax.set_facecolor("white")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#9c9c9c")
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors=INK2, labelsize=8, length=3)
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def save(fig, stem: str, rows: list):
    for ext in ("png", "svg"):
        # An SVG made by matplotlib carries the date and random ids; both are fixed so the file (and the hash in paper_tables.md) is the same every run.
        extra = {"metadata": {"Date": None}} if ext == "svg" else {}
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, facecolor="white", bbox_inches="tight", **extra)
    plt.close(fig)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT / f"{stem}.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {stem}.png, .svg, .csv")


plt.rcParams.update({"svg.hashsalt": "ensembits-eval-06", "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
                     "svg.fonttype": "path", "text.color": INK, "axes.labelcolor": INK2, "axes.titlecolor": INK})


# ---------------------------------------------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------------------------------------------

def figure_1():
    """Experiment 04: how well each measure separates the 32 X-ray movers from the 35 controls (whole protein)."""
    rows = [r for r in csv_rows(RESULTS / "04-single-chain-hinge-benchmark" / "evaluations.csv")
            if r["evaluation"] == "1 whole-protein AUC" and r["statistic"] == "mean" and r["group"] in ("X-ray", "cryo-EM")]
    order = ["flip", "latent", "codeword", "descriptor", "jaccard", "rmsd"]
    groups = [("X-ray", SLOT[0], "o"), ("cryo-EM", SLOT[1], "s")]
    fig, ax = plt.subplots(figsize=(6.2, 3.3))
    style_axes(ax)
    ax.grid(axis="y", visible=False)
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    plotted = []
    for gi, (group, colour, marker) in enumerate(groups):
        for mi, measure in enumerate(order):
            row = next(r for r in rows if r["group"] == group and r["measure"] == measure)
            y = mi + (-0.16 if gi == 0 else 0.16)
            v, lo, hi = float(row["value"]), float(row["low"]), float(row["high"])
            ax.plot([lo, hi], [y, y], color=colour, linewidth=1.6, solid_capstyle="round", zorder=2)
            ax.plot([v], [y], marker=marker, markersize=6.5, color=colour, markeredgecolor="white", markeredgewidth=1.0, zorder=3)
            plotted.append({"group": group, "measure": measure, "n_movers": row["n_movers"], "n_controls": row["n_controls"],
                            "auc": v, "ci_low": lo, "ci_high": hi})
    ax.axvline(0.5, color=INK2, linewidth=0.9, linestyle=(0, (4, 3)))
    ax.text(0.505, -0.52, "chance", fontsize=7.5, color=INK2, va="top")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([LABELS[m] for m in order], fontsize=8.5)
    ax.set_ylim(5.6, -0.6)
    ax.set_xlim(0.45, 1.0)
    ax.set_xlabel("AUC: does the measure rank a hinge-mover pair above a control pair? (mean over proteins, 95% interval)", fontsize=8)
    n = {g: next((r["n_movers"], r["n_controls"]) for r in rows if r["group"] == g) for g, _, _ in groups}
    handles = [Line2D([0], [0], marker=m, color=c, linewidth=1.6, markersize=6.5, markeredgecolor="white",
                      label=f"{g}: {n[g][0]} movers, {n[g][1]} controls") for g, c, m in groups]
    ax.legend(handles=handles, loc="lower left", fontsize=8, frameon=False, bbox_to_anchor=(0.0, -0.02))
    ax.set_title("Experiment 04 (P = 1): whole-protein change, mover pairs vs control pairs", fontsize=9.5, loc="left")
    save(fig, "fig1_exp04_whole_protein_auc", plotted)


def figure_2():
    """Experiment 05: held-out score against frames per ensemble, for the two proteins whose states stayed apart."""
    rows = [r for r in csv_rows(RESULTS / "05-multiframe-hinge-benchmark" / "per_protein_p_sweep.csv")
            if r["choice"] == "even" and r["status"] == "stayed apart"]
    proteins = [("adk", "Adenylate kinase (214 residues)"), ("arf6", "ARF6 (164 residues)")]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), sharey=True)
    plotted = []
    for ax, (key, title) in zip(axes, proteins):
        style_axes(ax)
        ends = []
        for i, m in enumerate(MEASURES7):
            pts = sorted(((int(r["P"]), float(r["heldout_score"])) for r in rows if r["protein"] == key and r["measure"] == m))
            xs, ys = [p for p, _ in pts], [v for _, v in pts]
            ax.plot(xs, ys, color=SLOT[i], linestyle=STYLES[i], marker=MARKERS[i], markersize=5.5, linewidth=1.5,
                    markeredgecolor="white", markeredgewidth=0.8, zorder=3)
            ends.append((ys[-1], m, i))
            plotted += [{"protein": key, "P": p, "measure": m, "held_out_score": v} for p, v in pts]
        ax.axhline(0.5, color=INK2, linewidth=0.9, linestyle=(0, (4, 3)))
        ax.text(1.0, 0.503, "chance", fontsize=7.5, color=INK2, va="bottom")
        # direct labels at the right end, pushed apart so they do not overlap
        ends.sort()
        placed = []
        for value, m, i in ends:
            y = value if not placed else max(value, placed[-1] + 0.021)
            placed.append(y)
            ax.plot([10.15, 10.4], [value, y], color=SLOT[i], linewidth=0.9, zorder=2)
            ax.text(10.5, y, m, fontsize=7.5, color=INK, va="center")
        ax.set_xticks([1, 5, 10])
        ax.set_xlim(0.6, 12.9)
        ax.set_xlabel("frames per ensemble (P)", fontsize=8.5)
        ax.set_title(title, fontsize=9.5, loc="left")
    axes[0].set_ylabel("held-out score (fraction of triples where the\nsame-state replica is the closer one)", fontsize=8.5)
    axes[0].set_ylim(0.45, 1.0)
    handles = [Line2D([0], [0], color=SLOT[i], linestyle=STYLES[i], marker=MARKERS[i], markersize=5.5, linewidth=1.5,
                      markeredgecolor="white", label=LABELS[m]) for i, m in enumerate(MEASURES7)]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=7.5, frameon=False, bbox_to_anchor=(0.5, -0.12))
    fig.suptitle("Experiment 05: held-out score against P, frames from 0.2 ns implicit-solvent MD", fontsize=9.5, x=0.01, ha="left", y=1.0)
    save(fig, "fig2_exp05_p_sweep", plotted)


def figure_3():
    """Experiment 06: the four pre-registered contrasts against the SFTD weight lambda (AdK and ARF6, P = 10)."""
    rows = csv_rows(OUT / "lambda_contrasts.csv")
    tags = list(dict.fromkeys(r["checkpoint"] for r in rows))
    shown = {"lam0": "0", "lam0p05": "0.05", "e0": "0.1", "lam0p25": "0.25", "lam0p5": "0.5", "lam1": "1", "lam5": "5",
             "lam10": "10", "lam50": "50", "lam100": "100", "lam500": "500", "nosftd": "no\nSFTD"}
    panels = [("Q_latent_minus_flip", "Q: held-out latent − flip", 0.05),
              ("W_zpool_minus_latent", "W: held-out z_pool − latent", 0.05),
              ("F_flip_floor_P10", "F: flip same-state floor", None),
              ("G_latent_gain_P1_to_P10", "G: latent held-out, P10 − P1", None)]
    proteins = [("adk", "AdK", SLOT[0], "o"), ("arf6", "ARF6", SLOT[1], "s")]
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.4), sharex=True)
    plotted = []
    for ax, (col, title, margin) in zip(axes.ravel(), panels):
        style_axes(ax)
        ax.axvspan(tags.index("lam10") - 0.4, tags.index("lam10") + 0.4, color="#f0f0f0", zorder=0)
        for key, name, colour, marker in proteins:
            ys = [float(next(r[col] for r in rows if r["checkpoint"] == t and r["protein"] == key)) for t in tags]
            xs = list(range(len(tags)))
            ax.plot(xs[:-1], ys[:-1], color=colour, marker=marker, markersize=5.5, linewidth=1.5, markeredgecolor="white",
                    markeredgewidth=0.8, zorder=3)
            ax.plot(xs[-1:], ys[-1:], color=colour, marker=marker, markersize=6.5, markerfacecolor="white", markeredgewidth=1.5,
                    linestyle="none", zorder=3)
            plotted += [{"panel": col, "protein": key, "checkpoint": t, "lambda": shown[t].replace("\n", " "), "value": y} for t, y in zip(tags, ys)]
        if margin is not None:
            ax.axhline(margin, color=INK2, linewidth=0.9, linestyle=(0, (4, 3)))
            ax.text(-0.3, margin, "decision margin +0.05", fontsize=7, color=INK2, va="bottom", ha="left")
            ax.axhline(0, color="#9c9c9c", linewidth=0.8)
        ax.set_title(title, fontsize=9, loc="left")
        if col == "W_zpool_minus_latent":
            ax.set_ylim(-0.065, 0.065)
        ax.set_xticks(range(len(tags)))
        ax.set_xticklabels([shown[t] for t in tags], fontsize=7.5)
    fig.supxlabel("SFTD consistency weight λ (shaded: λ = 10, the checkpoint used in experiments 02-05)", fontsize=8, color=INK2, y=0.065)
    handles = [Line2D([0], [0], marker=m, color=c, linewidth=1.5, markersize=5.5, markeredgecolor="white", label=n)
               for _, n, c, m in proteins]
    handles.append(Line2D([0], [0], marker="o", color=INK2, markerfacecolor="white", markeredgewidth=1.5, linestyle="none",
                          markersize=6.5, label="trained without SFTD"))
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle("Experiment 06: what changes when the tokenizer is trained with another λ (P = 10, even frames)", fontsize=9.5, x=0.01, ha="left", y=0.995)
    fig.tight_layout(rect=(0, 0.1, 1, 0.97))
    save(fig, "fig3_exp06_lambda_sweep", plotted)


# ---------------------------------------------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------------------------------------------

def provenance() -> str:
    out = ["## 0. What produced these numbers\n"]
    ck = json.loads((OUT / "checkpoints.json").read_text())
    src = ck["_source"]
    pinned = ck["_gate_1"]["pinned_best_pt_sha256"]
    out.append(table(["item", "value"], [
        ["tokenizer repository", "https://github.com/OliverLaboratory/Ensembits.git (arXiv 2605.13789)"],
        ["pinned commit", f"`{src['vendor_commit']}`"],
        ["pinned checkpoint", "`bioemu_cath_misato_lam10` (λ = 10), best.pt SHA-256 `" + pinned + "`"],
        ["authors' archive of all checkpoints", f"DOI {src['doi']}, {src['archive_size_bytes']:,} bytes, zip MD5 `{src['zenodo_md5']}`"],
        ["archive SHA-256 as published by the authors", f"`{src['archive_sha256_as_published_by_the_authors']}`"],
        ["how experiment 06 read the archive", src["how_read"]],
        ["gate 1: archive λ = 10 equals the pinned checkpoint", f"best.pt byte-identical: **{ck['_gate_1']['archive_lam10_best_pt_equals_pinned']}**; "
                                                                f"stats.npz equal: {ck['_gate_1']['stats_equal']}"],
        ["this repository at the time of writing", f"HEAD `{git('rev-parse', '--short', 'HEAD')}` on `{git('rev-parse', '--abbrev-ref', 'HEAD')}`"],
        ["environment", "`.venvs/ensembits-eval` (env/requirements.txt: numpy 2.4.6, mdtraj 1.11.1.post2, torch 2.16.0, scipy 1.17.1, matplotlib 3.11.2 for figures only)"],
    ], ["l", "l"]))

    out.append("### Experiment directories: README hashes, frozen hashes, git state\n")
    rows = []
    for exp in EXPERIMENTS:
        readme = PROJECT / "experiments" / exp / "README.md"
        frozen = "-"
        for name, key in (("preregistered.json", "readme_sha256_above_the_changes_heading"), ("frozen.json", "sha256")):
            path = PROJECT / "experiments" / exp / name
            if path.is_file():
                d = json.loads(path.read_text())
                if key == "sha256":
                    manifest = PROJECT / d["manifest"]
                    frozen = (f"pair manifest `{d['sha256'][:16]}…` frozen {d['frozen_on']}; file now "
                              f"{'matches' if sha256(manifest) == d['sha256'] else '**DOES NOT MATCH**'}")
                else:
                    text = readme.read_text()
                    marker = "\n## Changes after this was frozen"
                    now = hashlib.sha256(text.split(marker)[0].encode()).hexdigest() if marker in text else None
                    frozen = (f"text above the changes heading `{d[key][:16]}…` frozen {d['frozen_utc']}; "
                              f"{'intact' if now == d[key] else '**CHANGED since**'}")
        rows.append([f"`{exp}`", f"`{sha256(readme)}`", frozen,
                     git_state(f"projects/ensembits-eval/experiments/{exp}") + " / results: " + git_state(f"projects/ensembits-eval/results/{exp}")])
    out.append(table(["experiment", "README.md SHA-256 (file as it is now)", "pre-registration", "git (last commit touching it)"], rows,
                     ["l", "l", "l", "l"]))
    out.append("Experiments 01-03 were run before this project froze READMEs by hash; they have no frozen hash. "
               "Where git says `not committed`, that experiment's files are in the working tree and nothing in this table can be "
               "checked against a commit yet.\n")

    out.append("### Frames: every sealed ensemble the results cite\n")
    seen, rows = {}, []
    for exp in EXPERIMENTS:
        for path in sorted((RESULTS / exp).glob("*.json")):
            d = json.loads(path.read_text())
            for e in (d.get("ensembles") or []):
                if isinstance(e, dict) and "spec_hash" in e:
                    seen.setdefault(e["spec_hash"], (e, set()))[1].add(exp.split("-")[0])
    for spec, (e, exps) in seen.items():
        rows.append([e["label"], e["run"], f"`{spec}`", e["code_rev"], e["frames"], e["members"], ", ".join(sorted(exps))])
    out.append(table(["label", "run", "spec hash", "code rev", "frames", "members", "cited by experiments"], rows,
                     ["l", "l", "l", "l", "r", "r", "l"]))
    out.append("`+dirty` in a code revision means the platform's working tree had uncommitted changes when the run was made; "
               "the spec hash, not the revision, is what makes two runs comparable.\n")

    out.append("### Input structures\n")
    rows = []
    manifest = csv_rows(RESULTS / "05-multiframe-hinge-benchmark" / "manifest.csv")
    for r in manifest:
        digest = r["input_sha256"]
        path = REPO / r["input_file"]
        if not re.fullmatch(r"[0-9a-f]{64}", digest) and path.is_file():
            digest = sha256(path)
        rows.append([r["protein"], r["state"], r["entry"], r["input_file"], f"`{digest}`"])
    out.append(table(["protein", "state", "entry", "file", "SHA-256"], rows, ["l", "l", "l", "l", "l"]))
    out.append("Experiment 04's 92 pairs (184 files) carry `sha256_a` and `sha256_b` in "
               "`results/04-single-chain-hinge-benchmark/pairs_manifest.csv`; the file itself is pinned above.\n")
    return "\n".join(out)


def exp02() -> str:
    out = ["## 1. Experiment 02: adenylate kinase calibration (P = 10 unless said)\n"]
    base = RESULTS / "02-adenylate-kinase-calibration"
    rows = []
    for label, name in (("crystals (4AKE, 1AKE), P = 1 copy each", "crystal"), ("MD, P = 10 even", "md"),
                        ("MD, P = 10 farthest-point", "md.p10-fps"), ("MD, P = 1 (frame 50)", "md.p1-even")):
        d = json.loads((base / f"{name}.result.json").read_text())
        m = d["measured"]
        rows.append([label,
                     f(get(m, "same_state.flip_rate.by_tier.all")), f(get(m, "between_state.flip_rate.by_tier.all")),
                     f(get(m, "same_state.latent_distance_median.by_tier.all")), f(get(m, "between_state.latent_distance_median.by_tier.all")),
                     f(get(m, "latent_closer.by_tier.all")), f(get(m, "decoder_closer.by_tier.all")), get(m, "latent_closer.triples", "-")])
    out.append(table(["frames", "flip rate, same state", "flip rate, between", "latent distance, same (median)", "latent distance, between (median)",
                      "held-out latent", "held-out decoder", "triples"], rows))
    out.append("Held-out = the fraction of triples where the replica from the same state is the closer one; chance 0.5. "
               "Source: `results/02-adenylate-kinase-calibration/*.result.json`, path `measured.….by_tier.all`.\n")
    return "\n".join(out)


def exp03() -> str:
    out = ["## 2. Experiment 03: baselines on the adenylate kinase frames and the hinge panel\n"]
    rows = []
    for r in csv_rows(RESULTS / "03-baselines-and-hinge-panel" / "summary.csv"):
        rows.append([r["dataset"], r["residues"], r["triples"]] +
                    [f(num(r[c])) for c in ("heldout_token", "heldout_latent", "heldout_codeword", "heldout_jaccard", "heldout_descriptor", "heldout_decoder")] +
                    [r["latent_vs_jaccard"], r["latent_vs_token"]])
    out.append(table(["dataset", "residues", "triples", "flip (token)", "latent", "codeword", "Jaccard", "descriptor", "decoder",
                      "latent vs Jaccard", "latent vs flip"], rows,
                     ["l", "r", "r", "r", "r", "r", "r", "r", "r", "l", "l"]))
    out.append("Held-out scores, chance 0.5. A row with 0 triples has one structure per state and so no replica triple to score; its cells are `-` here as in the file. "
               "Source: `results/03-baselines-and-hinge-panel/summary.csv`. Exp 03's panel proteins are single-frame crystal pairs "
               "or short runs and were never pooled with the AdK result.\n")
    return "\n".join(out)


def exp04() -> str:
    out = ["## 3. Experiment 04: 92 single-chain pairs at P = 1 (frozen manifest)\n"]
    ev = csv_rows(RESULTS / "04-single-chain-hinge-benchmark" / "evaluations.csv")
    order = ["flip", "latent", "codeword", "descriptor", "jaccard", "rmsd"]

    def pick(evaluation, group, statistic, measure):
        return next((r for r in ev if r["evaluation"] == evaluation and r["group"] == group and r["statistic"] == statistic and r["measure"] == measure), None)

    rows = []
    for m in order:
        cells = [LABELS[m]]
        for group in ("X-ray", "cryo-EM"):
            r = pick("1 whole-protein AUC", group, "mean", m)
            cells.append(f"{f(num(r['value']))} [{f(num(r['low']))}, {f(num(r['high']))}]" if r else "-")
        for group in ("X-ray",):
            r = pick("2 localization hinge_vs_unchanged", group, "median AUC (low, high = IQR)", m)
            cells.append(f"{f(num(r['value']))} [{f(num(r['low']))}, {f(num(r['high']))}]" if r else "-")
            r = pick("2 rigid cores, mover vs control AUC", group, "mean over core", m)
            cells.append(f"{f(num(r['value']))} [{f(num(r['low']))}, {f(num(r['high']))}]" if r else "-")
        rows.append(cells)
    r0 = pick("1 whole-protein AUC", "X-ray", "mean", "latent")
    r1 = pick("1 whole-protein AUC", "cryo-EM", "mean", "latent")
    r2 = pick("2 localization hinge_vs_unchanged", "X-ray", "median AUC (low, high = IQR)", "latent")
    out.append(table(["measure", f"whole-protein AUC, X-ray ({r0['n_movers']} movers / {r0['n_controls']} controls)",
                      f"whole-protein AUC, cryo-EM ({r1['n_movers']} / {r1['n_controls']})",
                      f"hinge vs unchanged residues, X-ray, median over {r2['n_movers']} movers (IQR)",
                      "rigid-core mover vs control AUC, X-ray"], rows, ["l", "l", "l", "l", "l"]))
    out.append("Whole-protein AUC: chance 0.5; brackets are the 95% interval over proteins (bootstrap, as stored). "
               "Source: `results/04-single-chain-hinge-benchmark/evaluations.csv`. The Jaccard rigid-core value of exactly 0.5 is a "
               "construction (a rigid core is defined as the residues whose neighbour set did not change), not a result.\n")
    ov = json.loads((OUT / "exp04_training_overlap.json").read_text())
    out.append("### How much of Experiment 04 shares a PDB entry with the tokenizer's training data (post hoc, descriptive; nothing is scored by it)\n")
    rows = [[k, ov[k]["pairs"], ov[k]["either_entry_in_a_training_cache"], ov[k]["both_entries_in_a_training_cache"]]
            for k in ("all", "movers", "controls", "xray", "cryoem")]
    out.append(table(["pairs", "n", "either entry id in a training cache", "both entries in a training cache"], rows))
    out.append("Matched by PDB id against the file names of the MISATO and BioEmu-CATH backbone caches in the authors' archive "
               "(`authors_archive_cache_names.json.gz`; `training_overlap.py`). A match means the entry's id is in a training folder, not that the exact chain "
               "or frames were fitted, and a non-match can still be seen through a homolog. Per pair: `exp04_training_overlap.csv`.\n")
    out.append("### Is the latent better than another measure at telling movers from controls? (X-ray, difference in AUC)\n")
    rows = []
    for m in ("flip", "codeword", "jaccard", "descriptor"):
        r = pick("1 latent minus other, AUC", "X-ray", "mean", m)
        rows.append([f"latent − {LABELS[m]}", f(num(r["value"]), sign=True), f"[{f(num(r['low']), sign=True)}, {f(num(r['high']), sign=True)}]", r["verdict"]])
    out.append(table(["contrast", "difference", "95% interval", "verdict (margin 0.05)"], rows, ["l", "r", "r", "l"]))
    return "\n".join(out)


def exp05() -> str:
    out = ["## 4. Experiment 05: P = 1, 5, 10 on new implicit-solvent MD (4 proteins, 2 stayed apart)\n"]
    man = csv_rows(RESULTS / "05-multiframe-hinge-benchmark" / "manifest.csv")
    by = {}
    for r in man:
        by.setdefault(r["protein"], []).append(r)
    rows = []
    for key, pair in by.items():
        a = pair[0]
        rows.append([key, a["residues"], a["atoms"], "open: " + a["ligand_handling"] + "; closed: " + pair[1]["ligand_handling"],
                     f(num(a["between_median_A"]), 2),
                     f(num(a["within_median_A"]), 2),
                     f(num(a["start_rmsd_A"]), 2),
                     a["c1_own_side"], a["c2_gap_kept"], a["c3_platform_pass"], a["stay_apart_status"]])
    out.append(table(["protein", "residues", "atoms", "ligand handling", "between median Å", "within median Å", "start RMSD Å",
                      "C1 own side", "C2 gap kept", "C3 platform", "status"], rows, ["l", "r", "r", "l", "r", "r", "r", "l", "l", "l", "l"]))
    out.append("C1, C2, C3 are the stay-apart rules fixed before any frame was read (README of experiment 05). A protein that does not stay "
               "apart is `incomplete — did not stay apart` and is not pooled or scored. **Only AdK and ARF6 are scored; LAO and MBP are not.** "
               "Source: `results/05-multiframe-hinge-benchmark/manifest.csv`.\n")

    sweep = csv_rows(RESULTS / "05-multiframe-hinge-benchmark" / "per_protein_p_sweep.csv")
    out.append("### Held-out score by measure and P (even frames; chance 0.5; min-max over the 36 triples in brackets)\n")
    for key, name in (("adk", "Adenylate kinase"), ("arf6", "ARF6")):
        rows = []
        for m in MEASURES7:
            cells = [LABELS[m]]
            for P in ("1", "5", "10"):
                r = next(x for x in sweep if x["protein"] == key and x["choice"] == "even" and x["P"] == P and x["measure"] == m)
                cells.append(f"{f(num(r['heldout_score']))} [{f(num(r['heldout_min']))}, {f(num(r['heldout_max']))}]")
            r = next(x for x in sweep if x["protein"] == key and x["choice"] == "even" and x["P"] == "10" and x["measure"] == m)
            cells.append(f(num(r["same_state_mean"])))
            rows.append(cells)
        out.append(f"**{name}**\n")
        out.append(table(["measure", "P = 1", "P = 5", "P = 10", "same-state mean at P = 10 (the floor; each measure in its own unit)"], rows, ["l", "r", "r", "r", "r"]))
    verdicts = csv_rows(RESULTS / "05-multiframe-hinge-benchmark" / "verdicts_macro.csv")
    out.append("### What each measure adds to another (macro verdicts over the 2 proteins; margin 0.05)\n")
    keep = [("latent", "level", "flip"), ("latent", "level", "jaccard"), ("latent", "level", "descriptor"), ("latent", "level", "z_pool"),
            ("latent", "level", "codeword"), ("latent", "level", "angle"), ("latent", "delta", "jaccard"), ("latent", "delta", "z_pool")]
    rows = []
    for lead, test, comp in keep:
        cells = [f"{lead} vs {comp}" + (" (gain from P=1 to 10)" if test == "delta" else "")]
        for at in (("P1", "P5", "P10") if test == "level" else ("1->10",)):
            r = next((x for x in verdicts if x["lead"] == lead and x["test"] == test and x["comparator"] == comp and x["at"] == at and x["basis"] == "even"), None)
            cells.append(f"{r['verdict']} ({f(num(r['macro_gap']), sign=True)}; {r['per_protein_mean_gap']})" if r else "-")
        while len(cells) < 4:
            cells.append("")
        rows.append(cells)
    out.append(table(["contrast", "P = 1", "P = 5", "P = 10"], rows, ["l", "l", "l", "l"]))
    out.append("`adds` = every per-triple gap above 0 and the mean at least +0.05; `loses` is the mirror; otherwise `reflects`. With two proteins the "
               "macro is a mean of two, not a population estimate. Source: `results/05-multiframe-hinge-benchmark/verdicts_macro.csv`.\n")
    return "\n".join(out)


def exp06() -> str:
    out = ["## 5. Experiment 06, Part B: the tokenizer trained with other SFTD weights\n"]
    ck = json.loads((OUT / "checkpoints.json").read_text())
    sweep = json.loads((OUT / "sweep.result.json").read_text())
    contrasts = json.loads((OUT / "contrasts.result.json").read_text())
    out.append(f"Gate 2: with λ = 10 this code reproduces experiment 05's scores to a largest difference of "
               f"{sweep['gate_2']['largest_difference']:.1e} over {sweep['gate_2']['numbers']} numbers. The three measures that do not use the model "
               f"(Jaccard, descriptor, angle) are bit-identical across all checkpoints. Frames: AdK and ARF6 from experiment 05, 6 ensembles each.\n")
    rows = []
    for tag, e in contrasts["values"].items():
        info = ck[tag]
        lam = info["lambda_config"]
        label = "none (no SFTD)" if tag == "nosftd" else ("0" if lam == 0 else f"{lam:g}" if lam is not None else "-")
        cells = [tag, label, f"`{info['sha256']['best.pt'][:12]}…`"]
        for key in ("adk", "arf6"):
            v = e[key]
            cells += [f"{f(v['Q']['mean'], sign=True)} {v['Q']['verdict']}", f"{f(v['W']['mean'], sign=True)} {v['W']['verdict']}",
                      f(v["F"]), f(v["G"], sign=True)]
        rows.append(cells)
    out.append(table(["checkpoint", "λ", "best.pt SHA-256", "AdK Q", "AdK W", "AdK F", "AdK G", "ARF6 Q", "ARF6 W", "ARF6 F", "ARF6 G"], rows,
                     ["l", "r", "l"] + ["r"] * 8))
    out.append("Q = held-out latent − held-out flip at P = 10 (does the continuous latent hold information the level-0 token drops?). "
               "W = held-out z_pool − held-out latent at P = 10 (does pooling ten per-frame latents beat the model's own Set Encoder output?). "
               "F = the flip rate between replicas of the same state at P = 10 (the floor: lower is a steadier token). "
               "G = held-out latent at P = 10 minus P = 1. Labels use the pre-registered margin 0.05. "
               "Full SHA-256s of all 36 files are in `results/06-paper-closure/checkpoints.json`. λ = 500 collapses to a single token "
               "(flip floor 0.000), so it is a degenerate model and is shown for completeness.\n")
    out.append("### Pre-registered verdicts\n")
    rows = []
    for k, name in (("Q", "quantization gap Q"), ("W", "pooling advantage W"), ("F", "flip same-state floor F"), ("G", "latent gain G (P = 1 → 10)")):
        c = contrasts["contrasts"][k]
        rho = c["spearman_with_log_lambda"]
        rows.append([name, c["verdict"], f"{c['low_lambda_different_in_both']} of {c['of']}", f"adk {rho['adk']:+.2f}, arf6 {rho['arf6']:+.2f}",
                     "adk " + ("yes" if c["nosftd_different"]["adk"] else "no") + ", arf6 " + ("yes" if c["nosftd_different"]["arf6"] else "no")])
    out.append(table(["contrast", "verdict", "low-λ checkpoints different from λ = 10 in both proteins", "Spearman ρ with log λ (λ > 0)", "no-SFTD model different from λ = 10"],
                     rows, ["l", "l", "r", "l", "l"]))
    out.append("The rule (README of experiment 06, frozen before any score): *depends on λ* = at least 4 of the 7 low-λ checkpoints (0, 0.05, 0.1, 0.25, 0.5, 1, 5) differ "
               "from λ = 10 in both proteins; *does not depend* = none of the other ten differs in either protein; else *mixed*. Two proteins, so these "
               "are statements about AdK and ARF6, not about hinge proteins in general.\n")

    out.append("### The same checkpoints on Experiment 04's pairs (subset of ten = the 5 matched X-ray proteins with the fewest aligned residues, each mover with its control)\n")
    e4 = csv_rows(OUT / "exp04_by_lambda.csv")
    rows = []
    for tag in dict.fromkeys(r["checkpoint"] for r in e4):
        cells = [tag]
        for scope in ("subset of ten", "all 92 scored"):
            for m in ("flip", "latent", "jaccard"):
                r = next(x for x in e4 if x["checkpoint"] == tag and x["scope"] == scope and x["measure"] == m)
                cells.append(f(num(r["mover_vs_control_auc"])))
        rows.append(cells)
    out.append(table(["checkpoint", "subset flip", "subset latent", "subset Jaccard", "all-pairs flip", "all-pairs latent", "all-pairs Jaccard"], rows))
    sample = next(x for x in e4 if x["scope"] == "subset of ten")
    full = next(x for x in e4 if x["scope"] == "all 92 scored")
    out.append(f"Whole-protein mover-vs-control AUC (chance 0.5). The subset has {sample['movers']} movers and {sample['controls']} controls, so a single "
               f"pair moves an AUC by 0.04 or more; the all-pairs columns have {full['movers']} movers and {full['controls']} controls (the 92 scored pairs). "
               "At λ = 10 both reproduce experiment 04 exactly (gate 3, 1,380 numbers, largest difference 0). Source: `results/06-paper-closure/exp04_by_lambda.csv`.\n")
    return "\n".join(out)


def slot0() -> str:
    out = ["## 6. Experiment 06, Part C2: does the residue's own slot 0 matter for the Jaccard baseline and the rigid cores?\n"]
    s0 = json.loads((OUT / "slot0.result.json").read_text())
    s0b = json.loads((OUT / "slot0b.result.json").read_text())
    out.append("The model's 16-residue neighbour list has the residue itself in slot 0, so Jaccard on those lists shares one element by "
               "construction. Two ways of leaving it out: the 15 others (what the model's descriptor sees; **pre-registered**) and 16 others "
               "(the 17 nearest with the residue removed; **post hoc**, added after the first had been scored and reported as such in the README of experiment 06).\n")
    out.append(f"Gate 4 (slot 0 included reproduces experiment 05): largest difference {s0['gate_4']['largest_difference']:.1e}; "
               f"gate 4b (experiment 04): {s0['gate_4b']['largest_difference']:.1e}.\n")
    rows = []
    for key in ("adk", "lao", "mbp", "arf6"):
        w = s0["exp05"][key]["with_self"]
        a = s0["exp05"][key]["without_self"]
        b = s0b["exp05"][key]["without_self"]
        for lab, name in (("V1_latent_minus_jaccard_at_P10", "latent − Jaccard at P=10"), ("V2_latent_gain_minus_jaccard_gain", "latent gain − Jaccard gain (P=1→10)")):
            rows.append([key, name] + [f"{x['labels'][lab]['verdict']} ({f(x['labels'][lab]['mean'], sign=True)})" for x in (w, a, b)])
    out.append(table(["protein", "contrast", "slot 0 included", "15 others (pre-reg.)", "16 others (post hoc)"], rows, ["l", "l", "l", "l", "l"]))
    out.append("Every label is the same under all three readings. LAO and MBP are in this table because the question is about the residue's own slot, "
               "not about whether their states stayed apart; they are not used for any claim about hinge motions.\n")
    rows = []
    for key in ("adk", "lao", "mbp", "arf6"):
        w = s0["exp05"][key]["with_self"]["classes_trimmed"]
        a = s0["exp05"][key]["without_self"]["classes_trimmed"]
        b = s0b["exp05"][key]["without_self"]["classes_trimmed"]
        for cls in ("rigid", "hinge", "unchanged", "nn_changed"):
            if cls in w:
                rows.append([key, cls, w[cls], a[cls], b[cls]])
    out.append(table(["protein", "residue class (5 terminal residues trimmed)", "slot 0 included", "15 others", "16 others"], rows, ["l", "l", "r", "r", "r"]))
    out.append("Under the 15-others reading no class changes size: a class is built from one frame per start structure, where the residue is slot 0 of both "
               "sets, so equality of the two sets does not depend on it. This is why the pre-registered prediction that the classes would shift was wrong. "
               "Under the 16-others reading the rigid class changes (AdK 39 → 25, ARF6 22 → 30), which moves every rigid-core number.\n")
    flagged = csv_rows(OUT / "slot0_flagged.csv")
    sens = csv_rows(OUT / "slot0_sensitivity.csv")
    for variant in sorted({r["variant"] for r in sens}):
        n_all = sum(1 for r in sens if r["variant"] == variant)
        n_flag = sum(1 for r in flagged if r["variant"] == variant)
        out.append(f"- **{variant}**: {n_all} quantities compared, {n_flag} flagged "
                   f"(score moved ≥ 0.02, class count moved ≥ 10%, or a label changed).\n")
    out.append("\nFlagged quantities by kind (16 others, post hoc):\n")
    kinds = {}
    for r in flagged:
        if r["variant"].startswith("16"):
            q = r["quantity"]
            kind = ("rigid-core " + q.split()[1]) if q.startswith("rigid-core") else ("localisation excess AUC" if q.startswith("localisation") else
                    ("class size (residues)" if q.startswith("class size") else ("pair AUC" if q.startswith("pair AUC") else q.rsplit(" ", 1)[0].rstrip(","))))
            kinds.setdefault((r["experiment"], kind), []).append(abs(float(r["difference"])))
    rows = [[exp, kind, len(v), f(max(v))] for (exp, kind), v in sorted(kinds.items())]
    out.append(table(["experiment", "quantity", "flagged", "largest absolute change"], rows, ["l", "l", "r", "r"]))
    out.append("All 1,150 comparisons: `results/06-paper-closure/slot0_sensitivity.csv`; the flagged ones: `slot0_flagged.csv`. "
               "None of the labels in the first table changes. What does change under the post hoc reading is listed in the table above: the size of the rigid "
               "class (and so the rigid-core numbers), the localisation excess AUCs of two proteins, and a few pair-level AUCs, all by the amounts shown.\n")
    return "\n".join(out)


def token_check_sentence() -> str:
    log = (OUT / "c1_neural_run_log.txt").read_text()
    proteins = re.findall(r"^== (\w+) \{", log, re.M)
    tokens = sum(int(x) for x in re.findall(r'"residue_tokens": (\d+)', log))
    wrong = sum(int(x) for x in re.findall(r'"mismatches_vs_authors": (\d+)', log))
    blocks = len(re.findall(r'"residue_tokens": (\d+)', log))
    changed = sum(int(a) for a, _ in re.findall(r'"tokens_changed_of": "(\d+)/(\d+)"', log))
    lines = len(log.splitlines())
    summary = (OUT / "comparison06b_summary.txt").read_text()
    row = re.search(r"flip\s+arf6\s+P1: n=(\d+) \S+ \| P5: n=(\d+) \S+ \| P10: n=(\d+)", summary)
    arf6_flip = sum(int(x) for x in row.groups())
    missing = [x for x in ("lao", "mbp", "arf6") if x not in proteins]
    return (f"**Two different coverages.** The 3,000-number comparison above spans LAO, MBP and ARF6. The direct token-by-token check is narrower: the agent's run log "
            f"(`c1_neural_run_log.txt`, kept as received, {lines} lines) records its own float64 nearest-code search against the authors' tokens in {blocks} blocks, for "
            f"{' and '.join(x.upper() for x in proteins)}: {tokens:,} residue tokens, {wrong} mismatches; rounding the descriptors to float16 changed {changed} of them. "
            f"**{' and '.join(x.upper() for x in missing)}: unchecked at the token level**, because the kept log has no block for it (whether the agent ran one and it was not kept, I cannot tell); "
            f"no token agreement is claimed for it; its {arf6_flip} `flip` numbers (which are computed from the tokens) match exactly, which is indirect evidence, not a token check.")


def audit() -> str:
    out = ["## 7. Experiment 06, Part C1: independent recomputation of the neural outputs\n"]
    text = (OUT / "comparison06b_summary.txt").read_text().splitlines()
    out.append("Written by a Sonnet agent from the authors' own library (not this project's `model.py`/`multiframe.py`) for LAO, MBP and ARF6 at P = 1, 5, 10, "
               "without the pipeline's pair or AUC code; its scripts are in `experiments/06-paper-closure/c1_recompute/`. Result, unedited:\n")
    keep = [ln for ln in text if ln.startswith(("numeric comparisons", "largest numeric abs diff", "numeric differences >"))
            or re.match(r"\s+(flip|latent|codeword|descriptor|z_pool)\s+n=\s*\d+ max", ln) or ln.startswith("max abs diff per measure (all")]
    out.append("```\n" + "\n".join(keep) + "\n```\n")
    out.append("The 26 differences between 1e-7 and 1e-6 are float32 against float64 effects (descriptor pair means; residue-level AUC ties of 0.5 / 3,058,776). "
               "`flip` matches exactly on all 600 numbers. " + token_check_sentence() + " "
               f"Row-level comparison: `comparison06b.json.gz` (SHA-256 of the gzip `{sha256(OUT / 'comparison06b.json.gz')}`; the uncompressed JSON hashes to "
               f"`{hashlib.sha256(gzip.open(OUT / 'comparison06b.json.gz').read()).hexdigest()}`). "
               "Not covered: AdK, the other frame choices (fps, P1 draws), the derived verdicts and CSVs, the DCD → N/CA/C step, and whether the authors' model "
               "reproduces the paper. **The agent's comparison was read before the preregistration was frozen**, so it is a check, not a prediction.\n")
    return "\n".join(out)


def part_a() -> str:
    out = ["## 8. Experiment 06, Part A: more stay-apart movers for P = 10\n"]
    out.append("**Not done.** P = 10 is still scored on two proteins (AdK, ARF6). Two things were tried or checked:\n\n"
               "1. *Public multi-frame explicit-solvent MD or BioEmu/MD ensembles of open/closed single-chain hinges*: surveyed (see "
               "`public_md_survey.md`). Nothing public gives a two-state pair under a comparable protocol for any panel protein without overlapping the "
               "tokenizer's training data. The nearest, MDposit's MBP (1EZ9 and 1ANF, 500 frames each), is in MISATO, which the tokenizer was trained on; "
               "bringing it in would also need a platform change.\n"
               "2. *Two new short OpenMM movers*: **not run.** The screening step that chooses them was not completed in this session; no new "
               "simulation was started and no frame was scored. By the user's decision (2026-12-23) it is not pursued: the paper states that P = 10 rests on two stay-apart proteins (AdK, ARF6), with LAO and MBP reported as incomplete and not pooled.\n")
    return "\n".join(out)


def scope() -> str:
    ov = json.loads((OUT / "exp04_training_overlap.json").read_text())
    OVERLAP = (f"{ov['all']['either_entry_in_a_training_cache']} of {ov['all']['pairs']} pairs share an entry id with a training cache "
               f"({ov['movers']['either_entry_in_a_training_cache']} of {ov['movers']['pairs']} movers, {ov['controls']['either_entry_in_a_training_cache']} of "
               f"{ov['controls']['pairs']} controls, none of the cryo-EM pairs), all of them through MISATO; no result was split by this.")
    c = json.loads((OUT / "contrasts.result.json").read_text())["values"]
    floor = (f"it is {c['lam0']['adk']['F']:.2f} (AdK) and {c['lam0']['arf6']['F']:.2f} (ARF6) at λ = 0, "
             f"{c['lam10']['adk']['F']:.2f} and {c['lam10']['arf6']['F']:.2f} at λ = 10, {c['lam100']['adk']['F']:.2f} and {c['lam100']['arf6']['F']:.2f} at λ = 100")
    e0 = (f"AdK / ARF6 at P = 10: latent minus flip {c['e0']['adk']['Q']['mean']:+.3f} / {c['e0']['arf6']['Q']['mean']:+.3f} (`{c['e0']['adk']['Q']['verdict']}` / `{c['e0']['arf6']['Q']['verdict']}`), "
          f"z_pool minus latent {c['e0']['adk']['W']['mean']:+.3f} / {c['e0']['arf6']['W']['mean']:+.3f} (`{c['e0']['adk']['W']['verdict']}` / `{c['e0']['arf6']['W']['verdict']}`), "
          f"flip floor {c['e0']['adk']['F']:.2f} / {c['e0']['arf6']['F']:.2f}, against {c['lam10']['adk']['F']:.2f} / {c['lam10']['arf6']['F']:.2f} at λ = 10; it says nothing about the 192-D model.")
    return """## 9. Scope and not tested

What these experiments do **not** show. Each item is something the paper should not claim from this work.

1. **Cross-protein vocabulary tasks.** Nothing here tests whether a token or codeword means the same thing in two different proteins (a shared vocabulary, retrieval across proteins, transfer between families). Every comparison is within one protein, between its own states or replicas.
2. **P = 1 RMSF (flexibility from a single frame).** Not tested. P = 1 appears here only as the lowest frame count in a sweep, and as one structure per state in experiments 03-04; no per-residue fluctuation was derived from a single frame.
3. **Function.** No claim about enzymatic activity, binding, affinity, EC or GO terms, or any biological effect. A change in token or latent is a change in the backbone's local geometry as the model sees it.
4. **Open-to-closed motion as a trajectory.** Frames are 0.2 ns of implicit-solvent MD from each crystal state. They are samples around two starting points, not a transition; neither state ever left its own side in the two scored proteins (C1-C3), and the stay-apart rule being met means the runs stayed near their starts, not that they moved between states.
5. **Explicit solvent and long sampling.** All MD is GBn2 implicit solvent, amber14, 310 K, 3 replicas × 0.2 ns per state (a frame every 2 ps). Results at other force fields, with waters, or at microseconds may differ; Experiment 05 dropped waters and organic ligands the force field has no template for (the "ligand handling" column of §4 says what was left out of each structure).
6. **How many proteins.** P = 10 conclusions rest on **two** stay-apart proteins (AdK, ARF6); LAO and MBP did not stay apart and are `incomplete`, never pooled. Experiment 04's 92 pairs are single-frame crystal or cryo-EM pairs and say nothing about frame sampling. A third and fourth P = 10 mover (Part A) were not added.
7. **Training overlap.** The checkpoint was trained on BioEmu-CATH and MISATO. By PDB id, the authors' MISATO backbone caches include 1LST, 1ANF (the closed LAO and MBP structures used in experiment 05) and 1EZ9, 4MBP, 3MBP, 4KAX, 1FTJ, 2QW1, but not 2LAO, 1OMP, 4AKE, 1AKE, 1E0S or 2J5X, and no BioEmu-CATH cache name matches any of the experiment 05 or experiment 04-subset entries. In experiment 04, """ + OVERLAP + """ Whether any of these proteins was seen in training through another route (a homolog, a different entry) was not tested.
8. **Which model the paper's numbers come from (the 192-D checkpoint).** The public 25.5 GB archive (DOI 10.5281/zenodo.23936269) holds thirteen Ensembits checkpoints (`archive_members.json`); every one has a 256-D descriptor (`input_dim` 256: 16 neighbours × [12 frame numbers + 4 dihedral numbers]) and none has `combined` in its name. Twelve were swept here: λ = 0, 0.05, 0.1 (`e0`), 0.25, 0.5, 1, 5, 10, 50, 100, 500, and one trained without SFTD; the thirteenth, `vq2048`, is a one-level 2048-code quantiser and was not used. The authors' own code at the pinned commit names a **192-D** model: a comment in `downstream/_compile_rebuttal_results.py` equates `combined_esm3` with the "ENSEMBITS 192-D (paper)" row, whose run name in that file is `combined_mdcath_misato_P10_esm3desc_K16_rvq_2048_128_128_varP_consMSE01_distillMax_P10_realbb` (which I read as a combined mdCATH + MISATO model, RVQ 2048-128-128, λ = 0.1; that reading of `consMSE01` is mine, not stated there), and the authors' descriptor code says the 192-D variant is the 16 × 12 frame part only. That model's weights are **not in the public archive**; the Zenodo record named for it (DOI 10.5281/zenodo.20160175, "Ensembits — reproduction data bundle", 2026-05-13) is marked `restricted`: its file list returned 403, so whether it ships `ckpt/combined_esm3/` could **not be checked here**, and no 192-D checkpoint was loaded or scored. Running it would also need a 192-D descriptor path in `model.py` (it accepts 256-D only), which is a change to how the tokenizer is called, not a quick rerun. The closest public stand-in is `e0` (same λ and quantiser, but 256-D and trained on BioEmu-CATH + MISATO): """ + e0 + """ The pinned checkpoint is λ = 10 (byte-identical to the public archive's `ensembits_bm_lam10_rv/best.pt`); that is the model every number in experiments 02-06 comes from.
9. **Two proteins for the λ sweep.** The statements about which effects depend on λ are statements about AdK and ARF6 at P = 10, even frames. The same-state flip floor depends strongly on λ (""" + floor + """); the gap between latent and flip, and the pooling advantage, did not.
10. **Slot 0.** The pre-registered 15-others reading changed nothing; the post hoc 16-others reading changes the size of the rigid class and hence the rigid-core numbers, not any label.
11. **What `z_pool` is.** Experiment 05's `z_pool` is the mean of the per-frame (P = 1) latents; it is a baseline defined by this project, not a quantity the authors define.
12. **The C1 recomputation** covers the neural outputs only. Its 3,000-number comparison is for LAO, MBP and ARF6 (not AdK); its direct token-by-token check against the authors' tokens (10,944 tokens, 0 mismatches, 0 changed by float16) is in the kept log for **LAO and MBP only**, and ARF6's token check is **unchecked** (see §7).
"""


def appendix_hashes() -> str:
    out = ["## Appendix: SHA-256 of every result file (experiments 01-06)\n"]
    rows = []
    for exp in EXPERIMENTS:
        for path in sorted((RESULTS / exp).rglob("*")):
            if path.is_file() and path.name != "paper_tables.md":
                rows.append([f"`{path.relative_to(RESULTS)}`", f"{path.stat().st_size:,}", f"`{sha256(path)}`"])
    out.append(table(["file", "bytes", "SHA-256"], rows, ["l", "r", "l"]))
    out.append("This file (`paper_tables.md`) is not in the list because it contains the list. The figures and their CSVs are in it: they are written before the hashes are taken.\n")
    return "\n".join(out)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    for needed in ("sweep.result.json", "contrasts.result.json", "exp04.result.json", "slot0.result.json", "slot0b.result.json",
                   "lambda_contrasts.csv", "exp04_by_lambda.csv", "archive_members.json", "slot0_flagged.csv", "comparison06b_summary.txt", "comparison06b.json.gz"):
        if not (OUT / needed).is_file():
            print(f"missing {needed}: run experiments/06-paper-closure/run.py (stages sweep, exp04, slot0, slot0b, report) first")
            return 2
    figure_1()
    figure_2()
    figure_3()
    parts = ["# Ensembits evaluation: tables for the paper\n",
             "Made by `experiments/06-paper-closure/paper_tables.py` from the result files of experiments 01-06. Nothing in this file was typed in by hand "
             "except the prose between the tables; every number is read from the file named under its table. A `-` is a number that is not in the file, "
             "not a zero. Where an experiment's files are not committed, the git column says so.\n",
             "Figures: `fig1_exp04_whole_protein_auc`, `fig2_exp05_p_sweep`, `fig3_exp06_lambda_sweep` (each `.png` at 300 dpi, `.svg`, and the numbers plotted in `.csv`).\n",
             provenance(), exp02(), exp03(), exp04(), exp05(), exp06(), slot0(), audit(), part_a(), scope(), appendix_hashes()]
    (OUT / "paper_tables.md").write_text("\n".join(parts))
    print(f"wrote {(OUT / 'paper_tables.md').relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
