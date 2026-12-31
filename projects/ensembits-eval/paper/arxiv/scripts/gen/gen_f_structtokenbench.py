"""Experiment 14 (StructTokenBench's sensitivity metric): the macros and tables the paper uses for it, read from `results/14-structtokenbench-sensitivity/`.

Writes
  tables/stb_numbers.tex    every number the prose of Sections 4.2 and 5.1, the abstract and the appendices quotes about experiment 14, as a
                            \\providecommand (so that no number of this experiment is typed in a .tex file)
  tables/stb_main.tex       the compact table of Section 4.2
  tables/stb_contrasts.tex  the sixteen protocol-matched contrasts (appendix I.1)
  tables/stb_partial.tex    the partial correlation given length, by how the length is summarised (appendix I.1)
  tables/stb_overlap.tex    rho with and without the pairs that have a chain in the training caches (appendix I.1)

Sources: rho_table.csv, paired_table.csv, published_table.csv, partial_table.csv, partial_paired_table.csv, partial_by_length_summary.csv,
substitution_scores.csv, training_overlap.csv, rho_without_training_overlap.csv, gates.json, result.json. The generator fails when a claim the prose
makes no longer holds (an assertion below), so the text cannot drift from the files.
"""
from __future__ import annotations
import csv
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import importlib.util as _ilu  # the paper's helper module is loaded by path, not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
PROJECT, RESULTS, TABLES, write_table, esc, T, f, signed = (_common.PROJECT, _common.RESULTS, _common.TABLES, _common.write_table, _common.esc,
                                                         _common.T, _common.f, _common.signed)

R14 = RESULTS / "14-structtokenbench-sensitivity"
R04 = RESULTS / "04-single-chain-hinge-benchmark"
SPLITS = (("fold_switching", "fold switching"), ("apo_holo", "apo--holo"))
FS, AH = "fold_switching", "apo_holo"
ENS = ("E-latent", "E-L0", "E-RVQ2", "E-RVQ3")
RERUNS = ("AminoAseed-discrete", "ESM3-discrete", "AminoAseed-continuous", "ESM3-continuous")


def csv_rows(name):
    with open(R14 / name, newline="") as fh:
        return list(csv.DictReader(fh))


def span(values, nd=3):
    lo, hi = f(min(values), nd), f(max(values), nd)
    return lo if lo == hi else f"{lo}--{hi}"


def pub3(x):
    """A published value (given to four decimals, i.e. percent to two) at three decimals, half up: 0.5405 -> 0.541, not the 0.540 a binary float gives."""
    from decimal import Decimal, ROUND_HALF_UP
    return str(Decimal(f"{float(x):.4f}").quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))


def floor3(x):
    return f"{math.floor(float(x) * 1000) / 1000:.3f}"


def p_cell(p):
    p = float(p)
    return r"$\le 10^{-4}$" if p <= 1.0001e-4 else f(p, 4)


def main() -> None:
    rho = {(r["row"], r["split"]): r for r in csv_rows("rho_table.csv")}
    paired = csv_rows("paired_table.csv")
    published_rows = csv_rows("published_table.csv")
    pub = {(r["tokenizer"], r["split"]): float(r["published_rho"]) for r in published_rows}
    partial_pairs = csv_rows("partial_paired_table.csv")
    by_summary = {(r["row"], r["split"], r["length_summary"]): r for r in csv_rows("partial_by_length_summary.csv")}
    sub = {r["set"]: r for r in csv_rows("substitution_scores.csv")}
    overlap = {r["split"]: r for r in csv_rows("training_overlap.csv")}
    without = {(r["row"], r["split"]): r for r in csv_rows("rho_without_training_overlap.csv")}
    gates = json.loads((R14 / "gates.json").read_text())
    result = json.loads((R14 / "result.json").read_text())
    n = result["n_pairs"]
    R = lambda row, s: float(rho[row, s]["rho"])  # noqa: E731

    # ---- the claims the prose makes, held against the files -----------------------------------------------------------------------
    assert gates["all_pass"] and gates["on_published_scale"]
    headline = [r for r in paired if r["headline"] == "True"]
    assert len(headline) == 16 and all(float(r["delta"]) < 0 and r["interval_excludes_zero"] == "True" and r["holm_rejects"] == "True" for r in headline)
    matched = lambda a: [b for b in RERUNS if b.endswith("discrete") == (a == "E-L0")]  # noqa: E731
    cen = [x for x in paired if any(x["split"] == s and x["a"] == a + "+S1" and x["b"] == b + "+S1" for s, _ in SPLITS for a in ENS for b in matched(a))]
    assert len(cen) == 16 and all(float(x["delta"]) < 0 for x in cen)
    cen_sig = sum(x["interval_excludes_zero"] == "True" for x in cen)
    raw = {s: [R(e, s) for e in ENS] for s, _ in SPLITS}
    centred = {s: [R(e + "+S1", s) for e in ENS] for s, _ in SPLITS}
    assert all(min(raw[s]) < pub["Cheap (CHEAP)", s] + 0.003 for s, _ in SPLITS)
    assert all(float(rho[e, s]["rho_of_score_with_length"]) > 0.99 for e in ENS for s, _ in SPLITS)
    for s, _ in SPLITS:   # "the lowest published value" in the prose
        assert min(v for (t, sp), v in pub.items() if sp == s) == pub["Cheap (CHEAP)", s], s
    rvq_raw = max(abs(R(e, s) - R("E-latent", s)) for e in ("E-RVQ2", "E-RVQ3") for s, _ in SPLITS)
    rvq_cen = max(abs(R(e + "+S1", s) - R("E-latent+S1", s)) for e in ("E-RVQ2", "E-RVQ3") for s, _ in SPLITS)
    raw_sets = ("E-latent", "E-L0", "E-L0-vec", "E-RVQ2", "E-RVQ3")
    assert all(float(sub[k]["share_positive"]) == 1.0 for k in raw_sets)
    assert len({int(float(sub[k]["pairs_sampled"])) for k in raw_sets}) == 1
    shared = {s: int(overlap[s]["pairs_with_an_entry_in_experiment_04_panel"]) for s, _ in SPLITS}
    # the one pair named in the prose: stored in the experiment's own README and in experiment 04's manifest
    readme = (PROJECT / "experiments" / "14-structtokenbench-sensitivity" / "README.md").read_text()
    assert "1GQZ chain A, 2GKE chain A" in readme and "mov-xray-dapf-1gqz-2gke" in readme
    assert any(r["pair_id"] == "mov-xray-dapf-1gqz-2gke" and r["included"] == "yes" for r in csv.DictReader(open(R04 / "pairs_manifest.csv", newline="")))
    g4, first = gates["G4"], gates["G4"]["first_run_as_frozen"]
    assert g4["pass"] and not first["pass"]

    # ---- macros --------------------------------------------------------------------------------------------------------------------------
    M: dict[str, str] = {}

    def put(name, value):
        assert name.isalpha(), name
        M[name] = str(value)

    for key, tag in (("fold_switching", "FS"), ("apo_holo", "AH")):
        put("stbN" + tag, n[key])
        put("stbAmino" + tag, f(R("AminoAseed-discrete", key)))
        put("stbEsm" + tag, f(R("ESM3-discrete", key)))
        put("stbAminoPub" + tag, f(pub["AminoAseed", key]))
        put("stbEsmPub" + tag, f(pub["ESM3", key]))
        put("stbCheap" + tag, f(pub["Cheap (CHEAP)", key]))
        put("stbLength" + tag, f(R("S2-length", key)))
        put("stbRaw" + tag, span(raw[key]))
        put("stbCentred" + tag, span(centred[key]))
        put("stbRawShort" + tag, span(raw[key], 2))
        put("stbLengthShort" + tag, f(R("S2-length", key), 2))
        put("stbCentredShort" + tag, span(centred[key], 2))
        put("stbLatent" + tag, f(R("E-latent", key)))
        put("stbLatentCentred" + tag, f(R("E-latent+S1", key)))
        put("stbToken" + tag, f(R("E-L0", key)))
        put("stbTokenCentred" + tag, f(R("E-L0+S1", key)))
    put("stbReproduction", f(max(abs(v["difference"]) for v in result["reproduction_of_published_table_3"].values()), 4))
    put("stbSampled", f"{int(float(sub['E-latent']['pairs_sampled'])):,}".replace(",", "{,}"))
    put("stbCosMean", f"{round(float(sub['E-latent']['mean'])):d}")
    put("stbCosSd", f"{round(float(sub['E-latent']['std'])):d}")
    put("stbLengthCorr", floor3(min(float(rho[e, s]["rho_of_score_with_length"]) for e in ENS for s, _ in SPLITS)))
    put("stbContrasts", len(headline))
    put("stbCentredContrasts", len(cen))
    put("stbCentredSignificant", cen_sig)
    put("stbOverlapFS", overlap[FS]["pairs_with_a_chain_in_training_caches"])
    put("stbOverlapAH", overlap[AH]["pairs_with_a_chain_in_training_caches"])
    put("stbOverlapBoth", overlap[AH]["pairs_with_both_chains_in_training_caches"])
    put("stbSharedFourAH", shared[AH])
    put("stbSharedFourFS", shared[FS])
    put("stbGfourDiffer", f"{first['pairs_that_differ']:,}".replace(",", "{,}"))
    put("stbGfourOf", f"{first['pairs_compared']:,}".replace(",", "{,}"))
    mant, exp = f"{first['max_relative_difference']:.1e}".split("e")
    put("stbGfourRel", rf"${mant}\times 10^{{{int(exp)}}}$")
    put("stbPartialLatentSum", signed(float(by_summary["E-latent", FS, "sum"]["partial_rho"]), 2))
    put("stbPartialLatentMin", signed(float(by_summary["E-latent", FS, "min"]["partial_rho"]), 2))
    put("stbAHCorr", f(float(rho["E-latent", AH]["rho_of_score_with_length"]), 4))
    put("stbAHRoot", f(math.sqrt(1 - float(rho["E-latent", AH]["rho_of_score_with_length"]) ** 2), 3))
    ah_part = [float(by_summary[e, AH, "sum"]["partial_rho"]) for e in ("E-latent", "E-L0")]
    put("stbPartialAHLow", f(min(ah_part), 2))
    put("stbPartialAHHigh", f(max(ah_part), 2))
    pp_cen = [r for r in partial_pairs if r["a"].endswith("+S1")]
    put("stbPartialCentredNot", sum(r["interval_excludes_zero"] != "True" for r in pp_cen))
    put("stbPartialCentredOf", len(pp_cen))
    put("stbResamples", f"{result['bootstrap']['resamples']:,}".replace(",", "{,}"))
    put("stbSpreadRaw", f(max(max(v) - min(v) for v in raw.values()), 4))
    put("stbRvqRaw", f(math.ceil(rvq_raw * 1000) / 1000, 3))        # an upper bound at three places, not a rounded value
    put("stbRvqCentred", f(math.ceil(rvq_cen * 1000) / 1000, 3))
    put("stbWithoutFS", int(without["E-latent", FS]["n_without_training_cache_pairs"]))
    put("stbWithoutAH", int(without["E-latent", AH]["n_without_training_cache_pairs"]))
    raw_w = [r for r in ("E-latent", "E-L0", "E-RVQ3")]
    put("stbWithLengthAH", f(math.ceil(max(abs(float(without[r, AH]["rho_without"]) - float(without["S2-length", AH]["rho_without"])) for r in raw_w) * 1000) / 1000, 3))
    # "moves every row, up on apo-holo and down on fold switching" (the prose of appendix I.1)
    assert all(float(w["rho_without"]) > float(w["rho_all"]) for (r, s), w in without.items() if s == AH)
    assert all(float(w["rho_without"]) < float(w["rho_all"]) for (r, s), w in without.items() if s == FS)
    rerun_rows = ("AminoAseed-discrete", "AminoAseed-continuous", "ESM3-discrete", "ESM3-continuous")
    # numbers the main-text section (4.9) and the abstract quote; each is computed from the stored files and bounded by what the prose says
    len_gap = max(abs(R(e, s) - R("S2-length", s)) for e in ENS for s, _ in SPLITS)
    put("stbLenGap", f(math.ceil(len_gap * 100) / 100, 2))                      # "within 0.03 of chain length alone", an upper bound
    assert len_gap < 0.03
    gain = [R(e + "+S1", s) - R(e, s) for e in ENS for s, _ in SPLITS]
    put("stbCentringGain", span(gain, 2))                                        # "raises it by 0.08 to 0.10"
    assert min(gain) > 0
    esm_pub_gap = max(abs(R(e + "+S1", s) - pub["ESM3", s]) for e in ENS for s, _ in SPLITS)
    put("stbCentredNearEsm", f(math.ceil(esm_pub_gap * 100) / 100, 2))           # "within 0.03 of ESM3's published values"
    deltas = [abs(float(r["delta"])) for r in headline]
    put("stbDeltaRange", span(deltas, 2))                                        # the sixteen contrasts, |delta rho|
    rerun_len = min(float(rho[r, s]["rho_of_score_with_length"]) for r in rerun_rows for s, _ in SPLITS)
    put("stbRerunLengthCorr", f(math.floor(rerun_len * 100) / 100, 2))           # "0.87 or more for the re-runs"
    assert rerun_len > 0.87
    # the scale of the discrete substitution scores of the best re-run (mean and sd), for the sentence on where the scores sit
    put("stbAminoSubMean", f(float(sub["AminoAseed-discrete"]["mean"]), 1))
    put("stbAminoSubSd", f(float(sub["AminoAseed-discrete"]["std"]), 0))
    import re as _re   # the gap penalty is the experiment's own constant (score.py: GAP_PENALTY, biotite's default), not a number typed here
    gap = int(_re.search(r"^GAP_PENALTY = (-?\d+)", (PROJECT / "experiments" / "14-structtokenbench-sensitivity" / "score.py").read_text(), _re.M).group(1))
    assert gap == -10 and "gap penalty of −10" in (R14 / "report.md").read_text()
    put("stbGapPenalty", str(-gap))
    # Ensembits minus chain length alone, paired (a secondary comparison: not among the 16, not Holm-adjusted). Each value carries its own sign.
    vs_len = {(r["split"], r["a"]): r for r in paired if r["b"] == "S2-length"}
    for tag, key in (("FS", FS), ("AH", AH)):
        r = vs_len[key, "E-latent"]
        put("stbLenDelta" + tag, signed(float(r["delta"]), 3))
        put("stbLenLo" + tag, signed(float(r["ci_low"]), 3))
        put("stbLenHi" + tag, signed(float(r["ci_high"]), 3))
        r0 = vs_len[key, "E-L0"]
        put("stbLenTokenDelta" + tag, signed(float(r0["delta"]), 4))
        put("stbLenTokenLo" + tag, signed(float(r0["ci_low"]), 4))
        put("stbLenTokenHi" + tag, signed(float(r0["ci_high"]), 4))
    assert vs_len[FS, "E-latent"]["interval_excludes_zero"] == "True" and vs_len[AH, "E-latent"]["interval_excludes_zero"] == "False"
    assert vs_len[FS, "E-L0"]["interval_excludes_zero"] == "True" and vs_len[AH, "E-L0"]["interval_excludes_zero"] == "False"
    put("stbAHRootToken", f(math.sqrt(1 - float(rho["E-L0", AH]["rho_of_score_with_length"]) ** 2), 3))
    put("stbAHCorrToken", f(float(rho["E-L0", AH]["rho_of_score_with_length"]), 4))
    moves =[max(float(by_summary[r, s, h]["partial_rho"]) for h in ("sum", "min", "max")) - min(float(by_summary[r, s, h]["partial_rho"]) for h in ("sum", "min", "max"))
             for r in rerun_rows for s, _ in SPLITS]
    put("stbRerunMove", f(math.ceil(max(moves) * 100) / 100, 2))
    (TABLES / "stb_numbers.tex").write_text(
        "% written by scripts/gen/gen_f_structtokenbench.py from results/14-structtokenbench-sensitivity/; do not edit\n"
        + "".join(f"\\providecommand{{\\{k}}}{{{v}}}\n" for k, v in M.items()))

    # ---- the compact table of section 4.2 --------------------------------------------------------------------------------------------
    def with_ci(row, s):
        r = rho[row, s]
        return f"{f(float(r['rho']))} [{f(float(r['ci_low']))}, {f(float(r['ci_high']))}]"

    rows = [[r"\textit{published, not re-run (no interval)}", "", ""],
            ["AminoAseed", pub3(pub["AminoAseed", FS]), pub3(pub["AminoAseed", AH])],
            ["ProTokens", pub3(pub["ProTokens", FS]), pub3(pub["ProTokens", AH])],
            ["ESM3", pub3(pub["ESM3", FS]), pub3(pub["ESM3", AH])],
            ["FoldSeek", pub3(pub["FoldSeek", FS]), pub3(pub["FoldSeek", AH])],
            ["CHEAP (the lowest published)", pub3(pub["Cheap (CHEAP)", FS]), pub3(pub["Cheap (CHEAP)", AH])],
            [r"\textit{re-run here, the authors' pipeline}", "", ""],
            ["AminoAseed tokens", with_ci("AminoAseed-discrete", FS), with_ci("AminoAseed-discrete", AH)],
            ["ESM3 tokens", with_ci("ESM3-discrete", FS), with_ci("ESM3-discrete", AH)],
            [r"\textit{no representation}", "", ""],
            ["chain lengths alone", with_ci("S2-length", FS), with_ci("S2-length", AH)],
            [r"\textit{Ensembits, the benchmark's raw score (one frame per chain)}", "", ""],
            ["latent $z$ (continuous)", with_ci("E-latent", FS), with_ci("E-latent", AH)],
            ["level-0 token (discrete)", with_ci("E-L0", FS), with_ci("E-L0", AH)],
            [r"\textit{Ensembits, mean-centred (secondary row, not the published metric)}", "", ""],
            ["latent $z$ (continuous)", with_ci("E-latent+S1", FS), with_ci("E-latent+S1", AH)],
            ["level-0 token (discrete)", with_ci("E-L0+S1", FS), with_ci("E-L0+S1", AH)]]
    write_table(
        "stb_main",
        f"StructTokenBench's sensitivity metric: the Spearman $\\rho$ of an alignment score of two chains' per-residue representations against their "
        f"TM-score, on {n[FS]} fold-switching and {n[AH]} apo--holo pairs (chance: $\\rho = 0$). Brackets are 95\\,\\% bootstrap intervals over pairs "
        f"({result['bootstrap']['resamples']:,} resamples, the same draws for every row of a split); published values come without intervals. RVQ depths 2 and 3 "
        f"(not shown) differ from the latent by less than {math.ceil(rvq_raw * 1000) / 1000:.3f} raw and {math.ceil(rvq_cen * 1000) / 1000:.3f} centred. "
        f"The centred rows subtract one global mean of the vectors.",
        "stb-main", ["", "fold switching", "apo--holo"], rows, colspec="lrr", size="scriptsize", placement="!htbp",
        note="Sources: \\texttt{results/14-structtokenbench-sensitivity/rho\\_table.csv} and \\texttt{published\\_table.csv} (the benchmark's Table 3, and its Table 12 for CHEAP).")

    # ---- the sixteen contrasts -------------------------------------------------------------------------------------------------------
    name = {"E-latent": "latent", "E-L0": "level-0 token", "E-RVQ2": "RVQ depth 2", "E-RVQ3": "RVQ depth 3",
            "AminoAseed-discrete": "AminoAseed tokens", "ESM3-discrete": "ESM3 tokens", "AminoAseed-continuous": "AminoAseed continuous",
            "ESM3-continuous": "ESM3 continuous"}
    cells = {(r["split"], r["b"]) for r in headline}
    n_cells = len(cells)
    assert n_cells == 8 and sum(b.endswith("-continuous") for _, b in cells) == 4, cells
    cont_bound = math.ceil(max(max(R(e, s) for e in ("E-latent", "E-RVQ2", "E-RVQ3")) - min(R(e, s) for e in ("E-latent", "E-RVQ2", "E-RVQ3"))
                               for s, _ in SPLITS) * 1000) / 1000
    assert cont_bound <= 0.001
    rows = [[label, name[r["a"]], name[r["b"]], signed(float(r["delta"])), f"[{signed(float(r['ci_low']))}, {signed(float(r['ci_high']))}]",
             p_cell(r["p_bootstrap"]), "yes" if r["holm_rejects"] == "True" else "no"]
            for s, label in SPLITS for r in headline if r["split"] == s]
    write_table(
        "stb_contrasts",
        "The sixteen protocol-matched contrasts on StructTokenBench (Ensembits' raw score minus the re-run row; discrete level-0 against tokens, "
        "continuous against continuous). Paired bootstrap, 95\\,\\% interval; $p$ is two-sided with a floor of $10^{-4}$ (10{,}000 resamples); Holm is over these "
        f"sixteen. All are negative and all survive. They are {({8: 'eight'}[n_cells])} distinct comparisons (two splits, two reference models, discrete or continuous "
        f"protocol); each continuous one is repeated for three Ensembits rows (latent, RVQ depths 2 and 3) whose $\\rho$ differ by less than {cont_bound:.3f}, "
        "so the sixteen are not sixteen independent results.",
        "stb-contrasts", ["split", "Ensembits", "re-run", r"$\Delta\rho$", "95\\,\\% interval", "$p$", "Holm"],
        rows, colspec="llllrrl", size="scriptsize", long=True,
        note="Source: \\texttt{results/14-structtokenbench-sensitivity/paired\\_table.csv}.")

    # ---- partial correlation given length ----------------------------------------------------------------------------------------------
    labels = {"E-latent": "Ensembits latent", "E-L0": "Ensembits level-0 token", "E-latent+S1": "Ensembits latent, centred",
              "AminoAseed-discrete": "AminoAseed tokens", "AminoAseed-continuous": "AminoAseed continuous", "ESM3-discrete": "ESM3 tokens",
              "ESM3-continuous": "ESM3 continuous"}
    rows = []
    for key, text in labels.items():
        cells = [text]
        for s, _ in SPLITS:
            cells.append(f(float(rho[key, s]["rho_of_score_with_length"]), 4))
            cells.append(" / ".join(signed(float(by_summary[key, s, h]["partial_rho"]), 2) for h in ("sum", "min", "max")))
        rows.append(cells)
    write_table(
        "stb_partial",
        "Post hoc: the partial rank correlation of the alignment score with TM-score given the pair's length, for three summaries of the length "
        "(sum / shorter chain / longer chain), and $r$, the correlation of the score with the summed length. Ensembits' raw rows are length "
        "to within a rounding of $r$, so dividing by $\\sqrt{1 - r^2}$ amplifies tiny differences; read these as fragile.",
        "stb-partial", ["row", r"$r$ (fold sw.)", r"partial $\rho$ (fold sw.)", r"$r$ (apo--holo)", r"partial $\rho$ (apo--holo)"],
        rows, colspec="lrrrr", size="scriptsize",
        note="Source: \\texttt{results/14-structtokenbench-sensitivity/partial\\_by\\_length\\_summary.csv}, \\texttt{rho\\_table.csv}.")

    # ---- training-cache overlap ---------------------------------------------------------------------------------------------------------
    rows = []
    for key in ("E-latent", "E-L0", "E-latent+S1", "AminoAseed-discrete", "ESM3-discrete", "S2-length"):
        cells = [labels.get(key, "chain lengths alone")]
        for s, _ in SPLITS:
            w = without[key, s]
            cells.append(f"{f(float(w['rho_all']))} $\\to$ {f(float(w['rho_without']))} [{f(float(w['ci_low']))}, {f(float(w['ci_high']))}]")
        rows.append(cells)
    o1, o2 = overlap[FS], overlap[AH]
    write_table(
        "stb_overlap",
        f"Post hoc: $\\rho$ on all pairs and on the pairs left when those with a chain whose PDB entry is in the BioEmu-CATH or MISATO cache folders "
        f"Ensembits was trained on are removed ({o1['pairs_with_a_chain_in_training_caches']} of {o1['pairs']} fold-switching and "
        f"{o2['pairs_with_a_chain_in_training_caches']} of {o2['pairs']} apo--holo pairs). By entry id only; a homolog is not seen, and the training sets "
        f"of AminoAseed and ESM3 were not checked.",
        "stb-overlap", ["row", f"fold switching, {o1['pairs']} $\\to$ {int(without['E-latent', FS]['n_without_training_cache_pairs'])} pairs",
                        f"apo--holo, {o2['pairs']} $\\to$ {int(without['E-latent', AH]['n_without_training_cache_pairs'])} pairs"],
        rows, colspec="lrr", size="scriptsize",
        note="Sources: \\texttt{results/14-structtokenbench-sensitivity/rho\\_without\\_training\\_overlap.csv}, \\texttt{training\\_overlap.csv}.")


if __name__ == "__main__":
    main()
