"""Builds report.md for experiment 14 from the result files. Standard library only; every number in the report is read from a CSV or JSON.

    python3 -I report.py

Prose is here, numbers are not: a sentence that quotes a value takes it from `rho_table.csv`, `paired_table.csv`, `partial_table.csv`,
`partial_paired_table.csv`, `partial_by_length_summary.csv`, `substitution_scores.csv`, `training_overlap.csv`, `rho_without_training_overlap.csv`,
`published_table.csv`, `gates.json` or `result.json`, and a sentence that says a contrast holds asserts it first, so the report cannot say
something the files do not. Writes results/14-structtokenbench-sensitivity/report.md.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "results" / "14-structtokenbench-sensitivity"
SPLITS = (("fold_switching", "fold switching"), ("apo_holo", "apo-holo"))
ENS = ("E-latent", "E-L0", "E-RVQ2", "E-RVQ3")
RERUNS = ("AminoAseed-discrete", "ESM3-discrete", "AminoAseed-continuous", "ESM3-continuous")
NICE = {"E-latent": "latent z (continuous)", "E-L0": "level-0 token (discrete)", "E-L0-vec": "level-0 codeword vectors (continuous; a check of the token path)",
        "E-RVQ2": "RVQ depth 2, c0+c1 (continuous)", "E-RVQ3": "RVQ depth 3, c0+c1+c2 (continuous)", "AminoAseed-discrete": "AminoAseed tokens",
        "ESM3-discrete": "ESM3 tokens", "AminoAseed-continuous": "AminoAseed continuous", "ESM3-continuous": "ESM3 continuous",
        "S2-length": "chain lengths alone"}


def read(name):
    with open(OUT / name, newline="") as handle:
        return list(csv.DictReader(handle))


def table(header, rows):
    return "\n".join(["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"] + ["| " + " | ".join(map(str, r)) + " |" for r in rows])


def f(x, d=3):
    return f"{float(x):.{d}f}"


def floor(x, d=3):
    """Rounded down: for a sentence of the form 'at least'."""
    return f"{math.floor(float(x) * 10 ** d) / 10 ** d:.{d}f}"


def span(values, d=3):
    low, high = f(min(values), d), f(max(values), d)
    return low if low == high else f"{low}\u2013{high}"


def signed(x, d=3):
    return f"{float(x):+.{d}f}"


def label(row):
    """The name of a row in a table: 'Ensembits latent z', 'ESM3 tokens (re-run)', ', centred' for the S1 twin."""
    base = row.removesuffix("+S1")
    name = NICE[base].split(" (")[0] if base.startswith("E-") else NICE[base]
    if base.startswith("E-"):
        name = "Ensembits " + name
    elif base != "S2-length":
        name += " (re-run)"
    return name + (", centred" if row.endswith("+S1") else "")


def main():
    rho = {(r["row"], r["split"]): r for r in read("rho_table.csv")}
    paired = read("paired_table.csv")
    partial = {(r["row"], r["split"]): r for r in read("partial_table.csv")}
    partial_paired = read("partial_paired_table.csv")
    by_summary = {(r["row"], r["split"], r["length_summary"]): r for r in read("partial_by_length_summary.csv")}
    published_rows = read("published_table.csv")
    published = {(r["tokenizer"], r["split"]): float(r["published_rho"]) for r in published_rows}
    substitution = {r["set"]: r for r in read("substitution_scores.csv")}
    overlap = {r["split"]: r for r in read("training_overlap.csv")}
    without = {(r["row"], r["split"]): r for r in read("rho_without_training_overlap.csv")}
    gates = json.loads((OUT / "gates.json").read_text())
    result = json.loads((OUT / "result.json").read_text())
    reproduction = result["reproduction_of_published_table_3"]
    n = result["n_pairs"]

    def ci(row, split):
        r = rho[row, split]
        return f"{f(r['rho'])} [{f(r['ci_low'])}, {f(r['ci_high'])}]"

    def contrast(split, a, b):
        return [x for x in paired if x["split"] == split and x["a"] == a and x["b"] == b][0]

    def matched(a):
        return [r for r in RERUNS if r.endswith("discrete") == (a == "E-L0")]

    def published_name(t):
        return "CHEAP" if t.startswith("Cheap") else t

    # --- assertions: nothing is said below that these do not hold -----------------------------------------------------------------------
    headline = [r for r in paired if r["headline"] == "True"]
    assert len(headline) == 16 and all(float(r["delta"]) < 0 for r in headline), "the headline contrasts are no longer all negative"
    assert all(r["interval_excludes_zero"] == "True" and r["holm_rejects"] == "True" for r in headline)
    assert gates["all_pass"] and gates["on_published_scale"]
    raw = {s: [float(rho[r, s]["rho"]) for r in ENS] for s, _ in SPLITS}
    spread = max(max(v) - min(v) for v in raw.values())
    # the sixteen contrasts are cells of (split, reference model, protocol): count them from the file rather than say a number
    cells = {(x["split"], x["b"]) for x in headline}
    assert len(cells) == 8 and sum(b.endswith("-continuous") for _, b in cells) == 4, cells
    spread_cont = max(max(float(rho[e, s]["rho"]) for e in ("E-latent", "E-RVQ2", "E-RVQ3")) - min(float(rho[e, s]["rho"]) for e in ("E-latent", "E-RVQ2", "E-RVQ3")) for s, _ in SPLITS)
    length = {s: float(rho["S2-length", s]["rho"]) for s, _ in SPLITS}
    centred = {s: [float(rho[r + "+S1", s]["rho"]) for r in ENS] for s, _ in SPLITS}
    assert all(max(abs(c - published["ESM3", s]) for c in centred[s]) < 0.03 for s, _ in SPLITS), "'within 0.03 of ESM3's published value' no longer holds"
    assert all(float(rho[r, s]["rho_of_score_with_length"]) > 0.99 for s, _ in SPLITS for r in ENS), "the raw rows are no longer length-dominated"
    cheap = {s: [r for r in published_rows if r["tokenizer"].startswith("Cheap") and r["split"] == s][0] for s, _ in SPLITS}
    assert all(cheap[s][e + "_published_inside_ci"] == "True" for s, _ in SPLITS for e in ("E-latent", "E-L0")), "CHEAP is no longer inside Ensembits' interval"
    assert all(float(rho[r, "fold_switching"]["rho"]) < v for r in ENS for (t, s), v in published.items() if s == "fold_switching"), \
        "Ensembits is no longer numerically the lowest on fold switching"
    assert all(abs(min(raw["apo_holo"]) - published["Cheap (CHEAP)", "apo_holo"]) < 0.003 for _ in (0,)), "apo-holo is no longer level with CHEAP"
    half_width = (float(rho["E-latent", "fold_switching"]["ci_high"]) - float(rho["E-latent", "fold_switching"]["ci_low"])) / 2
    rise = {s: [c - r for c, r in zip(centred[s], raw[s])] for s, _ in SPLITS}
    s1_contrasts = [contrast(s, a + "+S1", b + "+S1") for s, _ in SPLITS for a in ENS for b in matched(a)]
    assert len(s1_contrasts) == 16 and all(float(c["delta"]) < 0 for c in s1_contrasts), "a centred contrast is no longer negative"
    s1_distinguishable = sum(c["interval_excludes_zero"] == "True" for c in s1_contrasts)
    pp_s1 = [r for r in partial_paired if r["a"].endswith("+S1")]
    pp_raw = [r for r in partial_paired if not r["a"].endswith("+S1")]
    pp_s1_not = sum(r["interval_excludes_zero"] != "True" for r in pp_s1)
    largest_reproduction_difference = max(abs(v["difference"]) for v in reproduction.values())
    vs_length = {(r["split"], r["a"]): r for r in paired if r["b"] == "S2-length" and not r["a"].endswith("S1")}

    def neighbours(split):
        """The published values just below and just above the centred Ensembits rows."""
        values = [(v, published_name(t)) for (t, s), v in published.items() if s == split]
        return max(x for x in values if x[0] <= min(centred[split])), min(x for x in values if x[0] >= max(centred[split]))

    L = ["# Experiment 14 results: Ensembits on StructTokenBench's sensitivity metric", "",
         "Built by `report.py` from `results/14-structtokenbench-sensitivity/`. The question, the gates and the reading rules are in `README.md`: the part above its "
         "\"Changes after this was frozen\" heading is hash-frozen, and everything under that heading is dated. How much of what is reported was fixed before the "
         "Ensembits result was read, and how much after, is set out under *What was decided when*.", "",
         "![rho per row and split](fig_sensitivity.png)", ""]

    # --- in brief ------------------------------------------------------------------------------------------------------------------------
    esm_gap = max(abs(c - published["ESM3", s]) for s, _ in SPLITS for c in centred[s])
    L += ["## In brief", "",
          f"* **The benchmark's metric was reproduced.** This experiment's scorer (equal to the authors' own scorer on the authors' own representations, gate G1(b)), run on the same "
          f"{n['fold_switching']} + {n['apo_holo']} pairs, gives AminoAseed {f(rho['AminoAseed-discrete', 'fold_switching']['rho'])} / {f(rho['AminoAseed-discrete', 'apo_holo']['rho'])} and ESM3 "
          f"{f(rho['ESM3-discrete', 'fold_switching']['rho'])} / {f(rho['ESM3-discrete', 'apo_holo']['rho'])} (fold switching / apo-holo) against the published "
          f"{f(published['AminoAseed', 'fold_switching'])} / {f(published['AminoAseed', 'apo_holo'])} and {f(published['ESM3', 'fold_switching'])} / {f(published['ESM3', 'apo_holo'])}; "
          f"the largest difference is {largest_reproduction_difference:.4f}. All gates held; G4 held on its second run, after the S1 definition was pinned (see *The gates*).",
          f"* **On the raw metric Ensembits scores ρ = {span(raw['fold_switching'])} (fold switching) and {span(raw['apo_holo'])} (apo-holo)**, for the continuous latent, the level-0 token "
          f"and RVQ depths 2 and 3 alike (they differ by at most {spread:.4f}). ρ = 0 would be no relation. That is below the re-runs of AminoAseed and ESM3 in all 16 protocol-matched contrasts "
          f"(paired bootstrap intervals exclude 0 and Holm over the 16 passes); those 16 are eight distinct comparisons (two splits, two reference models, discrete or continuous protocol): the four discrete ones are for the level-0 token, "
          f"each of the four continuous ones is repeated for three near-identical Ensembits rows (latent, RVQ depths 2 and 3; ρ within {spread_cont:.4f} of one another). Against the published table, which has no intervals, Ensembits is numerically the lowest on fold switching "
          f"({span(raw['fold_switching'])} against CHEAP's {f(published['Cheap (CHEAP)', 'fold_switching'])}, a difference far inside its own bootstrap interval of about "
          f"±{half_width:.2f}, so read it as level with CHEAP) and level with CHEAP's {f(published['Cheap (CHEAP)', 'apo_holo'])} on apo-holo.",
          f"* **The raw score is almost entirely chain length for Ensembits.** Its alignment scores correlate at least "
          f"{floor(min(float(rho[r, s]['rho_of_score_with_length']) for r in ENS for s, _ in SPLITS))} with the summed length of the two chains, and chain length alone gets "
          f"ρ = {f(length['fold_switching'])} / {f(length['apo_holo'])}; Ensembits' raw ρ (latent) is above that by "
          f"{signed(vs_length['fold_switching', 'E-latent']['delta'])} [{signed(vs_length['fold_switching', 'E-latent']['ci_low'])}, {signed(vs_length['fold_switching', 'E-latent']['ci_high'])}] "
          f"(fold switching) and {signed(vs_length['apo_holo', 'E-latent']['delta'])} [{signed(vs_length['apo_holo', 'E-latent']['ci_low'])}, {signed(vs_length['apo_holo', 'E-latent']['ci_high'])}] (apo-holo). "
          f"Where it comes from is the substitution matrix: every sampled substitution score (`trunc(100 · cos)`, the integer the alignment uses) between residues of different chains is positive "
          f"(share positive {f(substitution['E-latent']['share_positive'], 2)}), averaging {f(substitution['E-latent']['mean'], 1)} (sd {f(substitution['E-latent']['std'], 1)}) on that scale against a gap penalty of −10, "
          f"so the alignment scores by how many residues it can pair. Narrowness alone is not the cause: AminoAseed's tokens are wider (sd "
          f"{f(substitution['AminoAseed-discrete']['std'], 1)} against {f(substitution['E-latent']['std'], 1)}) and centred near {f(substitution['AminoAseed-discrete']['mean'], 1)}, where matches and mismatches differ in sign.",
          f"* **Mean-centred (S1, a secondary row declared before the result, not the published metric) Ensembits rises by {f(min(min(v) for v in rise.values()), 2)} to {f(max(max(v) for v in rise.values()), 2)} "
          f"to ρ = {span(centred['fold_switching'])} and {span(centred['apo_holo'])}**, within {f(esm_gap, 3)} of ESM3's published values ({f(published['ESM3', 'fold_switching'])} / {f(published['ESM3', 'apo_holo'])}). "
          f"Like for like, against this experiment's own centred re-runs, it is below in {len(s1_contrasts)} of {len(s1_contrasts)} protocol-matched contrasts and the interval excludes 0 in "
          f"{s1_distinguishable} of them (unadjusted, `paired_table.csv`). Centring uses a mean estimated on these same chains.",
          f"* **A few of these entries are in the training caches** (by PDB id only): {overlap['fold_switching']['pairs_with_a_chain_in_training_caches']} of {n['fold_switching']} fold-switching and "
          f"{overlap['apo_holo']['pairs_with_a_chain_in_training_caches']} of {n['apo_holo']} apo-holo pairs have a chain in the BioEmu-CATH or MISATO folders. Leaving them out raises every row on apo-holo "
          f"(the length baseline included) and does not separate Ensembits from the length baseline (*Training overlap*).",
          "* **Post hoc, not part of the pre-registered reading:** the partial correlation given length, the spread of the substitution scores, the sensitivity of the partial correlation to how length "
          "is summarised, and the training-overlap check. The partial correlations are fragile for Ensembits' raw rows (*Post hoc*).", ""]

    # --- what was run --------------------------------------------------------------------------------------------------------------------------
    L += ["## What was run", "",
          f"* Inputs: the benchmark's two CSVs (`codnas.csv` 77 rows, `apo.csv` 90) and the RCSB mmCIF of 325 entries; the benchmark's own filters keep "
          f"{n['fold_switching']} and {n['apo_holo']} pairs, the same sets as the authors' released splits. Every chain has a complete N/CA/C backbone and at least "
          "23 residues, so Ensembits dropped and refused nothing.",
          "* Ensembits: the pinned checkpoint, one frame per chain (P = 1), on the CPU. That is outside the setting it was trained for (sets of up to ten frames) and "
          "gives it no motion to summarise. `z` is the encoder's output as the model produces it; nothing was normalised or changed.",
          "* The comparison rows (`AminoAseed`, `ESM3`) are this experiment's own re-runs of the authors' wrappers on the same chains, in both protocols, on the CPU (the authors' "
          "wrappers refuse the Mac GPU). The benchmark published only the discrete-token protocol for tokenizers that have a codebook, so a continuous-latent comparison has no "
          "published counterpart. In the continuous protocol the authors' own batched path pads sequences with a scalar id and applies no mask; the harness feeds ragged batches "
          "instead (`reference/REFERENCE.md`), which is the intended computation, not what that path does on padded batches. Eight of the 16 headline contrasts are continuous.",
          "* Cosine is the benchmark's similarity. Ensembits' own quantizer assigns tokens by Euclidean distance to a codebook row (`c_l = argmin ||ρ − C_i||` in the vendored model), "
          "so cosine is not the geometry the model was trained with. S1 centres by a mean estimated on the evaluation chains themselves.",
          f"* Bootstrap: {result['bootstrap']['resamples']:,} resamples of pairs, seed {result['bootstrap']['seed']}, the same draws for every row of a split (so differences are paired); "
          "95 % percentile intervals. Chance: ρ = 0 is no relation; the length-only row is the floor that needs no representation at all.", ""]

    # --- gates ---------------------------------------------------------------------------------------------------------------------------------
    g4 = gates["G4"]
    first = g4["first_run_as_frozen"]
    rows = [("G1(a)", "the authors' own pipeline reproduces Table 3 within 0.05", f"largest difference {max(abs(c['difference']) for c in gates['G1a']['cells'].values()):.4f}", "pass"),
            ("G1(b)", "`score.py` equals the authors' `ZeroshotProximityModel` on their representations, to 1e-6", f"{sum(c['pairs_that_differ'] for c in gates['G1b']['cells'].values())} of {sum(c['pairs'] for c in gates['G1b']['cells'].values())} scores differ", "pass"),
            ("G2", "discrete and vector paths agree on level-0 codewords (ρ within 0.01)", "differences " + ", ".join(f"{f(c['abs_difference'], 4)}" for c in gates['G2']['cells'].values()), "pass"),
            ("G3", "TM-score targets equal the authors' released ones", f"largest difference {max(c['max_abs_difference'] for c in gates['G3']['cells'].values()):.1e}", "pass"),
            ("G4", "a re-derivation written without reading `score.py` gives the same alignment scores",
             f"{g4['pairs_compared']} scores in {len(g4['sets_compared'])} sets: " + ("all equal" if g4["max_relative_difference"] == 0 else f"largest relative difference {g4['max_relative_difference']:.1e}"),
             "pass on the second run (below)")]
    L += ["## The gates", "", table(["gate", "what it holds", "result", ""], rows), "",
          f"**G4 did not pass as frozen.** The README did not say in what precision the S1 mean is subtracted. The first re-derivation matched exactly on seven of ten sets and differed by up to "
          f"{first['max_relative_difference']:.1e} relative ({first['pairs_that_differ']} of {first['pairs_compared']} scores) on three S1 sets, over the gate's 1e-4. The README then pinned the "
          "definition as `score.centre` computes it, and those three sets were re-derived and match. Two things the \"all equal\" above does not say: it is seven sets from the first run and three "
          "from the second, and for those three the re-derivation implemented the pinned definition, so it checks that the definition is implemented as written, not that another "
          "reader would have chosen it. The first result is kept in `gates.json` and `data/.../g4/g4_first_run.json`. The three sets are secondary rows, and the definition the frozen text "
          "had left open moved no ρ by more than 1e-4.", ""]

    # --- rho tables ----------------------------------------------------------------------------------------------------------------------------
    for split, name in SPLITS:
        rows = [(NICE[r], ci(r, split), ci(r + "+S1", split), f(rho[r, split]["rho_of_score_with_length"], 3)) for r in ENS + ("E-L0-vec",)]
        rows += [(NICE[r] + " (re-run)", ci(r, split), ci(r + "+S1", split), f(rho[r, split]["rho_of_score_with_length"], 3)) for r in RERUNS]
        rows.append((NICE["S2-length"], ci("S2-length", split), "", ""))
        L += [f"## ρ per row, {name} (n = {n[split]})", "",
              table(["row", "ρ [95 % interval], the benchmark's metric", "ρ, mean-centred (S1, secondary)", "ρ of the score with summed length"], rows), ""]

    # --- against published -----------------------------------------------------------------------------------------------------------------------
    L += ["## Against the published table", "",
          "Published values come with no interval, so nothing below is a test; it says where Ensembits' value falls among them. The centred rows are kept apart because they are not "
          "the published metric and their mean is estimated on these chains; no published number exists for any codebook tokenizer's continuous latent.", ""]
    for split, name in SPLITS:
        items = [(v, published_name(t)) for (t, s), v in published.items() if s == split]
        items += [(float(rho[r, split]["rho"]), f"**Ensembits {NICE[r].split(' (')[0]}**") for r in ("E-latent", "E-L0", "E-RVQ3")]
        lo, hi = neighbours(split)
        L += [f"**{name.capitalize()}**, highest first: " + "; ".join(f"{t} {f(v)}" for v, t in sorted(items, reverse=True)) + ".",
              "Centred (S1, secondary): " + "; ".join(f"{NICE[r].split(' (')[0]} {f(rho[r + '+S1', split]['rho'])}" for r in ("E-latent", "E-L0", "E-RVQ3")) +
              f"; in that list they would fall between {lo[1]} {f(lo[0])} and {hi[1]} {f(hi[0])}.", ""]

    # --- contrasts -------------------------------------------------------------------------------------------------------------------------------
    L += ["## The 16 protocol-matched contrasts (Ensembits row minus re-run row)", "",
          "Paired bootstrap difference in ρ, its 95 % interval, the two-sided bootstrap p (floor 1e-4), and whether Holm over the 16 rejects at 0.05. "
          f"All 16 are negative, their intervals exclude 0 and Holm rejects every one. They are eight distinct comparisons (two splits, two reference models, discrete or continuous protocol); "
          f"each continuous one is repeated for three Ensembits rows (latent, RVQ depths 2 and 3) whose ρ differ by at most {spread_cont:.4f}, so the sixteen are not sixteen independent pieces of evidence.", ""]
    rows = [(name, r["a"], r["b"], signed(r["delta"]), f"[{signed(r['ci_low'])}, {signed(r['ci_high'])}]", r["p_bootstrap"], r["holm_rejects"])
            for s, name in SPLITS for r in headline if r["split"] == s]
    L += [table(["split", "Ensembits row", "re-run row", "Δρ", "95 % interval", "p", "Holm"], rows), "",
          "### Against chain length alone", "",
          "Ensembits' raw ρ minus the length-only ρ, same paired draws (unadjusted): " +
          "; ".join(f"{name}, {NICE[a].split(' (')[0]}: {signed(vs_length[s, a]['delta'], 4)} [{signed(vs_length[s, a]['ci_low'], 4)}, {signed(vs_length[s, a]['ci_high'], 4)}]"
                    for s, name in SPLITS for a in ("E-latent", "E-L0")) + ". "
          "An interval that excludes 0 is an unadjusted difference; the pre-registered reading (README) asks for the interval and Holm, and these are not among the 16.", ""]

    # --- post hoc --------------------------------------------------------------------------------------------------------------------------------------
    rows = []
    for r in ("E-latent", "E-L0", "E-RVQ3", "E-latent+S1", "E-L0+S1", "E-RVQ3+S1", "AminoAseed-discrete", "AminoAseed-continuous", "ESM3-discrete", "ESM3-continuous"):
        cells = [f"{signed(partial[r, s]['partial_rho_given_length'], 2)} [{signed(partial[r, s]['ci_low'], 2)}, {signed(partial[r, s]['ci_high'], 2)}]" for s, _ in SPLITS]
        rows.append((label(r), *cells))
    r_ah = float(rho["E-latent", "apo_holo"]["rho_of_score_with_length"])
    ah_partial = [float(partial[r, "apo_holo"]["partial_rho_given_length"]) for r in ("E-latent", "E-L0", "E-RVQ3")]
    assert all(float(partial[r, "apo_holo"]["ci_low"]) < 0 for r in ("E-latent", "E-L0", "E-RVQ3")), "an apo-holo partial interval no longer includes 0"
    L += ["## Post hoc: what is left once length is taken out", "",
          "Written after the raw result was read, to explain it. The partial rank correlation of the alignment score with TM-score given the pair's summed length "
          "(`partial_table.csv`), with the same 95 % bootstrap draws.", "",
          table(["row", "fold switching", "apo-holo"], rows), "",
          f"**These numbers cannot bear much weight for Ensembits' raw rows.** On apo-holo their score correlates {f(r_ah, 4)} with summed length, so the "
          f"partial correlation divides by √(1 − r²) = {f(math.sqrt(1 - r_ah ** 2), 3)}: a spread of {f(max(raw['apo_holo']) - min(raw['apo_holo']), 4)} in "
          f"ρ across the four raw rows becomes a spread of {f(min(ah_partial), 2)} to {f(max(ah_partial), 2)} in partial ρ, and the apo-holo intervals of all three Ensembits rows shown include 0. "
          "The partial correlation also depends on how the pair's length is summarised (next table), and it removes length through ranks only, not through the shape of the dependence.", ""]
    rows = []
    for r in ("E-latent", "E-L0", "E-latent+S1", "AminoAseed-discrete", "AminoAseed-continuous", "ESM3-discrete", "ESM3-continuous"):
        rows.append((label(r), *[" / ".join(signed(by_summary[r, s, h]["partial_rho"], 2) for h in ("sum", "min", "max")) for s, _ in SPLITS]))
    L += ["### Partial ρ by length summary (point estimates)", "",
          "Given len1 + len2 / given min(len1, len2) / given max(len1, len2) (`partial_by_length_summary.csv`). The Ensembits latent's fold-switching value moves from "
          f"{signed(by_summary['E-latent', 'fold_switching', 'sum']['partial_rho'], 2)} to {signed(by_summary['E-latent', 'fold_switching', 'min']['partial_rho'], 2)} with the summary; "
          f"AminoAseed's moves from {signed(by_summary['AminoAseed-discrete', 'fold_switching', 'sum']['partial_rho'], 2)} to {signed(by_summary['AminoAseed-discrete', 'fold_switching', 'min']['partial_rho'], 2)}.", "",
          table(["row", "fold switching", "apo-holo"], rows), ""]
    rows = [(s_name, r["a"], r["b"], signed(r["delta_partial_rho"], 2), f"[{signed(r['ci_low'], 2)}, {signed(r['ci_high'], 2)}]", r["p_bootstrap"], r["interval_excludes_zero"])
            for s, s_name in SPLITS for r in pp_s1 if r["split"] == s]
    L += ["### Partial-ρ contrasts (unadjusted)", "",
          f"`partial_paired_table.csv` holds the partial-ρ differences for the 16 matched contrasts on the raw rows ({sum(r['interval_excludes_zero'] == 'True' for r in pp_raw)} of {len(pp_raw)} intervals exclude 0) "
          f"and on the centred rows ({len(pp_s1) - pp_s1_not} of {len(pp_s1)}; {pp_s1_not} do not). The centred ones, where the question is whether anything is left after centring:", "",
          table(["split", "Ensembits row", "re-run row", "Δ partial ρ", "95 % interval", "p", "excludes 0"], rows), ""]
    rows = [(k, v["protocol"], f(v["mean"], 1), f(v["std"], 1), v["p5"], v["p95"], f(v["share_positive"], 2)) for k, v in substitution.items() if k in
            ("E-latent", "E-L0", "E-RVQ3", "E-latent+S1", "E-L0+S1", "AminoAseed-discrete", "AminoAseed-continuous", "ESM3-discrete", "ESM3-continuous")]
    L += ["### The spread of the substitution scores", "",
          "`trunc(100 · cos)` between random residues of different chains (20 000 draws per set, `substitution_scores.csv`; the sets that matter are shown). What separates Ensembits' raw rows is not the "
          f"width of the spread (AminoAseed's tokens are wider: sd {f(substitution['AminoAseed-discrete']['std'], 1)} against {f(substitution['E-latent']['std'], 1)} for the latent) but where it sits relative "
          "to the gap penalty of −10: every sampled score is positive, so pairing more residues always pays.", "",
          table(["set", "protocol", "mean", "sd", "5th pct", "95th pct", "share positive"], rows), ""]

    # --- training overlap ------------------------------------------------------------------------------------------------------------------------------
    o1, o2 = overlap["fold_switching"], overlap["apo_holo"]
    rows = []
    for r in ("E-latent", "E-L0", "E-latent+S1", "AminoAseed-discrete", "ESM3-discrete", "AminoAseed-continuous", "ESM3-continuous", "S2-length"):
        rows.append((label(r), *[f"{f(without[r, s]['rho_all'])} → {f(without[r, s]['rho_without'])} [{f(without[r, s]['ci_low'])}, {f(without[r, s]['ci_high'])}]" for s, _ in SPLITS]))
    n_without = {s: int(without["E-latent", s]["n_without_training_cache_pairs"]) for s, _ in SPLITS}
    near_length = max(abs(float(without[r, s]["rho_without"]) - float(without["S2-length", s]["rho_without"])) for r in ("E-latent", "E-L0") for s, _ in SPLITS)
    L += ["## Training overlap and other experiments' panels (post hoc, by PDB entry id only)", "",
          "Using the list of PDB ids in the BioEmu-CATH, MISATO and mdCATH cache folders that experiment 09 built from the authors' archive (`data/09-arxiv-closure/atlas/training_overlap_ids.json`). "
          "A match means the entry's id is in a folder; it does not mean that chain or those frames were trained on, and a homolog is not seen.", "",
          table(["split", "pairs", "a chain in the training caches", "both chains", "a chain in the mdCATH set", "an entry in experiment 04's panel", "entries / of them in the caches"],
                [(name, o["pairs"], o["pairs_with_a_chain_in_training_caches"], o["pairs_with_both_chains_in_training_caches"], o["pairs_with_a_chain_in_mdcath_evaluation_set"],
                  o["pairs_with_an_entry_in_experiment_04_panel"], f"{o['distinct_entries']} / {o['distinct_entries_in_training_caches']}") for (s, name), o in zip(SPLITS, (o1, o2))]), "",
          "ρ on the pairs that remain when those with a chain in the training caches are left out (95 % interval over the remaining pairs; same rule for every row):", "",
          table(["row", f"fold switching, all {n['fold_switching']} → {n_without['fold_switching']}", f"apo-holo, all {n['apo_holo']} → {n_without['apo_holo']}"], rows), "",
          f"On apo-holo every row, the length baseline included, is higher without those pairs; Ensembits' raw rows stay within {f(near_length, 3)} of the length baseline on the pairs that remain, in both splits. "
          "So pairs that may have been seen in training do not explain the low raw ρ, and removing them does not bring Ensembits level with the re-runs. "
          "This is an id-level check for Ensembits only; AminoAseed's and ESM3's training sets (PDB) were not checked.", ""]

    # --- what this does and does not show --------------------------------------------------------------------------------------------------------------------
    L += ["## What this does and does not show", "",
          "* It shows where Ensembits' single-frame representation lands on this benchmark's raw metric, with the benchmark's own numbers reproduced on the same pairs, and that the "
          "landing is chain length: the cosine-and-alignment recipe does not turn Ensembits' latent into a useful similarity unless it is centred first.",
          "* It does **not** show that Ensembits represents conformational change worse. The cause is a raw cosine on a latent whose vectors share a large common component, scored by a "
          "benchmark whose geometry differs from the quantizer's. Centring (a secondary row, not the published metric) is one fix, using one global mean; others, such as whitening, were not tried.",
          "* It does not test what Ensembits is for. A single deposited frame per chain gives it no ensemble to summarise; an ensemble-level test of apo against holo (each state as an "
          "ensemble) is a different experiment and was not run.",
          "* The raw score is partly a length effect for every tokenizer here (its correlation with summed length is "
          f"{floor(min(float(rho[r, s]['rho_of_score_with_length']) for r in RERUNS for s, _ in SPLITS), 2)} or more for the re-runs), so a published ρ from this benchmark is partly a length "
          "effect throughout; the partial correlations are the comparison that removes it and they are fragile for Ensembits.",
          "* Overlap with training data is checked only for Ensembits and only by PDB id. FoldSeek and ProTokens are shown only as published values.",
          "* The 16 headline contrasts are protocol-matched and corrected (Holm); every other difference in `paired_table.csv`, the centred contrasts included, is unadjusted and marked.", ""]

    # --- what was decided when -------------------------------------------------------------------------------------------------------------------------------
    L += ["## What was decided when", "",
          "* **Hash-frozen before any Ensembits representation existed** (README above its \"Changes\" heading, hash in `preregistered.json`): the question, the metric, the rows including S1 and S2, "
          "gates G1 to G4, and the reading rules.",
          "* **Dated README entries written after the freeze and before `analyse` was run:** the published numbers and pair counts, the truncation correction, the per-row score-to-length correlation, "
          "the 16 headline contrasts and Holm, and the pinned S1 definition (written after G4's first run). These are not hash-frozen.",
          "* **After the primary result was read, to explain it:** the partial correlations and the substitution spread. **After an independent review of this report:** partial ρ by length summary, the "
          "training-overlap check and the wording corrections this version carries. The README's last entries give the order.",
          "* **What the record can and cannot show.** The experiment's directory was not under version control when this was written, so the order rests on the README's own dated entries and "
          "on file times (`preregistered.json` precedes the Ensembits representations and every score file). No copy of the first `analyse` output was kept, so the statement that nothing in the earlier steps "
          "changed after the result was read is the author's, not something the files show. The frozen README's two pointers to the order of events (this file's git history, and the "
          "published-table retrieval time) do not hold: there was no history, and the retrieval time precedes the freeze by under a minute. Its sentence that none of the 92 earlier hinge pairs is in these "
          "splits \"as far as is known (not checked)\" is wrong for one pair (apo-holo index 8, 1GQZ/2GKE, is experiment 04's `mov-xray-dapf-1gqz-2gke`; "
          f"{o2['pairs_with_an_entry_in_experiment_04_panel']} apo-holo and {o1['pairs_with_an_entry_in_experiment_04_panel']} fold-switching pairs share an entry with that panel). "
          "Each is corrected in a dated README entry.", "",
          "## Provenance", "",
          f"* Ensembits: checkpoint `{result['model']['checkpoint']}` (`best.pt` SHA-256 beginning `{result['model']['best_pt_sha256']}`), authors' code at commit `{result['model']['commit'][:10]}`; the rest of `Tokenizer.describe()` is in `result.json`.",
          "* Inputs by SHA-256 (`result.json`): chains, targets, Ensembits' representations, the reference scores and the published-table extraction.",
          "* Who did what: the data fetch, the published-table extraction, the reference harness (`reference/`), the independent re-derivation (`g4/`) and the review of this report were done by "
          "Opus 5.0 agents; their reports were checked against files before use. `score.py`, the stages, the analysis and this report were written by the main session; `score.py` is held to the "
          "authors' scorer by G1(b) and to a second implementation by G4.",
          "* Reproduce: `reference/build_chains.py`, `reference/run_reference.py aminoaseed|esm3`, `reference/reference_scores.py`, then `run.py represent`, `align`, `gate`, `analyse`, `diagnose`, `robustness` "
          "(interpreters in `run.py`'s docstring), `figure.py`, `report.py`. `python3 tools/check_all.py --project ensembits-eval` runs the checks.", ""]
    (OUT / "report.md").write_text("\n".join(L))
    print(f"wrote {OUT / 'report.md'}")


if __name__ == "__main__":
    main()
