"""Tables of section 4.7 (multiple comparisons and the independent recomputation).

Stored sources, all under results/09-arxiv-closure/:
  holm.result.json             the effects, the raw p-values and the limits of each test
  holm.csv                     the Holm-adjusted p-values over the family of 15 and within each experiment
  audit/comparison_summary.txt the second implementation's own summary, as it left it: field comparisons and the token-by-token check
"""
from __future__ import annotations
import re
import sys
from pathlib import Path

A = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(A))
import importlib.util as _ilu  # the paper's helper module is loaded by path (as experiments/09 does), not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
RESULTS, T, f, signed, write_table, read_csv, read_json = _common.RESULTS, _common.T, _common.f, _common.signed, _common.write_table, _common.read_csv, _common.read_json

R9 = RESULTS / "09-arxiv-closure"
PROTEINS = [("adk", "AdK"), ("arf6", "ARF6"), ("livbp", "LIVBP"), ("eftu", "EF-Tu"), ("pgk", "PGK")]


def _contrast(s: str) -> str:
    """The stored contrast strings carry unicode minus signs, deltas and arrows; put them into LaTeX."""
    for a, b in ((" (blind macro)", ""), (", held-out, P10", ""), ("AUC latent − AUC", "latent $-$"),
                 ("−", "$-$"), ("Δ(1→10)", "$\\Delta_{1 \\to 10}$"), ("z_pool", "\\M{z_pool}"),
                 ("P10", "$P=10$"), ("Δ", "$\\Delta$")):
        s = s.replace(a, b)
    return s


def _p(x: float) -> str:
    if x >= 0.001:
        return f"{x:.4f}"
    return f"{x:.1e}".replace("e-0", "$\\times 10^{-") + "}$"


def holm(h, adj):
    effect = {r["id"]: r["difference"] for r in h["experiment_04"]}
    contrast = {r["id"]: r["contrast"] for r in h["experiment_04"]}
    for r in h["md"]:
        effect[r["id"]] = r["macro_gap_blind"]
        contrast[r["id"]] = r["contrast"] + " (blind macro)"
    rows = []
    for r in adj:
        i = r["id"]
        within = r["holm_adjusted_experiment_04_alone"] or r["holm_adjusted_md_alone"]
        rows.append([T(i), _contrast(contrast[i]), signed(effect[i]), _p(float(r["p"])),
                     _p(float(r["holm_adjusted_all_15"])), _p(float(within)),
                     "\\textbf{yes}" if r["survives_all_15"] == "True" else "no"])
    write_table(
        "c_holm",
        "The fifteen headline contrasts, fixed before the check was run, with Holm-Bonferroni adjustment over all fifteen and "
        "within each experiment. The effect is a difference of whole-protein AUCs for the experiment-04 rows (E-\\dots, one frame per "
        "structure) and the blind macro gap in held-out score at $P=10$ for the MD rows (M1--M7); chance is 0.5 in both cases.",
        "holm",
        ["id", "contrast", "effect", "$p$", "Holm, 15", "Holm, within exp.", "survives"],
        rows, colspec="llrrrrl", size="scriptsize", long=True, note="Sources: \\code{holm.result.json}, \\code{holm.csv}.")


def signflip(h):
    rows = []
    for r in h["md"]:
        name = ("latent $-$ " if r["kind"] == "level" else "$\\Delta_{1 \\to 10}$: latent $-$ ") + \
               ("\\M{z_pool}" if r["comparator"] == "z_pool" else r["comparator"])
        rows.append([T(r["id"]), name] + [signed(r["per_protein"][k]["mean_gap"]) for k, _ in PROTEINS] +
                    [f(r["across_proteins_blind"]["p"], 4), f(r["across_proteins_all_five"]["p"], 4)])
    write_table(
        "c_signflip",
        "The seven MD contrasts protein by protein, with the exact sign-flip test that treats proteins as the units. Each gap is a mean "
        "over that protein's 36 triples at $P=10$ with even frames (chance for a held-out score is 0.5); AdK is the calibration protein "
        "and is outside the blind macro. With four proteins the smallest two-sided $p$ this test can give is 0.125, and with five "
        "0.0625: the column is a statement about how few proteins there are, not about the size of the effects.",
        "signflip",
        ["id", "contrast"] + [n for _, n in PROTEINS] + ["$p$, 4 blind", "$p$, all 5"],
        rows, colspec="ll" + "r" * 7, size="scriptsize", note="Source: \\code{holm.result.json}.")


def recompute():
    text = (R9 / "audit" / "comparison_summary.txt").read_text()
    rows = []
    pat = re.compile(r"^\s*(\w+)\s+ensembles\s+(\d+)\s+tokens compared\s+(\d+)\s+mismatches\s+(\d+)", re.M)
    show = {"adk": "AdK", "arf6": "ARF6", "livbp": "LIVBP", "eftu": "EF-Tu", "pgk": "PGK"}
    total = 0
    for m in pat.finditer(text):
        rows.append([show.get(m.group(1), m.group(1)), m.group(2), f"{int(m.group(3)):,}", m.group(4)])
        total += int(m.group(3))
    fields = re.search(r"ALL PROTEINS: (\d+) required fields, largest \|diff\| ([\deE.+-]+)", text)
    mant, exp = fields.group(2).split("e-")
    big = "$" + mant + r" \times 10^{-" + str(int(exp)) + "}$"
    write_table(
        "c_recompute",
        "The independent recomputation of experiment 09: every token of the four blind proteins' ensembles, compared with the tokens "
        f"the authors' own inference script produces, {total:,} in all. The same run compared {fields.group(1)} required fields "
        f"(the same-state and between-state means, their ratio, the pair AUC, the residue AUC and the held-out score of every measure) "
        f"with the stored values of experiments 05 and 08: the largest difference was {big}, and none was above $10^{{-6}}$.",
        "recompute",
        ["protein", "ensembles", "tokens compared", "mismatches with the authors' script"],
        rows, size="small", note="Source: \\code{audit/comparison_summary.txt}, as the second implementation left it.")
    print(f"  tokens total {total:,}; required fields {fields.group(1)}, largest diff {fields.group(2)}")


def main():
    h = read_json(R9 / "holm.result.json")
    adj = read_csv(R9 / "holm.csv")
    holm(h, adj)
    signflip(h)
    recompute()
    surv = [r["id"] for r in adj if r["survives_all_15"] == "True"]
    print("  survivors:", ", ".join(surv), f"({len(surv)} of {h['family_size']})")
    for lim in h["limits"]:
        print("  limit:", lim[:110])


if __name__ == "__main__":
    main()
