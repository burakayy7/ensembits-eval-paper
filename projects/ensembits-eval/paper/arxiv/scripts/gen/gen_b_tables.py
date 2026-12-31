"""Tables for sections 4.1-4.3 (writer B) and for their part of the supplementary appendix.

Every number is read from a stored result file; nothing is retyped. Run through gen_all.py, or:
    .venvs/ensembits-eval/bin/python -I paper/arxiv/scripts/gen/gen_b_tables.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
A = HERE.parent
sys.path.insert(0, str(A))

import importlib.util as _ilu  # the paper's helper module is loaded by path (as experiments/09 does), not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
RESULTS, T, esc, f, md_tables, read_csv, read_json, signed, write_table = _common.RESULTS, _common.T, _common.esc, _common.f, _common.md_tables, _common.read_csv, _common.read_json, _common.signed, _common.write_table

EXP04 = RESULTS / "04-single-chain-hinge-benchmark"
EXP08 = RESULTS / "08-more-movers"
EXP09 = RESULTS / "09-arxiv-closure"
PROJECT = RESULTS.parent
TOKJSON = PROJECT / "experiments" / "09-arxiv-closure" / "tokenizers" / "tokenizers.json"

# display names, in the order the paper uses
NAME = {"flip": T("flip") + " (level-0 token)", "latent": T("latent"), "codeword": T("c0") + " (level-0 codeword)",
        "descriptor": T("descriptor") + " (geometry)", "jaccard": "Jaccard (neighbour sets)", "rmsd": r"C$\alpha$ RMSD",
        "z_pool": T("z_pool") + " (mean of latents)", "angle": T("angle") + " (backbone torsions)"}
SHORT = {"flip": T("flip"), "latent": T("latent"), "codeword": T("c0"), "descriptor": T("descriptor"),
         "jaccard": "Jaccard", "rmsd": r"C$\alpha$ RMSD", "z_pool": T("z_pool"), "angle": T("angle")}
MEASURES6 = ["flip", "latent", "codeword", "descriptor", "jaccard", "rmsd"]
MEASURES7 = ["flip", "latent", "z_pool", "codeword", "jaccard", "descriptor", "angle"]
PROTEINS = [("adk", "AdK"), ("arf6", "ARF6"), ("livbp", "LIVBP"), ("eftu", "EF-Tu"), ("pgk", "PGK")]
VERDICT = {"adds": T("adds"), "reflects": T("reflects"), "loses": T("loses")}


# stored markdown carries a few non-ASCII characters; map them rather than hope the engine copes
_UNI = {"\u00c5": r"\AA{}", "\u2013": "--", "\u2014": "---", "\u00b0": r"$^\circ$", "\u03b1": r"$\alpha$",
        "\u03c1": r"$\rho$", "\u2265": r"$\geq$", "\u2264": r"$\leq$", "\u00d7": r"$\times$", "\u2212": "$-$",
        "\u2192": r"$\rightarrow$", "\u2248": r"$\approx$", "\u03bb": r"$\lambda$", "\u2026": r"\ldots{}"}
PRETTY = {"adk": "AdK", "arf6": "ARF6", "livbp": "LIVBP", "eftu": "EF-Tu", "pgk": "PGK", "lao": "LAO", "mbp": "MBP",
          "argk": "ArgK", "xray": "X-ray", "cryoem": "cryo-EM", "nn_changed": "neighbour set changed"}


def cell(s) -> str:
    """A stored markdown cell as LaTeX: escaped, non-ASCII characters mapped, protein keys spelled as the paper does,
    and a hyphen in front of a number turned into a real minus sign."""
    s = str(s).strip()
    bold = s.startswith("**") and s.endswith("**") and len(s) > 4
    if bold:
        s = s[2:-2]
    s = PRETTY.get(s, s)
    for key, name in PRETTY.items():
        if key.islower() and key in s and s != name:
            s = re.sub(rf"\b{key}\b", name, s)
    out = []
    for i, c in enumerate(s):
        if c == "-" and (i == 0 or not s[i - 1].isalnum()) and i + 1 < len(s) and s[i + 1].isdigit():
            out.append("$-$")
        else:
            out.append(_UNI.get(c, esc(c)))
    text = "".join(out)
    return "\\textbf{" + text + "}" if bold else text


def tight(cols, pad="4pt"):
    """A column spec with the inter-column padding cut down, so a wide table still fits the text block."""
    return "@{}" + ("@{\\hspace{%s}}" % pad).join(cols) + "@{}"


def iv(lo, hi, nd=3):
    return f"[{f(lo, nd)}, {f(hi, nd)}]"


def siv(lo, hi, nd=3):
    return f"[{signed(lo, nd)}, {signed(hi, nd)}]"


# ----------------------------------------------------------------------------- shared readers

def exp04_evaluations():
    return read_csv(EXP04 / "evaluations.csv")


def pick(rows, **kw):
    for r in rows:
        if all(r[k] == v for k, v in kw.items()):
            return r
    raise KeyError(kw)


def exp04_summary():
    """overall medians/quartiles by group, keyed (category, subgroup, measure)."""
    out = {}
    for r in read_csv(EXP04 / "summary_by_type.csv"):
        if r["grouping"] == "overall":
            out[(r["category"], r["subgroup"], r["measure"])] = r
    return out


def report04_tables():
    return md_tables(EXP04 / "report.md")


def paper_tables():
    return md_tables(EXP09 / "paper_tables.md")


def find_table(tables, *header_parts):
    """The one stored markdown table whose header holds every one of these strings."""
    hits = [t for t in tables if all(any(p in h for h in t["header"]) for p in header_parts)]
    if len(hits) != 1:
        raise KeyError((header_parts, len(hits)))
    return hits[0]


# ----------------------------------------------------------------------------- 4.1 main tables

def floors():
    """Same-state floors and movers by modality, with the rank correlation of each with resolution."""
    s = exp04_summary()
    rho = {}
    for row in find_table(report04_tables(), "Spearman")["rows"]:
        label, target = row[0].split(" against ")
        if target.strip() == "resolution":
            who, quantity = label.split(": ")
            rho[(who.strip(), quantity.strip())] = row[2].split(" (")[0]
    key = {"flip": "L0 token flip", "latent": "latent z", "jaccard": "16-NN Jaccard", "descriptor": "raw descriptor",
           "rmsd": "RMSD"}
    rows = []
    for m in MEASURES6:
        cells = []
        for cat, sub in (("same-state controls", "X-ray"), ("movers", "X-ray"),
                         ("same-state controls", "cryo-EM"), ("movers", "cryo-EM")):
            r = s[(cat, sub, m)]
            cells.append(f"{f(float(r['median']))} {iv(float(r['q1']), float(r['q3']))}"
                         if cat.startswith("same-state") else f(float(r["median"])))
        for who in ("X-ray controls", "X-ray movers"):
            hit = [v for (w, q), v in rho.items() if w == who and key.get(m, "@") in q]
            cells.append(esc(hit[0]) if len(hit) == 1 else "--")
        rows.append([SHORT[m]] + cells)
    write_table(
        "b_floors",
        "Experiment 04, one frame. What each measure reads between two entries of one protein in one state (the "
        "same-state floor) and between the two states of a hinge pair: controls as the median with the quartiles in "
        "brackets, movers as the median. A token flip is a share of residues, the others distances in their own "
        "units. The last two columns are the Spearman correlation of the same quantity with the worse resolution of "
        "the two entries (post hoc, descriptive).",
        "floors-modality",
        ["measure", "X-ray ctrl.\\,(35)", "X-ray mov.\\,(32)", "cryo-EM ctrl.\\,(12)", "cryo-EM mov.\\,(13)",
         r"$\rho$, ctrl.", r"$\rho$, mov."],
        rows, colspec=tight(["l"] + ["r"] * 6, "5pt"), size="scriptsize",
        note="Sources: \\texttt{04-single-chain-hinge-benchmark/summary\\_by\\_type.csv} (grouping \\texttt{overall}) "
             "and that experiment's \\texttt{report.md}, A10. No resolution correlation was computed for \\texttt{c0}.")


def auc_single():
    """Whole-protein AUC of mover pairs against control pairs, and the margin verdicts against the latent."""
    ev = exp04_evaluations()
    auc = {(r["group"], r["measure"]): r for r in ev if r["evaluation"] == "1 whole-protein AUC" and r["statistic"] == "mean"}
    con = {(r["group"], r["measure"]): r for r in ev if r["evaluation"].startswith("1 latent minus other") and r["statistic"] == "mean"}
    rows = []
    for m in MEASURES6:
        cells = [SHORT[m]]
        for g in ("X-ray", "cryo-EM"):
            r = auc[(g, m)]
            cells.append(f"{f(float(r['value']))} {iv(float(r['low']), float(r['high']))}")
        for g in ("X-ray", "cryo-EM"):
            r = con.get((g, m))
            if m == "latent" or r is None:
                cells += ["--", "--"]
            elif g == "X-ray":
                cells += [f"{signed(float(r['value']))} {siv(float(r['low']), float(r['high']))}", VERDICT[r["verdict"]]]
            else:
                cells += [signed(float(r["value"])), VERDICT[r["verdict"]]]
        rows.append(cells)
    write_table(
        "b_auc_single",
        "Experiment 04, one frame, 92 pairs. Whole-protein AUC of the mover-against-control test (the share of "
        "(mover, control) combinations in which the mover scores higher, ties half; chance 0.5), with 95\\,\\% "
        "bootstrap intervals over proteins, then the latent's AUC minus each other measure's on the same resamples, "
        "labelled at the 0.05 margin. The cryo-EM intervals all cross the margin; C$\\alpha$ RMSD is not contrasted "
        "because the movers were selected partly by it.",
        "auc-single",
        ["measure", "AUC, X-ray (32/35)", "AUC, cryo-EM (13/12)", r"latent $-$ this, X-ray", "label",
         r"cryo-EM", "label"],
        rows, colspec=tight(["l", "r", "r", "r", "l", "r", "l"], "4pt"), size="scriptsize",
        note="Source: \\texttt{04-single-chain-hinge-benchmark/evaluations.csv}.")


# ----------------------------------------------------------------------------- 4.2 main table

def tokenizers():
    """Four public structure tokenizers on the same 92 pairs, one frame each."""
    tok = read_json(EXP09 / "tokenizers.result.json")["tokenizers"]
    meta = read_json(TOKJSON)
    chance = read_json(EXP09 / "rvq_chance.result.json")["experiment_04"]
    arch = read_json(RESULTS / "06-paper-closure" / "checkpoints.json")["lam10"]["architecture"]
    s = exp04_summary()
    ev = exp04_evaluations()
    auc = {(r["group"], r["measure"]): r for r in ev if r["evaluation"] == "1 whole-protein AUC" and r["statistic"] == "mean"}
    con = {(r["group"], r["measure"]): r for r in ev if r["evaluation"].startswith("1 latent minus other") and r["statistic"] == "mean"}
    rows = []
    for g in ("X-ray", "cryo-EM"):
        r = con[(g, "flip")]
        rows.append(["Ensembits (L0)", f"{arch['codebooks'][0]} / {arch['latent_dim']}", g,
                     str(chance[g]["flip"]["distinct_tuples"]), f(chance[g]["flip"]["chance_flip"], 4),
                     f(float(s[("same-state controls", g, "flip")]["median"]), 2),
                     f(float(s[("same-state controls", g, "latent")]["median"]), 2),
                     f(float(auc[(g, "flip")]["value"])), f(float(auc[(g, "latent")]["value"])),
                     f"{signed(float(r['value']))} {VERDICT[r['verdict']]}"])
    for key, label in (("dplm2", "DPLM-2"), ("aminoaseed", "AminoAseed"), ("esm3", "ESM3")):
        t = tok[key]
        for g in ("X-ray", "cryo-EM"):
            gr = t["groups"][g]
            d = gr["latent_minus_flip"]
            rows.append([label, f"{meta[key]['vocabulary']} / {meta[key]['latent_dim']}", g,
                         str(t["tokens_used"]), f(t["chance_flip"], 4),
                         f(gr["floor"]["flip"]["median"], 2), f(gr["floor"]["latent"]["median"], 2),
                         f(gr["auc"]["flip"]["auc"]), f(gr["auc"]["latent"]["auc"]),
                         f"{signed(d['difference'])} {VERDICT[d['verdict']]}"])
    write_table(
        "b_tokenizers",
        "Four public structure tokenizers on the 92 pairs, one frame each. ``Used'' is how many distinct tokens the "
        "184 structures drew and ``chance'' the probability that two residues drawn from that tokenizer's own usage "
        "differ, so every floor sits far below it; the floors are medians over the controls of that method and are "
        "\\emph{not} on one scale, the vocabularies differing. AUC is the mover-against-control test of "
        "\\cref{tab:auc-single} (chance 0.5), the last column the latent's lead over its own token at the margin.",
        "tokenizers",
        ["tokenizer", "codes / dim", "data", "used", "chance", "floor, flip", "floor, latent",
         "AUC flip", "AUC latent", r"latent $-$ flip"],
        rows, colspec=tight(["l", "l", "l"] + ["r"] * 6 + ["l"], "5pt"), size="scriptsize", placement="!htbp",
        note="Sources: \\texttt{09-arxiv-closure/tokenizers.result.json}, \\texttt{rvq\\_chance.result.json}, "
             "\\texttt{06-paper-closure/checkpoints.json} (codebook sizes), "
             "\\texttt{experiments/09-arxiv-closure/tokenizers/tokenizers.json} (vocabularies and latent dimensions), "
             "\\texttt{04-single-chain-hinge-benchmark/\\{summary\\_by\\_type,evaluations\\}.csv}.")


# ----------------------------------------------------------------------------- 4.3 main table

def psweep():
    """Held-out score at P = 1, 5 and 10 for the five proteins whose two states stayed apart."""
    rows08 = [r for r in read_csv(EXP08 / "per_protein_p_sweep.csv") if r["choice"] == "even" and r["status"] == "stayed apart"]
    rows = []
    for m in MEASURES7:
        cells = [SHORT[m]]
        for key, _ in PROTEINS:
            vals = {int(r["P"]): float(r["heldout_score"]) for r in rows08 if r["protein"] == key and r["measure"] == m}
            cells.append("/".join(f(vals[P]) for P in (1, 5, 10)))
        rows.append(cells)
    write_table(
        "b_psweep",
        "Held-out score at $P = 1$ / 5 / 10 evenly spaced frames per ensemble, for the five proteins whose two states "
        "stayed apart (0.2\\,ns, implicit solvent, three replicas per state, 36 triples per protein); each cell is the "
        "score at one, five and ten frames and chance is 0.5. AdK is the calibration protein and is not in the blind "
        "macro.",
        "psweep",
        ["measure"] + [name for _, name in PROTEINS], rows, colspec=tight(["l"] + ["r"] * 5, "7pt"),
        size="scriptsize", placement="!htbp",
        note="Source: \\texttt{08-more-movers/per\\_protein\\_p\\_sweep.csv}. Per-triple ranges, the same-state floors "
             "and the pair-level AUCs are in \\cref{tab:floor-p10}.")


# ----------------------------------------------------------------------------- appendix tables

def adk_cal():
    """The calibration protein, crystals and MD, transposed so the three frame sets are the columns."""
    data = {r["dataset"]: r for r in read_csv(RESULTS / "03-baselines-and-hinge-panel" / "summary.csv")
            if r["dataset"].startswith("AdK ")}
    order = ["AdK crystals P=1", "AdK MD P=1", "AdK MD P=10"]
    head = ["quantity", "crystal copies, $P = 1$", "MD, $P = 1$", "MD, $P = 10$"]
    spec = [("triples", "triples", None), ("flip_same", T("flip") + ", same state", 3),
            ("flip_between", T("flip") + ", between states", 3), ("latent_same", T("latent") + ", same state", 3),
            ("latent_between", T("latent") + ", between states", 3),
            ("heldout_token", "held-out " + T("flip"), 3), ("heldout_latent", "held-out " + T("latent"), 3),
            ("heldout_jaccard", "held-out Jaccard", 3), ("heldout_descriptor", "held-out " + T("descriptor"), 3),
            ("latent_vs_token", "label, latent $-$ " + T("flip"), None),
            ("latent_vs_jaccard", "label, latent $-$ Jaccard", None),
            ("latent_vs_descriptor", "label, latent $-$ " + T("descriptor"), None)]
    rows = []
    for key, label, nd in spec:
        cells = [label]
        for ds in order:
            v = data[ds][key]
            cells.append(f(float(v), nd) if nd else VERDICT.get(v, esc(v)))
        rows.append(cells)
    write_table(
        "b_adk_cal",
        "The calibration protein (AdK, 4AKE open against 1AKE closed) on crystal copies and on 0.2\\,ns "
        "implicit-solvent frames. Flips and latent distances are means over residues, over the same-state and over the "
        "between-state pairs; held-out chance 0.5, label at the 0.05 margin. The crystal column's same-state pairs are "
        "two chains of one entry, sharing a lattice and a ligand state.",
        "adk-cal", head, rows, colspec=tight(["l", "r", "r", "r"], "10pt"), size="small",
        note="Source: \\texttt{03-baselines-and-hinge-panel/summary.csv}.")


def res_strata():
    """AUC by resolution stratum (post hoc), transposed; the strata are the columns."""
    t = find_table(report04_tables(), "movers / controls", "latent z")
    short = {"X-ray, all": "all",
             "X-ray, both entries at 2.2 \u00c5 or better": "both $\\leq 2.2$\\,\\AA{}",
             "X-ray, both entries at 2.0 \u00c5 or better": "both $\\leq 2.0$\\,\\AA{}",
             "X-ray, each mover with the control nearest in resolution (within 0.3 \u00c5, one control used once)":
                 "resolution-matched"}
    cols = [(short.get(r[0], cell(r[0])), r) for r in t["rows"]]
    head = ["measure"] + [f"{name} ({cell(r[1])})" for name, r in cols]
    rows = []
    for i, name in enumerate(t["header"][2:]):
        if "RMSD" in name:
            continue
        rows.append([cell(name)] + [cell(r[i + 2]) for _, r in cols])
    write_table(
        "b_res_strata",
        "Whole-protein AUC of X-ray movers against X-ray controls with resolution handled four ways (post hoc; "
        "95\\,\\% interval in brackets, chance 0.5). The last column pairs each mover with the control nearest it in "
        "resolution, within 0.3\\,\\AA{}, each control used once. Global C$\\alpha$ RMSD, 0.99--1.00 everywhere, is left "
        "out.",
        "res-strata", head, rows, colspec=tight(["l", "r", "r", "r", "r"], "8pt"), size="scriptsize",
        note="Source: \\texttt{04-single-chain-hinge-benchmark/report.md}, A10.")


def localisation():
    """Which residues moved, and the strictly rigid residues."""
    ev = exp04_evaluations()
    loc = {(r["group"], r["measure"]): r for r in ev
           if r["evaluation"] == "2 localization hinge_vs_unchanged" and r["statistic"].startswith("median AUC")}
    locd = {(r["group"], r["measure"]): r for r in ev if r["evaluation"].startswith("2 localization hinge_vs_unchanged, latent")}
    core = {(r["group"], r["measure"]): r for r in ev if r["evaluation"] == "2 rigid cores, mover vs control AUC"}
    rows = []
    for m in ["flip", "latent", "codeword", "descriptor", "jaccard"]:
        cells = [SHORT[m]]
        for g in ("X-ray", "cryo-EM"):
            r = loc[(g, m)]
            cells.append(f"{f(float(r['value']))} {iv(float(r['low']), float(r['high']))}")
            d = locd.get((g, m))
            cells.append("--" if m == "latent" or d is None else f"{signed(float(d['value']))} {VERDICT[d['verdict']]}")
        for g in ("X-ray", "cryo-EM"):
            cells.append(f(float(core[(g, m)]["value"])))
        rows.append(cells)
    write_table(
        "b_localisation",
        "Two residue-level readings of experiment 04, one frame. Left: the AUC of ranking hinge residues "
        "($\\geq 30^\\circ$ torsion) above backbone-unchanged ones ($< 10^\\circ$), median over movers with the "
        "interquartile range, and the latent's mean lead with its label. Right: the AUC of the mean over strictly rigid "
        "residues; the Jaccard's 0.500 there is a construction.",
        "localisation",
        ["measure", "X-ray (29)", "lead", "cryo-EM (13)", "lead", "rigid, X-ray", "rigid, cryo-EM"],
        rows, colspec=tight(["l", "r", "l", "r", "l", "r", "r"], "4pt"), size="scriptsize",
        note="Source: \\texttt{04-single-chain-hinge-benchmark/evaluations.csv}.")


def motion_type():
    """Rigid-domain movers against local movers."""
    t = find_table(paper_tables(), "L0+L1+L2 flip", "c0+c1+c2")
    rows = [[cell(c) for c in r] for r in t["rows"]]
    write_table(
        "b_motion_type",
        "Each group of movers against all controls of the same method, one frame (experiment 04). Rigid-domain movers "
        "are those whose dynamic domain turns $20^\\circ$ or more. Descriptive, not labelled: the groups are of "
        "different sizes and are not independent samples of motions.",
        "motion-type",
        [cell(h) for h in t["header"]], rows, colspec=tight(["l", "l"] + ["r"] * 8, "5pt"), size="scriptsize",
        note="Source: \\texttt{09-arxiv-closure/paper\\_tables.md}, \\S10.7.")


def overlap():
    """Experiment 04 with and without the pairs that share an entry with a training cache."""
    ts = paper_tables()
    counts = find_table(ts, "either entry id in a training cache")
    labels = find_table(ts, "without the 8 overlapping")
    write_table(
        "b_overlap_counts",
        "How much of experiment 04 shares a PDB entry with the tokenizer's training caches (BioEmu-CATH and MISATO), "
        "matched by entry id (post hoc, descriptive; nothing is scored by it). A match means the entry's id is in a "
        "training folder, not that the chain or the frames were fitted, and a non-match can still be seen through a "
        "homologue.",
        "overlap-counts",
        [cell(h) for h in counts["header"]], [[cell(c) for c in r] for r in counts["rows"]], size="small",
        note="Source: \\texttt{09-arxiv-closure/paper\\_tables.md}, \\S3.")
    write_table(
        "b_overlap_labels",
        "Every single-frame contrast of experiment 04 with all 92 pairs and with the 8 training-overlap "
        "pairs dropped. Exactly one label changes.",
        "overlap-labels",
        [cell(h) for h in labels["header"]], [[cell(c) for c in r] for r in labels["rows"]],
        colspec="llllc", size="scriptsize",
        note="Source: \\texttt{09-arxiv-closure/paper\\_tables.md}, \\S10.7.")


def slot0():
    """Residue classes under the three readings of the neighbour list."""
    t = find_table(paper_tables(), "residue class (5 terminal residues trimmed)")
    rows = [[cell(c) for c in r] for r in t["rows"]]
    write_table(
        "b_slot0",
        "Residues per class under the three readings of ``the $K = 16$ nearest neighbours'' (five terminal residues "
        "trimmed). Slot 0 is the residue itself; ``15 others'' is the pre-registered reading and the one the tokenizer's "
        "own paper states. Only the post hoc reading changes a class size.",
        "slot0",
        [cell(h) for h in t["header"]], rows, colspec="llrrr", size="scriptsize",
        note="Source: \\texttt{09-arxiv-closure/paper\\_tables.md}, \\S6 "
             "(all 1{,}150 comparisons: \\texttt{06-paper-closure/slot0\\_sensitivity.csv}).")


def tok_detail():
    """Per-measure detail for the three other tokenizers."""
    tok = read_json(EXP09 / "tokenizers.result.json")["tokenizers"]
    rows = []
    for key, label in (("dplm2", "DPLM-2"), ("aminoaseed", "AminoAseed"), ("esm3", "ESM3")):
        for g in ("X-ray", "cryo-EM"):
            gr = tok[key]["groups"][g]
            for m in ("flip", "latent"):
                fl, au = gr["floor"][m], gr["auc"][m]
                res = gr["resolution"]
                rows.append([label, g, T(m),
                             f"{f(fl['median'], 2)} {iv(fl['q1'], fl['q3'], 2)}",
                             f"{f(au['auc'])} {iv(*au['interval'])}",
                             f(res["controls"][m]["rho"], 2) if res.get("controls") else "--",
                             f(res["movers"][m]["rho"], 2) if res.get("movers") else "--",
                             f(gr["motion"]["rigid_domain"][m]["auc"]),
                             f(gr["motion"]["local"][m]["auc"])])
    write_table(
        "b_tok_detail",
        "The three other tokenizers, measure by measure: control floor (median, quartiles), whole-protein AUC "
        "with its 95\\,\\% interval, the Spearman correlation with the worse of the two resolutions (X-ray only), and the "
        "AUC split by type of motion, each group against all controls of its method.",
        "tok-detail",
        ["tokenizer", "data", "measure", "control floor", "AUC [95\\,\\%]", r"$\rho$ ctrl.", r"$\rho$ mov.",
         "AUC rigid-dom.", "AUC local"],
        rows, colspec=tight(["l", "l", "l"] + ["r"] * 6, "5pt"), size="scriptsize",
        note="Source: \\texttt{09-arxiv-closure/tokenizers.result.json}.")


def tok_setup():
    """What each of the three other tokenizers is, and what it was run from (appendix D)."""
    meta = read_json(TOKJSON)
    tok = read_json(EXP09 / "tokenizers.result.json")["tokenizers"]
    arch = read_json(RESULTS / "06-paper-closure" / "checkpoints.json")["lam10"]["architecture"]
    pinned = read_json(RESULTS / "04-single-chain-hinge-benchmark" / "scores.result.json")
    model = pinned["model"]
    assert read_json(RESULTS / "06-paper-closure" / "checkpoints.json")["lam10"]["sha256"]["best.pt"].startswith(model["best_pt_sha256"])
    rows = [["Ensembits (the pinned checkpoint)", str(arch["levels"]),
             ", ".join(str(c) for c in arch["codebooks"]), str(arch["latent_dim"]),
             T(model["commit"][:10]), T(model["best_pt_sha256"][:10]), str(len(pinned["pairs"]))]]
    for key, label in (("dplm2", "DPLM-2"), ("aminoaseed", "AminoAseed"), ("esm3", "ESM3")):
        m = meta[key]
        rows.append([esc(label), str(m["levels"]), str(m["vocabulary"]), str(m["latent_dim"]),
                     T(m["commit"][:10]), T(m["weights_sha256"][:10]),
                     str(tok[key]["pairs_scored"])])
    write_table(
        "b_tok_setup",
        "The three other structure tokenizers as they were run, beside the checkpoint under evaluation. ``Codes'' is the "
        "codebook size at each level. The commit is the authors' own repository at the pinned revision and the weight "
        "hash the first bytes of the SHA-256 of the released checkpoint file as downloaded; the last column is the "
        "number of the 92 pairs each scored. Each reports the vector just before its own quantizer, which is what "
        "``latent'' means for it in \\cref{sec:floors}, and each scale is its own.",
        "tok-setup",
        ["tokenizer", "levels", "codes", "latent dim.", "code at commit", "weights SHA-256", "pairs scored"],
        rows, colspec=tight(["l", "r", "l", "r", "l", "l", "r"], "6pt"), size="scriptsize", placement="!htbp",
        note="Sources: \\texttt{experiments/09-arxiv-closure/tokenizers/tokenizers.json}, "
             "\\texttt{09-arxiv-closure/tokenizers.result.json}, \\texttt{06-paper-closure/checkpoints.json}; for the Ensembits row "
             "\\texttt{04-single-chain-hinge-benchmark/scores.result.json}.")


def tok_vs_ens():
    """Each tokenizer against Ensembits on the same pairs."""
    rows = []
    for tt in md_tables(EXP09 / "report.md"):
        if any("this tokenizer minus Ensembits" in h for h in tt["header"]):
            rows = [[(T(c.strip().strip("`")) if c.strip().startswith("`") else cell(c)) for c in r] for r in tt["rows"]]
            header = [cell(h) for h in tt["header"]]
            break
    else:
        raise KeyError("tokenizer-vs-Ensembits table")
    assert not any("`" in c for r in rows for c in r)
    write_table(
        "b_tok_vs_ens",
        "Each other tokenizer's token and latent against Ensembits' token and latent on the same pairs and the "
        "same bootstrap resamples, one frame. Differences of whole-protein AUCs at the 0.05 margin. Not a ranking: the "
        "intervals mostly overlap and none of the three states a hold-out of these entries.",
        "tok-vs-ens", header, rows, colspec="llrl", size="scriptsize",
        note="Source: \\texttt{09-arxiv-closure/report.md}, Part 2.")


def stay_apart():
    """Did the two states stay two states?"""
    rows = []
    src = [("05", RESULTS / "05-multiframe-hinge-benchmark" / "manifest.csv"),
           ("07", RESULTS / "07-liganded-hinges" / "manifest.csv"),
           ("08", EXP08 / "manifest.csv")]
    shown = {"adk": "AdK", "arf6": "ARF6", "livbp": "LIVBP", "eftu": "EF-Tu", "pgk": "PGK", "lao": "LAO",
             "mbp": "MBP", "argk": "ArgK"}
    for exp, path in src:
        seen = {}
        for r in read_csv(path):
            seen.setdefault(r["protein"], []).append(r)
        for protein, pair in seen.items():
            o = next(r for r in pair if r["state"] == "open")
            c = next(r for r in pair if r["state"] == "closed")
            name = shown.get(protein, protein.upper()) + (" + maltose" if exp == "07" else "")
            label = "02 / 05" if (exp == "05" and protein == "adk") else exp
            rows.append([esc(label), esc(name), esc(f"{o['entry']} / {c['entry']}"), o["residues"],
                         f(float(o["between_median_A"]), 2), f(float(o["within_median_A"]), 2),
                         f(float(o["start_rmsd_A"]), 2),
                         "yes" if o["c1_own_side"] == "True" else "no",
                         "yes" if o["c2_gap_kept"] == "True" else "no", cell(o["stay_apart_status"])])
    order = {"stayed apart": 0}
    rows.sort(key=lambda r: (order.get(r[-1], 1),))
    write_table(
        "b_stay_apart",
        "Every protein of the hinge molecular-dynamics line under the one stay-apart rule. C1: every replica has "
        "at least 90\\,\\% of its frames nearer its own start. C2: the between-state median is at least $1.25\\times$ the "
        "within-state median and half the starting RMSD. C3 (the platform verdict) held everywhere. A protein that fails "
        "any is shown and never pooled. res.: residues of the open state.",
        "stay-apart",
        ["exp.", "protein", "open / closed", "res.", "between (\\AA)", "within (\\AA)", "start (\\AA)", "C1", "C2",
         "status"],
        rows, colspec=tight(["l", "l", "c", "r", "r", "r", "r", "c", "c", "l"], "5pt"), size="scriptsize",
        note="Sources: the \\texttt{manifest.csv} of experiments 05, 07 and 08.")


def floor_p10():
    """The same-state floor and the pair-level AUC at P = 10."""
    rows08 = [r for r in read_csv(EXP08 / "per_protein_p_sweep.csv") if r["choice"] == "even" and r["status"] == "stayed apart"]
    rows = []
    for m in MEASURES7:
        cells = [SHORT[m]]
        for key, _ in PROTEINS:
            r = next(x for x in rows08 if x["protein"] == key and x["measure"] == m and int(x["P"]) == 10)
            cells.append(f"{f(float(r['same_state_mean']))} / {f(float(r['pair_level_auc']), 2)}")
        rows.append(cells)
    write_table(
        "b_floor_p10",
        "At $P = 10$ evenly spaced frames: the same-state mean of each measure (its floor, in its own unit) and, "
        "after the slash, the pair-level AUC, the share of between-state ensemble pairs scoring above same-state pairs "
        "(chance 0.5). Only PGK is below a ceiling of 1.00.",
        "floor-p10",
        ["measure"] + [n for _, n in PROTEINS],
        rows, colspec=tight(["l"] + ["r"] * 5, "6pt"), size="scriptsize",
        note="Source: \\texttt{08-more-movers/per\\_protein\\_p\\_sweep.csv}.")


def contrasts_md():
    """The pre-registered multi-frame contrasts, blind macro and all five."""
    rows = []
    for r in read_csv(EXP08 / "verdicts_macro.csv"):
        if (r["basis"] == "even" and r["at"] in ("P10", "1->10") and r["lead"] == "latent"
                and r["comparator"] in ("flip", "jaccard", "descriptor", "z_pool", "codeword")):
            comparator = {"codeword": "c0", "jaccard": "Jaccard", "descriptor": "descriptor"}.get(r["comparator"], r["comparator"])
            rows.append([esc(r["scope"]), f"latent $-$ {esc(comparator)}",
                         "held-out at $P = 10$" if r["test"] == "level" else "gain, 1 to 10 frames",
                         VERDICT[r["verdict"]], signed(float(r["macro_gap"])), cell(r["per_protein_mean_gap"])])
    rows.sort(key=lambda r: (r[0] != "blind",))
    write_table(
        "b_contrasts_md",
        "The pre-registered multi-frame contrasts as the macro over the four blind proteins and as the macro over "
        "all five with the calibration protein added. Margin 0.05, labels for the evenly spaced frames; ``gain'' is the "
        "change in held-out score from one frame to ten. Every label also holds on the farthest-point set and five random "
        "sets.",
        "contrasts-md",
        ["macro over", "contrast", "quantity", "label", "macro gap", "per protein"],
        rows, colspec=tight(["l", "l", "l", "l", "r", ">{\\raggedright\\arraybackslash}p{4.9cm}"], "5pt"),
        size="scriptsize",
        note="Source: \\texttt{08-more-movers/verdicts\\_macro.csv} (whether a label survives a change of frames: its "
             "\\texttt{downgraded} and \\texttt{other\\_bases} columns).")


def chain_gap():
    """Intact chains against chains with a built and omitted loop, transposed."""
    t = find_table(paper_tables(), "residues of the built loop (left out)")
    head = ["quantity"] + [cell(r[0]) for r in t["rows"]]
    short = {"chain": None, "residues analysed": "residues analysed",
             "residues of the built loop (left out)": "of those, built and left out",
             "flip floor P = 10": T("flip") + " floor, $P = 10$",
             "held-out flip P = 10": "held-out " + T("flip") + ", $P = 10$",
             "held-out latent P = 10": "held-out " + T("latent") + ", $P = 10$",
             "Q (latent \u2212 flip)": "$Q$: latent $-$ " + T("flip"),
             "V2 gain gap": "the same lead on the gain, 1 to 10"}
    rows = []
    for i, name in enumerate(t["header"][1:]):
        label = short.get(name.strip(), cell(name))
        if label is None:
            continue
        rows.append([label] + [cell(r[i + 1]) for r in t["rows"]])
    write_table(
        "b_chain_gap",
        "The three intact chains beside the two whose chains have residues no crystal resolved: that loop was "
        "built from SEQRES, simulated, and left out of every frame's backbone before anything was compared. Three "
        "proteins against two, so a table and not a test. $Q$ is the latent's lead over the level-0 flip at $P = 10$.",
        "chain-gap", head, rows, colspec=tight(["l", "r", "r", "r", "r", "r"], "8pt"), size="scriptsize",
        note="Source: \\texttt{09-arxiv-closure/paper\\_tables.md}, \\S10.8.")


def main():
    floors()
    auc_single()
    tokenizers()
    psweep()
    adk_cal()
    res_strata()
    localisation()
    motion_type()
    overlap()
    slot0()
    tok_detail()
    tok_setup()
    tok_vs_ens()
    stay_apart()
    floor_p10()
    contrasts_md()
    chain_gap()


if __name__ == "__main__":
    main()
