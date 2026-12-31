"""The evaluations of a benchmark of pairs, from the scores: floors and separation, localization, types.

Used by experiment 04 (`experiments/04-single-chain-hinge-benchmark/`).

Every decision follows the rule written in README.md before any score was computed:
`hingebench.verdict` on a difference z - m with a 95% bootstrap interval over proteins,
the margin 0.05, and no decision under the stated minimum numbers of proteins.
Nothing here computes a number the README did not name.
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import numpy as np

from . import hingebench as hb

MEASURES = hb.MEASURES                         # flip, latent, codeword, jaccard, descriptor
SHOWN = ("latent", "flip", "codeword", "jaccard", "descriptor")
LABEL = {"latent": "latent z", "flip": "L0 token flip", "codeword": "L0 codeword", "jaccard": "16-NN Jaccard",
         "descriptor": "raw descriptor", "rmsd": "global Cα RMSD"}
NO_NETWORK = ("jaccard", "descriptor")
ANGLE_BINS = (("small (<20°)", 0.0, 20.0), ("medium (20–45°)", 20.0, 45.0), ("large (>45°)", 45.0, 1e9))
NN_BINS = (("low (<0.30)", 0.0, 0.30), ("mid (0.30–0.60)", 0.30, 0.60), ("high (≥0.60)", 0.60, 2.0))
ALL = lambda r: True                                                       # noqa: E731
GROUPS = (("X-ray", lambda r: r["subgroup"] == "xray"),
          ("cryo-EM", lambda r: r["subgroup"] == "em"),
          ("X-ray + cryo-EM", ALL))
# sensitivity groups, used for the floors and the whole-protein separation only: the movers and controls
# that share a protein (a 30% cluster), and controls that do not cite the movers' paper
SENSITIVITY = (("X-ray, only proteins that have both a mover and a control", lambda r: r["subgroup"] == "xray" and r["matched"]),
               ("X-ray, controls from different papers only", lambda r: r["subgroup"] == "xray" and not r["same_paper"]),
               ("cryo-EM, controls from different papers only", lambda r: r["subgroup"] == "em" and not r["same_paper"]))


def f(x, spec="{:.2f}"):
    return "–" if x is None or (isinstance(x, float) and not np.isfinite(x)) else spec.format(x)


def span(interval, spec="{:.2f}"):
    return "–" if not interval else f"{spec.format(interval[0])} to {spec.format(interval[1])}"


def table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(lines)


def value(row, measure, stat="mean"):
    if measure == "rmsd":
        return row["geometry"]["ca_rmsd_unmasked"]
    return row["whole"][measure][stat]


def pick(rows, role, where):
    return [r for r in rows if r["role"] == role and where(r)]


# -- 1. the floor and the separation --------------------------------------------

def floors(rows):
    """Median, IQR and range of each measure's whole-protein mean across controls and movers."""
    out = {}
    for role in ("control", "mover"):
        for label, subs in GROUPS + SENSITIVITY:
            chosen = pick(rows, role, subs)
            if not chosen:
                continue
            cell = {}
            for m in (*MEASURES, "rmsd"):
                v = np.array([value(r, m) for r in chosen], float)
                cell[m] = {"n": int(len(v)), "median": float(np.median(v)),
                           "q1": float(np.percentile(v, 25)), "q3": float(np.percentile(v, 75)),
                           "min": float(v.min()), "max": float(v.max())}
            out[(role, label)] = cell
    return out


def separation(rows):
    """AUC of mover against control for every measure, summary and group, and the
    z - m decisions on the mean."""
    out = {"auc": [], "verdicts": []}
    for label, subs in GROUPS + SENSITIVITY:
        movers, controls = pick(rows, "mover", subs), pick(rows, "control", subs)
        for stat in hb.SUMMARIES:
            for m in (*MEASURES, "rmsd"):
                if m == "rmsd" and stat != "mean":
                    continue
                mv = [value(r, m, stat) for r in movers]
                ct = [value(r, m, stat) for r in controls]
                res = hb.auc_with_interval(mv, ct)
                out["auc"].append({"group": label, "statistic": stat, "measure": m, **res})
        for m in ("flip", "codeword", "jaccard", "descriptor"):
            res = hb.auc_with_interval([value(r, "latent") for r in movers], [value(r, "latent") for r in controls],
                                       [value(r, m) for r in movers], [value(r, m) for r in controls])
            out["verdicts"].append({"group": label, "versus": m, "statistic": "mean", **res,
                                    "verdict": hb.verdict(res)})
    return out


# -- 2. localization inside a mover ----------------------------------------------

def localisation(rows, which):
    """Per mover, the AUC of each measure at the first set against the second; per group, the
    summaries across movers and the z - m decisions where the README allows them."""
    out = {}
    for label, subs in GROUPS:
        movers = pick(rows, "mover", subs)
        per = {m: [] for m in MEASURES}
        ratios = {m: [] for m in MEASURES}
        names = []
        for r in movers:
            loc = r["localisation"][which]
            if not loc.get("estimable"):
                continue
            names.append(r["family"])
            for m in MEASURES:
                per[m].append(loc["measures"][m]["auc"])
                ratios[m].append(loc["measures"][m]["ratio"] if loc["measures"][m]["ratio"] is not None else float("nan"))
        summary = {}
        for m in MEASURES:
            v = np.array(per[m], float)
            rr = np.array(ratios[m], float)
            summary[m] = {"n": int(len(v)),
                          "median_auc": float(np.median(v)) if len(v) else None,
                          "mean_auc": float(v.mean()) if len(v) else None,
                          "q1": float(np.percentile(v, 25)) if len(v) else None,
                          "q3": float(np.percentile(v, 75)) if len(v) else None,
                          "median_ratio": float(np.nanmedian(rr)) if len(rr) and np.isfinite(rr).any() else None}
        verdicts = {}
        for m in ("flip", "codeword", "jaccard", "descriptor"):
            by_construction = which == "moving_vs_rigid" and m in NO_NETWORK
            res = hb.mean_difference_with_interval(per["latent"], per[m])
            verdicts[m] = {**res, "verdict": "by construction, not decided" if by_construction else hb.verdict(res)}
        out[label] = {"per_protein": {m: per[m] for m in MEASURES}, "families": names, "summary": summary,
                      "verdicts": verdicts, "n": len(names), "movers": len(movers)}
    return out


def rigid_cores(rows):
    """Mean of each measure over each pair's strictly rigid residues: movers against controls."""
    out = []
    for label, subs in GROUPS:
        movers = [r for r in pick(rows, "mover", subs) if r["localisation"]["rigid_core"]]
        controls = [r for r in pick(rows, "control", subs) if r["localisation"]["rigid_core"]]
        cell = {"group": label, "movers": len(movers), "controls": len(controls), "measures": {}}
        for m in MEASURES:
            mv = [r["localisation"]["rigid_core"][m] for r in movers]
            ct = [r["localisation"]["rigid_core"][m] for r in controls]
            cell["measures"][m] = {**hb.auc_with_interval(mv, ct),
                                   "median_movers": float(np.median(mv)) if mv else None,
                                   "median_controls": float(np.median(ct)) if ct else None}
        cell["verdicts"] = {}
        for m in ("flip", "codeword", "descriptor"):
            mv_z = [r["localisation"]["rigid_core"]["latent"] for r in movers]
            ct_z = [r["localisation"]["rigid_core"]["latent"] for r in controls]
            res = hb.auc_with_interval(mv_z, ct_z, [r["localisation"]["rigid_core"][m] for r in movers],
                                       [r["localisation"]["rigid_core"][m] for r in controls])
            cell["verdicts"][m] = {**res, "verdict": hb.verdict(res)}
        out.append(cell)
    return out


# -- 3. types and correlations -----------------------------------------------------

def categories(movers):
    """Each mover's category under the three groupings of the README."""
    out = {}
    for r in movers:
        d = r["geometry"]["domains"]
        angle = next((name for name, low, high in ANGLE_BINS if d["found"] and low <= d["angle_deg"] < high), "none found")
        closure = ("closure-dominated" if d["closure_share"] >= 50.0 else "twist-dominated") if d["found"] else "none found"
        nn = next(name for name, low, high in NN_BINS if low <= r["geometry"]["nn_changed_fraction"] < high)
        out[id(r)] = {"rotation angle": angle, "closure or twist": closure, "NN-changed fraction": nn}
    return out


def by_type(rows):
    movers = pick(rows, "mover", ALL)
    cats = categories(movers)
    entries = []

    def add(kind, category, members, subgroup="all movers"):
        if not members:
            return
        entry = {"grouping": kind, "category": category, "subgroup": subgroup, "n": len(members), "measures": {}}
        for m in (*MEASURES, "rmsd"):
            v = np.array([value(r, m) for r in members], float)
            entry["measures"][m] = {"median": float(np.median(v)), "mean": float(v.mean()),
                                    "q1": float(np.percentile(v, 25)), "q3": float(np.percentile(v, 75)),
                                    "min": float(v.min()), "max": float(v.max())}
        entries.append(entry)

    for kind in ("rotation angle", "closure or twist", "NN-changed fraction"):
        for category in sorted({c[kind] for c in cats.values()}):
            in_category = [r for r in movers if cats[id(r)][kind] == category]
            add(kind, category, in_category)
            for label, where in GROUPS[:2]:                       # X-ray and cryo-EM, apart
                add(kind, category, [r for r in in_category if where(r)], label)
    for label, subs in GROUPS:
        add("overall", "movers", pick(rows, "mover", subs), label)
        add("overall", "same-state controls", pick(rows, "control", subs), label)

    # one vote per family, and with the fold groups counted once each
    def macro(members):
        out = {}
        for m in MEASURES:
            by_fold = {}
            for r in members:
                by_fold.setdefault(r["fold_group"] or r["family"], []).append(value(r, m))
            out[m] = {"per_family": float(np.mean([value(r, m) for r in members])),
                      "per_fold_group": float(np.mean([np.mean(v) for v in by_fold.values()])),
                      "families": len(members), "fold_groups": len(by_fold)}
        return out
    macros = {label: macro(pick(rows, "mover", subs)) for label, subs in GROUPS if pick(rows, "mover", subs)}
    return {"entries": entries, "macro": macros, "categories": {r["family"]: cats[id(r)] for r in movers}}


def correlations(rows):
    from scipy.stats import spearmanr
    out = []
    movers = pick(rows, "mover", ALL)
    everything = [r for r in rows if r["role"] in ("mover", "control")]
    targets = {
        "global Cα RMSD": lambda r: r["geometry"]["ca_rmsd_unmasked"],
        "rotation angle": lambda r: r["geometry"]["domains"]["angle_deg"] if r["geometry"]["domains"]["found"] else None,
        "NN-changed fraction": lambda r: r["geometry"]["nn_changed_fraction"]}
    for target, getter in targets.items():
        for label, members in (("movers", movers), ("X-ray movers", [r for r in movers if r["subgroup"] == "xray"]),
                               ("cryo-EM movers", [r for r in movers if r["subgroup"] == "em"]), ("movers + controls", everything)):
            if target == "rotation angle" and label == "movers + controls":
                continue
            have = [r for r in members if getter(r) is not None]
            if len(have) < 5:
                out.append({"against": target, "set": label, "n": len(have), "estimable": False})
                continue
            x = [getter(r) for r in have]
            cell = {"against": target, "set": label, "n": len(have), "estimable": True}
            for m in MEASURES:
                rho, p = spearmanr(x, [value(r, m) for r in have])
                cell[m] = {"rho": float(rho), "p": float(p)}
            out.append(cell)
    return out


# -- 4. checks made after the scores had been seen -----------------------------------------
# The README names evaluations 1 to 3. These were added after the first look at the tables,
# because the floor of the controls rises with the resolution of the structures and the movers
# are of worse resolution than the controls. They are descriptive, they decide nothing, and the
# report says they are post hoc.

CALIPER = 0.3                                   # Å, resolution matching of a mover to a control


def worse_resolution(manifest):
    out = {}
    for r in manifest:
        try:
            out[r["pair_id"]] = max(float(r["resolution_a"]), float(r["resolution_b"]))
        except (KeyError, ValueError):
            pass
    return out


def caliper_pairs(movers, controls):
    """Each mover, in order of resolution then id, takes the unused control nearest in
    resolution, if within CALIPER. Deterministic."""
    used, pairs = set(), []
    for m in sorted(movers, key=lambda r: (r["resolution"], r["_id"])):
        best = min(((abs(c["resolution"] - m["resolution"]), i) for i, c in enumerate(controls) if i not in used), default=None)
        if best is not None and best[0] <= CALIPER:
            used.add(best[1])
            pairs.append((m, controls[best[1]]))
    return pairs


def post_hoc(rows, manifest):
    from scipy.stats import spearmanr
    res = worse_resolution(manifest)
    for r in rows:
        r["resolution"] = res.get(r["_id"])
    out = {"resolution": {}, "spearman": [], "strata": [], "detection": []}
    xray = [r for r in rows if r["subgroup"] == "xray" and r["resolution"] is not None]
    for sub, group in (("xray", xray), ("em", [r for r in rows if r["subgroup"] == "em" and r["resolution"] is not None])):
        for role in ("control", "mover"):
            v = [r["resolution"] for r in group if r["role"] == role]
            if v:
                out["resolution"][f"{sub} {role}"] = {"n": len(v), "median": float(np.median(v)), "range": [min(v), max(v)]}

    def rho(label, group, a, b):
        have = [r for r in group if a(r) is not None and b(r) is not None]
        if len(have) < 8:
            return
        x, p = spearmanr([a(r) for r in have], [b(r) for r in have])
        out["spearman"].append({"set": label, "n": len(have), "rho": float(x), "p": float(p)})

    resolution = lambda r: r["resolution"]                                            # noqa: E731
    for label, group in (("X-ray controls", [r for r in xray if r["role"] == "control"]), ("X-ray movers", [r for r in xray if r["role"] == "mover"])):
        for m in ("latent", "flip", "jaccard", "descriptor"):
            rho(f"{label}: {LABEL[m]} against resolution", group, lambda r, m=m: value(r, m), resolution)
    movers = [r for r in xray if r["role"] == "mover"]
    rho("X-ray movers: Cα RMSD against resolution", movers, lambda r: value(r, "rmsd"), resolution)
    rho("X-ray movers: NN-changed fraction against resolution", movers, lambda r: r["geometry"]["nn_changed_fraction"], resolution)
    rho("X-ray movers: NN-changed fraction against Cα RMSD", movers, lambda r: r["geometry"]["nn_changed_fraction"], lambda r: value(r, "rmsd"))
    rho("X-ray movers: latent z against Cα RMSD", movers, lambda r: value(r, "latent"), lambda r: value(r, "rmsd"))

    ctr = [r for r in xray if r["role"] == "control"]
    strata = [("X-ray, all", movers, ctr),
              ("X-ray, both entries at 2.2 Å or better", [r for r in movers if r["resolution"] <= 2.2], [r for r in ctr if r["resolution"] <= 2.2]),
              ("X-ray, both entries at 2.0 Å or better", [r for r in movers if r["resolution"] <= 2.0], [r for r in ctr if r["resolution"] <= 2.0])]
    matched = caliper_pairs(movers, ctr)
    for label, mv, cv in strata:
        cell = {"set": label, "movers": len(mv), "controls": len(cv), "auc": {}}
        for m in (*MEASURES, "rmsd"):
            cell["auc"][m] = hb.auc_with_interval([value(r, m) for r in mv], [value(r, m) for r in cv])
        out["strata"].append(cell)
    cell = {"set": f"X-ray, each mover with the control nearest in resolution (within {CALIPER} Å, one control used once)",
            "movers": len(matched), "controls": len(matched), "auc": {}, "wins": {}}
    for m in (*MEASURES, "rmsd"):
        cell["auc"][m] = hb.auc_with_interval([value(a, m) for a, _ in matched], [value(b, m) for _, b in matched])
        cell["wins"][m] = int(sum(value(a, m) > value(b, m) for a, b in matched))
    out["strata"].append(cell)

    for sub, name in (("xray", "X-ray"), ("em", "cryo-EM")):
        mv, cv = pick(rows, "mover", lambda r, sub=sub: r["subgroup"] == sub), pick(rows, "control", lambda r, sub=sub: r["subgroup"] == sub)
        for m in (*MEASURES, "rmsd"):
            c = np.array([value(r, m) for r in cv])
            top, p90 = float(c.max()), float(np.sort(c)[max(0, int(np.ceil(0.9 * len(c))) - 1)])
            vals = [value(r, m) for r in mv]
            out["detection"].append({"set": name, "measure": m, "movers": len(mv), "controls": len(cv), "control_max": top,
                                     "above_max": int(sum(v > top for v in vals)), "control_p90": p90, "above_p90": int(sum(v > p90 for v in vals))})
    return out


# -- tables and files ----------------------------------------------------------------

def make_tables(rows, manifest, ev):
    t = {}
    # pairs and exclusions
    counts = {}
    for r in manifest:
        key = (r["role"], r["subgroup"])
        c = counts.setdefault(key, {"proposed": 0, "included": 0, "scored": 0})
        c["proposed"] += 1
        c["included"] += r["included"] == "yes"
    for r in rows:
        counts[(r["role"], r["subgroup"])]["scored"] += 1
    t["pairs"] = table(["role", "subgroup", "proposed", "pass every rule", "scored"],
                       [[k[0], {"xray": "X-ray", "em": "cryo-EM"}[k[1]], v["proposed"], v["included"], v["scored"]]
                        for k, v in sorted(counts.items(), key=lambda kv: (kv[0][0] != "mover", kv[0][1]))])
    # floors
    rowsf = []
    for (role, label), cell in ev["floors"].items():
        for m in ("flip", "latent", "codeword", "jaccard", "descriptor", "rmsd"):
            c = cell[m]
            rowsf.append([label, "same-state controls" if role == "control" else "movers", c["n"], LABEL[m],
                          f"{f(c['median'])} ({f(c['q1'])}–{f(c['q3'])})", f"{f(c['min'])}–{f(c['max'])}"])
    t["floors"] = table(["group", "pairs", "n", "measure (whole-protein mean)", "median (IQR)", "range"], rowsf)
    # AUC of the mean
    aucs = {(a["group"], a["statistic"], a["measure"]): a for a in ev["separation"]["auc"]}
    rowsa = []
    for label, _ in GROUPS + SENSITIVITY:
        for m in ("rmsd", "latent", "flip", "codeword", "jaccard", "descriptor"):
            cells = []
            for stat in hb.SUMMARIES:
                a = aucs.get((label, stat, m))
                cells.append("–" if a is None else
                             ("not estimated" if not a["estimable"] else f"{a['auc']:.2f} ({a['interval'][0]:.2f}–{a['interval'][1]:.2f})"))
            first = aucs[(label, "mean", m)]
            rowsa.append([label, f"{first['movers']} / {first['controls']}", LABEL[m], *cells])
    t["auc"] = table(["group", "movers / controls", "measure", "AUC of the mean", "AUC of the median", "AUC of the 90th pct"], rowsa)
    rowsv = [[v["group"], LABEL[v["versus"]],
              "–" if not v["estimable"] else f"{v['auc']:.2f}", "–" if not v["estimable"] else f"{v['auc_other']:.2f}",
              "–" if not v["estimable"] else f"{v['difference']:+.3f} ({v['difference_interval'][0]:+.3f} to {v['difference_interval'][1]:+.3f})",
              v["verdict"]] for v in ev["separation"]["verdicts"]]
    t["verdicts"] = table(["group", "latent z against", "AUC z", "AUC other", "difference (95% bootstrap)", "verdict"], rowsv)
    # localization
    for which, name in (("hinge_vs_unchanged", "loc_b"), ("moving_vs_rigid", "loc_a")):
        rowsl, rowsd = [], []
        for label, _ in GROUPS:
            loc = ev[which][label]
            for m in SHOWN:
                s_ = loc["summary"][m]
                mark = " (by construction)" if which == "moving_vs_rigid" and m in NO_NETWORK else ""
                rowsl.append([label, LABEL[m] + mark, s_["n"], f(s_["median_auc"]), f"{f(s_['q1'])}–{f(s_['q3'])}",
                              f(s_["median_ratio"], "{:.1f}")])
            for m in ("flip", "codeword", "jaccard", "descriptor"):
                v = loc["verdicts"][m]
                rowsd.append([label, LABEL[m], v.get("proteins", "–"),
                              "–" if not v.get("estimable") else f"{v['mean']:+.3f} ({v['interval'][0]:+.3f} to {v['interval'][1]:+.3f})",
                              v["verdict"]])
        t[name] = table(["movers", "measure", "movers estimable", "median AUC", "IQR", "median fold-enrichment"], rowsl)
        t[name + "_verdicts"] = table(["movers", "latent z against", "n", "mean difference of AUC (95% bootstrap)", "verdict"], rowsd)
    rowsr = []
    for cell in ev["rigid"]:
        for m in ("latent", "flip", "codeword", "descriptor", "jaccard"):
            c = cell["measures"][m]
            rowsr.append([cell["group"], f"{cell['movers']} / {cell['controls']}", LABEL[m] + (" (0 by construction)" if m == "jaccard" else ""),
                          f(c["median_movers"], "{:.3f}"), f(c["median_controls"], "{:.3f}"),
                          "not estimated" if not c["estimable"] else f"{c['auc']:.2f} ({c['interval'][0]:.2f}–{c['interval'][1]:.2f})"])
    t["rigid"] = table(["group", "movers / controls", "measure", "median over movers' cores", "median over controls' cores", "AUC mover vs control"], rowsr)
    rowsv2 = [[cell["group"], LABEL[m], "–" if not v["estimable"] else f"{v['difference']:+.3f} ({v['difference_interval'][0]:+.3f} to {v['difference_interval'][1]:+.3f})", v["verdict"]]
              for cell in ev["rigid"] for m, v in cell["verdicts"].items()]
    t["rigid_verdicts"] = table(["group", "latent z against", "difference in AUC (95% bootstrap)", "verdict"], rowsv2)
    # by type
    rowst = []
    for e in ev["types"]["entries"]:
        if e["grouping"] == "overall":
            continue
        z, fl = e["measures"]["latent"], e["measures"]["flip"]
        rowst.append([e["grouping"], e["category"], {"all movers": "both"}.get(e["subgroup"], e["subgroup"]), e["n"], f"{f(z['median'])} ({f(z['min'])}–{f(z['max'])})",
                      f"{f(fl['median'])} ({f(fl['min'])}–{f(fl['max'])})",
                      f"{f(e['measures']['jaccard']['median'], '{:.3f}')}", f(e["measures"]["descriptor"]["median"]),
                      f(e["measures"]["rmsd"]["median"])])
    t["types"] = table(["grouping", "category", "movers", "n", "latent z: median (range)", "L0 flip: median (range)", "Jaccard median", "descriptor median", "Cα RMSD median"], rowst)
    rowsm = []
    for label, cell in ev["types"]["macro"].items():
        for m in SHOWN:
            c = cell[m]
            rowsm.append([label, LABEL[m], c["families"], f(c["per_family"], "{:.3f}"), c["fold_groups"], f(c["per_fold_group"], "{:.3f}")])
    t["macro"] = table(["movers", "measure", "families", "macro-average, one vote per family", "fold groups", "with fold groups as one vote"], rowsm)
    rowsc = []
    for c in ev["correlations"]:
        if not c["estimable"]:
            rowsc.append([c["against"], c["set"], c["n"], "not estimable", "", "", "", ""])
            continue
        rowsc.append([c["against"], c["set"], c["n"]] + [f"{c[m]['rho']:+.2f} (p {c[m]['p']:.3f})" for m in ("latent", "flip", "codeword", "jaccard", "descriptor")])
    t["correlations"] = table(["against", "over", "n", "latent z", "L0 flip", "L0 codeword", "Jaccard", "descriptor"], rowsc)
    ph = ev["post_hoc"]
    t["posthoc_resolution"] = table(["pairs", "n", "resolution of the worse of the two entries, median (range) Å"],
                                    [[k, v["n"], f"{v['median']:.2f} ({v['range'][0]:.2f} to {v['range'][1]:.2f})"] for k, v in ph["resolution"].items()])
    t["posthoc_spearman"] = table(["set", "n", "Spearman ρ (p)"], [[c["set"], c["n"], f"{c['rho']:+.2f} (p {c['p']:.3f})"] for c in ph["spearman"]])
    rows_s = []
    for c in ph["strata"]:
        cells = []
        for m in (*SHOWN, "rmsd"):
            a = c["auc"][m]
            cells.append("–" if not a["estimable"] else f"{a['auc']:.2f} ({a['interval'][0]:.2f}–{a['interval'][1]:.2f})")
        rows_s.append([c["set"], f"{c['movers']} / {c['controls']}"] + cells)
    t["posthoc_strata"] = table(["set", "movers / controls"] + [LABEL[m] for m in (*SHOWN, "rmsd")], rows_s)
    t["posthoc_detection"] = table(["set", "measure", "movers", "above the largest control value", "above the controls' 90th percentile"],
                                   [[d["set"], LABEL[d["measure"]], d["movers"],
                                     f"{d['above_max']} (> {d['control_max']:.3g})", f"{d['above_p90']} (> {d['control_p90']:.3g})"] for d in ph["detection"]])
    # one compact row per protein
    rowsp = []
    for r in sorted(rows, key=lambda r: (r["role"] != "mover", r["subgroup"], r["family"].lower())):
        g = r["geometry"]
        d = g["domains"]
        w = r["whole"]
        rowsp.append([r["role"][:3], {"xray": "X", "em": "EM"}[r["subgroup"]], r["family"][:26], "/".join(r["entries"]), r["unmasked"],
                      f(g["ca_rmsd_unmasked"], "{:.1f}"), f(d["angle_deg"], "{:.0f}") if d["found"] else "none",
                      f(g["nn_changed_fraction"]), f(w["latent"]["mean"]), f(w["flip"]["mean"]), f(w["codeword"]["mean"]),
                      f(w["jaccard"]["mean"], "{:.3f}"), f(w["descriptor"]["mean"])])
    t["proteins"] = table(["role", "", "family", "entries", "residues", "RMSD Å", "angle°", "NN-changed", "z", "flip", "codeword", "Jaccard", "descriptor"], rowsp)
    return t


def long_rows(ev):
    """Every AUC, decision and correlation as one long table: evaluations.csv."""
    out = []
    for a in ev["separation"]["auc"]:
        out.append({"evaluation": "1 whole-protein AUC", "group": a["group"], "statistic": a["statistic"], "measure": a["measure"],
                    "n_movers": a.get("movers"), "n_controls": a.get("controls"), "value": a.get("auc"),
                    "low": (a.get("interval") or [None, None])[0], "high": (a.get("interval") or [None, None])[1]})
    for v in ev["separation"]["verdicts"]:
        out.append({"evaluation": "1 latent minus other, AUC", "group": v["group"], "statistic": "mean", "measure": v["versus"],
                    "n_movers": v.get("movers"), "n_controls": v.get("controls"), "value": v.get("difference"),
                    "low": (v.get("difference_interval") or [None, None])[0], "high": (v.get("difference_interval") or [None, None])[1],
                    "verdict": v["verdict"]})
    for which in ("hinge_vs_unchanged", "moving_vs_rigid"):
        for label, cell in ev[which].items():
            for m, s in cell["summary"].items():
                out.append({"evaluation": f"2 localization {which}", "group": label, "statistic": "median AUC (low, high = IQR)", "measure": m,
                            "n_movers": s["n"], "value": s["median_auc"], "low": s["q1"], "high": s["q3"]})
            for m, v in cell["verdicts"].items():
                out.append({"evaluation": f"2 localization {which}, latent minus other", "group": label, "statistic": "mean of AUC differences",
                            "measure": m, "n_movers": v.get("proteins"), "value": v.get("mean"),
                            "low": (v.get("interval") or [None, None])[0], "high": (v.get("interval") or [None, None])[1], "verdict": v["verdict"]})
    for cell in ev["rigid"]:
        for m, c in cell["measures"].items():
            out.append({"evaluation": "2 rigid cores, mover vs control AUC", "group": cell["group"], "statistic": "mean over core", "measure": m,
                        "n_movers": c.get("movers"), "n_controls": c.get("controls"), "value": c.get("auc"),
                        "low": (c.get("interval") or [None, None])[0], "high": (c.get("interval") or [None, None])[1]})
        for m, v in cell["verdicts"].items():
            out.append({"evaluation": "2 rigid cores, latent minus other, AUC", "group": cell["group"], "statistic": "mean over core", "measure": m,
                        "n_movers": v.get("movers"), "n_controls": v.get("controls"), "value": v.get("difference"),
                        "low": (v.get("difference_interval") or [None, None])[0], "high": (v.get("difference_interval") or [None, None])[1],
                        "verdict": v["verdict"]})
    for c in ev["correlations"]:
        if c["estimable"]:
            for m in MEASURES:
                out.append({"evaluation": "3 Spearman correlation", "group": c["set"], "statistic": f"rho against {c['against']}",
                            "measure": m, "n_movers": c["n"], "value": c[m]["rho"], "low": c[m]["p"], "high": None})
    return out


def write_csvs(out_dir: Path, rows, ev):
    per_columns = ["pair_id", "role", "subgroup", "family", "entry_a", "entry_b", "chain_a", "chain_b", "residues_aligned", "residues_unmasked",
                   "ca_rmsd_unmasked_A", "nn_changed_fraction", "hinge_residues", "moving_residues", "rigid_residues", "domain_found", "domain_angle_deg",
                   "closure_share", "n_dynamic_domains", "domain_ratio"]
    for m in MEASURES:
        per_columns += [f"{m}_{s}" for s in hb.SUMMARIES]
    for which, tag in (("moving_vs_rigid", "locA"), ("hinge_vs_unchanged", "locB")):
        per_columns += [f"{tag}_{m}_auc" for m in MEASURES] + [f"{tag}_{m}_fold" for m in MEASURES]
    per_columns += [f"rigid_core_{m}" for m in MEASURES]
    with open(out_dir / "per_protein_results.csv", "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=per_columns)
        w.writeheader()
        for pid, r in rows_with_ids(rows):
            g, d = r["geometry"], r["geometry"]["domains"]
            line = {"pair_id": pid, "role": r["role"], "subgroup": r["subgroup"], "family": r["family"], "entry_a": r["entries"][0],
                    "entry_b": r["entries"][1], "chain_a": r["chains"][0], "chain_b": r["chains"][1], "residues_aligned": r["residues"],
                    "residues_unmasked": r["unmasked"], "ca_rmsd_unmasked_A": round(g["ca_rmsd_unmasked"], 3),
                    "nn_changed_fraction": round(g["nn_changed_fraction"], 4), "hinge_residues": g["class_sizes"]["hinge"],
                    "moving_residues": g["class_sizes"]["moving"], "rigid_residues": g["class_sizes"]["rigid"],
                    "domain_found": d["found"], "domain_angle_deg": d["angle_deg"], "closure_share": d["closure_share"],
                    "n_dynamic_domains": d["n_dynamic_domains"], "domain_ratio": d["ratio"]}
            for m in MEASURES:
                for s in hb.SUMMARIES:
                    line[f"{m}_{s}"] = round(r["whole"][m][s], 5)
            for which, tag in (("moving_vs_rigid", "locA"), ("hinge_vs_unchanged", "locB")):
                loc = r["localisation"][which]
                for m in MEASURES:
                    if loc.get("estimable"):
                        line[f"{tag}_{m}_auc"] = round(loc["measures"][m]["auc"], 4)
                        line[f"{tag}_{m}_fold"] = None if loc["measures"][m]["ratio"] is None else round(loc["measures"][m]["ratio"], 3)
            core = r["localisation"]["rigid_core"]
            if core:
                for m in MEASURES:
                    line[f"rigid_core_{m}"] = round(core[m], 5)
            w.writerow({k: ("" if v is None else v) for k, v in line.items()})
    with open(out_dir / "summary_by_type.csv", "w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["grouping", "category", "subgroup", "n", "measure", "median", "mean", "q1", "q3", "min", "max"])
        for e in ev["types"]["entries"]:
            for m, c in e["measures"].items():
                w.writerow([e["grouping"], e["category"], e["subgroup"], e["n"], m] + [round(c[k], 5) for k in ("median", "mean", "q1", "q3", "min", "max")])
        for label, cell in ev["types"]["macro"].items():
            for m, c in cell.items():
                w.writerow(["macro-average", "one vote per family", label, c["families"], m, "", round(c["per_family"], 5), "", "", "", ""])
                w.writerow(["macro-average", "fold groups as one vote", label, c["fold_groups"], m, "", round(c["per_fold_group"], 5), "", "", "", ""])
    keys = ["evaluation", "group", "statistic", "measure", "n_movers", "n_controls", "value", "low", "high", "verdict"]
    with open(out_dir / "evaluations.csv", "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=keys)
        w.writeheader()
        for line in long_rows(ev):
            w.writerow({k: ("" if line.get(k) is None else (round(line[k], 5) if isinstance(line.get(k), float) else line[k])) for k in keys})


_ids = {}


def rows_with_ids(rows):
    return [(r["_id"], r) for r in rows]


def report(out_dir: Path, here: Path, manifest_path: Path, frozen_path: Path) -> int:
    scores = json.loads((out_dir / "scores.result.json").read_text())
    with open(manifest_path, newline="") as handle:
        manifest = list(csv.DictReader(handle))
    frozen = json.loads(frozen_path.read_text())
    rows = []
    for pid, r in scores["pairs"].items():
        if r["status"] == "scored":
            rows.append({**r, "_id": pid})
    if not rows:
        raise SystemExit("no pair was scored")
    for subgroup in ("xray", "em"):
        by_role = {role: {r["cluster30"] for r in rows if r["subgroup"] == subgroup and r["role"] == role}
                   for role in ("mover", "control")}
        shared = by_role["mover"] & by_role["control"]
        for r in rows:
            if r["subgroup"] == subgroup:
                r["matched"] = r["cluster30"] in shared
    ev = {"floors": floors(rows), "separation": separation(rows), "hinge_vs_unchanged": localisation(rows, "hinge_vs_unchanged"),
          "moving_vs_rigid": localisation(rows, "moving_vs_rigid"), "rigid": rigid_cores(rows), "types": by_type(rows),
          "correlations": correlations(rows), "post_hoc": post_hoc(rows, manifest)}
    write_csvs(out_dir, rows, ev)
    tables = make_tables(rows, manifest, ev)
    (out_dir / "evaluations.result.json").write_text(json.dumps(
        {"experiment": scores["experiment"], "stage": "report", "ensembles": [], "no_frames_because": scores["no_frames_because"],
         "manifest_sha256": frozen["sha256"], "model": scores["model"],
         "floors": {f"{k[0]} / {k[1]}": v for k, v in ev["floors"].items()}, "separation": ev["separation"],
         "localisation": {k: ev[k] for k in ("hinge_vs_unchanged", "moving_vs_rigid")}, "rigid_cores": ev["rigid"],
         "types": ev["types"], "correlations": ev["correlations"], "post_hoc": ev["post_hoc"], "incomplete": [p for p, r in scores["pairs"].items() if r["status"] != "scored"]},
        indent=1, default=str))
    template = here / "report_text.md"
    text = template.read_text() if template.is_file() else "\n\n".join(f"## {k}\n\n{{{{{k}}}}}" for k in tables)
    text = re.sub(r"\{\{(\w+)\}\}", lambda m: tables.get(m.group(1), f"**missing table {m.group(1)}**"), text)
    (out_dir / "report.md").write_text(text)
    missing = re.findall(r"missing table (\w+)", text)
    print(f"wrote report.md, per_protein_results.csv, summary_by_type.csv, evaluations.csv ({len(rows)} pairs scored)"
          + (f"; MISSING TABLES {missing}" if missing else ""))
    return 0
