"""The report of experiment 09: tables from the result files, and the prose of `report_text.md` with every number in it filled from them.

    python -I run.py report      ->  results/09-arxiv-closure/report.md

`report_text.md` holds the prose. A `{{table:NAME}}` in it is replaced by a table made here from the stored results; a `{{a.b.c}}` is replaced by the
value at that path of `values()`, and a path that is not there stops the build, so a number in the prose cannot drift from the file it came from.
Nothing here scores or fits anything: differences and shares of differences are the only arithmetic, and a number that is not in a file is a dash.
"""

from __future__ import annotations

import csv
import re

import numpy as np

DEPTH_FLIP = ("flip", "flip2", "flip3")
DEPTH_CW = ("codeword", "cw2", "cw3")
NAMES = {"flip": "L0 flip", "flip2": "L0+L1 flip", "flip3": "L0+L1+L2 flip", "codeword": "c0", "cw2": "c0+c1", "cw3": "c0+c1+c2",
         "latent": "latent", "jaccard": "Jaccard", "descriptor": "descriptor", "z_pool": "z_pool"}
MIDPOINT_RULE_NEIGHBOUR_SHARE = 25.0            # README 1.2: 25 times the chance of landing in the 10 nearest codes
TITLES = {"adk": "AdK", "arf6": "ARF6", "livbp": "LIVBP", "eftu": "EF-Tu", "pgk": "PGK"}


def f(x, nd=3, sign=False):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "-"
    if isinstance(x, str):
        return x
    return f"{x:+.{nd}f}" if sign else f"{x:.{nd}f}"


def interval(lo, hi, nd=3, sign=False):
    return f"[{f(lo, nd, sign)}, {f(hi, nd, sign)}]"


def table(headers, rows, align=None):
    align = align or ["l"] + ["r"] * (len(headers) - 1)
    rule = ["---:" if a == "r" else ":---" for a in align]
    out = ["| " + " | ".join(headers) + " |", "|" + "|".join(rule) + "|"]
    out += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(out) + "\n"


def csv_rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


# ======================================================================================================================
# what the report reads
# ======================================================================================================================

def load(C) -> dict:
    out = {"closing": C.read(C.OUT / "rvq_md_contrasts.result.json"), "md": C.read(C.OUT / "rvq_md_scores.result.json"),
           "chance": C.read(C.OUT / "rvq_chance.result.json"), "all": C.read(C.OUT / "rvq04_analysis_all.result.json")["groups"],
           "nov": C.read(C.OUT / "rvq04_analysis_without_overlap.result.json")["groups"], "holm": C.read(C.OUT / "holm.result.json"),
           "splits": C.read(C.OUT / "exp04_splits.result.json"), "gap": C.read(C.OUT / "exp08_chain_gap_note.result.json"),
           "static": C.read(C.OUT / "rvq04_scores.result.json"), "atlas": C.read(C.OUT / "atlas_floors.result.json")}
    path = C.OUT / "tokenizers.result.json"
    out["tok"] = C.read(path)["tokenizers"] if path.exists() else {}
    out["splits_auc"] = csv_rows(C.OUT / "exp04_splits_auc.csv")
    out["splits_labels"] = csv_rows(C.OUT / "exp04_splits_labels.csv")
    return out


def status_04(diff: dict, base: dict) -> str:
    """The README's rule for experiment 04: closed if the label is not `adds`; narrowed if it still is and the difference is at most half of depth 1's."""
    if diff["verdict"] != "adds":
        return "closed"
    return "narrowed" if base["verdict"] == "adds" and diff["difference"] <= 0.5 * base["difference"] and diff is not base else "not closed"


def ensembits_resolution(C, data) -> dict:
    """The Spearman correlation of Ensembits' own pair means with the worse of the two resolutions, by the same rule as `part2` (for the same pairs)."""
    from scipy.stats import spearmanr
    manifest = {r["pair_id"]: r for r in csv_rows(C.EXP04 / "pairs_manifest.csv") if r["included"] == "yes"}
    out = {}
    for role in ("control", "mover"):
        rows = []
        for pair in data["static"]["pairs"].values():
            if pair["role"] != role or pair["subgroup"] != "xray":
                continue
            m = manifest[pair["pair_id"]]
            try:
                res = max(float(m["resolution_a"]), float(m["resolution_b"]))
            except ValueError:
                continue
            rows.append((res, pair["whole"]["flip"]["mean"], pair["whole"]["latent"]["mean"]))
        a = np.array(rows)
        out[role + "s"] = {"n": len(rows), "flip": float(spearmanr(a[:, 1], a[:, 0])[0]), "latent": float(spearmanr(a[:, 2], a[:, 0])[0])}
    return out


def values(C, data) -> dict:
    V = {"closing": {}, "e04": {}, "md": {}, "mdrange": {}, "fd": {}, "holm": {}, "tok": {}, "ens": {}, "split": {}}
    # -- the MD closing table
    for scope in ("blind", "all"):
        rows = data["closing"][f"closing_{scope}"]
        for r in rows:
            V["closing"].setdefault(scope, {}).setdefault(r["at"], {})[r["token"]] = {
                "label": r["label"], "even": r["even_label"], "gap": f(r["macro_gap_latent_minus_token"], 3, True),
                "share": f(r["share_of_the_level_0_gap"], 2), "state": r["gap_state"]}
    # -- experiment 04
    for group in ("X-ray", "cryo-EM"):
        g = data["all"][group]
        base = {"flip": g["difference"]["flip"], "codeword": g["difference"]["codeword"]}
        cell = {}
        for m, a in g["auc"].items():
            d = g["difference"].get(m)
            e = {"auc": f(a["auc"]), "lo": f(a["interval"][0]), "hi": f(a["interval"][1]), "floor": f(g["floor"][m]["median"]),
                 "chance": f(data["chance"]["experiment_04"][group].get(m, {}).get("chance_flip"))}
            if d:
                family = "flip" if m in DEPTH_FLIP else "codeword" if m in DEPTH_CW else None
                e.update({"diff": f(d["difference"], 3, True), "dlo": f(d["difference_interval"][0], 3, True), "dhi": f(d["difference_interval"][1], 3, True),
                          "verdict": d["verdict"]})
                if family:
                    e["status"] = "closed" if d["verdict"] != "adds" else ("not closed" if m == family else status_04(d, base[family]))
            cell[m] = e
        V["e04"][group] = cell
    # -- the MD floors, held-out score and decided share at each P, with the range over the five proteins
    for key, p in data["md"]["proteins"].items():
        V["md"][key] = {}
        for at in ("P1", "P5", "P10"):
            fl, ho = p["choices"][at]["floors"], p["choices"][at]["held_out"]
            V["md"][key][at] = {m: {"floor": f(fl[m]["same_mean"]), "held": f(ho[m]["score"]), "decided": f(ho[m]["decided"], 2)} for m in fl if m in ho}
    for at in ("P1", "P5", "P10"):
        for m in ("flip", "flip2", "flip3", "codeword", "cw2", "cw3", "latent"):
            for field, name in (("same_mean", "floor"), ("score", "held")):
                v = [(p["choices"][at]["floors"][m]["same_mean"] if field == "same_mean" else p["choices"][at]["held_out"][m]["score"]) for p in data["md"]["proteins"].values()]
                V["mdrange"].setdefault(at, {}).setdefault(m, {})[name] = f"{min(v):.2f} to {max(v):.2f}"
            d = [p["choices"][at]["held_out"][m]["decided"] for p in data["md"]["proteins"].values()]
            V["mdrange"][at][m]["decided"] = f"{min(d):.2f} to {max(d):.2f}"
        ch = [data["chance"]["md"][k][at]["flip3"]["chance_flip"] for k in data["chance"]["md"]]
        V["mdrange"][at]["chance_flip3"] = f"{min(ch):.3f} to {max(ch):.3f}"
    # -- how far a flip goes
    sc = data["md"]["codebook_scales"]
    V["fd"]["nearest"], V["fd"]["pair"], V["fd"]["midpoint"] = f(sc["nearest"], 2), f(sc["pair"], 2), f(sc["midpoint"], 2)
    for group in ("X-ray", "cryo-EM"):
        fd = data["all"][group]["flip_distance"]
        for role in ("control", "mover"):
            s = fd[role]
            V["fd"].setdefault(group, {})[role] = {"flips": f"{s['flips']:,}", "rate": f(s["flip_rate"]), "median": f(s["distance_median"], 2), "q1": f(s["distance_q1"], 2),
                                                   "q3": f(s["distance_q3"], 2), "r1": f(s["share_rank_le_1"], 3), "r3": f(s["share_rank_le_3"], 3), "r10": f(s["share_rank_le_10"], 3),
                                                   "pair_median": f(s["per_pair_median_distance"]["median"], 2), "kind": neighbour_kind(s, sc["midpoint"])}
        e = fd["mover_median_exceeds_control"]
        V["fd"][group]["exceeds"] = {"auc": f(e["auc"]), "lo": f(e["interval"][0]), "hi": f(e["interval"][1])}
    for at in ("P1", "P5", "P10"):
        same = [p["flip_distance"][at]["same_state"] for p in data["md"]["proteins"].values()]
        between = [p["flip_distance"][at]["between_state"] for p in data["md"]["proteins"].values()]
        V["fd"].setdefault("md", {})[at] = {
            "same_median": f"{min(s['distance_median'] for s in same):.2f} to {max(s['distance_median'] for s in same):.2f}",
            "same_r10": f"{min(s['share_rank_le_10'] for s in same):.2f} to {max(s['share_rank_le_10'] for s in same):.2f}",
            "between_median": f"{min(s['distance_median'] for s in between):.2f} to {max(s['distance_median'] for s in between):.2f}",
            "proteins_minor": str(sum(neighbour_kind(s, sc["midpoint"]) != "large" for s in same)),
            "proteins_neighbour": str(sum(neighbour_kind(s, sc["midpoint"]) == "neighbour-code flips" for s in same))}
        for tag, group in (("hinge", "between_state_hinge"), ("unchanged", "between_state_unchanged")):
            g = [p["flip_distance"][at][group] for p in data["md"]["proteins"].values()]
            V["fd"]["md"][at][f"{tag}_median"] = f"{min(x['distance_median'] for x in g):.2f} to {max(x['distance_median'] for x in g):.2f}"
            V["fd"]["md"][at][f"{tag}_r10"] = f"{min(x['share_rank_le_10'] for x in g):.2f} to {max(x['share_rank_le_10'] for x in g):.2f}"
        names = {"adk": "AdK", "arf6": "ARF6", "livbp": "LIVBP", "eftu": "EF-Tu", "pgk": "PGK"}
        per = {k: (p["flip_distance"][at]["between_state_hinge"], p["flip_distance"][at]["between_state_unchanged"]) for k, p in data["md"]["proteins"].items()}
        farther = [k for k, (h, u) in per.items() if h["distance_median"] > u["distance_median"]]
        V["fd"]["md"][at]["hinge_by_protein"] = ", ".join(f"{names[k]} {h['distance_median']:.2f}" for k, (h, u) in per.items())
        V["fd"]["md"][at]["hinge_n_by_protein"] = ", ".join(f"{names[k]} {h['flips']}" for k, (h, u) in per.items())
        V["fd"]["md"][at]["hinge_r10_by_protein"] = ", ".join(f"{names[k]} {h['share_rank_le_10']:.2f}" for k, (h, u) in per.items())
        V["fd"]["md"][at]["n_hinge_farther"] = str(len(farther))
        V["fd"]["md"][at]["hinge_not_farther"] = ", ".join(names[k] for k in per if k not in farther) or "none"
        V["fd"]["md"][at]["hinge_near_midpoint"] = ", ".join(names[k] for k, (h, u) in per.items() if h["distance_median"] > 0.9 * sc["midpoint"]) or "none"
    # -- Holm
    for t in data["holm"]["experiment_04"]:
        V["holm"][t["id"]] = {"effect": f(t["difference"], 3, True), "p": f"{t['p']:.4f}"}
    for t in data["holm"]["md"]:
        V["holm"][t["id"]] = {"effect": f(t["macro_gap_blind"], 3, True), "p": f"{t['fisher_blind']['p']:.5f}", "across": f"{t['across_proteins_blind']['p']:.3f}"}
    for t in data["holm"]["adjusted"]:
        V["holm"][t["id"]].update({"adj": f(t["holm_adjusted_all_15"], 4), "survives": "yes" if t["survives_all_15"] else "no"})
    V["holm"]["survivors"] = ", ".join(t["id"] for t in data["holm"]["adjusted"] if t["survives_all_15"])
    V["holm"]["n_survivors"] = str(sum(t["survives_all_15"] for t in data["holm"]["adjusted"]))
    V["holm"]["n_e04_survivors"] = str(sum(t["survives_all_15"] for t in data["holm"]["adjusted"] if t["id"].startswith("E")))
    # -- Exp 04 without overlap
    for group in ("X-ray", "cryo-EM"):
        g, n = data["all"][group], data["nov"][group]
        V["split"][group] = {"n_movers": str(n["movers"]), "n_controls": str(n["controls"]),
                             "max_auc_change": f(max(abs(n["auc"][m]["auc"] - g["auc"][m]["auc"]) for m in g["auc"]), 3),
                             "labels_changed": ", ".join(f"latent − {m}: {g['difference'][m]['verdict']} → {n['difference'][m]['verdict']}" for m in g["difference"]
                                                         if g["difference"][m]["verdict"] != n["difference"][m]["verdict"]) or "none"}
    # -- the other tokenizers
    ens = ensembits_resolution(C, data)
    V["ens"] = {"res_controls_flip": f(ens["controls"]["flip"], 2, True), "res_controls_latent": f(ens["controls"]["latent"], 2, True), "n_controls": str(ens["controls"]["n"])}
    for name, t in data["tok"].items():
        if t.get("status") != "scored":
            V["tok"][name] = {"status": t.get("status", "-")}
            continue
        x = t["groups"]["X-ray"]
        e = {"status": "scored", "chance_flip": f(t["chance_flip"], 4), "tokens_used": str(t["tokens_used"]), "pairs": str(t["pairs_scored"]),
             "floor_flip": f(x["floor"]["flip"]["median"], 2), "floor_flip_q": f"{x['floor']['flip']['q1']:.2f} to {x['floor']['flip']['q3']:.2f}",
             "auc_flip": f(x["auc"]["flip"]["auc"], 2)}
        if "latent" in x["floor"]:
            r = x["resolution"].get("controls", {})
            e.update({"floor_latent": f(x["floor"]["latent"]["median"], 2), "auc_latent": f(x["auc"]["latent"]["auc"], 2), "lmf": f(x["latent_minus_flip"]["difference"], 3, True),
                      "lmf_verdict": x["latent_minus_flip"]["verdict"], "rho_latent": f(r.get("latent", {}).get("rho"), 2, True), "rho_flip": f(r.get("flip", {}).get("rho"), 2, True)})
            e["same_pattern"] = pattern(t)
            for kind in ("flip", "latent"):
                e[f"rigid_{kind}"] = f(x["motion"]["rigid_domain"][kind]["auc"], 2)
                e[f"local_{kind}"] = f(x["motion"]["local"][kind]["auc"], 2)
            for key, tag in (("flip − Ensembits flip", "ff"), ("latent − Ensembits latent", "ll"), ("latent − Ensembits flip", "lf"), ("flip − Ensembits latent", "fl")):
                hit = x["against_ensembits"][f"{name} {key}"]
                e[f"vs_{tag}"], e[f"vs_{tag}_verdict"] = f(hit["difference"], 3, True), hit["verdict"]
            c = t["groups"]["cryo-EM"]
            e.update({"em_floor_flip": f(c["floor"]["flip"]["median"], 2), "em_auc_flip": f(c["auc"]["flip"]["auc"], 2), "em_auc_latent": f(c["auc"]["latent"]["auc"], 2),
                      "em_lmf": f(c["latent_minus_flip"]["difference"], 3, True), "em_lmf_verdict": c["latent_minus_flip"]["verdict"]})
        V["tok"][name] = e
    return V


def neighbour_kind(s: dict, midpoint: float) -> str:
    """README 1.2: minor if the median distance is at most the midpoint; neighbour-code flips if also at least 25 times the chance of landing in the ten nearest codes."""
    if s["distance_median"] is None:
        return "-"
    if s["distance_median"] > midpoint:
        return "large"
    return "neighbour-code flips" if s["share_rank_le_10"] >= MIDPOINT_RULE_NEIGHBOUR_SHARE * s["chance_rank_le_10"] else "minor"


def pattern(t: dict) -> str:
    """README Part 2: the three statements, each in X-ray: control `flip` floor >= 0.20; resolution rho of the controls' latent >= +0.3; latent not `loses` against flip."""
    x = t["groups"]["X-ray"]
    a = x["floor"]["flip"]["median"] >= 0.20
    r = x["resolution"].get("controls", {}).get("latent", {}).get("rho")
    b = r is not None and r >= 0.3
    c = x["latent_minus_flip"]["verdict"] != "loses"
    return f"floor {'yes' if a else 'no'}; resolution {'yes' if b else 'no'}; latent not behind flip {'yes' if c else 'no'}"


# ======================================================================================================================
# tables
# ======================================================================================================================

def t_closing(data, scope) -> str:
    out = []
    rows = {(r["family"], r["token"], r["at"]): r for r in data["closing"][f"closing_{scope}"]}
    for family, names in (("flip", DEPTH_FLIP), ("codeword", DEPTH_CW)):
        body = []
        for name in names:
            cells = []
            for at in ("P1", "P5", "P10"):
                r = rows[(family, name, at)]
                cells.append(f"`{r['label']}` {f(r['macro_gap_latent_minus_token'], 3, True)} ({f(r['share_of_the_level_0_gap'], 2)}) **{r['gap_state']}**")
            body.append([f"{NAMES[name]}"] + cells)
        out.append(f"*{'The flip' if family == 'flip' else 'The codeword distance'}: `latent` minus each depth, macro over the {'four blind proteins (ARF6, LIVBP, EF-Tu, PGK)' if scope == 'blind' else 'five proteins'}; "
                   f"label that survives a change of frames, macro gap, share of the level-0 gap, status*\n")
        out.append(table(["depth", "P = 1", "P = 5", "P = 10 (primary)"], body, ["l", "l", "l", "l"]))
    return "\n".join(out)


def t_closing_agree(V) -> str:
    rows = []
    for family, names in (("flip", DEPTH_FLIP), ("codeword", DEPTH_CW)):
        for name in names:
            md = V["closing"]["blind"]["P10"][name]
            e = V["e04"]["X-ray"][name]
            rows.append([f"{family}", NAMES[name], f"`{md['label']}` {md['gap']} → **{md['state']}**", f"`{e['verdict']}` {e['diff']} → **{e['status']}**",
                         "agree" if md["state"] == e["status"] else "**differ**"])
    return table(["family", "depth", "five-MD-protein blind macro, P = 10", "experiment 04, X-ray, whole-protein AUC", "the two readings"], rows, ["l", "l", "l", "l", "l"])


def t_e04(V) -> str:
    out = []
    for group in ("X-ray", "cryo-EM"):
        rows = []
        for m in ("latent",) + DEPTH_FLIP + DEPTH_CW + ("jaccard", "descriptor"):
            e = V["e04"][group][m]
            rows.append([NAMES[m], f"{e['auc']} {interval(e['lo'], e['hi'])}", f"{e.get('diff', '-')} {interval(e['dlo'], e['dhi']) if 'dlo' in e else ''}" if m != "latent" else "-",
                         f"`{e['verdict']}`" if 'verdict' in e else "-", e.get("status", "-"), e["floor"], e["chance"] if m in DEPTH_FLIP else "-"])
        out.append(f"*{group}, {V['_n'][group]}*\n")
        out.append(table(["measure", "AUC [95% interval]", "latent − measure [interval]", "label", "gap status", "control floor (median)", "chance flip"], rows, ["l", "r", "r", "l", "l", "r", "r"]))
    return "\n".join(out)


def t_md_depth(V) -> str:
    rows = []
    for key in ("adk", "arf6", "livbp", "eftu", "pgk"):
        for at in ("P1", "P10"):
            c = V["md"][key][at]
            rows.append([TITLES[key], at.replace("P", "P = ")] + [f"{c[m]['floor']} / {c[m]['held']}" for m in DEPTH_FLIP + DEPTH_CW + ("latent",)])
    return table(["protein", "frames"] + [NAMES[m] for m in DEPTH_FLIP + DEPTH_CW + ("latent",)], rows, ["l", "l"] + ["r"] * 7) + \
        "\nEach cell: same-state floor / held-out score. The floor of the flips is the mean share of residues whose code (tuple) differs between two replicas of one state; of the distances, their mean in codebook units. " \
        "The held-out score is the share of triples in which the same-state replica is the closer one (chance 0.5).\n"


def t_decided(V) -> str:
    rows = []
    for key in ("adk", "arf6", "livbp", "eftu", "pgk"):
        c = V["md"][key]["P10"]
        rows.append([TITLES[key]] + [c[m]["decided"] for m in ("flip", "flip2", "flip3", "codeword", "cw2", "cw3", "latent")])
    return table(["protein (P = 10)"] + [NAMES[m] for m in ("flip", "flip2", "flip3", "codeword", "cw2", "cw3", "latent")], rows) + \
        "\nThe share of residue-level decisions of the held-out test that were not ties: a flip that is 0 for both candidates cannot decide, and the deeper the flip the more often it is 1 for both.\n"


def t_level_leads(data) -> str:
    rows = []
    for r in csv_rows_macro(data):
        rows.append(r)
    return table(["deeper token", "against", "P", "label that survives a change of frames", "macro gap", "per protein"], rows, ["l", "l", "l", "l", "r", "l"])


def csv_rows_macro(data) -> list:
    return data.get("_level_rows", [])


def t_flipdist_04(V) -> str:
    rows = []
    for group in ("X-ray", "cryo-EM"):
        for role in ("control", "mover"):
            e = V["fd"][group][role]
            rows.append([group, role + "s", e["flips"], e["rate"], f"{e['median']} [{e['q1']}, {e['q3']}]", e["pair_median"], e["r1"], e["r3"], e["r10"], e["kind"]])
    note = (f"\nCodebook scales: nearest {V['fd']['nearest']}, midpoint {V['fd']['midpoint']}, median distance between two codes {V['fd']['pair']}. "
            f"Chance of landing in the 1, 3, 10 nearest codes: 0.0005, 0.0015, 0.0049.\n")
    ex = [f"{g}: AUC {V['fd'][g]['exceeds']['auc']} {interval(V['fd'][g]['exceeds']['lo'], V['fd'][g]['exceeds']['hi'])}" for g in ("X-ray", "cryo-EM")]
    return table(["data", "pairs", "flipped residues", "flip rate", "distance of a flip: median [q1, q3]", "median of the pairs' medians", "rank ≤ 1", "rank ≤ 3", "rank ≤ 10", "reading"],
                 rows, ["l", "l", "r", "r", "r", "r", "r", "r", "r", "l"]) + note + \
        "\nA mover's median flip distance exceeds a control's (AUC of the per-pair medians, pairs with at least 5 flips): " + "; ".join(ex) + ".\n"


def t_flipdist_md(data, V) -> str:
    rows = []
    mid = data["md"]["codebook_scales"]["midpoint"]
    for key, p in data["md"]["proteins"].items():
        for at in ("P1", "P10"):
            fd = p["flip_distance"][at]
            for group, label in (("same_state", "same state"), ("between_state", "between states"), ("between_state_hinge", "between, hinge residues"),
                                 ("between_state_unchanged", "between, unchanged residues")):
                s = fd[group]
                rows.append([TITLES[key], at.replace("P", "P = "), label, f"{s['flips']:,}", f(s["flip_rate"], 2), f(s["distance_median"], 2), f(s["share_rank_le_3"], 2),
                             f(s["share_rank_le_10"], 2), neighbour_kind(s, mid)])
    return table(["protein", "frames", "pairs of ensembles", "flips", "flip rate", "median distance", "rank ≤ 3", "rank ≤ 10", "reading"], rows, ["l", "l", "l", "r", "r", "r", "r", "r", "l"])


def t_localisation(data) -> str:
    rows = []
    for group in ("X-ray", "cryo-EM"):
        loc = data["all"][group]["localisation"]
        for m in ("latent",) + DEPTH_FLIP + DEPTH_CW + ("jaccard", "descriptor"):
            d = loc["difference"].get(m)
            rows.append([group, NAMES[m], f(loc["median_auc"][m]), f"{f(d['mean'], 3, True)} {interval(*d['interval'], sign=True)} `{d['verdict']}`" if d else "-"])
    return table(["data", "measure", "median per-mover AUC, hinge vs unchanged residues", "latent − measure, mean over movers [interval]"], rows, ["l", "l", "r", "l"]) + \
        f"\nOnly movers with both classes are read ({data['all']['X-ray']['localisation']['movers_estimable']} X-ray, {data['all']['cryo-EM']['localisation']['movers_estimable']} cryo-EM).\n"


def t_holm(data, V) -> str:
    rows = []
    adj = {t["id"]: t for t in data["holm"]["adjusted"]}
    for t in data["holm"]["experiment_04"]:
        a = adj[t["id"]]
        rows.append([t["id"], t["contrast"], f(t["difference"], 3, True), f"{t['p']:.4f}",
                     f"{a['holm_adjusted_all_15']:.4f}", f"{a['holm_adjusted_experiment_04_alone']:.4f}", "**yes**" if a["survives_all_15"] else "no"])
    for t in data["holm"]["md"]:
        a = adj[t["id"]]
        rows.append([t["id"], t["contrast"] + " (blind macro)", f(t["macro_gap_blind"], 3, True), f"{t['fisher_blind']['p']:.5f}", f"{a['holm_adjusted_all_15']:.4f}",
                     f"{a['holm_adjusted_md_alone']:.4f}", "**yes**" if a["survives_all_15"] else "no"])
    return table(["id", "contrast", "effect (difference of AUCs, or macro gap)", "p", "Holm-adjusted, 15 tests", "Holm-adjusted, within its experiment", "survives α = 0.05 over 15"],
                 rows, ["l", "l", "r", "r", "r", "r", "l"])


def t_holm_across(data) -> str:
    rows = []
    for t in data["holm"]["md"]:
        per = "; ".join(f"{TITLES[k]} {f(v['mean_gap'], 3, True)}" for k, v in t["per_protein"].items())
        rows.append([t["id"], t["contrast"], per, f"{t['across_proteins_blind']['p']:.3f}", f"{t['across_proteins_all_five']['p']:.4f}"])
    return table(["id", "contrast", "mean gap per protein (all five)", "across the 4 blind proteins: exact sign-flip p", "across all 5"], rows, ["l", "l", "l", "r", "r"])


def t_splits(data) -> str:
    rows = []
    for r in data["splits_auc"]:
        if r["subset"].startswith("without") and r["group"] in ("X-ray",):
            rows.append([r["group"], NAMES.get(r["measure"], r["measure"]), f"{r['movers_all']} / {r['controls_all']}", f(float(r["auc_all"])), f"{r['movers_part']} / {r['controls_part']}", f(float(r["auc_part"])),
                         f(float(r["change"]), 3, True)])
    t1 = table(["data", "measure", "pairs (movers / controls)", "AUC, all", "pairs without the 8", "AUC, without", "change"], rows, ["l", "l", "r", "r", "r", "r", "r"])
    rows = [[r["group"], f"latent − {NAMES.get(r['latent_minus'], r['latent_minus'])}", f"{r['label_all']} ({f(float(r['difference_all']), 3, True)})",
             f"{r['label_part']} ({f(float(r['difference_part']), 3, True)})", "**changed**" if r["changed"] == "True" else "same"]
            for r in data["splits_labels"] if r["subset"].startswith("without") and r["group"] in ("X-ray", "cryo-EM")]
    t2 = table(["data", "contrast", "all 92 pairs", "without the 8 overlapping", "label"], rows, ["l", "l", "l", "l", "l"])
    return t1 + "\n" + t2


def t_motion(data) -> str:
    rows = []
    for tag, subset in (("rigid-domain movers", "rigid"), ("local movers", "local")):
        for group in ("X-ray", "cryo-EM"):
            members = [r for r in data["splits_auc"] if r["subset"].startswith(subset) and r["group"] == group]
            if not members:
                continue
            n = members[0]["movers_part"]
            rows.append([tag, group, f"{n} / {members[0]['controls_part']}"] + [f(float(next(r for r in members if r["measure"] == m)["auc_part"])) for m in ("latent", "flip", "flip3", "codeword", "cw3", "jaccard", "descriptor")])
    return table(["movers", "data", "movers / controls", "latent", "L0 flip", "L0+L1+L2 flip", "c0", "c0+c1+c2", "Jaccard", "descriptor"], rows, ["l", "l", "r"] + ["r"] * 7) + \
        "\nEach AUC is that group's movers against all the controls of the same method. The rigid-domain movers are those with a dynamic domain turning 20° or more, the local movers the rest.\n"


def t_gap(data) -> str:
    rows = [[r["protein"], r["chain"], r["residues_analysed"], r["loop_residues_built"], f(float(r["flip_floor_P10"]), 3), f(float(r["heldout_flip_P10"]), 3), f(float(r["heldout_latent_P10"]), 3),
             f(float(r["Q_latent_minus_flip_P10"]), 3, True), f(float(r["V2_delta_latent_minus_delta_flip"]), 3, True)] for r in data["gap"]["rows"]]
    g = data["gap"]["by_group"]

    def span(key, grp):
        v = g[grp][key]
        return f"{min(v):.3f} to {max(v):.3f}"
    note = "\n".join(f"* {key}: intact {span(key, 'intact')}; gapped {span(key, 'gapped')}" for key in ("flip_floor_P10", "Q_latent_minus_flip_P10", "V2_delta_latent_minus_delta_flip"))
    return table(["protein", "chain", "residues analysed", "residues of the built loop (left out)", "flip floor P = 10", "held-out flip P = 10", "held-out latent P = 10", "Q (latent − flip)", "V2 gain gap"],
                 rows, ["l", "l", "r", "r", "r", "r", "r", "r", "r"]) + "\n" + note + "\n\n" + data["gap"]["no_test"] + ".\n"


def t_tok(data, V, C) -> str:
    if not data["tok"]:
        return "No tokenizer was scored.\n"
    names = list(data["tok"])
    out = []
    for name in names:
        t = data["tok"][name]
        if t.get("status") != "scored":
            out.append([name, "-", "-", "-", "-", "-", "-", "-", t.get("status", "-")])
            continue
        for group, g in t["groups"].items():
            row = [name, group, str(t["tokens_used"]), f(t["chance_flip"], 3), f(g["floor"]["flip"]["median"], 2),
                   f(g["floor"]["latent"]["median"], 2) if "latent" in g["floor"] else "-", f(g["auc"]["flip"]["auc"], 3),
                   f(g["auc"]["latent"]["auc"], 3) if "latent" in g["auc"] else "-"]
            row.append(f"{f(g['latent_minus_flip']['difference'], 3, True)} `{g['latent_minus_flip']['verdict']}`" if "latent_minus_flip" in g else "-")
            out.append(row)
    return table(["tokenizer", "data", "distinct tokens used", "chance flip", "control floor, flip (median)", "control floor, latent (median)", "AUC flip", "AUC latent", "latent − flip"],
                 out, ["l", "l", "r", "r", "r", "r", "r", "r", "l"])


def t_tok_detail(data, V) -> str:
    out = []
    for name, t in data["tok"].items():
        if t.get("status") != "scored":
            continue
        for group, g in t["groups"].items():
            for kind in g["auc"]:
                res = g["resolution"]
                motion = g["motion"]
                out.append([name, group, kind, f"{f(g['floor'][kind]['median'], 3)} [{f(g['floor'][kind]['q1'], 3)}, {f(g['floor'][kind]['q3'], 3)}]", f"{f(g['auc'][kind]['auc'], 3)} {interval(*g['auc'][kind]['interval'])}",
                            (f"{f(res['controls'][kind]['rho'], 2, True)} (n {res['controls'][kind]['n']})" if res.get('controls', {}).get(kind) else "-"),
                            (f"{f(res['movers'][kind]['rho'], 2, True)} (n {res['movers'][kind]['n']})" if res.get('movers', {}).get(kind) else "-"),
                            f"{f(motion['rigid_domain'][kind]['auc'], 3)} (n {motion['rigid_domain'][kind]['movers_in_group']})", f"{f(motion['local'][kind]['auc'], 3)} (n {motion['local'][kind]['movers_in_group']})"])
    return table(["tokenizer", "data", "measure", "control floor: median [q1, q3]", "AUC movers vs controls [interval]", "Spearman ρ with resolution, controls", "ρ, movers",
                  "AUC, rigid-domain movers", "AUC, local movers"], out, ["l", "l", "l", "r", "r", "r", "r", "r", "r"])


def t_tok_against(data) -> str:
    rows = []
    for name, t in data["tok"].items():
        if t.get("status") != "scored":
            continue
        for group, g in t["groups"].items():
            for k, v in g["against_ensembits"].items():
                rows.append([group, k, f"{f(v['difference'], 3, True)} {interval(*v['difference_interval'], sign=True)}", f"`{v['verdict']}`"])
    return table(["data", "difference of AUCs (this tokenizer minus Ensembits, same pairs)", "difference [interval]", "label"], rows, ["l", "l", "r", "l"])


def t_pattern(V, data) -> str:
    rows = [["Ensembits (level 0, the pinned checkpoint)", V["e04"]["X-ray"]["flip"]["floor"], V["ens"]["res_controls_latent"], f"`{V['e04']['X-ray']['flip']['verdict']}`"]]
    for name, t in data["tok"].items():
        if t.get("status") != "scored":
            rows.append([name, "-", "-", t.get("status", "-")])
            continue
        e = V["tok"][name]
        rows.append([name, e["floor_flip"], e.get("rho_latent", "-"), f"`{e.get('lmf_verdict', '-')}` ({e.get('lmf', '-')})" + f" → {e.get('same_pattern', '')}"])
    return table(["tokenizer", "X-ray control flip floor (median)", "ρ of the controls' latent with resolution", "latent − flip (X-ray) and the three statements"], rows, ["l", "r", "r", "l"])


def t_atlas(data) -> str:
    a = data["atlas"]
    if a.get("status") == "not done":
        return "**Not done.** " + a["reason"] + "\n"
    return "ATLAS floors were scored; see `atlas_floors.csv` and `atlas_summary.csv`.\n"


def t_audit(C) -> str:
    base = C.OUT / "audit"
    lines = (base / "comparison_summary.txt").read_text().splitlines()
    keep = [line for line in lines if line.startswith(("ALL PROTEINS", "COMPARISON", "Required fields", "  required fields above", "Reported beside"))]
    tokens = [line.strip() for line in lines if "tokens compared" in line and line.strip().startswith(("arf6", "livbp", "eftu", "pgk"))][:4]
    rows = []
    for line in tokens:
        parts = line.split()
        rows.append([parts[0], parts[parts.index("ensembits") + 1] if "ensembits" in parts else parts[2], parts[parts.index("compared") + 1], parts[parts.index("mismatches") + 1]])
    return "```\n" + "\n".join(keep) + "\n```\n\n" + table(["protein", "ensembles", "tokens compared", "mismatches with the authors' inference script"], rows, ["l", "r", "r", "r"])


TABLES = {
    "closing_blind": lambda C, d, V: t_closing(d, "blind"), "closing_all": lambda C, d, V: t_closing(d, "all"), "closing_agree": lambda C, d, V: t_closing_agree(V),
    "e04": lambda C, d, V: t_e04(V), "md_depth": lambda C, d, V: t_md_depth(V), "decided": lambda C, d, V: t_decided(V), "level_leads": lambda C, d, V: t_level_leads(d),
    "flipdist_04": lambda C, d, V: t_flipdist_04(V), "flipdist_md": lambda C, d, V: t_flipdist_md(d, V), "localisation": lambda C, d, V: t_localisation(d),
    "holm": lambda C, d, V: t_holm(d, V), "holm_across": lambda C, d, V: t_holm_across(d), "splits": lambda C, d, V: t_splits(d), "motion": lambda C, d, V: t_motion(d),
    "gap": lambda C, d, V: t_gap(d), "tok": lambda C, d, V: t_tok(d, V, C), "tok_detail": lambda C, d, V: t_tok_detail(d, V), "tok_against": lambda C, d, V: t_tok_against(d),
    "pattern": lambda C, d, V: t_pattern(V, d), "atlas": lambda C, d, V: t_atlas(d), "audit": lambda C, d, V: t_audit(C),
}


def level_rows(C, data) -> list:
    rows = []
    for r in csv_rows(C.OUT / "rvq_md_verdicts_macro.csv"):
        if r["scope"] == "blind" and r["lead"] in ("flip2", "flip3", "cw2", "cw3") and r["test"] == "level" and r["at"] == "P10" and r["basis"] == "robust":
            rows.append([NAMES[r["lead"]], NAMES.get(r["comparator"], r["comparator"]), r["at"], f"`{r['verdict']}`", f(float(r["macro_gap"]), 3, True), r["per_protein_mean_gap"]])
    return rows


def build(C) -> int:
    C.check_frozen()
    data = load(C)
    data["_level_rows"] = level_rows(C, data)
    V = values(C, data)
    V["_n"] = {g: f"{data['all'][g]['movers']} movers, {data['all'][g]['controls']} controls" for g in ("X-ray", "cryo-EM")}
    text = (C.HERE / "report_text.md").read_text()

    def fill(match):
        key = match.group(1).strip()
        if key.startswith("table:"):
            name = key[6:]
            if name not in TABLES:
                raise SystemExit(f"report_text.md asks for table {name!r}, which report.py does not make")
            return TABLES[name](C, data, V).rstrip("\n") + "\n"
        node = V
        for part in key.split("."):
            if not isinstance(node, dict) or part not in node:
                raise SystemExit(f"report_text.md cites {{{{{key}}}}}, which is not in the results (stopped at {part!r})")
            node = node[part]
        return str(node)
    out = re.sub(r"\{\{([^}]+)\}\}", fill, text)
    (C.OUT / "report.md").write_text(out)
    print(f"wrote {(C.OUT / 'report.md').relative_to(C.ROOT)} ({len(out.splitlines())} lines)")
    return 0
