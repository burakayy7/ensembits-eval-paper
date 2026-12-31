"""From the scores of experiment 05 to its verdicts, CSV rows and report tables.

Reads the dict `run.py score` writes (`proteins -> choices -> floors / held_out /
localisation / rigid`) and the separation result, and applies the README's rules
(`multiframe.verdict`, `multiframe.macro_verdict`, `multiframe.pair_level_rescue`)
without any new decision of its own: where it adds a view (the ten single-frame draws,
the random sets, even against fps) the README named it, and it is labelled so.
"""

from __future__ import annotations

import numpy as np

from . import multiframe as mf

MEASURES = mf.MEASURES
PRIMARY = ("P1", "P5", "P10", "P10fps")
P1_DRAWS = [f"P1d{k}" for k in range(10)]
SEEDS = range(1, 6)
COMPARATORS = ("flip", "jaccard", "descriptor", "z_pool", "codeword", "angle")
# README, "The verdicts that are pre-registered" (V2b and the robust label are in "Changes after this was frozen")
V1 = {"flip": ("P1", "P5", "P10"), "jaccard": ("P1", "P5", "P10"), "descriptor": ("P1", "P5", "P10")}
V2 = ("flip", "jaccard", "descriptor")
V2B_LEADS = ("flip", "codeword")                   # the L0 tokens, against the two measures that use no network
V2B_COMPARATORS = ("jaccard", "descriptor")
LEADS = {"latent": COMPARATORS, **{lead: V2B_COMPARATORS for lead in V2B_LEADS}}
V3_LEVELS = ("P5", "P10")
RESCUE_PROTEINS = ("lao", "mbp")
EVEN_FPS_TOLERANCE = 0.03
BLIND_EXCLUDE = ("adk",)                           # AdK's V1 and V2 gaps were known before this experiment
AVG = "P1 averaged over ten draws"
SEED_BASES = [f"R{s}" for s in SEEDS]
LEVEL_P = {"P1": 1, "P5": 5, "P10": 10}
CEILING_MORE = 0.98                                # the ceiling at five and ten frames (0.95 at one: mf.CEILING)
ROBUST_SEEDS = 4                                   # of five random sets must agree with the primary label


def held(protein: dict, name: str) -> dict:
    return protein["choices"][name]["held_out"]


def _p1_average(protein: dict) -> dict:
    """The ten single-frame draws, averaged per triple: a P = 1 that is not one lucky frame."""
    # the measures present are those the scores hold: the seven of experiments 05 and 08, or more (experiment 09 adds the deeper levels)
    return {m: {"per_triple": np.mean([held(protein, d)[m]["per_triple"] for d in P1_DRAWS], axis=0),
                "score": float(np.mean([held(protein, d)[m]["score"] for d in P1_DRAWS]))} for m in held(protein, P1_DRAWS[0])}


def _held_at(protein: dict, at: str, basis: str) -> dict:
    """The held-out scores that `basis` means at P = `at`: the even choice, fps (ten only), the ten draws
    averaged (one only), or the random set of that seed."""
    if basis == "even":
        return held(protein, at)
    if basis == "fps":
        return held(protein, "P10fps")
    if basis == AVG:
        return _p1_average(protein)
    return held(protein, f"R{LEVEL_P[at]}s{basis[1:]}")


def _level_bases(at: str) -> list:
    return ["even"] + (["fps"] if at == "P10" else []) + ([AVG] if at == "P1" else []) + SEED_BASES


DELTA_BASES = ["even", "fps", AVG] + SEED_BASES


def _delta_ends(protein: dict, basis: str) -> tuple:
    """(high, low) held-out dicts for the gain from one frame to ten on `basis`."""
    if basis == "even":
        return held(protein, "P10"), held(protein, "P1")
    if basis == "fps":
        return held(protein, "P10fps"), held(protein, "P1")
    if basis == AVG:
        return held(protein, "P10"), _p1_average(protein)
    return held(protein, f"R10s{basis[1:]}"), held(protein, f"R1s{basis[1:]}")


def _row(protein, status, lead, test, comparator, at, basis, gaps, ceiling=False, preregistered=False, extra=None):
    v = mf.verdict(gaps)
    row = {"protein": protein, "status": status, "lead": lead, "test": test, "comparator": comparator, "at": at,
           "basis": basis, "verdict": v["verdict"], "mean_gap": v["mean"], "min_gap": v["min"], "max_gap": v["max"],
           "ceiling": bool(ceiling), "preregistered": preregistered}
    row.update(extra or {})
    return row


def verdict_rows(scores: dict) -> list:
    """Every verdict of the README, per protein: V1 (level, latent against a comparator), V2 (the gain from one frame to
    ten, latent against a comparator), V2b (the same for the L0 flip and codeword against jaccard and descriptor) and V3
    (the set encoder against its own pooling). Each on the primary even choice, then the same on the fps choice, on the
    ten-draw P = 1, and on each of the five random sets, so that `robust_rows` can ask whether the label depends on which
    frames. `ceiling` is set when either measure scored at least 0.95 at one frame (0.98 at five or ten)."""
    rows = []
    for key, protein in scores["proteins"].items():
        status = protein["status"]
        for lead, comparators in LEADS.items():
            for comparator in comparators:
                if lead == "latent":
                    for at in ("P1", "P5", "P10"):
                        pre = (comparator in V1 and at in V1[comparator]) or (comparator == "z_pool" and at in V3_LEVELS)
                        for basis in _level_bases(at):
                            h = _held_at(protein, at, basis)
                            cap = mf.CEILING if at == "P1" else CEILING_MORE
                            rows.append(_row(key, status, lead, "level", comparator, at, basis,
                                             mf.gap(h[lead]["per_triple"], h[comparator]["per_triple"]),
                                             ceiling=max(h[lead]["score"], h[comparator]["score"]) >= cap, preregistered=pre))
                pre = (lead == "latent" and (comparator in V2 or comparator == "z_pool")) or lead in V2B_LEADS
                for basis in DELTA_BASES:
                    high, low = _delta_ends(protein, basis)
                    ceiling = (max(low[lead]["score"], low[comparator]["score"]) >= mf.CEILING
                               or max(high[lead]["score"], high[comparator]["score"]) >= CEILING_MORE)
                    rows.append(_row(key, status, lead, "delta", comparator, "1->10", basis,
                                     mf.delta_gap(high, low, lead, comparator), ceiling=ceiling, preregistered=pre))
    return rows


def robust_label(labels: dict) -> tuple:
    """`labels` maps a basis to a label. The primary is `even`. `adds` or `loses` stands only if every other
    basis present (fps, the ten draws) says the same and at least `ROBUST_SEEDS` of the five random sets do;
    otherwise the label is `reflects` ("could not tell"). Returns (label, whether it was downgraded)."""
    primary = labels["even"]
    if primary == "reflects":
        return "reflects", False
    others = [v for k, v in labels.items() if k in ("fps", AVG)]
    seeds = [labels[k] for k in SEED_BASES if k in labels]
    stable = all(o == primary for o in others) and sum(1 for v in seeds if v == primary) >= ROBUST_SEEDS
    return (primary, False) if stable else ("reflects", True)


def robust_rows(rows: list) -> list:
    """Per protein, per verdict: the label that survives a change of frames (`robust_label`), with the mean gap of the
    primary even choice and the labels on every other basis."""
    groups = {}
    for r in rows:
        groups.setdefault((r["protein"], r["lead"], r["test"], r["comparator"], r["at"]), {})[r["basis"]] = r
    out = []
    for (protein, lead, test, comparator, at), by_basis in groups.items():
        even = by_basis["even"]
        label, downgraded = robust_label({k: v["verdict"] for k, v in by_basis.items()})
        out.append({**even, "basis": "robust", "verdict": label, "even_verdict": even["verdict"], "downgraded": downgraded,
                    "other_bases": "; ".join(f"{k}: {v['verdict']}" for k, v in by_basis.items() if k != "even"),
                    "ceiling": even["ceiling"]})
    return out


SCOPES = {"all": (), "blind": BLIND_EXCLUDE}


def macro_rows(rows: list) -> list:
    """One vote per protein over the proteins that stayed apart, per (scope, lead, test, comparator, at, basis), where
    the scope is every such protein or, `blind`, those but AdK (whose V1 and V2 gaps were known beforehand). Then, per
    (scope, lead, test, comparator, at), the macro label that survives a change of frames (`robust_label` applied to
    the macro label of each basis), as basis `robust`."""
    out = []
    for scope, excluded in SCOPES.items():
        selected = [r for r in rows if r["status"] == "stayed apart" and r["protein"] not in excluded]
        keys = dict.fromkeys((r["lead"], r["test"], r["comparator"], r["at"], r["basis"], r["preregistered"]) for r in selected)
        scope_rows = []
        for lead, test, comparator, at, basis, pre in keys:
            matching = [r for r in selected if (r["lead"], r["test"], r["comparator"], r["at"], r["basis"]) == (lead, test, comparator, at, basis)]
            macro = mf.macro_verdict({r["protein"]: {"verdict": r["verdict"], "mean": r["mean_gap"]} for r in matching})
            if macro is None:
                continue
            scope_rows.append({"scope": scope, "lead": lead, "test": test, "comparator": comparator, "at": at, "basis": basis,
                               "preregistered": pre, "verdict": macro["verdict"], "macro_gap": macro["macro_gap"],
                               "proteins": macro["proteins"], "ceiling_proteins": sum(1 for r in matching if r["ceiling"]),
                               "adds": macro["counts"]["adds"], "reflects": macro["counts"]["reflects"], "loses": macro["counts"]["loses"],
                               "per_protein_mean_gap": "; ".join(f"{k} {v:+.3f}" for k, v in macro["per_protein_mean"].items())})
        out += scope_rows
        groups = {}
        for r in scope_rows:
            groups.setdefault((r["lead"], r["test"], r["comparator"], r["at"]), {})[r["basis"]] = r
        for (lead, test, comparator, at), by_basis in groups.items():
            even = by_basis["even"]
            label, downgraded = robust_label({k: v["verdict"] for k, v in by_basis.items()})
            out.append({**even, "basis": "robust", "verdict": label, "even_verdict": even["verdict"], "downgraded": downgraded,
                        "other_bases": "; ".join(f"{k}: {v['verdict']}" for k, v in by_basis.items() if k != "even")})
    return out


def sweep_rows(scores: dict, measures=MEASURES) -> list:
    """per_protein_p_sweep.csv: every measure at each primary frame choice, floor / between / held-out (with its gain from
    P = 1, raw and normalised by the room left) / localisation (trimmed ends, primary; untrimmed beside it) / rigid."""
    out = []
    for key, protein in scores["proteins"].items():
        for name in PRIMARY:
            choice = protein["choices"][name]
            for m in measures:
                f, h, loc, rig = choice["floors"][m], choice["held_out"][m], choice["localisation"][m], choice["rigid"][m]
                raw = choice.get("localisation_untrimmed", {}).get(m, {})
                one = protein["choices"]["P1"]["held_out"][m]["score"]
                out.append({
                    "protein": key, "status": protein["status"], "frames": name, "P": {"P1": 1, "P5": 5, "P10": 10, "P10fps": 10}[name],
                    "choice": "fps" if name.endswith("fps") else "even", "measure": m,
                    "same_state_mean": f["same_mean"], "between_state_mean": f["between_mean"], "between_over_same": f["ratio"],
                    "pair_level_auc": f["pair_auc"], "pair_level_margin": f.get("pair_margin"), "residue_level_auc": f["residue_auc"],
                    "heldout_score": h["score"], "heldout_min": h["min"], "heldout_max": h["max"], "heldout_decided": h["decided"],
                    "heldout_delta_from_P1": h["score"] - one,
                    "heldout_gain_normalised": (h["score"] - one) / (1 - one) if one < 1 else None,
                    "localisation_auc_excess_over_floor": loc["auc_excess"], "localisation_auc_hinge_vs_unchanged": loc["auc"],
                    "localisation_auc_excess_untrimmed": raw.get("auc_excess"), "localisation_auc_untrimmed": raw.get("auc"),
                    "hinge_residues": loc["hinge"], "unchanged_residues": loc["unchanged"],
                    "rigid_core_auc": rig["auc"], "rigid_core_ratio": rig["ratio"], "rigid_core_leak": rig["leak"],
                    "rigid_residues": rig["rigid"]})
    return out


def robustness_rows(scores: dict) -> list:
    """The ten single-frame draws and the five random sets for each of P = 1, 5, 10, per protein and measure."""
    out = []
    for key, protein in scores["proteins"].items():
        for name in P1_DRAWS + [f"R{p}s{s}" for p in (1, 5, 10) for s in SEEDS]:
            choice = protein["choices"][name]
            for m in MEASURES:
                f, h = choice["floors"][m], choice["held_out"][m]
                out.append({"protein": key, "status": protein["status"], "frames": name, "measure": m,
                            "same_state_mean": f["same_mean"], "between_state_mean": f["between_mean"],
                            "pair_level_auc": f["pair_auc"], "pair_level_margin": f.get("pair_margin"),
                            "heldout_score": h["score"]})
    return out


def rescue_rows(scores: dict) -> list:
    """README (b), per protein and measure: the pair-level AUC (and margin) at one frame and at ten (even), with the fps
    choice and the spread over the ten single-frame draws and over the five random sets of ten, and the label.
    `consistent` is whether the fps choice gives the same label and every random set of ten is on the same side of
    0.9 as the even choice (the README's "not contradicting it")."""
    out = []
    for key, protein in scores["proteins"].items():
        for m in MEASURES:
            f = lambda name: protein["choices"][name]["floors"][m]
            one, ten, fps = f("P1")["pair_auc"], f("P10")["pair_auc"], f("P10fps")["pair_auc"]
            seeds = [f(f"R10s{s}")["pair_auc"] for s in SEEDS]
            seeds_one = [f(d)["pair_auc"] for d in P1_DRAWS]
            label, label_fps = mf.pair_level_rescue(one, ten), mf.pair_level_rescue(one, fps)
            out.append({"protein": key, "status": protein["status"], "measure": m, "pair_auc_P1": one, "pair_auc_P5": f("P5")["pair_auc"],
                        "pair_auc_P10": ten, "pair_auc_P10_fps": fps, "pair_auc_P10_random_min": min(seeds), "pair_auc_P10_random_max": max(seeds),
                        "pair_auc_P1_ten_draws_min": min(seeds_one), "pair_auc_P1_ten_draws_max": max(seeds_one),
                        "pair_margin_P1": f("P1").get("pair_margin"), "pair_margin_P10": f("P10").get("pair_margin"),
                        "label": label, "label_fps": label_fps,
                        "consistent": label == label_fps and all((a >= 0.9) == (ten >= 0.9) for a in seeds)})
    return out


def agreement_rows(scores: dict, rows: list) -> list:
    """Even against fps at ten frames: the largest difference in a held-out score, and whether each V1 verdict agrees."""
    out = []
    for key, protein in scores["proteins"].items():
        worst, where = 0.0, ""
        for m in MEASURES:
            d = abs(held(protein, "P10")[m]["score"] - held(protein, "P10fps")[m]["score"])
            if d > worst:
                worst, where = d, m
        def verdict_of(c, basis):
            return next(r["verdict"] for r in rows if r["protein"] == key and r["lead"] == "latent" and r["test"] == "level"
                        and r["comparator"] == c and r["at"] == "P10" and r["basis"] == basis)
        pairs = {c: (verdict_of(c, "even"), verdict_of(c, "fps")) for c in V1}
        out.append({"protein": key, "status": protein["status"], "largest_heldout_difference": worst, "measure": where,
                    "within_tolerance": worst < EVEN_FPS_TOLERANCE,
                    "v1_even_vs_fps": "; ".join(f"{c} {a}/{b}" for c, (a, b) in pairs.items()),
                    "v1_agree": all(a == b for a, b in pairs.values())})
    return out


def macro_summary(scores: dict, measures=MEASURES) -> list:
    """Macro (over the proteins that stayed apart; and `blind`, those but AdK): per frame choice and measure, the mean over
    proteins of the same-state mean, between-state mean, held-out score, pair-level AUC, localisation AUC (raw and excess
    over the same-state shift) and rigid-core AUC, with the range, and how many proteins had a value."""
    out = []
    for scope, excluded in SCOPES.items():
        stayed = [p for k, p in scores["proteins"].items() if p["status"] == "stayed apart" and k not in excluded]
        if not stayed:
            continue
        for name in PRIMARY:
            for m in measures:
                row = {"scope": scope, "frames": name, "measure": m, "proteins": len(stayed)}
                for label, getter in (("same_state_mean", lambda c: c["floors"][m]["same_mean"]),
                                      ("between_state_mean", lambda c: c["floors"][m]["between_mean"]),
                                      ("between_over_same", lambda c: c["floors"][m]["ratio"]),
                                      ("pair_level_auc", lambda c: c["floors"][m]["pair_auc"]),
                                      ("heldout_score", lambda c: c["held_out"][m]["score"]),
                                      ("localisation_auc_excess", lambda c: c["localisation"][m]["auc_excess"]),
                                      ("localisation_auc", lambda c: c["localisation"][m]["auc"]),
                                      ("rigid_core_auc", lambda c: c["rigid"][m]["auc"])):
                    values = [v for v in (getter(p["choices"][name]) for p in stayed) if v is not None]
                    row[label] = float(np.mean(values)) if values else None
                    row[label + "_min"] = float(min(values)) if values else None
                    row[label + "_max"] = float(max(values)) if values else None
                    row[label + "_n"] = len(values)
                out.append(row)
    return out


# -- markdown --------------------------------------------------------------------------------------------

def md(header: list, rows: list) -> str:
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(out)


def f(x, digits=3, sign=False):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "n/a"
    return f"{x:+.{digits}f}" if sign else f"{x:.{digits}f}"
