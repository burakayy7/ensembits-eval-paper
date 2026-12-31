"""Part 4: multiplicity-adjusted checks, the overlap and motion-type splits of experiment 04, and the chain-gap note.

    python -I run.py holm        # Holm-Bonferroni over the headline contrasts of experiments 04 and 05+08
    python -I run.py splits      # experiment 04 without the pairs that share an entry with a training cache; by rigid-domain and local motion
    python -I run.py gapnote     # intact against gapped chains in the MD pool

Every number is read from stored scores of experiments 04, 05 and 08 or from this experiment's `rvq04_scores` (which reproduced
experiment 04 exactly). Nothing is re-simulated and no decision rule of an earlier experiment is changed: these are p-values for a
check on its headline contrasts, with the limits the README states.
"""

from __future__ import annotations

import csv

import numpy as np

# -- the family of headline contrasts, README Part 4 ---------------------------------------------------------------

EXP04_VERSUS = ("flip", "jaccard", "descriptor", "codeword")
MD_CONTRASTS = (                              # (id, lead, comparator, kind): `level` at P10 or `delta` (the gain from P1 to P10)
    ("M1", "latent", "flip", "level"), ("M2", "latent", "jaccard", "level"), ("M3", "latent", "descriptor", "level"),
    ("M4", "latent", "flip", "delta"), ("M5", "latent", "jaccard", "delta"), ("M6", "latent", "descriptor", "delta"),
    ("M7", "latent", "z_pool", "level"))
MD_NAMES = {"M1": "latent \u2212 flip, held-out, P10", "M2": "latent \u2212 jaccard, held-out, P10", "M3": "latent \u2212 descriptor, held-out, P10",
            "M4": "\u0394(1\u219210) latent \u2212 \u0394 flip", "M5": "\u0394(1\u219210) latent \u2212 \u0394 jaccard",
            "M6": "\u0394(1\u219210) latent \u2212 \u0394 descriptor", "M7": "latent \u2212 z_pool, held-out, P10"}
BLIND = ("arf6", "livbp", "eftu", "pgk")
REFERENCES = 6                                 # reference replicas per protein: the 36 triples are 6 blocks of 6 with one reference each


def per_reference(gap) -> np.ndarray:
    """(6,) the mean gap of each reference replica's six triples. The 36 triples of `multiframe.analyse` come in blocks of six
    that share a reference ensemble (for each reference, 2 held-out replicas of its state x 3 of the other)."""
    g = np.asarray(gap, float)
    if g.shape != (36,):
        raise ValueError(f"expected 36 per-triple gaps, got {g.shape}")
    return g.reshape(REFERENCES, 6).mean(axis=1)


def md_gap(protein: dict, lead: str, comparator: str, kind: str) -> np.ndarray:
    from ensembits_eval import multiframe as mf, sweep
    if kind == "level":
        h = protein["choices"]["P10"]["held_out"]
        return mf.gap(h[lead]["per_triple"], h[comparator]["per_triple"])
    high, low = protein["choices"]["P10"]["held_out"], protein["choices"]["P1"]["held_out"]
    return mf.delta_gap(high, low, lead, comparator)


def stored_md(C) -> dict:
    """The five stay-apart proteins' stored scores: AdK and ARF6 from experiment 05, the others from 08."""
    five = C.read(C.EXP05 / "scores.result.json")["proteins"]
    eight = C.read(C.EXP08 / "scores.result.json")["proteins"]
    out = {k: five[k] for k in ("adk", "arf6")}
    out.update({k: eight[k] for k in ("livbp", "eftu", "pgk")})
    for k, p in out.items():
        if p["status"] != "stayed apart":
            raise SystemExit(f"{k} is not a stay-apart protein in the stored scores")
    return out


def md_tests(C) -> list:
    """For each MD contrast: per protein, the exact two-sided sign-flip p over the six reference-replica means; over the four blind
    proteins, Fisher's combination of those p-values and the exact sign-flip over the four protein means (whose smallest possible
    two-sided p is 0.125); and the same over all five proteins."""
    from ensembits_eval import stats
    proteins = stored_md(C)
    out = []
    for cid, lead, comparator, kind in MD_CONTRASTS:
        per = {}
        for key, protein in proteins.items():
            gap = md_gap(protein, lead, comparator, kind)
            refs = per_reference(gap)
            test = stats.sign_flip_p(refs)
            per[key] = {"mean_gap": float(np.mean(gap)), "reference_means": [float(x) for x in refs], "p": test["p"],
                        "smallest_possible_p": test["smallest_possible"], "direction": "lead ahead" if np.mean(gap) > 0 else "lead behind"}
        blind = [per[k] for k in BLIND]
        allfive = list(per.values())
        across_blind = stats.sign_flip_p([p["mean_gap"] for p in blind])
        across_all = stats.sign_flip_p([p["mean_gap"] for p in allfive])
        out.append({"id": cid, "contrast": MD_NAMES[cid], "kind": kind, "lead": lead, "comparator": comparator, "per_protein": per,
                    "macro_gap_blind": float(np.mean([p["mean_gap"] for p in blind])),
                    "fisher_blind": stats.fisher([max(p["p"], 1e-12) for p in blind]),
                    "across_proteins_blind": across_blind, "across_proteins_all_five": across_all,
                    "same_direction_blind": int(sum(p["mean_gap"] > 0 for p in blind)) if np.mean([p["mean_gap"] for p in blind]) > 0
                    else int(sum(p["mean_gap"] < 0 for p in blind))})
    return out


def exp04_tests(C) -> list:
    """Experiment 04's headline: the AUC of the latent against the AUC of each other measure, whole-protein mean at one frame, X-ray and
    cryo-EM separately, by the paired bootstrap of its README (4000 draws, seed 0); p from the bootstrap tails."""
    from ensembits_eval import stats
    scores = C.read(C.EXP04 / "scores.result.json")["pairs"]
    out = []
    for label, subgroup in (("X-ray", "xray"), ("cryo-EM", "em")):
        movers = [p for p in scores.values() if p["status"] == "scored" and p["role"] == "mover" and p["subgroup"] == subgroup]
        controls = [p for p in scores.values() if p["status"] == "scored" and p["role"] == "control" and p["subgroup"] == subgroup]
        for m in EXP04_VERSUS:
            test = stats.bootstrap_auc_difference_p([p["whole"]["latent"]["mean"] for p in movers], [p["whole"]["latent"]["mean"] for p in controls],
                                                    [p["whole"][m]["mean"] for p in movers], [p["whole"][m]["mean"] for p in controls])
            out.append({"id": f"E-{subgroup}-{m}", "contrast": f"AUC latent \u2212 AUC {m}, {label}", "movers": len(movers), "controls": len(controls), **test})
    return out


def holm(C):
    from ensembits_eval import stats
    C.check_frozen()
    e4, md = exp04_tests(C), md_tests(C)
    family = [(t["id"], t["contrast"], t["p"]) for t in e4] + [(t["id"], t["contrast"], t["fisher_blind"]["p"]) for t in md]
    adjusted = stats.holm([p for _, _, p in family])
    rows, by_id = [], {}
    for (cid, name, p), a in zip(family, adjusted):
        rows.append({"id": cid, "contrast": name, "p": p, "holm_adjusted_all_15": a["adjusted"], "rank": a["rank"], "survives_all_15": a["reject"]})
        by_id[cid] = rows[-1]
    for ids, tag in (([t["id"] for t in e4], "experiment_04_alone"), ([t["id"] for t in md], "md_alone")):
        sub = stats.holm([by_id[i]["p"] for i in ids])
        for i, a in zip(ids, sub):
            by_id[i][f"holm_adjusted_{tag}"] = a["adjusted"]
            by_id[i][f"survives_{tag}"] = a["reject"]
    C.write(C.OUT / "holm.result.json", {
        "experiment": C.NAME, "stage": "holm", "ensembles": [], "readme_sha256": C.sha(C.frozen_text()), "alpha": stats.ALPHA, "family_size": len(family),
        "no_frames_because": "experiment 04's pairs are static structures; the MD contrasts are read from the stored scores of experiments 05 and 08",
        "experiment_04": e4, "md": md, "adjusted": rows,
        "limits": ["the MD p-values treat the six reference replicas of a protein as exchangeable under the null; they share held-out replicas with each other, "
                   "so the test is anti-conservative by an amount not measured here",
                   "an exact test over four proteins cannot give a two-sided p below 0.125; the across-protein column shows it and the adjusted family uses "
                   "Fisher's combination of the per-protein p-values, which asks whether the effect is there in these four systems, not whether it would be in a new one",
                   "the bootstrap p of experiment 04 is a percentile-tail approximation"]})
    C.write_csv(C.OUT / "holm.csv", rows)
    return 0


# -- experiment 04 without the overlapping pairs, and by type of motion ------------------------------------------------------------

def overlapping_pairs(C) -> set:
    with open(C.EXP06 / "exp04_training_overlap.csv", newline="") as handle:
        return {r["pair_id"] for r in csv.DictReader(handle) if r["either_in_training"] in ("True", "true", "1")}


def compare_cells(full: dict, part: dict, group: str) -> list:
    rows = []
    for m in full["groups"][group]["auc"]:
        a, b = full["groups"][group]["auc"][m], part["groups"][group]["auc"][m]
        if not a.get("estimable") or not b.get("estimable"):
            continue
        rows.append({"group": group, "measure": m, "movers_all": a["movers"], "movers_part": b["movers"], "controls_all": a["controls"],
                     "controls_part": b["controls"], "auc_all": a["auc"], "auc_part": b["auc"], "change": b["auc"] - a["auc"]})
    return rows


def label_rows(full: dict, part: dict, group: str) -> list:
    rows = []
    for m, a in full["groups"][group]["difference"].items():
        b = part["groups"][group]["difference"][m]
        rows.append({"group": group, "latent_minus": m, "label_all": a["verdict"], "label_part": b["verdict"], "changed": a["verdict"] != b["verdict"],
                     "difference_all": a.get("difference"), "difference_part": b.get("difference")})
    return rows


def splits(C):
    part1 = C.sibling("part1")
    C.check_frozen()
    drop = overlapping_pairs(C)
    full = part1.static_analysis(C, suffix="_all")
    without = part1.static_analysis(C, drop=drop, suffix="_without_overlap")
    rigid = part1.static_analysis(C, only=lambda p: p["role"] == "control" or part1.rigid_domain(p), suffix="_rigid_domain_movers")
    local = part1.static_analysis(C, only=lambda p: p["role"] == "control" or not part1.rigid_domain(p), suffix="_local_movers")
    auc_rows, label = [], []
    for tag, part in (("without the pairs that share an entry with a training cache", without), ("rigid-domain movers against all controls", rigid),
                      ("local movers against all controls", local)):
        for group in ("X-ray", "cryo-EM", "X-ray + cryo-EM"):
            if part["groups"][group]["movers"] < 4 or part["groups"][group]["controls"] < 4:
                continue
            for r in compare_cells(full, part, group):
                auc_rows.append({"subset": tag, **r})
            for r in label_rows(full, part, group):
                label.append({"subset": tag, **r})
    C.write_csv(C.OUT / "exp04_splits_auc.csv", auc_rows)
    C.write_csv(C.OUT / "exp04_splits_labels.csv", label)
    C.write(C.OUT / "exp04_splits.result.json", {"experiment": C.NAME, "stage": "splits", "ensembles": [], "readme_sha256": C.sha(C.frozen_text()),
                                                 "no_frames_because": "static structures from the PDB, one frame each",
                                                 "dropped_pairs": sorted(drop), "movers_by_motion": {
                                                     "rigid_domain": {g: rigid["groups"][g]["movers"] for g in rigid["groups"]},
                                                     "local": {g: local["groups"][g]["movers"] for g in local["groups"]}},
                                                 "definition": "rigid-domain: the domain-fit found a dynamic domain turning at least 20 degrees; local: smaller or none"})
    return 0


# -- the chain-gap note --------------------------------------------------------------------------------------------------------------

def gapnote(C):
    from ensembits_eval import sweep
    C.check_frozen()
    proteins = stored_md(C)
    structures = C.read(C.EXP_DIR / "08-more-movers" / "structures.json")
    rows = []
    for key, protein in proteins.items():
        built = 0 if key in ("adk", "arf6", "livbp") else structures[key]["states"]["open"]["built_ids"].__len__()
        row = {"protein": C.TITLES[key], "chain": "intact" if key in C.INTACT else "gapped (loop built from SEQRES, left out of the analysis)",
               "residues_analysed": protein["residues"], "loop_residues_built": built}
        for at in ("P1", "P10"):
            ch = protein["choices"][at]
            for m in ("latent", "flip", "jaccard"):
                row[f"heldout_{m}_{at}"] = ch["held_out"][m]["score"]
            row[f"flip_floor_{at}"] = ch["floors"]["flip"]["same_mean"]
        row["Q_latent_minus_flip_P10"] = row["heldout_latent_P10"] - row["heldout_flip_P10"]
        row["V2_delta_latent_minus_delta_flip"] = ((row["heldout_latent_P10"] - row["heldout_latent_P1"]) - (row["heldout_flip_P10"] - row["heldout_flip_P1"]))
        rows.append(row)
    by = {}
    for g, keys in (("intact", C.INTACT), ("gapped", C.GAPPED)):
        by[g] = {c: [r[c] for r in rows if r["protein"] in [C.TITLES[k] for k in keys]] for c in ("Q_latent_minus_flip_P10", "V2_delta_latent_minus_delta_flip", "flip_floor_P10")}
    C.write_csv(C.OUT / "exp08_chain_gap_note.csv", rows)
    C.write(C.OUT / "exp08_chain_gap_note.result.json", {"experiment": C.NAME, "stage": "gapnote", "ensembles": C.read(C.OUT / "rvq_md_scores.result.json")["ensembles"], "readme_sha256": C.sha(C.frozen_text()),
                                                          "rows": rows, "by_group": by, "no_test": "three proteins against two: a table, not a test"})
    return 0
