"""Part 1: the three levels of the residual quantizer, and how far a level-0 flip goes. CPU, on frames that exist.

    python -I run.py rvq04      # experiment 04's 92 pairs (P = 1), every measure at depth 1, 2, 3
    python -I run.py rvqmd      # the five stay-apart MD proteins at P = 1, 5, 10 and the frame choices that test them

The definitions, the gates and the decision rules are README.md's, frozen before either stage was run. Both stages
refuse to run if the frozen part of the README has changed, and both stop at the first number that does not
reproduce the stored one of experiment 04, 05 or 08.
"""

from __future__ import annotations

import csv
import json
import time
from itertools import combinations

import numpy as np

STATIC_STATS = ("mean", "median", "p90")
COMPARATORS = ("flip", "flip2", "flip3", "codeword", "cw2", "cw3")
BASELINES = ("jaccard", "descriptor")
RANK_SHARES = (1, 3, 10)
THETA = 30.0
MIN_FLIPS_PER_PAIR = 5                  # a pair's median conditional distance is read only from at least this many flips


# ======================================================================================================================
# experiment 04: static pairs, P = 1
# ======================================================================================================================

def flip_summary(distance: np.ndarray, rank: np.ndarray, residues: int, codes: int) -> dict:
    """What a group of flips looks like: how many, how far, and how near in the codebook; `chance` is the share of
    flips that would land on one of the k nearest of the other codes if the second code were any of them."""
    n = int(len(distance))
    out = {"flips": n, "residues_compared": int(residues), "flip_rate": n / residues if residues else None}
    if n:
        out.update({"distance_median": float(np.median(distance)), "distance_mean": float(distance.mean()),
                    "distance_q1": float(np.percentile(distance, 25)), "distance_q3": float(np.percentile(distance, 75))})
        for k in RANK_SHARES:
            out[f"share_rank_le_{k}"] = float((rank <= k).mean())
    for k in RANK_SHARES:
        out[f"chance_rank_le_{k}"] = k / (codes - 1)
    return out


def static(C):
    from ensembits_eval import baselines, hingebench as hb, model, rvq, vendor, frames

    C.check_frozen()
    frozen = C.read(C.EXP_DIR / "04-single-chain-hinge-benchmark" / "frozen.json")
    manifest = C.EXP04 / "pairs_manifest.csv"
    if C.sha(manifest) != frozen["sha256"]:
        raise SystemExit("experiment 04's manifest is not the frozen one")
    with open(manifest, newline="") as handle:
        rows = [r for r in csv.DictReader(handle) if r["included"] == "yes"]
    stored = C.read(C.EXP04 / "scores.result.json")["pairs"]
    tok = model.Tokenizer("cpu")
    measurer = baselines.Measurer(tok)
    book0 = measurer.book0
    scales = rvq.codebook_scales(book0)
    rank = rvq.code_rank(scales["matrix"])
    codes = len(book0)
    measures = baselines.MEASURES + rvq.EXTRA
    results, flips, worst, began = {}, {}, 0.0, time.time()
    for n, row in enumerate(rows, 1):
        pid = row["pair_id"]
        for key in ("a", "b"):
            if C.sha(C.PROJECT / row[f"file_{key}"]) != row[f"sha256_{key}"]:
                raise SystemExit(f"{row[f'file_{key}']} is not the file the manifest was made from")
        pair = hb.build_pair(C.PROJECT / row["file_a"], row["chain_a"], C.PROJECT / row["file_b"], row["chain_b"])
        g = hb.geometry(pair, THETA)
        a, b = measurer.prepare(pair.coords_a[None]), measurer.prepare(pair.coords_b[None])
        values = rvq.static_between(measurer, a, b)
        mask = pair.mask
        whole = {m: hb.summarise(values[m], mask) for m in measures}
        arrays = g["arrays"]
        hinge = hb.localisation({m: values[m] for m in measures}, arrays["hinge"], arrays["unchanged"])
        moving = hb.localisation({m: values[m] for m in measures}, arrays["moving"], arrays["rigid"])
        # the gate: what experiment 04 stored, for the five measures it had, to the last digit asked
        old = stored[pid]
        for m in baselines.MEASURES:
            for stat in STATIC_STATS:
                worst = max(worst, abs(whole[m][stat] - old["whole"][m][stat]))
            if hinge.get("estimable") and old["localisation"]["hinge_vs_unchanged"].get("estimable"):
                worst = max(worst, abs(hinge["measures"][m]["auc"] - old["localisation"]["hinge_vs_unchanged"]["measures"][m]["auc"]))
        if worst >= C.GATE:
            raise SystemExit(f"the reproduction gate failed at {pid} (largest difference {worst:.2e}, limit {C.GATE:.0e}); nothing else is scored")
        fl = rvq.flip_distance(a.tokens0[mask], b.tokens0[mask], book0, rank)
        flips[pid] = {"distance": fl["distance"], "rank": fl["rank"]}
        results[pid] = {"pair_id": pid, "role": row["role"], "subgroup": row["subgroup"], "family": row["family"], "protein": row["protein"],
                        "entries": [row["entry_a"], row["entry_b"]], "residues": int(pair.residues), "unmasked": int(mask.sum()),
                        "whole": whole, "localisation": {"hinge_vs_unchanged": hinge, "moving_vs_rigid": moving},
                        "geometry": {k: g["summary"][k] for k in ("ca_rmsd_unmasked", "nn_changed_fraction", "class_sizes")},
                        "domains": {"found": g["summary"]["domains"]["found"], "angle_deg": g["summary"]["domains"]["angle_deg"]},
                        "flips": flip_summary(fl["distance"], fl["rank"], int(mask.sum()), codes), "status": "scored"}
        if n % 10 == 0 or n == len(rows):
            print(f"[{n}/{len(rows)}] {pid} ({time.time() - began:.0f} s), largest difference from experiment 04 so far {worst:.1e}", flush=True)
    C.write(C.OUT / "rvq04_scores.result.json", {
        "experiment": C.NAME, "stage": "rvq04", "env": frames.env_digest(C.PROJECT), "model": vendor.model(), "device": "cpu", "ensembles": [],
        "no_frames_because": "static structures from the PDB, one frame each; not frames of a simulation",
        "manifest_sha256": frozen["sha256"], "readme_sha256": C.sha(C.frozen_text()),
        "reproduces_experiment_04": {"largest_difference": worst, "limit": C.GATE, "fields": "whole-protein mean, median and p90 of the five measures, "
                                     "and the hinge-vs-unchanged AUC of the five, for all 92 pairs"},
        "codebook_scales": {k: v for k, v in scales.items() if k != "matrix"}, "codes": codes, "pairs": results})
    np.savez_compressed(C.OUT / "rvq04_flip_distances.npz", **{f"{pid}__{k}": v for pid, d in flips.items() for k, v in d.items()})
    print(f"wrote results/09-arxiv-closure/rvq04_flip_distances.npz")
    return 0


# ======================================================================================================================
# the MD proteins
# ======================================================================================================================

def classes_of(starts: dict, hb) -> dict:
    a, b = starts["open"], starts["closed"]
    n = len(a)
    join = (np.linalg.norm(a[:-1, 2] - a[1:, 0], axis=-1) <= hb.BOND_MAX) & (np.linalg.norm(b[:-1, 2] - b[1:, 0], axis=-1) <= hb.BOND_MAX)
    mask = np.ones(n, bool)
    mask[:-1] &= join
    mask[1:] &= join
    numbers = np.arange(1, n + 1)
    geometry = hb.geometry(hb.Pair(a, b, numbers, numbers, join, mask, None, "A", "A", n, n))
    arrays = geometry["arrays"]
    return {"hinge": arrays["hinge"], "unchanged": arrays["unchanged"], "rigid": arrays["rigid"], "nn_changed": arrays["nn_changed"],
            "sizes": geometry["summary"]["class_sizes"]}


def trimmed(classes: dict, ends: int) -> dict:
    n = len(classes["hinge"])
    keep = np.ones(n, bool)
    keep[:ends] = False
    keep[n - ends:] = False
    out = {k: np.asarray(classes[k], bool) & keep for k in ("hinge", "unchanged", "rigid", "nn_changed")}
    out["sizes"] = {k: int(v.sum()) for k, v in out.items()}
    return out


def start_structure(C, entry: dict):
    from ensembits_eval import backbone
    structure = backbone.read_pdb(C.ROOT / entry["start_file"], entry["chain"])
    if len(structure.coords) != 1:
        raise SystemExit(f"{entry['start_file']} has {len(structure.coords)} models")
    return structure.coords[0].astype(np.float32)


def load_protein(C, key: str):
    """The ensembles of a protein as its own experiment loaded them (experiment 05's for AdK and ARF6, 08's for the rest):
    every frame of every replica, protein backbone only, a built loop left out; and the two start structures."""
    from ensembits_eval import backbone, frames
    if key in ("adk", "arf6"):
        runs = C.read(C.EXP_DIR / "05-multiframe-hinge-benchmark" / "runs.json")[key]
        numbers = {"open": None, "closed": None}
        status = C.read(C.EXP05 / "separation.result.json")["proteins"][key]["status"]
    else:
        runs = C.read(C.EXP_DIR / "08-more-movers" / "runs.json")[key]
        structures = C.read(C.EXP_DIR / "08-more-movers" / "structures.json")[key]["states"]
        numbers = {s: (structures[s]["numbers"] if structures[s]["built_ids"] else None) for s in ("open", "closed")}
        status = C.read(C.EXP08 / "separation.result.json")["proteins"][key]["status"]
    ensembles, trajectories, starts = {}, {}, {}
    for state in ("open", "closed"):
        entry = runs[state]
        ens = frames.get(entry["run"], verdicts=("pass", "fail", "incomplete", "unknown"))
        ensembles[state] = ens
        starts[state] = start_structure(C, entry)
        for k, member in enumerate(ens.members[:3], 1):
            trajectories[(state, k)] = backbone.load(ens, member, numbers=numbers[state])
        if trajectories[(state, 1)].shape[1] != len(starts[state]):
            raise SystemExit(f"{entry['run']}: the frames have {trajectories[(state, 1)].shape[1]} residues, the start {len(starts[state])}")
    return ensembles, trajectories, starts, status


def stored_scores(C, key: str) -> dict:
    if key in ("adk", "arf6"):
        return C.read(C.EXP05 / "scores.result.json")["proteins"][key]
    return C.read(C.EXP08 / "scores.result.json")["proteins"][key]


def md_flip_stats(ensembles: dict, state_of: dict, book0, rank, kept: dict) -> dict:
    """The level-0 flips between two ensembles: for the same-state pairs and the between-state pairs, how many residues flipped,
    how far apart the two codes are and where the second sits among the first's neighbours; the between-state flips again at the
    hinge residues and at the backbone-unchanged ones (classes without the first and last five residues)."""
    from ensembits_eval import rvq
    codes = len(book0)
    pooled = {"same_state": [], "between_state": [], "between_state_hinge": [], "between_state_unchanged": []}
    sizes = dict.fromkeys(pooled, 0)
    for a, b in combinations(list(ensembles), 2):
        group = "same_state" if state_of[a] == state_of[b] else "between_state"
        ta, tb = ensembles[a].item.tokens0, ensembles[b].item.tokens0
        fl = rvq.flip_distance(ta, tb, book0, rank)
        pooled[group].append((fl["distance"], fl["rank"]))
        sizes[group] += len(ta)
        if group == "between_state":
            for label, mask in (("between_state_hinge", kept["hinge"]), ("between_state_unchanged", kept["unchanged"])):
                sub = rvq.flip_distance(ta[mask], tb[mask], book0, rank)
                pooled[label].append((sub["distance"], sub["rank"]))
                sizes[label] += int(mask.sum())
    out = {}
    for group, parts in pooled.items():
        d = np.concatenate([p[0] for p in parts]) if parts else np.array([])
        r = np.concatenate([p[1] for p in parts]) if parts else np.array([])
        out[group] = flip_summary(d, r, sizes[group], codes)
    return out


def md(C, only=None):
    from ensembits_eval import baselines, frames, hingebench as hb, model, multiframe as mf, rvq, vendor

    C.check_frozen()
    choice_names = ["P1", "P5", "P10", "P10fps"] + [f"P1d{k}" for k in range(10)] + [f"R{p}s{s}" for p in (1, 5, 10) for s in range(1, 6)]
    tok = model.Tokenizer("cpu")
    measurer = baselines.Measurer(tok)
    prep = mf.Preparer(measurer)
    book0 = measurer.book0
    scales = rvq.codebook_scales(book0)
    rank = rvq.code_rank(scales["matrix"])
    path = C.OUT / "rvq_md_scores.result.json"
    result = C.read(path) if path.exists() and only else {
        "experiment": C.NAME, "stage": "rvqmd", "env": frames.env_digest(C.PROJECT), "model": vendor.model(), "device": "cpu",
        "ensembles": [], "readme_sha256": C.sha(C.frozen_text()), "measures": list(rvq.MEASURES),
        "codebook_scales": {k: v for k, v in scales.items() if k != "matrix"}, "proteins": {}}
    for key in (only or C.PROTEINS):
        began = time.time()
        ensembles, trajectories, starts, status = load_protein(C, key)
        for state in ("open", "closed"):
            cite = ensembles[state].cite()
            if cite not in result["ensembles"]:
                result["ensembles"].append(cite)
        classes = classes_of(starts, hb)
        kept = trimmed(classes, C.TRIM_ENDS)
        old = stored_scores(C, key)
        choices = {k: mf.frame_choices(t) for k, t in trajectories.items()}
        entry = {"status": status, "residues": len(starts["open"]), "classes": classes["sizes"], "classes_trimmed": kept["sizes"],
                 "frames": {f"{state}_r{k}": {name: [int(i) for i in v] for name, v in idx.items()} for (state, k), idx in choices.items()},
                 "choices": {}, "flip_distance": {}}
        worst = 0.0
        print(f"{key}: {status}; classes {classes['sizes']}; {len(choice_names)} frame choices", flush=True)
        for name in choice_names:
            ens, state_of = {}, {}
            for (state, k), trajectory in trajectories.items():
                label = f"{state}_r{k}"
                ens[label] = prep.prepare(f"{key}/{label}", trajectory, choices[(state, k)][name])
                state_of[label] = state
            analysis = mf.analyse(measurer, ens, state_of, between_fn=rvq.between, measures=rvq.MEASURES)
            held, floor = mf.held_out(analysis, rvq.MEASURES), mf.floors(analysis, rvq.MEASURES)
            entry["choices"][name] = {"floors": floor, "held_out": held,
                                      "localisation": mf.localisation(analysis, kept["hinge"], kept["unchanged"], rvq.MEASURES),
                                      "rigid": mf.rigid_leak(analysis, kept["rigid"], rvq.MEASURES)}
            # the gate: every number of the seven measures that experiment 05 or 08 stored for this choice
            before = old["choices"][name]
            for m in mf.MEASURES:
                for label, new, was in (("held-out", held[m]["score"], before["held_out"][m]["score"]),
                                        ("same-state mean", floor[m]["same_mean"], before["floors"][m]["same_mean"]),
                                        ("between-state mean", floor[m]["between_mean"], before["floors"][m]["between_mean"]),
                                        ("residue AUC", floor[m]["residue_auc"], before["floors"][m]["residue_auc"]),
                                        ("pair AUC", floor[m]["pair_auc"], before["floors"][m]["pair_auc"])):
                    worst = max(worst, abs(new - was))
                    if abs(new - was) >= C.GATE:
                        raise SystemExit(f"the reproduction gate failed: {key} {name} {m} {label}: now {new!r}, stored {was!r}; nothing else is scored")
            if name in ("P1", "P5", "P10"):
                entry["flip_distance"][name] = md_flip_stats(ens, state_of, book0, rank, kept)
                h = entry["choices"][name]["held_out"]
                print(f"  {name:7s} held-out " + "  ".join(f"{m} {h[m]['score']:.3f}" for m in ("latent", "flip", "flip2", "flip3", "codeword", "cw2", "cw3")) +
                      f"   (gate so far {worst:.1e}, {time.time() - began:.0f} s)", flush=True)
        entry["reproduces_stored_scores"] = {"largest_difference": worst, "limit": C.GATE,
                                             "against": "results/05-multiframe-hinge-benchmark/scores.result.json" if key in ("adk", "arf6")
                                             else "results/08-more-movers/scores.result.json",
                                             "fields": "held-out score, same-state mean, between-state mean, residue AUC and pair AUC of the seven measures, "
                                                       "at all 29 frame choices"}
        result["proteins"][key] = entry
        C.write(path, result)                                   # after each protein, so a long run is not all lost
    return 0


# ======================================================================================================================
# the contrasts: does a deeper token close the gap to the latent?
# ======================================================================================================================

LEVEL_LEADS = (("flip2", "flip"), ("flip3", "flip"), ("cw2", "codeword"), ("cw3", "codeword"))      # does a deeper level help the token itself


def contrast_rows(scores: dict) -> list:
    """The verdict rows of experiment 05's machinery (`sweep`), for the contrasts of this README: the latent against every depth of
    the flip and of the codeword (level at P = 1, 5, 10 and the gain from one frame to ten), and each deeper token against level 0."""
    from ensembits_eval import multiframe as mf, sweep
    rows = []
    for key, protein in scores["proteins"].items():
        status = protein["status"]
        for comparator in COMPARATORS:
            for at in ("P1", "P5", "P10"):
                for basis in sweep._level_bases(at):
                    h = sweep._held_at(protein, at, basis)
                    cap = mf.CEILING if at == "P1" else sweep.CEILING_MORE
                    rows.append(sweep._row(key, status, "latent", "level", comparator, at, basis, mf.gap(h["latent"]["per_triple"], h[comparator]["per_triple"]),
                                           ceiling=max(h["latent"]["score"], h[comparator]["score"]) >= cap, preregistered=True))
            for basis in sweep.DELTA_BASES:
                high, low = sweep._delta_ends(protein, basis)
                ceiling = (max(low["latent"]["score"], low[comparator]["score"]) >= mf.CEILING
                           or max(high["latent"]["score"], high[comparator]["score"]) >= sweep.CEILING_MORE)
                rows.append(sweep._row(key, status, "latent", "delta", comparator, "1->10", basis, mf.delta_gap(high, low, "latent", comparator),
                                       ceiling=ceiling, preregistered=True))
        for lead, comparator in LEVEL_LEADS:
            for at in ("P1", "P5", "P10"):
                for basis in sweep._level_bases(at):
                    h = sweep._held_at(protein, at, basis)
                    cap = mf.CEILING if at == "P1" else sweep.CEILING_MORE
                    rows.append(sweep._row(key, status, lead, "level", comparator, at, basis, mf.gap(h[lead]["per_triple"], h[comparator]["per_triple"]),
                                           ceiling=max(h[lead]["score"], h[comparator]["score"]) >= cap, preregistered=True))
    return rows


def closing(macro: list, scope: str = "blind") -> list:
    """For every depth of the flip and of the codeword, at each P: does the latent still lead? `closed` if the macro label that survives
    a change of frames is not `adds`; `narrowed` if it is `adds` and the macro gap is at most half of the gap to level 0; `not closed`
    otherwise. The share is gap(depth) / gap(level 0)."""
    out = []
    for family, names in (("flip", ("flip", "flip2", "flip3")), ("codeword", ("codeword", "cw2", "cw3"))):
        for at in ("P1", "P5", "P10"):
            rows = {r["comparator"]: r for r in macro if r["scope"] == scope and r["lead"] == "latent" and r["test"] == "level"
                    and r["at"] == at and r["basis"] == "robust"}
            if names[0] not in rows:
                continue
            base = rows[names[0]]["macro_gap"]
            for depth, name in enumerate(names, 1):
                r = rows[name]
                share = r["macro_gap"] / base if base else None
                state = ("closed" if r["verdict"] != "adds" else "narrowed" if depth > 1 and share is not None and share <= 0.5 else "not closed")
                out.append({"scope": scope, "family": family, "depth": depth, "token": name, "at": at, "label": r["verdict"], "even_label": r.get("even_verdict"),
                            "macro_gap_latent_minus_token": r["macro_gap"], "share_of_the_level_0_gap": share, "gap_state": state,
                            "per_protein": r["per_protein_mean_gap"], "proteins": r["proteins"]})
    return out


def contrasts(C):
    from ensembits_eval import sweep
    scores = C.read(C.OUT / "rvq_md_scores.result.json")
    rows = contrast_rows(scores)
    robust = sweep.robust_rows(rows)
    macro = sweep.macro_rows(rows)
    out = {"experiment": C.NAME, "stage": "rvqmd-contrasts", "ensembles": scores["ensembles"], "readme_sha256": C.sha(C.frozen_text()),
           "closing_blind": closing(macro, "blind"), "closing_all": closing(macro, "all")}
    C.write(C.OUT / "rvq_md_contrasts.result.json", out)
    C.write_csv(C.OUT / "rvq_md_verdicts.csv", rows)
    C.write_csv(C.OUT / "rvq_md_verdicts_robust.csv", robust)
    C.write_csv(C.OUT / "rvq_md_verdicts_macro.csv", macro)
    C.write_csv(C.OUT / "rvq_md_p_sweep.csv", sweep.sweep_rows(scores, tuple(scores["measures"])))
    C.write_csv(C.OUT / "rvq_md_macro_summary.csv", sweep.macro_summary(scores, tuple(scores["measures"])))
    return 0


# ======================================================================================================================
# experiment 04, read off the scores
# ======================================================================================================================

GROUPS = (("X-ray", lambda r: r["subgroup"] == "xray"), ("cryo-EM", lambda r: r["subgroup"] == "em"), ("X-ray + cryo-EM", lambda r: True))
STATIC_MEASURES_SHOWN = ("latent", "flip", "flip2", "flip3", "codeword", "cw2", "cw3", "jaccard", "descriptor")


def rigid_domain(entry: dict) -> bool:
    """README, Part 4: a mover is `rigid-domain` if experiment 04's domain-fit found a dynamic domain turning 20 degrees or more
    (its `medium` and `large` motions) and `local` otherwise (`small`, under 20 degrees, or none found)."""
    d = entry["domains"]
    return bool(d["found"] and d["angle_deg"] is not None and d["angle_deg"] >= 20.0)


def static_analysis(C, drop: set = frozenset(), only=None, suffix: str = ""):
    """AUCs of mover against control for every measure, the latent against every depth of the flip and codeword with experiment 04's
    rule, the localisation, the floors, and the length of the flips. `drop` leaves pairs out (the MISATO-overlapping ones in Part 4)."""
    from ensembits_eval import hingebench as hb

    scores = C.read(C.OUT / "rvq04_scores.result.json")
    pairs = {pid: p for pid, p in scores["pairs"].items() if pid not in drop and (only is None or only(p))}
    out = {"pairs": len(pairs), "dropped": sorted(drop), "groups": {}}
    for label, pick in GROUPS:
        movers = [p for p in pairs.values() if p["role"] == "mover" and pick(p)]
        controls = [p for p in pairs.values() if p["role"] == "control" and pick(p)]
        cell = {"movers": len(movers), "controls": len(controls), "auc": {}, "difference": {}, "floor": {}, "localisation": {}, "flip_distance": {}}
        for m in STATIC_MEASURES_SHOWN:
            mv, ct = [p["whole"][m]["mean"] for p in movers], [p["whole"][m]["mean"] for p in controls]
            cell["auc"][m] = hb.auc_with_interval(mv, ct)
            if len(ct):
                v = np.array(ct)
                cell["floor"][m] = {"median": float(np.median(v)), "q1": float(np.percentile(v, 25)), "q3": float(np.percentile(v, 75)),
                                    "min": float(v.min()), "max": float(v.max()), "n": int(len(v))}
        for m in COMPARATORS + BASELINES:
            res = hb.auc_with_interval([p["whole"]["latent"]["mean"] for p in movers], [p["whole"]["latent"]["mean"] for p in controls],
                                       [p["whole"][m]["mean"] for p in movers], [p["whole"][m]["mean"] for p in controls])
            cell["difference"][m] = {**res, "verdict": hb.verdict(res)}
        per = {m: [] for m in STATIC_MEASURES_SHOWN}
        for p in movers:
            loc = p["localisation"]["hinge_vs_unchanged"]
            if loc.get("estimable"):
                for m in STATIC_MEASURES_SHOWN:
                    per[m].append(loc["measures"][m]["auc"])
        cell["localisation"] = {"movers_estimable": len(per["latent"]),
                                "median_auc": {m: (float(np.median(v)) if v else None) for m, v in per.items()},
                                "difference": {m: {**hb.mean_difference_with_interval(per["latent"], per[m]),
                                                   "verdict": hb.verdict(hb.mean_difference_with_interval(per["latent"], per[m]))}
                                               for m in COMPARATORS + BASELINES}}
        cell["flip_distance"] = flip_groups(C, movers, controls)
        out["groups"][label] = cell
    C.write(C.OUT / f"rvq04_analysis{suffix}.result.json", {"experiment": C.NAME, "stage": f"rvq04-analysis{suffix}", "ensembles": [],
                                                             "no_frames_because": scores["no_frames_because"], "readme_sha256": C.sha(C.frozen_text()),
                                                             "codebook_scales": scores["codebook_scales"], **out})
    return out


def flip_groups(C, movers: list, controls: list) -> dict:
    """The conditional distance of a level-0 flip, pooled over the pairs of a group and as a per-pair median (pairs with at least
    `MIN_FLIPS_PER_PAIR` flips); and the AUC that a mover's median exceeds a control's."""
    from ensembits_eval import hingebench as hb
    arrays = np.load(C.OUT / "rvq04_flip_distances.npz")
    scales = C.read(C.OUT / "rvq04_scores.result.json")["codebook_scales"]
    out = {}
    medians = {}
    for role, members in (("mover", movers), ("control", controls)):
        d = [arrays[f"{pid}__distance"] for pid in (p["pair_id"] for p in members)]
        r = [arrays[f"{pid}__rank"] for pid in (p["pair_id"] for p in members)]
        pooled_d, pooled_r = (np.concatenate(d), np.concatenate(r)) if d else (np.array([]), np.array([]))
        residues = sum(p["unmasked"] for p in members)
        out[role] = flip_summary(pooled_d, pooled_r, residues, 2048)
        out[role]["pairs"] = len(members)
        per = [float(np.median(x)) for x in d if len(x) >= MIN_FLIPS_PER_PAIR]
        medians[role] = per
        out[role]["pairs_with_enough_flips"] = len(per)
        out[role]["per_pair_median_distance"] = {"median": float(np.median(per)), "q1": float(np.percentile(per, 25)), "q3": float(np.percentile(per, 75))} if per else None
        out[role]["median_vs_midpoint"] = ("below" if out[role].get("distance_median", np.inf) <= scales["midpoint"] else "above") if out[role]["flips"] else None
    out["mover_median_exceeds_control"] = hb.auc_with_interval(medians["mover"], medians["control"]) if medians["mover"] and medians["control"] else None
    return out


# ======================================================================================================================
# the chance level of a deeper flip: two residues drawn from the code usage get the same tuple of codes
# ======================================================================================================================

def usage_chance(tokens: np.ndarray) -> dict:
    """tokens (N, 3): per depth k, 1 - sum p^2 over the tuples of the first k codes, the chance that two independent draws from this usage
    differ. A floor near it says the flip is saturated: the test cannot tell a changed residue from a re-drawn one."""
    out = {}
    for depth, name in ((1, "flip"), (2, "flip2"), (3, "flip3")):
        _, counts = np.unique(np.ascontiguousarray(tokens[:, :depth]), axis=0, return_counts=True)
        p = counts / counts.sum()
        out[name] = {"chance_flip": float(1.0 - (p ** 2).sum()), "distinct_tuples": int(len(counts)), "residues": int(counts.sum())}
    return out


def chance(C):
    from ensembits_eval import baselines, hingebench as hb, model, multiframe as mf

    C.check_frozen()
    tok = model.Tokenizer("cpu")
    measurer = baselines.Measurer(tok)
    prep = mf.Preparer(measurer)
    with open(C.EXP04 / "pairs_manifest.csv", newline="") as handle:
        rows = [r for r in csv.DictReader(handle) if r["included"] == "yes"]
    pooled = {"X-ray": [], "cryo-EM": []}
    for row in rows:
        pair = hb.build_pair(C.PROJECT / row["file_a"], row["chain_a"], C.PROJECT / row["file_b"], row["chain_b"])
        for coords in (pair.coords_a, pair.coords_b):
            tokens = measurer.prepare(coords[None]).prepared.encoded.tokens
            pooled["X-ray" if row["subgroup"] == "xray" else "cryo-EM"].append(np.asarray(tokens)[pair.mask])
    out = {"experiment_04": {g: usage_chance(np.concatenate(v)) for g, v in pooled.items()}, "md": {}}
    for key in C.PROTEINS:
        _, trajectories, _, _ = load_protein(C, key)
        choices = {k: mf.frame_choices(t) for k, t in trajectories.items()}
        out["md"][key] = {}
        for name in ("P1", "P5", "P10"):
            tokens = []
            for (state, k), trajectory in trajectories.items():
                tokens.append(np.asarray(prep.prepare(f"{key}/{state}_r{k}", trajectory, choices[(state, k)][name]).item.prepared.encoded.tokens))
            out["md"][key][name] = usage_chance(np.concatenate(tokens))
        print(f"{key}: P10 chance " + "  ".join(f"{m} {v['chance_flip']:.3f}" for m, v in out["md"][key]["P10"].items()), flush=True)
    C.write(C.OUT / "rvq_chance.result.json", {"experiment": C.NAME, "stage": "chance", "ensembles": [], "readme_sha256": C.sha(C.frozen_text()),
                                               "no_frames_because": "the code usage of structures and of MD frames already scored in rvq04 and rvqmd; nothing new is measured of them",
                                               "added": "after the freeze: the chance level of a deeper flip, which the README says is reported and which rvqmd did not write", **out})
    return 0
