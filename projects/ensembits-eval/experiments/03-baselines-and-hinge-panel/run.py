"""Baselines, a strain ablation and a hinge panel: what Ensembits adds to the geometry.

    python run.py adk --open-run <run id> --closed-run <run id>   # part 1
    python run.py panel                                           # part 2
    python run.py report                                          # tables from the two results

Run it as `python -I`, from the project's own interpreter: the structures are
downloaded files and are untrusted. The question, the definitions, the
predictions and what would count as an answer are in README.md, written before
any of this ran.

`adk` repeats the held-out test of experiment 02 with two measures that use no
network (the change in a residue's 16-neighbour set, and the paper's descriptor
loss between real descriptors) beside the network's own, on the 4AKE/1AKE
crystals and on the MD frames of two `openmm.sample` runs, and it first checks
that it reproduces experiment 02's numbers. `panel` does what can be done with
a pair of structures per protein for five more proteins.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

PROJECT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT))                 # this project's own package

from ensembits_eval import backbone, baselines, calibrate, frames, model, pairs, vendor   # noqa: E402

NAME = "03-baselines-and-hinge-panel"
ROOT = PROJECT.parents[1]
INPUTS = ROOT / "data" / "inputs"
PANEL_PDB = PROJECT / "data" / "03-hinge-panel" / "pdb"
PANEL_META = PROJECT / "data" / "03-hinge-panel" / "meta"
EXP02 = PROJECT / "results" / "02-adenylate-kinase-calibration"
OUT = PROJECT / "results" / NAME

THETA = 30.0                  # degrees: a residue is hinge/linker at or above this turn
THETA_SENSITIVITY = (20.0, 45.0)
MARGIN = 0.05                 # the size of a difference between two scores that is called one
RANDOM_MASKS = 200
ADK_LENGTH = 214
OTHER = ("token", "codeword", "decoder", "jaccard", "descriptor")

PANEL = [
    {"key": "AdK", "protein": "adenylate kinase, E. coli",
     "state_a": "open, apo (4AKE)", "state_b": "closed, with Ap5A (1AKE)",
     "a": [(INPUTS / "4ake.pdb", "A"), (INPUTS / "4ake.pdb", "B")],
     "b": [(INPUTS / "1ake.pdb", "A"), (INPUTS / "1ake.pdb", "B")], "pdb": ("4AKE", "1AKE")},
    {"key": "MBP", "protein": "maltodextrin-binding protein, E. coli",
     "state_a": "open, apo (1OMP)", "state_b": "closed, with maltose (1ANF)",
     "a": [(PANEL_PDB / "1OMP.pdb", "A")], "b": [(PANEL_PDB / "1ANF.pdb", "A")],
     "pdb": ("1OMP", "1ANF")},
    {"key": "LAO", "protein": "lysine/arginine/ornithine-binding protein, S. typhimurium",
     "state_a": "open, apo (2LAO)", "state_b": "closed, with lysine (1LST)",
     "a": [(PANEL_PDB / "2LAO.pdb", "A")], "b": [(PANEL_PDB / "1LST.pdb", "A")],
     "pdb": ("2LAO", "1LST")},
    {"key": "calmodulin", "protein": "calmodulin",
     "state_a": "Ca-free, 25 NMR models (1CFC)", "state_b": "4 Ca2+, X-ray (1CLL)",
     "a": [(PANEL_PDB / "1CFC.pdb", "A")], "b": [(PANEL_PDB / "1CLL.pdb", "A")],
     "pdb": ("1CFC", "1CLL")},
    {"key": "T4L", "protein": "T4 lysozyme",
     "state_a": "150L, four chains", "state_b": "148L, one chain (T26E mutant, covalent substrate)",
     "a": [(PANEL_PDB / "150L.pdb", c) for c in "ABCD"], "b": [(PANEL_PDB / "148L.pdb", "E")],
     "pdb": ("150L", "148L")},
    # added after the first panel run and the review: the copies of T4L fall into two groups by their
    # own Cα RMSD (150L B, C, D within 0.7 A of each other; 150L A within 1.1 A of 148L E), so the
    # labels "150L" and "148L" cut across the structure. The grouping was chosen by looking at the
    # same structures, so it favours the measures that read global geometry: post hoc.
    {"key": "T4L-regrouped", "protein": "T4 lysozyme, regrouped by the copies' own Cα RMSD (post hoc)",
     "state_a": "150L chains B, C, D", "state_b": "150L chain A and 148L chain E",
     "a": [(PANEL_PDB / "150L.pdb", c) for c in "BCD"],
     "b": [(PANEL_PDB / "150L.pdb", "A"), (PANEL_PDB / "148L.pdb", "E")], "pdb": ("150L", "148L")},
    {"key": "designed", "protein": "designed 146-residue zinc-gated hinge (proteinCAD)",
     "state_a": "apo design", "state_b": "holo, Zn-bound (a prediction)",
     "a": [(INPUTS / "hinge_resequenced_apo_full_atom.pdb", "A")],
     "b": [(INPUTS / "fixed_hinge_C32_C36_H146_Zn_holo_prediction.pdb", "A")],
     "pdb": None, "sequences_differ_by_design": True},
]


# -- reading and mapping the structures --------------------------------------

def sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()[:16]


def record(pdb_id: str) -> dict:
    """What the PDB itself says an entry is (title, method, resolution), from the
    copy of its metadata fetched next to the structure. Untrusted text, only quoted."""
    path = PANEL_META / f"{pdb_id}.json"
    if not path.is_file():
        return {}
    data = json.loads(path.read_text())
    return {"title": data["struct"]["title"],
            "method": data["exptl"][0]["method"],
            "resolution_A": (data.get("rcsb_entry_info") or {}).get("resolution_combined")}


def build(spec: dict) -> dict:
    """Load every chain of both states, keep the residues all of them have (by
    residue number), and say what that left out and what disagreed."""
    states = {"A": [(path, chain, backbone.read_pdb(path, chain)) for path, chain in spec["a"]],
              "B": [(path, chain, backbone.read_pdb(path, chain)) for path, chain in spec["b"]]}
    every = [s for items in states.values() for _, _, s in items]
    shared = sorted(set.intersection(*[set(s.numbers.tolist()) for s in every]))
    if len(shared) < model.L_MIN:
        raise SystemExit(f"{spec['key']}: only {len(shared)} residues are in every structure; "
                         f"Ensembits needs {model.L_MIN}.")
    gaps = [(x, y) for x, y in zip(shared, shared[1:]) if y != x + 1]
    reference = states["A"][0][2]
    names_at = lambda s: [s.names[int(np.where(s.numbers == n)[0][0])] for n in shared]    # noqa: E731
    reference_names = names_at(reference)
    differences = {}
    for label, items in states.items():
        for path, chain, s in items:
            differences[(label, f"{Path(path).stem}:{chain}")] = [
                (n, x, y) for n, x, y in zip(shared, reference_names, names_at(s)) if x != y]
    between = max(len(v) for (label, _), v in differences.items() if label == "B")
    within = max(len(v) for (label, _), v in differences.items() if label == "A")
    if not spec.get("sequences_differ_by_design") and max(between, within) > max(3, len(shared) // 20):
        raise SystemExit(f"{spec['key']}: the structures differ in sequence at {max(between, within)} "
                         f"of {len(shared)} residues; this is not the same protein.")
    copies = {"A": [], "B": []}
    structures = []
    for label, items in states.items():
        for path, chain, s in items:
            index = np.array([int(np.where(s.numbers == n)[0][0]) for n in shared])
            tag = f"{Path(path).stem}:{chain}"
            for k in range(len(s.coords)):
                copies[label].append((tag if len(s.coords) == 1 else f"{tag}#{k + 1}",
                                      s.coords[k:k + 1, index]))
            structures.append({
                "state": label, "file": Path(path).name, "sha256_16": sha(path), "chain": chain,
                "models": int(len(s.coords)), "residues_in_chain": int(len(s.numbers)),
                "numbered": [int(s.numbers[0]), int(s.numbers[-1])],
                "left_out_to_match_the_others": int(len(s.numbers) - len(shared)),
                "reader_notes": s.notes})
    pdb = spec["pdb"] or ()
    return {"copies": copies, "shared": shared,
            "coords_a": np.concatenate([c for _, c in copies["A"]]),
            "coords_b": np.concatenate([c for _, c in copies["B"]]),
            "mapping": {
                "residues_compared": len(shared), "first": shared[0], "last": shared[-1],
                "gaps_in_numbering": gaps, "structures": structures,
                "sequence_differences_from_state_A_first_chain": {
                    "between_states_max": between, "within_state_A_max": within,
                    "listed_as_number_first_chain_this_chain": {
                        f"{label}:{tag}": v[:12] for (label, tag), v in differences.items() if v}},
                "pdb_records": {pdb_id: record(pdb_id) for pdb_id in pdb}}}


def study(measurer, spec: dict) -> dict:
    """A pair of states, all the way through: items, the analysis, the classes."""
    built = build(spec)
    items, state_of = {}, {}
    for label, copies in built["copies"].items():
        for name, coords in copies:
            items[name] = measurer.prepare(coords)
            state_of[name] = label
    analysis = baselines.analyse(measurer, items, state_of)
    classes = pairs.classes(built["coords_a"], built["coords_b"], THETA)
    return {"built": built, "items": items, "analysis": analysis, "classes": classes}


# -- reading the results ------------------------------------------------------

def verdict(difference) -> str:
    """The README's rule, on a per-triple paired difference of latent minus another measure."""
    if difference is None:
        return "no held-out test (needs two copies of one state)"
    if difference["min"] > 0 and difference["mean"] >= MARGIN:
        return "adds"
    if difference["max"] < 0 and difference["mean"] <= -MARGIN:
        return "loses"
    return "reflects"


def enrichment_verdict(auc_latent: float, auc_other: float) -> str:
    gap = auc_latent - auc_other
    return "more enriched" if gap > MARGIN else "less enriched" if gap < -MARGIN else "similar"


def dataset(analysis, classes=None) -> dict:
    """What one pool of ensembles gave, as a plain dict."""
    out = {"pairs": {k: len(v) for k, v in analysis.pairs.items()},
           "triples": len(analysis.triples),
           "measures_between_vs_same": analysis.ratios(),
           "held_out": analysis.score()}
    if analysis.triples:
        out["paired_latent_minus"] = {m: analysis.paired_difference("latent", m) for m in OTHER}
        out["verdict_latent_vs"] = {m: verdict(out["paired_latent_minus"][m]) for m in OTHER}
        # not in the README's rules, which compare the latent only: added when the
        # tables were seen, to put per-triple differences under "the quantised outputs lose signal"
        out["post_hoc_paired_quantised_minus_raw"] = {
            a: {b: analysis.paired_difference(a, b) for b in ("jaccard", "descriptor")}
            for a in ("token", "codeword", "decoder")}
        # added after review: where Jaccard commits against where it ties, and each
        # reference on its own (a reference unlike its state-mates hides in the pooled mean)
        out["post_hoc_split_by_jaccard_decision"] = analysis.split_by_decision("jaccard")
        out["held_out_by_reference"] = analysis.by_reference()
    return out


def ablation(analysis, classes, rng) -> dict:
    """The held-out score on subsets of residues, beside random subsets of the same size."""
    length = len(classes.hinge)
    combined = classes.hinge | classes.nn_changed
    masks = {"all residues": None,
             "without hinge": ~classes.hinge,
             "without NN-changed": ~classes.nn_changed,
             "without hinge or NN-changed": ~combined,
             "strictly rigid only": classes.rigid,
             "hinge only": classes.hinge,
             "NN-changed only": classes.nn_changed,
             "hinge or NN-changed only": combined}
    per_residue = {m: analysis.closer[m].mean(0) for m in baselines.HELD_OUT}
    out = {}
    for name, mask in masks.items():
        size = length if mask is None else int(mask.sum())
        row = {"residues": size, "score": analysis.score(mask) if size else None}
        if mask is not None and 0 < size < length:
            draws = [rng.choice(length, size=size, replace=False) for _ in range(RANDOM_MASKS)]
            row["random_subsets_of_the_same_size"] = {
                m: {"mean": float(np.mean([per_residue[m][d].mean() for d in draws])),
                    "p2.5": float(np.percentile([per_residue[m][d].mean() for d in draws], 2.5)),
                    "p97.5": float(np.percentile([per_residue[m][d].mean() for d in draws], 97.5))}
                for m in baselines.HELD_OUT}
        if mask is not None and size:
            row["same_vs_between"] = analysis.ratios(mask)
        if size and analysis.triples:
            row["paired_latent_minus"] = {m: analysis.paired_difference("latent", m, mask)
                                          for m in ("descriptor", "jaccard", "token")}
        out[name] = row
    return out


def reproduce(analysis, path: Path, label: str) -> dict:
    """Experiment 02's own numbers, from its own result file, against this code's."""
    old = json.loads(Path(path).read_text())["measured"]
    score, ratios = analysis.score(), analysis.ratios()
    pairs_ = {
        "held-out latent": (score["latent"]["score"], old["latent_closer"]["by_tier"]["all"]),
        "held-out decoder": (score["decoder"]["score"], old["decoder_closer"]["by_tier"]["all"]),
        "same-state flips": (ratios["flip"]["same_mean"], old["same_state"]["flip_rate"]["by_tier"]["all"]),
        "between-state flips": (ratios["flip"]["between_mean"], old["between_state"]["flip_rate"]["by_tier"]["all"]),
        "triples": (len(analysis.triples), old["latent_closer"]["triples"])}
    worst = max(abs(mine - theirs) for mine, theirs in pairs_.values())
    if worst > 1e-6:
        raise SystemExit(f"{label} does not reproduce experiment 02 (largest difference {worst:.2e}):\n"
                         + "\n".join(f"  {k}: now {a!r}, then {b!r}" for k, (a, b) in pairs_.items()))
    print(f"  reproduces experiment 02 ({label}): " + ", ".join(
        f"{k} {a:.4f}" for k, (a, b) in pairs_.items() if k != "triples") + f"; largest difference {worst:.1e}")
    return {k: {"now": float(a), "experiment_02": float(b)} for k, (a, b) in pairs_.items()} | {
        "largest_difference": float(worst), "against": str(Path(path).name)}


def write(result: dict, name: str):
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / name).write_text(json.dumps(result, indent=1, default=lambda x: x.tolist()
                                       if hasattr(x, "tolist") else str(x)))
    print(f"\nwrote {OUT / name}")


# -- printing: for whoever is running it --------------------------------------

def show_scores(title: str, held: dict, ratios: dict | None = None):
    print(f"\n--- {title}")
    if ratios:
        print(f"  {'measure':11s} {'same':>8s} {'between':>8s} {'ratio':>6s} {'auc':>6s}")
        for m, r in ratios.items():
            print(f"  {m:11s} {r.get('same_mean', float('nan')):8.3f} {r['between_mean']:8.3f} "
                  f"{r.get('ratio_between_over_same') or float('nan'):6.2f} "
                  f"{r.get('auc_between_vs_same', float('nan')):6.3f}")
    print(f"  held-out (chance 0.5):  {'score':>7s} {'range over triples':>20s} {'decided':>8s}")
    for m in baselines.HELD_OUT:
        h = held[m]
        if h is None:
            print(f"    {m:11s} n/a")
        else:
            print(f"    {m:11s}   {h['score']:.3f}   [{h['range'][0]:.3f}, {h['range'][1]:.3f}]   {h['decided']:.2f}")


# -- part 1 -----------------------------------------------------------------

def md_items(measurer, open_run: str, closed_run: str, p: int, replicas: int = 3):
    runs = {"open": frames.get(open_run), "closed": frames.get(closed_run)}
    items, state_of, chosen = {}, {}, {}
    for state, ensemble in runs.items():
        if ensemble.residues != ADK_LENGTH:
            raise SystemExit(f"{ensemble.run_id} has {ensemble.residues} residues; this compares {ADK_LENGTH}.")
        for member in ensemble.members[:replicas]:
            trajectory = backbone.load(ensemble, member)
            pick = backbone.choose_frames(len(trajectory), p, "even")
            key = f"{state}_{member.name}"
            items[key], state_of[key], chosen[key] = measurer.prepare(trajectory[pick]), state, pick
    return runs, items, state_of, chosen


def adk(arguments) -> int:
    tok = model.Tokenizer(arguments.device)
    measurer = baselines.Measurer(tok)
    rng = np.random.default_rng(0)
    spec = PANEL[0]
    print("loading 4AKE and 1AKE with the strict reader, and against mdtraj's loader")
    crystal = study(measurer, spec)
    for label in ("A", "B"):
        for (path, chain), (name, coords) in zip(spec["a" if label == "A" else "b"], crystal["built"]["copies"][label]):
            loaded = backbone.load_structure(path, chain=chain)
            if np.abs(loaded - coords).max() > 2e-2:
                raise SystemExit(f"{name}: the strict reader and mdtraj's loader disagree")
    analysis, classes = crystal["analysis"], crystal["classes"]
    print(f"classes at {THETA:.0f} degrees: {classes.sizes()}")
    print(f"same-state spread of the crystal copies: {classes.same_state}")
    reproduction = {"crystal": reproduce(analysis, EXP02 / "crystal.result.json", "crystal")}
    results = {"crystal": dataset(analysis)}
    show_scores("crystals, P = 1 (4 structures, 8 triples)", results["crystal"]["held_out"],
                results["crystal"]["measures_between_vs_same"])

    ablate = {"classes": classes.sizes(), "threshold_deg": THETA,
              "same_state_spread": classes.same_state, "crystal": ablation(analysis, classes, rng)}
    sensitivity = {}
    for theta in THETA_SENSITIVITY:
        other = pairs.classes(crystal["built"]["coords_a"], crystal["built"]["coords_b"], theta)
        rows = ablation(analysis, other, rng)
        sensitivity[str(theta)] = {"classes": other.sizes(),
                                   "rows": {k: {"residues": v["residues"], "score": v["score"]}
                                            for k, v in rows.items()
                                            if "hinge" in k or "rigid" in k}}
    ablate["sensitivity_to_the_hinge_threshold"] = sensitivity
    print("\n--- strain ablation on the crystals (held-out score, tie = half)")
    print(f"  {'residues kept':34s} {'n':>4s}  " + "  ".join(f"{m:>10s}" for m in baselines.HELD_OUT))
    for name, row in ablate["crystal"].items():
        cells = ["      n/a  " if row["score"] is None or row["score"][m] is None else
                 f"{row['score'][m]['score']:.3f} ({row['score'][m]['decided']:.2f})" for m in baselines.HELD_OUT]
        print(f"  {name:34s} {row['residues']:4d}  " + "  ".join(f"{c:>10s}" for c in cells))
    print("  (in brackets: the share of residues where the two distances were not tied)")

    write({"experiment": NAME, "stage": "adk-crystal", "env": frames.env_digest(PROJECT),
           "model": vendor.model(), "device": arguments.device, "ensembles": [],
           "no_frames_because": "crystal structures from the PDB (4AKE, 1AKE), not frames of a simulation",
           "definitions": {"threshold_deg": THETA, "margin": MARGIN, "random_subsets": RANDOM_MASKS,
                           "neighbours": baselines.NEIGHBOURS},
           "mapping": crystal["built"]["mapping"], "reproduces_experiment_02": reproduction["crystal"],
           "results": results["crystal"], "strain_ablation": ablate,
           "not_shown": [
               "that the rigid residues are rigid in solution: they are rigid between two crystals",
               "that 'closer to a held-out copy of my state' is not 'closer to my crystal form': chains A "
               "and B of one file share a lattice, a ligand state and a refinement"]},
          "adk-crystal.result.json")

    print("\nloading the MD frames through assay.ensembles")
    md = {}
    for p in (1, 10):
        runs, items, state_of, chosen = md_items(measurer, arguments.open_run, arguments.closed_run, p)
        analysis_md = baselines.analyse(measurer, items, state_of)
        reproduction[f"md_p{p}"] = reproduce(
            analysis_md, EXP02 / ("md.result.json" if p == 10 else "md.p1-even.result.json"), f"MD P={p}")
        md[p] = {"analysis": analysis_md, "result": dataset(analysis_md),
                 "ablation": ablation(analysis_md, classes, rng), "chosen": chosen}
        show_scores(f"MD, P = {p} frames per ensemble, chosen evenly (6 ensembles, 36 triples)",
                    md[p]["result"]["held_out"], md[p]["result"]["measures_between_vs_same"])
    write({"experiment": NAME, "stage": "adk-md", "env": frames.env_digest(PROJECT),
           "model": vendor.model(), "device": arguments.device,
           "ensembles": [item.cite() for item in runs.values()],
           "frames": {"scheme": "even", "p_values": [1, 10], "replicas_per_state": 3,
                      "past_trained_p": False,
                      "chosen": {str(p): md[p]["chosen"] for p in md}},
           "definitions": {"threshold_deg": THETA, "margin": MARGIN,
                           "masks": "the residue classes of the 4AKE/1AKE crystal pair, applied to MD frames"},
           "reproduces_experiment_02": {k: v for k, v in reproduction.items() if k != "crystal"},
           "results": {f"P={p}": md[p]["result"] for p in md},
           "strain_ablation_with_crystal_masks": {f"P={p}": md[p]["ablation"] for p in md},
           "not_shown": [
               "anything about the transition between the states: the replicas start from one structure per state",
               "that implicit solvent, 310 K and 0.2 ns resemble Ensembits' training data",
               "that these masks are the right ones for the MD frames: they come from the crystals"]},
          "adk-md.result.json")
    return 0


# -- part 2 -----------------------------------------------------------------

def panel(arguments) -> int:
    tok = model.Tokenizer(arguments.device)
    measurer = baselines.Measurer(tok)
    rows = {}
    for spec in PANEL:
        print(f"\n=== {spec['key']}: {spec['state_a']}  ->  {spec['state_b']}")
        try:
            done = study(measurer, spec)
        except (backbone.BackboneError, baselines.BaselineError, pairs.PairError) as error:
            print(f"  could not tell: {error}")
            rows[spec["key"]] = {"protein": spec["protein"], "could_not_tell": str(error)}
            continue
        built, analysis, classes = done["built"], done["analysis"], done["classes"]
        a, b = built["coords_a"], built["coords_b"]
        cross = [pairs.ca_rmsd(x, y) for x in a for y in b]
        within = {label: [pairs.ca_rmsd(coords[i], coords[j])
                          for i in range(len(coords)) for j in range(i + 1, len(coords))]
                  for label, coords in (("A", a), ("B", b)) if len(coords) > 1}
        if spec["key"] == "AdK":
            old = json.loads((EXP02 / "crystal.result.json").read_text())["geometry"]
            mine = {"open_A_vs_closed_A": pairs.ca_rmsd(a[0], b[0]),
                    "open_A_vs_open_B": within["A"][0], "closed_A_vs_closed_B": within["B"][0]}
            theirs = {"open_A_vs_closed_A": old["ca_rmsd_all_fit_A"],
                      "open_A_vs_open_B": old["same_state_ca_rmsd_A"]["open"],
                      "closed_A_vs_closed_B": old["same_state_ca_rmsd_A"]["closed"]}
            worst = max(abs(mine[k] - theirs[k]) for k in mine)
            if worst > 2e-3:
                raise SystemExit(f"the global CA RMSDs do not reproduce experiment 02's "
                                 f"({mine} against {theirs})")
            print(f"  global CA RMSD reproduces experiment 02: {', '.join(f'{k} {v:.2f}' for k, v in mine.items())} A")
        names_a = [name for name, _ in built["copies"]["A"]]
        names_b = [name for name, _ in built["copies"]["B"]]
        by_copy = {name: [float(pairs.ca_rmsd(a[i], y)) for y in b] for i, name in enumerate(names_a)}
        result = dataset(analysis)
        between_values = {m: analysis.pair_values[m][1].mean(0) for m in baselines.MEASURES}
        positive, negative = classes.hinge | classes.nn_changed, classes.rigid
        enrich = pairs.enrichment(between_values, positive, negative)
        if enrich["estimable"]:
            enrich["latent_vs_others"] = {m: enrichment_verdict(enrich["measures"]["latent"]["auc"],
                                                               enrich["measures"][m]["auc"])
                                          for m in baselines.MEASURES if m != "latent"}
        row = {
            "protein": spec["protein"], "state_a": spec["state_a"], "state_b": spec["state_b"],
            "mapping": built["mapping"],
            "copies": {"A": len(a), "B": len(b)},
            "global_ca_rmsd_A": {"state_B_copies": names_b,
                                 "state_A_copy_to_each_B_copy": by_copy if len(a) <= 5 else {
                                     "median": float(np.median(cross)), "n_pairs": len(cross)},
                                 "cross_state_mean": float(np.mean(cross)),
                                 "cross_state_range": [float(min(cross)), float(max(cross))],
                                 "same_state_range": {k: [float(min(v)), float(max(v))]
                                                      for k, v in within.items()}},
            "share_of_residues_with_changed_16_neighbour_set": {
                "between_states": float(classes.changed_share.mean()),
                "same_state": {k: v["share_residues_with_changed_neighbour_set"]
                               for k, v in classes.same_state.items()}},
            "classes": classes.sizes(), "same_state_spread": classes.same_state,
            "result": result, "enrichment_hinge_or_nn_changed_vs_rigid": enrich,
            "one_sided_held_out": bool(analysis.triples) and (len(a) < 2 or len(b) < 2)}
        rows[spec["key"]] = row
        m = built["mapping"]
        print(f"  {m['residues_compared']} residues compared ({m['first']}-{m['last']}); copies A {len(a)}, B {len(b)}; "
              f"Ca RMSD {np.mean(cross):.2f} A; neighbour set changed at "
              f"{classes.changed_share.mean():.0%} of residues; classes {classes.sizes()}")
        for s in m["structures"]:
            extra = {k: v for k, v in s["reader_notes"].items()
                     if v and k not in ("models",)}
            print(f"    {s['state']} {s['file']} chain {s['chain']}: {s['residues_in_chain']} residues "
                  f"(numbered {s['numbered'][0]}-{s['numbered'][1]}), {s['models']} model(s), "
                  f"{s['left_out_to_match_the_others']} left out to match" + (f"; {extra}" if extra else ""))
        sd = m["sequence_differences_from_state_A_first_chain"]
        print(f"    sequence differences from the first A chain: {sd['between_states_max']} between states, "
              f"{sd['within_state_A_max']} within A: {sd['listed_as_number_first_chain_this_chain']}")
        ratios = result["measures_between_vs_same"]
        print("    " + "; ".join(f"{k} {v['between_mean']:.2f}" + (f" (same {v['same_mean']:.2f})" if v.get("same_mean") is not None else "")
                                 for k, v in ratios.items()))
        if analysis.triples:
            show_scores(f"{spec['key']} held-out ({len(analysis.triples)} triples"
                        f"{', one-sided' if row['one_sided_held_out'] else ''})", result["held_out"])
            print("  latent versus others: " + str(result["verdict_latent_vs"]))
        if enrich["estimable"]:
            print("  enrichment (hinge or NN-changed vs rigid) AUC: " + ", ".join(
                f"{k} {v['auc']:.2f}" for k, v in enrich["measures"].items())
                + f"   [{enrich['positive']} vs {enrich['negative']} residues]")
        else:
            print(f"  enrichment not estimable: {enrich['positive']} vs {enrich['negative']} residues")
    write({"experiment": NAME, "stage": "panel", "env": frames.env_digest(PROJECT),
           "model": vendor.model(), "device": arguments.device, "ensembles": [],
           "no_frames_because": "static structures from the PDB and from data/inputs, not frames of a simulation",
           "definitions": {"threshold_deg": THETA, "margin": MARGIN, "neighbours": baselines.NEIGHBOURS,
                           "frames_per_ensemble": 1},
           "panel": rows,
           "not_shown": [
               "anything about molecular dynamics: no frames were simulated for the panel",
               "that two crystal chains, or NMR models, are independent draws of one state"]},
          "panel.result.json")
    return 0

# -- the report: tables from the results, prose from report_text.md -----------

import csv                                                      # noqa: E402

HERE = Path(__file__).resolve().parent
LABELS = {"token": "level-0 token (flip)", "latent": "latent z", "codeword": "level-0 codeword",
          "decoder": "decoded set (decoder)", "jaccard": "16-NN Jaccard", "descriptor": "raw descriptor loss",
          "flip": "level-0 token (flip)"}
NO_NETWORK = {"jaccard", "descriptor"}


def md_table(header, rows) -> str:
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(lines)


def f2(x, spec="{:.2f}"):
    return "n/a" if x is None else spec.format(x)


def span(h, digits=2):
    return f"{h['score']:.{digits}f} ({h['range'][0]:.{digits}f}–{h['range'][1]:.{digits}f})"


def tables(crystal, md, panel_) -> dict:
    sets = {"crystals, P=1": crystal["results"], "MD, P=1": md["results"]["P=1"],
            "MD, P=10": md["results"]["P=10"]}
    out = {}
    # 1. the held-out test, every measure, three data sets
    rows = []
    for m in baselines.HELD_OUT:
        row = [LABELS[m] + ("" if m not in NO_NETWORK else " (no network)")]
        for r in sets.values():
            h = r["held_out"][m]
            row += [span(h), f"{h['decided']:.0%}"]
        rows.append(row)
    header = ["measure"] + [x for k in sets for x in (f"{k}: score (range over triples)", "decided")]
    out["baselines_held_out"] = md_table(header, rows)
    # 2. same-state vs between-state
    rows = []
    for m in baselines.MEASURES:
        row = [LABELS[m] + ("" if m not in NO_NETWORK else " (no network)")]
        for r in sets.values():
            v = r["measures_between_vs_same"][m]
            row.append(f"{v['same_mean']:.2f} → {v['between_mean']:.2f} (×{v['ratio_between_over_same']:.2f}, AUC {v['auc_between_vs_same']:.2f})")
        rows.append(row)
    out["baselines_ratios"] = md_table(["measure (mean per residue)"] + [f"{k}: same → between" for k in sets], rows)
    # 3. the verdicts
    rows = []
    for m in OTHER:
        row = [LABELS[m] + ("" if m not in NO_NETWORK else " (no network)")]
        for r in sets.values():
            d, v = r["paired_latent_minus"][m], r["verdict_latent_vs"][m]
            row.append(f"{d['mean']:+.3f} [{d['min']:+.3f}, {d['max']:+.3f}] **{v}**")
        rows.append(row)
    out["verdicts"] = md_table(["latent z minus …"] + list(sets), rows)
    # 4. the strain ablation
    ab = crystal["strain_ablation"]["crystal"]
    rows = []
    for name, row in ab.items():
        sc, rnd = row["score"], row.get("random_subsets_of_the_same_size")
        band = "—" if not rnd else f"{rnd['latent']['mean']:.2f} ({rnd['latent']['p2.5']:.2f}–{rnd['latent']['p97.5']:.2f})"
        rows.append([name, row["residues"], span(sc["latent"]), span(sc["descriptor"]), span(sc["token"]),
                     f"{sc['jaccard']['score']:.2f} ({sc['jaccard']['decided']:.0%} decided)", band])
    out["ablation"] = md_table(["residues kept", "n", "latent z", "raw descriptor", "level-0 token",
                                "16-NN Jaccard", "latent z on random subsets of that size"], rows)
    rows = []
    for name, row in ab.items():
        pl = row.get("paired_latent_minus")
        if not pl:
            continue
        cells = [name, row["residues"]]
        for m in ("descriptor", "jaccard"):
            d = pl[m]
            text = f"{d['mean']:+.3f} [{d['min']:+.3f}, {d['max']:+.3f}] **{verdict(d)}**"
            if m == "jaccard" and name in ("without NN-changed", "without hinge or NN-changed", "strictly rigid only"):
                text += " (by construction: Jaccard ties on NN-stable residues)"
            if m == "jaccard" and name in ("NN-changed only", "hinge or NN-changed only"):
                text += " (selected on Jaccard's own change)"
            cells.append(text)
        rows.append(cells)
    out["ablation_paired"] = md_table(["residues kept", "n", "latent z minus raw descriptor", "latent z minus 16-NN Jaccard"], rows)
    rows = []
    for a in ("token", "codeword", "decoder"):
        row = [LABELS[a]]
        for r in sets.values():
            for b in ("jaccard", "descriptor"):
                d = r["post_hoc_paired_quantised_minus_raw"][a][b]
                row.append(f"{d['mean']:+.2f} [{d['min']:+.2f}, {d['max']:+.2f}] **{verdict(d)}**")
        rows.append(row)
    header = ["minus …"] + [f"{k}: {b}" for k in sets for b in ("16-NN Jaccard", "raw descriptor")]
    out["quantized_vs_raw"] = md_table(header, rows)
    rows = []
    for k, r in sets.items():
        sp = r["post_hoc_split_by_jaccard_decision"]
        rows.append([k, sp["cells_decided"], sp["cells_tied"],
                     " / ".join(f"{sp['where_decided'][m]:.2f}" for m in ("jaccard", "latent", "descriptor", "token")),
                     " / ".join(f"{sp['where_tied'][m]:.2f}" for m in ("jaccard", "latent", "descriptor", "token"))])
    out["jaccard_split"] = md_table(["data set", "cells where Jaccard commits", "cells where it ties",
                                     "score where it commits: Jaccard / latent / descriptor / token",
                                     "score where it ties: Jaccard (½ by definition) / latent / descriptor / token"], rows)
    # 5. threshold sensitivity
    sens = crystal["strain_ablation"]["sensitivity_to_the_hinge_threshold"]
    rows = []
    for th, label in (("20.0", "20°"), ("30.0", "30° (primary)"), ("45.0", "45°")):
        if th == "30.0":
            sizes, rr = crystal["strain_ablation"]["classes"], ab
        else:
            sizes, rr = sens[th]["classes"], sens[th]["rows"]
            rr = {k: {"residues": v["residues"], "score": v["score"]} for k, v in rr.items()}
        cells = [label, sizes["hinge"]]
        for key in ("strictly rigid only", "hinge only"):
            sc = rr[key]["score"]
            cells += [rr[key]["residues"], f"{sc['latent']['score']:.2f}", f"{sc['descriptor']['score']:.2f}"]
        rows.append(cells)
    out["sensitivity"] = md_table(["hinge threshold", "hinge residues", "strictly rigid: n", "latent", "descriptor",
                                   "hinge only: n", "latent", "descriptor"], rows)
    # 6. the same masks on MD frames
    rows = []
    am = md["strain_ablation_with_crystal_masks"]
    for name in ("all residues", "strictly rigid only", "hinge only", "NN-changed only"):
        row = [name, am["P=1"][name]["residues"]]
        for P in ("P=1", "P=10"):
            sc = am[P][name]["score"]
            row += [f"{sc['latent']['score']:.2f}", f"{sc['descriptor']['score']:.2f}", f"{sc['jaccard']['score']:.2f}"]
        rows.append(row)
    out["ablation_md"] = md_table(["residues kept (masks from the crystals)", "n", "P=1 latent", "descriptor", "Jaccard",
                                   "P=10 latent", "descriptor", "Jaccard"], rows)
    # 7. the panel, one row per data set
    rows, csv_rows = [], []
    pan = panel_["panel"]

    def row_for(label, protein, r, rmsd, nn, copies, enrich, one_sided):
        mb = r["measures_between_vs_same"]
        held = r["held_out"]
        cells = [label, f2(rmsd), nn or "n/a", copies]
        for m in ("flip", "latent", "jaccard", "descriptor"):
            v = mb[m]
            cells.append(f"{v['between_mean']:.2f}" + (f" ; {v['same_mean']:.2f}" if v.get("same_mean") is not None else " ; —"))
        if r["triples"]:
            cells.append(" / ".join(f"{held[m]['score']:.2f}" for m in ("latent", "descriptor", "jaccard")) +
                         f" ({r['triples']} triples{', one-sided' if one_sided else ''})")
        else:
            cells.append("no copies: not run")
        if enrich and enrich.get("estimable"):
            e = enrich["measures"]
            cells.append(f"{e['latent']['auc']:.2f} (×{e['latent']['ratio']:.1f} shift) / {e['descriptor']['auc']:.2f} "
                         f"({enrich['positive']} vs {enrich['negative']} residues)")
        else:
            cells.append("not estimable" if enrich else "—")
        return cells

    def nn_text(v):
        b = v["share_of_residues_with_changed_16_neighbour_set"]
        same = "; ".join(f"{k} {x:.2f}" for k, x in b["same_state"].items())
        return f"{b['between_states']:.2f}" + (f" ; {same}" if same else " ; —")

    adk_pan = pan["AdK"]
    rows.append(row_for("AdK crystals (4AKE → 1AKE), P=1", "AdK", crystal["results"],
                        adk_pan["global_ca_rmsd_A"]["cross_state_mean"], nn_text(adk_pan), "2 / 2",
                        adk_pan["enrichment_hinge_or_nn_changed_vs_rigid"], False))
    for P in ("P=1", "P=10"):
        rows.append(row_for(f"AdK MD, {P} (3 replicas per state)", "AdK", md["results"][P], None, None, "3 / 3", None, False))
    names = {"MBP": "MBP (1OMP → 1ANF)", "LAO": "LAO (2LAO → 1LST)", "calmodulin": "calmodulin (1CFC NMR → 1CLL)",
             "T4L": "T4L (150L → 148L)", "T4L-regrouped": "T4L regrouped by RMSD (post hoc)", "designed": "designed hinge (apo → Zn holo, predicted)"}
    for key, label in names.items():
        v = pan[key]
        if "could_not_tell" in v:
            rows.append([label, "could not tell: " + v["could_not_tell"]] + [""] * 8)
            continue
        c = v["copies"]
        rows.append(row_for(label + ", P=1", key, v["result"], v["global_ca_rmsd_A"]["cross_state_mean"], nn_text(v),
                            f"{c['A']} / {c['B']}", v["enrichment_hinge_or_nn_changed_vs_rigid"], v["one_sided_held_out"]))
    out["panel"] = md_table(
        ["data set", "Cα RMSD, Å (all residues, one fit)", "16-NN set changed: between ; same-state",
         "copies A / B", "flip: between ; same", "latent z: between ; same", "Jaccard: between ; same",
         "raw descriptor: between ; same", "held-out score: latent / descriptor / Jaccard",
         "enrichment AUC at hinge ∪ NN-changed vs rigid: latent / descriptor"], rows)
    # 8. what was mapped
    rows = []
    for key in names:
        v = pan[key]
        if "could_not_tell" in v:
            continue
        m = v["mapping"]
        used = "; ".join(f"{s['file']} chain {s['chain']}" + (f" ({s['models']} models)" if s["models"] > 1 else "")
                         + (f" [{s['left_out_to_match_the_others']} residues left out to match]" if s["left_out_to_match_the_others"] else "")
                         for s in m["structures"])
        notes = []
        for s in m["structures"]:
            rn = s["reader_notes"]
            if rn.get("hetatm_amino_acids_left_out"):
                notes.append(f"{s['file']}: HETATM amino-acid residue {rn['hetatm_amino_acids_left_out'][0][1:]} (a bound ligand) left out")
            if rn.get("incomplete_backbone_left_out"):
                notes.append(f"{s['file']}: residue {rn['incomplete_backbone_left_out'][0][0]} has no full backbone, left out")
        sd = m["sequence_differences_from_state_A_first_chain"]
        seq = f"{sd['between_states_max']} of {m['residues_compared']} residues differ between the states"
        listed = {k: v2 for k, v2 in sd["listed_as_number_first_chain_this_chain"].items() if k.startswith("B:")}
        if listed and sd["between_states_max"] <= 8:
            seq += " (" + ", ".join(f"{a}{n}{b}" for v2 in listed.values() for n, a, b in
                                     [(n, backbone.ONE_LETTER.get(x, "X"), backbone.ONE_LETTER.get(y, "X")) for n, x, y in v2]) + ")"
        rows.append([key, used, f"{m['first']}–{m['last']} ({m['residues_compared']})", seq,
                     "; ".join(notes) or "—"])
    out["panel_mapping"] = md_table(["protein", "structures read", "residues compared", "sequence", "left out and why"], rows)
    return out, sets, pan


CAVEATS = {
    "AdK crystals P=1": "chains A and B of a file share a lattice and a ligand state: copies cannot separate state from crystal form; Ap5A not in the backbone",
    "AdK MD P=1": "3 replicas x 0.2 ns, implicit solvent, one starting structure per state; six ensembles reused across 36 triples",
    "AdK MD P=10": "ten evenly spaced frames per replica; otherwise as P=1; ten is the most the model was trained on",
    "MBP P=1": "one chain per state: no same-state floor, no held-out test; maltose not in the backbone",
    "LAO P=1": "one chain per state: no floor, no held-out test; 1LST's bound lysine is a HETATM residue named LYS, left out",
    "calmodulin P=1": "NMR models against an X-ray structure: method and state are confounded; apo models differ among themselves as much as from holo; one-sided held-out test; enrichment not estimable (one strictly rigid residue)",
    "T4L P=1": "150L chains differ among themselves and sit at different distances from 148L: not a clean two-state pair; 148L has four substitutions; one-sided held-out test",
    "T4L-regrouped P=1": "post hoc: groups chosen from these structures' own RMSDs (B, C, D against A and 148L E), which favours measures that read global geometry; 148L has four substitutions",
    "designed P=1": "sequences differ between the states; the holo is a prediction and its zinc is not in the backbone; no copies: no floor, no held-out test",
}


def csv_rows(crystal, md, panel_):
    rows = []
    pan = panel_["panel"]

    def add(label, protein, state_a, state_b, residues, copies, p, r, rmsd, nn, enrich, one_sided):
        mb, held = r["measures_between_vs_same"], r["held_out"]
        row = {"dataset": label, "protein": protein, "state_a": state_a, "state_b": state_b, "residues": residues,
               "copies_a": copies[0], "copies_b": copies[1], "frames_per_ensemble": p,
               "ca_rmsd_A": rmsd, "nn_changed_between": nn[0], "nn_changed_same": nn[1]}
        for m in baselines.MEASURES:
            row[f"{m}_between"], row[f"{m}_same"] = mb[m]["between_mean"], mb[m].get("same_mean")
            row[f"{m}_ratio"], row[f"{m}_auc_between_vs_same"] = mb[m].get("ratio_between_over_same"), mb[m].get("auc_between_vs_same")
        row["triples"], row["held_out_sided"] = r["triples"], ("one" if one_sided else "two") if r["triples"] else ""
        for m in baselines.HELD_OUT:
            h = held[m]
            row[f"heldout_{m}"] = h["score"] if h else None
            row[f"heldout_{m}_range_lo"] = h["range"][0] if h else None
            row[f"heldout_{m}_range_hi"] = h["range"][1] if h else None
            row[f"heldout_{m}_decided"] = h["decided"] if h else None
        if "verdict_latent_vs" in r:
            for m in OTHER:
                row[f"latent_vs_{m}"] = r["verdict_latent_vs"][m]
        for m in baselines.MEASURES:
            row[f"enrichment_auc_{m}"] = (enrich["measures"][m]["auc"] if enrich and enrich.get("estimable") else None)
        row["enrichment_hinge_or_nn_changed"] = enrich["positive"] if enrich else None
        row["enrichment_rigid"] = enrich["negative"] if enrich else None
        row["caveat"] = CAVEATS[label]
        rows.append(row)

    a = pan["AdK"]
    nn = lambda v: (v["share_of_residues_with_changed_16_neighbour_set"]["between_states"],       # noqa: E731
                    float(np.mean(list(v["share_of_residues_with_changed_16_neighbour_set"]["same_state"].values())))
                    if v["share_of_residues_with_changed_16_neighbour_set"]["same_state"] else None)
    add("AdK crystals P=1", a["protein"], a["state_a"], a["state_b"], a["mapping"]["residues_compared"], (2, 2), 1,
        crystal["results"], a["global_ca_rmsd_A"]["cross_state_mean"], nn(a),
        a["enrichment_hinge_or_nn_changed_vs_rigid"], False)
    for P in ("P=1", "P=10"):
        add(f"AdK MD {P}", a["protein"], "open, MD of 4AKE chain A", "closed, MD of 1AKE chain A", ADK_LENGTH, (3, 3),
            int(P.split("=")[1]), md["results"][P], None, (None, None), None, False)
    for key, v in pan.items():
        if key == "AdK" or "could_not_tell" in v:
            continue
        add(f"{key} P=1", v["protein"], v["state_a"], v["state_b"], v["mapping"]["residues_compared"],
            (v["copies"]["A"], v["copies"]["B"]), 1, v["result"], v["global_ca_rmsd_A"]["cross_state_mean"], nn(v),
            v["enrichment_hinge_or_nn_changed_vs_rigid"], v["one_sided_held_out"])
    return rows


def report(arguments) -> int:
    crystal = json.loads((OUT / "adk-crystal.result.json").read_text())
    md = json.loads((OUT / "adk-md.result.json").read_text())
    panel_ = json.loads((OUT / "panel.result.json").read_text())
    made, _, _ = tables(crystal, md, panel_)
    text = (HERE / "report_text.md").read_text() if (HERE / "report_text.md").is_file() else None
    if text is None:
        for name, table in made.items():
            print(f"\n[{name}]\n{table}")
        return 0
    for name, table in made.items():
        text = text.replace("{{" + name + "}}", table)
    left = [w for w in text.split() if w.startswith("{{")]
    if left:
        raise SystemExit(f"report_text.md asks for tables that do not exist: {left}")
    (OUT / "report.md").write_text(text)
    rows = csv_rows(crystal, md, panel_)
    columns = list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT / "summary.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for r in rows:
            writer.writerow({k: ("" if r.get(k) is None else (f"{r[k]:.4f}" if isinstance(r[k], float) else r[k])) for k in columns})
    ab_rows = []
    for dataset_name, blocks in (("crystals P=1", crystal["strain_ablation"]["crystal"]),
                                 ("MD P=1, crystal masks", md["strain_ablation_with_crystal_masks"]["P=1"]),
                                 ("MD P=10, crystal masks", md["strain_ablation_with_crystal_masks"]["P=10"])):
        for subset, block in blocks.items():
            for m in baselines.HELD_OUT:
                h = (block["score"] or {}).get(m)
                rnd = (block.get("random_subsets_of_the_same_size") or {}).get(m, {})
                ab_rows.append({"dataset": dataset_name, "residues_kept": subset, "n_residues": block["residues"],
                                "measure": m, "score": h["score"] if h else None,
                                "range_lo": h["range"][0] if h else None, "range_hi": h["range"][1] if h else None,
                                "decided": h["decided"] if h else None, "random_subset_mean": rnd.get("mean"),
                                "random_subset_p2.5": rnd.get("p2.5"), "random_subset_p97.5": rnd.get("p97.5")})
    with open(OUT / "part1_ablation.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(ab_rows[0]))
        writer.writeheader()
        for r in ab_rows:
            writer.writerow({k: ("" if v is None else (f"{v:.4f}" if isinstance(v, float) else v)) for k, v in r.items()})
    print(f"wrote {OUT / 'report.md'}, summary.csv ({len(rows)} rows) and part1_ablation.csv ({len(ab_rows)} rows)")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage", choices=("adk", "panel", "report"))
    parser.add_argument("--open-run", help="adk: the openmm.sample run of the open structure")
    parser.add_argument("--closed-run", help="adk: the openmm.sample run of the closed structure")
    parser.add_argument("--device", default="cpu")
    arguments = parser.parse_args(argv)
    if arguments.stage == "adk" and not (arguments.open_run and arguments.closed_run):
        parser.error("adk needs --open-run and --closed-run")
    return {"adk": adk, "panel": panel, "report": report}[arguments.stage](arguments)


if __name__ == "__main__":
    sys.exit(main())
