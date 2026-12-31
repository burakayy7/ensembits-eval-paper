"""Adenylate kinase: how much of a token change is noise, and can the decoder see a big hinge?

    python run.py crystal                                  # the four crystal chains, no MD
    python run.py md --open-run <run id> --closed-run <run id>   # replicas from openmm.sample

Two states of one protein with a known, large motion: 4AKE (open) and 1AKE
(closed, with the inhibitor Ap5A that holds it). Same sequence, 214 residues,
so every residue can be compared with itself. The questions, and what would
answer them, are in README.md. Nothing here is a de novo design; that is the
point of this being its own experiment.

`crystal` is the cheap half: the two chains of each crystal are independent
copies of one state, so they are a same-state noise floor with no simulation.
`md` is the half the project is for: replicas of each state from the platform,
the same measurements on frames.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

PROJECT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT))                 # this project's own package

from ensembits_eval import backbone, calibrate, frames, model, vendor   # noqa: E402

NAME = "02-adenylate-kinase-calibration"
ROOT = PROJECT.parents[1]
LENGTH = 214
# The three domains of adenylate kinase as they are usually drawn (NMP-binding
# 30-59, LID 122-159, the CORE the rest). Taken from the literature and *not*
# trusted: `domains_vs_data` prints how far each really moved, and the tiers
# below are what the comparisons are split by.
SPANS = {"NMP": [(30, 59)], "LID": [(122, 159)]}
TIER_EDGES = (1.0, 3.0)                      # angstroms, after fitting the CORE
JITTER_SIGMAS = (0.02, 0.05, 0.09, 0.15)


# -- the structures ----------------------------------------------------------

def text_ca(path: Path, chain: str) -> np.ndarray:
    """CA positions of one chain read straight off the PDB columns, taking the
    first alternate location. An independent reading to hold the loader against."""
    found = {}
    for line in Path(path).read_text().splitlines():
        if (line.startswith("ATOM") and line[21] == chain and line[12:16].strip() == "CA"
                and line[16] in " A"):
            found[(int(line[22:26]), line[26])] = [float(line[30:38]),
                                                   float(line[38:46]), float(line[46:54])]
    return np.array([found[key] for key in sorted(found)])


def load_crystals(open_path: Path, closed_path: Path) -> dict:
    out = {}
    for state, path in (("open", open_path), ("closed", closed_path)):
        for chain in ("A", "B"):
            coords = backbone.load_structure(path, chain=chain)
            if coords.shape != (1, LENGTH, 3, 3):
                raise SystemExit(f"{path} chain {chain} is {coords.shape[1]} residues, "
                                 f"and this experiment compares {LENGTH}.")
            drift = np.abs(coords[0, :, 1] - text_ca(path, chain)).max()
            if drift > 2e-2:
                raise SystemExit(f"{path} chain {chain}: the loader and a plain reading "
                                 f"of the file disagree by {drift:.3f} A.")
            out[f"{state}_{chain}"] = coords
    return out


def sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()[:16]


def geometry(crystals: dict) -> dict:
    """Domains, tiers and anchors, from the crystal pair: where things are, and how far they moved."""
    domain = calibrate.regions(LENGTH, SPANS, default="CORE")
    core = np.where(domain == "CORE")[0]
    open_a, closed_a = crystals["open_A"][0], crystals["closed_A"][0]
    moved = calibrate.displacement(open_a, closed_a, core)
    tier = calibrate.tiers(moved, TIER_EDGES)
    rotation, translation = calibrate.fit(open_a[:, 1], closed_a[:, 1])
    whole = np.sqrt(((open_a[:, 1] @ rotation.T + translation - closed_a[:, 1]) ** 2).sum(1).mean())
    return {"domain": domain, "core": core, "moved": moved, "tier": tier,
            "ca_rmsd_all_fit": float(whole),
            "same_state_ca_rmsd": {state: float(np.sqrt((calibrate.displacement(
                crystals[f"{state}_A"][0], crystals[f"{state}_B"][0],
                np.arange(LENGTH)) ** 2).mean())) for state in ("open", "closed")}}


# -- the measurements, the same for crystal copies and for MD replicas -------

def pooled(arrays, labels, statistic):
    return calibrate.summarise(np.concatenate([np.asarray(a, float) for a in arrays]),
                               np.tile(labels, len(arrays)), statistic)


def analyse(tok, ensembles: dict, state_of: dict, geo: dict) -> dict:
    """Every pair within a state against every pair across states; and, for each
    reference, whether it is closer to a held-out member of its own state."""
    names = list(ensembles)
    prepared = {name: calibrate.prepare(tok, ensembles[name]) for name in names}
    same = [(a, b) for a, b in combinations(names, 2) if state_of[a] == state_of[b]]
    between = [(a, b) for a, b in combinations(names, 2) if state_of[a] != state_of[b]]
    out = {"pairs": {"same_state": [list(p) for p in same],
                     "between_state": [list(p) for p in between]}}
    for label, pairs in (("same_state", same), ("between_state", between)):
        flip = [calibrate.flips(prepared[a], prepared[b]) for a, b in pairs]
        latent = [calibrate.latent_distance(prepared[a], prepared[b]) for a, b in pairs]
        change = [calibrate.descriptor_change(tok, prepared[a], prepared[b]) for a, b in pairs]
        out[label] = {
            "flip_rate": {"by_tier": pooled(flip, geo["tier"], np.mean),
                          "by_domain": pooled(flip, geo["domain"], np.mean)},
            "latent_distance_median": {"by_tier": pooled(latent, geo["tier"], np.median),
                                       "by_domain": pooled(latent, geo["domain"], np.median)},
            "descriptor_change_median": {"by_tier": pooled(change, geo["tier"], np.median),
                                         "by_domain": pooled(change, geo["domain"], np.median)},
            "flip_rate_per_pair": [round(float(f.mean()), 4) for f in flip],
        }
    triples, latent_closer, decoder_closer, loss = [], [], [], {"same": [], "other": []}
    for ref in names:
        for held in names:
            if held == ref or state_of[held] != state_of[ref]:
                continue
            for other in names:
                if state_of[other] == state_of[ref]:
                    continue
                result = calibrate.held_out(tok, prepared[ref], prepared[held], prepared[other])
                triples.append([ref, held, other])
                latent_closer.append(result["latent_closer"])
                decoder_closer.append(result["decoder_closer"])
                loss["same"].append(result["decoded_same"])
                loss["other"].append(result["decoded_other"])
    for label, arrays in (("latent_closer", latent_closer), ("decoder_closer", decoder_closer)):
        mean = np.mean(arrays, axis=0)
        out[label] = {
            "chance": 0.5, "triples": len(triples),
            "by_tier": calibrate.summarise(mean, geo["tier"], np.mean),
            "by_domain": calibrate.summarise(mean, geo["domain"], np.mean),
            # the spread of the overall mean across triples: the residues are not
            # independent draws, so this is a range, not an interval
            "overall_range_over_triples": [round(float(min(a.mean() for a in arrays)), 4),
                                           round(float(max(a.mean() for a in arrays)), 4)],
        }
    out["decoded_loss_median"] = {
        which: calibrate.summarise(np.mean(loss[which], axis=0), geo["tier"], np.median)
        for which in ("same", "other")}
    out["triples"] = triples
    return out


def jitter(tok, one: np.ndarray, geo: dict, draws: int) -> dict:
    out = {}
    for sigma in JITTER_SIGMAS:
        flipped = calibrate.jitter_flips(tok, one, sigma, draws, seed=0)
        out[str(sigma)] = {"rms_displacement_A": round(sigma * 3 ** 0.5, 3),
                           "flip_rate": calibrate.summarise(flipped.mean(0), geo["tier"], np.mean)}
    return out


BINS = ((0, 0), (1, 2), (3, 5), (6, 15))         # neighbours changed, of 15


def neighbourhood(tok, crystals: dict, state_of: dict, geo: dict) -> dict:
    """Is it what moved, or what changed around a residue, that the tokens follow?

    The descriptor is built from a residue's 16 nearest neighbours, so a domain
    that moves as a rigid body keeps its interior neighbourhoods and changes
    only where it meets something that stayed. Counted from the model's own
    neighbour list. One frame per structure, so crystal stage only."""
    from scipy.stats import spearmanr
    names = list(crystals)
    prepared = {name: calibrate.prepare(tok, crystals[name]) for name in names}
    out = {"bins_neighbours_changed_of_15": [list(b) for b in BINS]}
    cache = {}
    for label, want_same in (("same_state", True), ("between_state", False)):
        pairs = [(a, b) for a, b in combinations(names, 2) if (state_of[a] == state_of[b]) == want_same]
        change = np.concatenate([calibrate.neighbour_change(crystals[a], crystals[b]) for a, b in pairs])
        flip = np.concatenate([calibrate.flips(prepared[a], prepared[b]) for a, b in pairs])
        latent = np.concatenate([calibrate.latent_distance(prepared[a], prepared[b]) for a, b in pairs])
        moved = np.tile(geo["moved"], len(pairs))
        domain = np.tile(geo["domain"], len(pairs))
        cache[label] = (change, flip, latent)
        block = {"by_bin": {}, "median_neighbours_changed_by_domain": {
            name: float(np.median(change[domain == name])) for name in ("CORE", "NMP", "LID")},
            "fraction_with_any_change_by_domain": {
                name: float((change[domain == name] > 0).mean()) for name in ("CORE", "NMP", "LID")}}
        for low, high in BINS:
            chosen = (change >= low) & (change <= high)
            block["by_bin"][f"{low}-{high}"] = {
                "residues": int(chosen.sum()),
                "flip_rate": float(flip[chosen].mean()) if chosen.any() else None,
                "latent_median": float(np.median(latent[chosen])) if chosen.any() else None}
        block["spearman_latent_vs_neighbours_changed"] = round(float(spearmanr(latent, change)[0]), 3)
        block["spearman_latent_vs_displacement"] = round(float(spearmanr(latent, moved)[0]), 3)
        block["spearman_neighbours_changed_vs_displacement"] = round(float(spearmanr(change, moved)[0]), 3)
        out[label] = block
    return out


def show_neighbourhood(block: dict):
    print("\n neighbourhood: how many of a residue's 15 nearest neighbours are different residues in the other structure")
    for label in ("same_state", "between_state"):
        data = block[label]
        print(f"  {label.replace('_', ' ')}: " + "; ".join(
            f"{name} changed: {v['residues']} residues, flips {v['flip_rate']:.2f}, latent {v['latent_median']:.2f}"
            for name, v in data["by_bin"].items() if v["residues"]))
        any_change = {k: round(v, 2) for k, v in data["fraction_with_any_change_by_domain"].items()}
        print(f"    median neighbours changed by domain {data['median_neighbours_changed_by_domain']}; "
              f"fraction of residues with any change {any_change}")
        print(f"    Spearman: latent distance against neighbours changed {data['spearman_latent_vs_neighbours_changed']}, "
              f"against CA displacement {data['spearman_latent_vs_displacement']} "
              f"(and displacement against neighbours changed {data['spearman_neighbours_changed_vs_displacement']})")


# -- reading it ---------------------------------------------------------------

def show(measured: dict, geo: dict, title: str):
    tiers = ("still", "mid", "moved")
    sizes = {t: int((geo["tier"] == t).sum()) for t in tiers}
    print(f"\n=== {title}")
    print("residues by how far they moved between the two crystals (A against A, "
          f"after fitting the CORE): " + ", ".join(f"{t} {n}" for t, n in sizes.items()))

    def row(name, block, key=None, fmt="{:5.2f}"):
        data = block if key is None else block[key]
        cells = [fmt.format(data.get(t, float("nan"))) for t in tiers] + [fmt.format(data["all"])]
        print(f"  {name:44s}" + " ".join(f"{c:>8s}" for c in cells))

    print(f"  {'':44s}" + " ".join(f"{t:>8s}" for t in tiers + ("all",)))
    for label, nice in (("same_state", "same state"), ("between_state", "between states")):
        print(f" {nice} ({len(measured['pairs'][label])} pairs)")
        row("  level-0 token flips (fraction)", measured[label]["flip_rate"], "by_tier")
        row("  latent distance (median)", measured[label]["latent_distance_median"], "by_tier")
        row("  descriptor change, paper loss (median)", measured[label]["descriptor_change_median"], "by_tier")
    print(f" held-out test, chance 0.50 ({measured['latent_closer']['triples']} reference/held-out/other triples)")
    row("  closer to own state by latent distance", measured["latent_closer"], "by_tier")
    row("  closer to own state by decoded loss", measured["decoder_closer"], "by_tier")
    print(f"  overall range across triples: latent {measured['latent_closer']['overall_range_over_triples']}, "
          f"decoder {measured['decoder_closer']['overall_range_over_triples']}")
    row("  decoded loss to own state (median)", measured["decoded_loss_median"]["same"])
    row("  decoded loss to other state (median)", measured["decoded_loss_median"]["other"])


def domains_vs_data(geo: dict):
    print("domains as drawn in the literature, against what moved here "
          "(CA displacement after fitting the CORE, angstroms):")
    for name in ("CORE", "NMP", "LID"):
        mask = geo["domain"] == name
        print(f"  {name:5s} {int(mask.sum()):3d} residues  median {np.median(geo['moved'][mask]):5.2f}  "
              f"90th percentile {np.percentile(geo['moved'][mask], 90):5.2f}  "
              f"max {geo['moved'][mask].max():5.2f}")
    print(f"  whole chain, one fit over every residue: CA RMSD {geo['ca_rmsd_all_fit']:.2f} A; "
          f"same-state chain A against chain B: open {geo['same_state_ca_rmsd']['open']:.2f}, "
          f"closed {geo['same_state_ca_rmsd']['closed']:.2f} A")


def write(result: dict, name: str):
    out = PROJECT / "results" / NAME
    out.mkdir(parents=True, exist_ok=True)
    (out / name).write_text(json.dumps(result, indent=1, default=lambda x: x.tolist()
                                       if hasattr(x, "tolist") else str(x)))
    print(f"\nwrote {out / name}")


def geo_summary(geo: dict) -> dict:
    return {"anchor": "CORE (residues outside 30-59 and 122-159)", "tier_edges_A": TIER_EDGES,
            "tier_sizes": {t: int((geo["tier"] == t).sum()) for t in ("still", "mid", "moved")},
            "domain_literature_spans": SPANS,
            "ca_rmsd_all_fit_A": round(geo["ca_rmsd_all_fit"], 3),
            "same_state_ca_rmsd_A": {k: round(v, 3) for k, v in geo["same_state_ca_rmsd"].items()},
            "displacement_A_by_domain": {n: calibrate.summarise(geo["moved"], geo["domain"])[n]
                                         for n in ("CORE", "NMP", "LID")},
            "tier_per_residue": geo["tier"].tolist()}


# -- the stages ---------------------------------------------------------------

def crystal(arguments) -> int:
    tok = model.Tokenizer(arguments.device)
    crystals = load_crystals(arguments.open, arguments.closed)
    geo = geometry(crystals)
    domains_vs_data(geo)
    state_of = {name: name.split("_")[0] for name in crystals}
    measured = analyse(tok, crystals, state_of, geo)
    measured["jitter_on_4ake_chain_A"] = jitter(tok, crystals["open_A"], geo, arguments.draws)
    measured["neighbourhood"] = neighbourhood(tok, crystals, state_of, geo)
    show(measured, geo, "crystal copies: chains A and B of 4AKE (open) and of 1AKE (closed), one frame each")
    show_neighbourhood(measured["neighbourhood"])
    print("\n synthetic jitter on 4AKE chain A (not MD), flip fraction by tier")
    for sigma, block in measured["jitter_on_4ake_chain_A"].items():
        print(f"  sigma {sigma} A (rms {block['rms_displacement_A']} A): "
              + ", ".join(f"{t} {block['flip_rate'].get(t, float('nan')):.2f}" for t in ("still", "mid", "moved"))
              + f", all {block['flip_rate']['all']:.2f}")
    write({
        "experiment": NAME, "stage": "crystal", "env": frames.env_digest(PROJECT),
        "model": vendor.model(), "device": arguments.device,
        "ensembles": [],
        "no_frames_because": "crystal structures from the PDB (4AKE, 1AKE), not frames of a simulation",
        "inputs": {"open": {"file": str(arguments.open.name), "sha256_16": sha(arguments.open)},
                   "closed": {"file": str(arguments.closed.name), "sha256_16": sha(arguments.closed)}},
        "frames": "one structure per chain; chains A and B of each file are independent copies of one state",
        "geometry": geo_summary(geo), "measured": measured,
        "not_shown": [
            "anything about molecular dynamics: these are crystals",
            "that chains A and B are independent: they share a crystal and a packing",
            "that closed-with-inhibitor and open-without are the same chemistry: the "
            "tokenizer sees only the backbone, and the ligand is not given to it",
            "the effect of the number of frames: every ensemble here is one frame",
        ]}, "crystal.result.json")
    return 0


def drift_from_crystals(trajectories: dict, crystals: dict, geo: dict) -> dict:
    """Where each replica's frames sit against both crystals: did the closed ones stay closed?

    The median Cα displacement of the moved-tier residues after fitting the CORE,
    over all of a replica's frames, and for its first and last frame (a slide
    toward the other state would show as the last differing from the first).
    """
    moved = geo["tier"] == "moved"
    out = {}
    for key, trajectory in trajectories.items():
        row = {}
        for state in ("open", "closed"):
            reference = crystals[f"{state}_A"][0]
            per_frame = np.array([np.median(calibrate.displacement(
                frame, reference, geo["core"])[moved]) for frame in trajectory])
            row[f"from_{state}_crystal_A"] = {
                "median": round(float(np.median(per_frame)), 2),
                "first_frame": round(float(per_frame[0]), 2),
                "last_frame": round(float(per_frame[-1]), 2)}
        out[key] = row
    return out


def md(arguments) -> int:
    tok = model.Tokenizer(arguments.device)
    crystals = load_crystals(arguments.open, arguments.closed)
    geo = geometry(crystals)
    verdicts = tuple(arguments.verdict or ("pass",))
    runs = {"open": frames.get(arguments.open_run, verdicts),
            "closed": frames.get(arguments.closed_run, verdicts)}
    p, scheme = arguments.p, arguments.scheme
    chosen, ensembles, state_of, chosen_frames = {}, {}, {}, {}
    for state, ensemble in runs.items():
        if ensemble.residues != LENGTH:
            raise SystemExit(f"{ensemble.run_id} has {ensemble.residues} residues; "
                             f"this compares {LENGTH}.")
        members = ensemble.members[:arguments.replicas]
        if len(members) < 2:
            raise SystemExit(f"{ensemble.run_id} has {len(ensemble.members)} replica; "
                             f"the same-state noise floor needs at least two.")
        for member in members:
            trajectory = backbone.load(ensemble, member)
            pick = (backbone.fps_frames(trajectory, p) if scheme == "fps"
                    else backbone.choose_frames(len(trajectory), p, scheme))
            key = f"{state}_{member.name}"
            ensembles[key], state_of[key], chosen_frames[key] = trajectory[pick], state, pick
            chosen[key] = trajectory
    # how far apart the two states stayed in the simulation, in the same measure as the crystals
    moved = geo["tier"] == "moved"
    separation = {}
    for a in [k for k in ensembles if state_of[k] == "open"]:
        for b in [k for k in ensembles if state_of[k] == "closed"]:
            values = [np.median(calibrate.displacement(x, y, geo["core"])[moved])
                      for x in ensembles[a] for y in ensembles[b]]
            separation[f"{a}|{b}"] = float(np.median(values))
    within = {}
    for state in ("open", "closed"):
        keys = [k for k in ensembles if state_of[k] == state]
        for a, b in combinations(keys, 2):
            values = [np.median(calibrate.displacement(x, y, geo["core"])[moved])
                      for x in ensembles[a] for y in ensembles[b]]
            within[f"{a}|{b}"] = float(np.median(values))
    crystal_gap = float(np.median(geo["moved"][moved]))
    drift = drift_from_crystals(chosen, crystals, geo)
    print("each replica against both crystals (moved-tier median CA displacement, A; "
          "median over its frames, first -> last frame):")
    for key, row in drift.items():
        print(f"  {key:9s}" + "".join(
            f"  from {state} crystal {row[f'from_{state}_crystal_A']['median']:5.2f} "
            f"({row[f'from_{state}_crystal_A']['first_frame']:5.2f} -> "
            f"{row[f'from_{state}_crystal_A']['last_frame']:5.2f})" for state in ("open", "closed")))
    print(f"moved-tier residues, median CA displacement after fitting the CORE: "
          f"crystals open vs closed {crystal_gap:.2f} A; "
          f"MD frames open vs closed {np.median(list(separation.values())):.2f} A "
          f"(range {min(separation.values()):.2f}-{max(separation.values()):.2f}); "
          f"within a state {np.median(list(within.values())):.2f} A "
          f"(range {min(within.values()):.2f}-{max(within.values()):.2f})")
    domains_vs_data(geo)
    measured = analyse(tok, ensembles, state_of, geo)
    measured["jitter_on_first_open_frame"] = jitter(tok, ensembles[next(iter(ensembles))][:1],
                                                    geo, arguments.draws)
    show(measured, geo, f"MD replicas, {p} frames each chosen {scheme}")
    write({
        "experiment": NAME, "stage": "md", "env": frames.env_digest(PROJECT),
        "model": vendor.model(), "device": arguments.device,
        "ensembles": [item.cite() for item in runs.values()],
        "verdicts": {state: item.verdict for state, item in runs.items()},
        "frames": {"p": min(p, min(len(v) for v in chosen.values())), "scheme": scheme,
                   "past_trained_p": p > backbone.TRAINED_P_MAX,
                   "chosen": chosen_frames,
                   "per_replica_available": {k: len(v) for k, v in chosen.items()},
                   "spacing_ps": {s: sorted({m.spacing_ps for m in e.members})
                                  for s, e in runs.items()}},
        "state_separation_in_md": {"crystal_moved_tier_median_A": round(crystal_gap, 3),
                                   "md_open_vs_closed_median_A": round(float(np.median(list(separation.values()))), 3),
                                   "md_within_state_median_A": round(float(np.median(list(within.values()))), 3),
                                   "per_pair_open_vs_closed_A": {k: round(v, 3) for k, v in separation.items()},
                                   "per_pair_within_A": {k: round(v, 3) for k, v in within.items()}},
        "replica_against_crystals": drift,
        "geometry": geo_summary(geo), "measured": measured,
        "not_shown": [
            "that these frames cover the open-closed transition: they do not; "
            "it is a rare event on this timescale from one structure",
            "that the closed replicas stayed closed once the inhibitor was removed: "
            "`state_separation_in_md` says how far apart the states stayed",
            "that implicit solvent, 310 K and a few hundred picoseconds resemble "
            "Ensembits' training data",
        ]}, "md.result.json" if (p, scheme) == (10, "even") else f"md.p{p}-{scheme}.result.json")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage", choices=("crystal", "md"))
    parser.add_argument("--open", type=Path, default=ROOT / "data" / "inputs" / "4ake.pdb")
    parser.add_argument("--closed", type=Path, default=ROOT / "data" / "inputs" / "1ake.pdb")
    parser.add_argument("--open-run", help="md: an openmm.sample run of the open structure")
    parser.add_argument("--closed-run", help="md: an openmm.sample run of the closed structure")
    parser.add_argument("--replicas", type=int, default=3, help="md: replicas per state to use")
    parser.add_argument("--p", type=int, default=10,
                        help=f"md: frames per ensemble (trained on at most {backbone.TRAINED_P_MAX})")
    parser.add_argument("--scheme", default="even", choices=("even", "first", "random", "fps"))
    parser.add_argument("--verdict", action="append", default=None,
                        help="md: acceptable verdicts for the runs (default: pass)")
    parser.add_argument("--draws", type=int, default=20, help="jitter draws per sigma")
    parser.add_argument("--device", default="cpu")
    arguments = parser.parse_args(argv)
    if arguments.stage == "md" and not (arguments.open_run and arguments.closed_run):
        parser.error("md needs --open-run and --closed-run")
    return {"crystal": crystal, "md": md}[arguments.stage](arguments)


if __name__ == "__main__":
    sys.exit(main())
