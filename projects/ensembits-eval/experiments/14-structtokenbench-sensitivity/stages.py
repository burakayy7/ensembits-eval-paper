"""The stages of experiment 14 that make representations and scores, and the gates. No stage here prints a correlation of Ensembits.

    represent   Ensembits' per-residue representations of the 328 chains (runs represent_ensembits.py in .venvs/ensembits-eval)
    align       the alignment score of every pair, for every representation set and its mean-centred (S1) twin: data/.../scores/*.json
    gate        README gates G1 to G4 -> results/.../gates.json (G2 reads two Ensembits correlations and records only their difference)

`represent` needs nothing but the project's interpreter; `align` and `gate` run in `.venvs/ensembits-eval-aminoaseed` (biotite, torch).
Every stage refuses to run if the frozen part of the README has changed.
"""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def _load(name: str):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    module = sys.modules.get(name) or importlib.util.module_from_spec(spec)
    if name not in sys.modules:
        sys.modules[name] = module
        spec.loader.exec_module(module)
    return module


def pairs(C) -> list:
    """Every kept pair, in the manifest's order: split, index, the two chain keys, the TM-score target and the two lengths."""
    targets = C.read(C.TARGETS)
    return [{"split": split, "index": p["index"], "key1": p["key1"], "key2": p["key2"], "tm_score": p["tm_score"],
             "residues1": p["residues1"], "residues2": p["residues2"]}
            for split in C.SPLITS for p in targets["splits"][split]["pairs"]]


def represent(C) -> None:
    C.check_frozen()
    if not C.CHAINS.exists():
        raise SystemExit(f"{C.CHAINS} is missing: run reference/build_chains.py first")
    command = [str(C.PYTHON_ENSEMBITS), "-I", str(C.HERE / "represent_ensembits.py"), "--in", str(C.CHAINS), "--out", str(C.ENSEMBITS)]
    began = time.time()
    done = subprocess.run(command, capture_output=True, text=True)
    print(done.stdout.strip())
    if done.returncode:
        raise SystemExit(f"represent_ensembits.py failed: {done.stderr.strip()[-600:]}")
    print(f"{time.time() - began:.1f} s -> {C.ENSEMBITS}")


def _sets(C):
    """Yield (name, RepSet) for every representation set, one at a time so that two copies of a large one are never held."""
    sets = _load("sets")
    keys = list(np.load(C.CHAINS, allow_pickle=False).files)
    ensembits = sets.from_ensembits(C.ENSEMBITS, keys)
    for name, rs in ensembits.items():
        yield name, rs
        yield name + "+S1", sets.centre(rs)
    for path, tag in ((C.REF / "aminoaseed.npz", "AminoAseed"), (C.REF / "esm3.npz", "ESM3")):
        for name, rs in sets.from_reference(path, tag, keys).items():
            yield name, rs
            yield name + "+S1", sets.centre(rs)


def align(C) -> None:
    C.check_frozen()
    sets = _load("sets")
    listing = pairs(C)
    hashes = {p.name: C.sha(p) for p in (C.CHAINS, C.TARGETS, C.ENSEMBITS, C.REF / "aminoaseed.npz", C.REF / "esm3.npz")}
    for name, rs in _sets(C):
        began = time.time()
        scores = sets.align(rs, listing)
        C.write(C.SCORES / f"{name}.json", {"name": name, "protocol": rs.protocol, "centred": rs.centred, "source": rs.source,
                                            "inputs_sha256": hashes, "splits": scores})
        print(f"{name:26s} {rs.protocol:10s} {sum(len(s['scores']) for s in scores.values())} pairs  {time.time() - began:5.1f} s")


def read_scores(C, name: str) -> dict:
    return C.read(C.SCORES / f"{name}.json")


def published_rho(C) -> dict:
    """Table 3's Spearman rho as a fraction, {tokenizer: {split: rho}}, from the extracted JSON (read from the PDF, checked against it)."""
    out: dict = {}
    for row in C.read(C.PUBLISHED)["results"]:
        if row["metric"] == "Spearman rho%":
            out.setdefault(row["tokenizer"], {})[row["split"]] = row["value"] / 100.0
    return out


def targets_of(C, split: str) -> dict:
    return {p["index"]: p["tm_score"] for p in C.read(C.TARGETS)["splits"][split]["pairs"]}


def rho_of(C, score, name: str, split: str) -> float:
    entry = read_scores(C, name)["splits"][split]
    target = targets_of(C, split)
    return score.spearman(entry["scores"], [target[i] for i in entry["indices"]])


def gate(C) -> None:
    C.check_frozen()
    score = _load("score")
    published = published_rho(C)
    reference = C.read(C.REF / "reference_scores.json")
    out: dict = {"written_utc": C.now(), "readme_sha256_above_the_changes_heading": C.sha(C.frozen_text())}

    # G1(a): the authors' own harness, on these pairs, against Table 3 (discrete protocol: what Table 3 is)
    g1a, ok = {}, True
    for tag, key in (("AminoAseed", "aminoaseed"), ("ESM3", "esm3")):
        for split in C.SPLITS:
            mine = reference["results"][key]["discrete"][split]["rho"]
            difference = mine - published[tag][split]
            passed = abs(difference) <= C.G1_TOLERANCE
            ok &= passed
            g1a[f"{tag}/{split}"] = {"reference_rho": mine, "published_rho": published[tag][split], "difference": difference,
                                     "tolerance": C.G1_TOLERANCE, "pass": passed}
    out["G1a"] = {"cells": g1a, "pass": ok,
                  "meaning": "the benchmark's own pipeline, run here on the same pairs, reproduces Table 3's rho within the tolerance"}

    # G1(b): this experiment's score.py against the authors' ZeroshotProximityModel, pair by pair, on the authors' own representations
    g1b, ok = {}, True
    for tag, key in (("AminoAseed", "aminoaseed"), ("ESM3", "esm3")):
        for protocol in ("discrete", "continuous"):
            mine = read_scores(C, f"{tag}-{protocol}")["splits"]
            for split in C.SPLITS:
                theirs = reference["results"][key][protocol][split]
                assert list(mine[split]["indices"]) == list(theirs["pair_indices"]), "the pair order differs"
                a, b = np.asarray(mine[split]["scores"], dtype=np.float64), np.asarray(theirs["scores"], dtype=np.float64)
                worst = float(np.max(np.abs(a - b) / np.maximum(1.0, np.abs(b))))
                passed = worst <= 1e-6
                ok &= passed
                g1b[f"{tag}-{protocol}/{split}"] = {"pairs": int(len(a)), "max_relative_difference": worst,
                                                    "pairs_that_differ": int(np.sum(a != b)), "pass": passed}
    out["G1b"] = {"cells": g1b, "pass": ok,
                  "meaning": "score.py gives the authors' alignment scores, to 1e-6 relative, on the authors' own representations"}

    # G2: two code paths for the same level-0 vectors; only the difference is recorded
    g2, ok = {}, True
    for split in C.SPLITS:
        difference = abs(rho_of(C, score, "E-L0", split) - rho_of(C, score, "E-L0-vec", split))
        passed = difference < C.G2_TOLERANCE
        ok &= passed
        g2[split] = {"abs_difference": difference, "tolerance": C.G2_TOLERANCE, "pass": passed}
    out["G2"] = {"cells": g2, "pass": ok, "meaning": "the discrete path and the vector path agree on level-0 codewords (float16 against float32)"}

    # G3: the targets against the authors' own released ones
    targets = C.read(C.TARGETS)["splits"]
    g3 = {s: {"pairs": targets[s]["n"], "max_abs_difference": targets[s]["max_abs_difference"],
              "pass": targets[s]["max_abs_difference"] <= C.G3_TOLERANCE} for s in C.SPLITS}
    out["G3"] = {"cells": g3, "pass": all(c["pass"] for c in g3.values()),
                 "meaning": "the TM-score targets equal the authors' released ones, pair by pair"}

    # G4: the independent re-derivation, which is another agent's report and is read, not made, here
    if C.G4.exists():
        report = C.read(C.G4)
        passed = report["max_relative_difference"] <= C.G4_TOLERANCE and report["pairs_compared"] >= 40
        out["G4"] = {"pairs_compared": report["pairs_compared"], "sets_compared": report.get("sets_compared"),
                     "max_relative_difference": report["max_relative_difference"], "pass": passed,
                     "pinned_definition_rederivation": bool(report.get("pinned_definition_rederivation", False)),
                     "meaning": "a re-derivation written without reading score.py gives the same alignment scores"}
        first = C.G4.with_name("g4_first_run.json")
        if first.exists():                                # the result of the README as frozen, kept beside the one for the pinned definition
            one = C.read(first)
            out["G4"]["first_run_as_frozen"] = {
                "pairs_compared": one["pairs_compared"], "max_relative_difference": one["max_relative_difference"],
                "pairs_that_differ": one["pairs_that_differ"], "pass": one["max_relative_difference"] <= C.G4_TOLERANCE,
                "note": "three secondary S1 sets differed because the README did not say in what dtype the mean is subtracted; "
                        "the definition was then pinned (README, 'G4's first result') and those sets re-derived"}
    else:
        out["G4"] = {"pass": False, "meaning": f"not run: {C.G4} does not exist"}

    out["all_pass"] = all(out[g]["pass"] for g in ("G1a", "G1b", "G2", "G3", "G4"))
    out["on_published_scale"] = out["G1a"]["pass"]
    C.write(C.GATES, out)
    for g in ("G1a", "G1b", "G2", "G3", "G4"):
        print(f"{g}: {'pass' if out[g]['pass'] else 'FAIL'}")
    print(f"all gates pass: {out['all_pass']} -> {C.GATES}")


def diagnose(C) -> None:
    """POST HOC (after the primary result was read): how much the substitution scores vary. For every set, the distribution of the integer
    score `trunc(100 cos)` between 20 000 residues of one chain and 20 000 of a *different* chain drawn at random (seed fixed), as the
    alignment would see it. A set whose scores are all near one value can only count residues."""
    C.check_frozen()
    score = _load("score")
    rng = np.random.default_rng(C.SEED)
    rows = []
    for name, rs in _sets(C):
        if rs.protocol == "continuous":
            keys = list(rs.vectors)
            pool = {k: rs.vectors[k] for k in keys}
        else:
            keys = list(rs.tokens)
            matrix = score.codebook_matrix(rs.codebook)
        values = []
        for _ in range(20000):
            a, b = rng.choice(len(keys), 2, replace=False)
            if rs.protocol == "continuous":
                u, v = pool[keys[a]], pool[keys[b]]
                i, j = rng.integers(len(u)), rng.integers(len(v))
                values.append(float(score.vector_matrix(u[i:i + 1], v[j:j + 1])[0, 0]))
            else:
                u, v = rs.tokens[keys[a]], rs.tokens[keys[b]]
                values.append(int(matrix[u[rng.integers(len(u))], v[rng.integers(len(v))]]))
        v = np.array(values)
        rows.append({"set": name, "protocol": rs.protocol, "centred": rs.centred, "pairs_sampled": len(v), "mean": round(float(v.mean()), 3),
                     "std": round(float(v.std()), 3), "p5": float(np.percentile(v, 5)), "p50": float(np.percentile(v, 50)),
                     "p95": float(np.percentile(v, 95)), "share_positive": round(float((v > 0).mean()), 4)})
        print(f"{name:26s} mean {rows[-1]['mean']:7.2f}  sd {rows[-1]['std']:6.2f}  p5 {rows[-1]['p5']:6.1f}  p95 {rows[-1]['p95']:6.1f}")
    analyse = _load("analyse")
    analyse.write_csv(C.OUT / "substitution_scores.csv", rows)


ROBUSTNESS_ROWS = ("E-latent", "E-L0", "E-RVQ3", "E-latent+S1", "E-L0+S1", "AminoAseed-discrete", "ESM3-discrete", "AminoAseed-continuous",
                   "ESM3-continuous")


def robustness(C) -> None:
    """POST HOC (after the primary result was read, and after the independent review of the report): two checks the review asked for.

    1. Does the partial rank correlation given length depend on how the pair's length is summarised? The report's partial correlation uses
       len1 + len2; here the same point estimate is given with min(len1, len2) and max(len1, len2) instead.
    2. Training overlap and the other experiments' panels, by PDB entry id only (not chain, not frames; a homolog is not seen): how many pairs
       have a chain whose entry is in the BioEmu-CATH / MISATO cache folders the Ensembits checkpoint trained on (the list experiment 09
       built from the authors' archive), how many are also in experiment 04's panel, and rho on the pairs left when the first are removed.
    """
    C.check_frozen()
    analyse, score = _load("analyse"), _load("score")
    listing = pairs(C)
    overlap = C.read(C.PROJECT / "data" / "09-arxiv-closure" / "atlas" / "training_overlap_ids.json")
    trained, evaluated = set(overlap["drop_if_in"]), set(overlap["record_if_in"])
    panel04 = set()
    with open(C.PROJECT / "results" / "04-single-chain-hinge-benchmark" / "pairs_manifest.csv", newline="") as handle:
        for r in csv.DictReader(handle):
            if r["included"] == "yes":
                panel04 |= {r["entry_a"].lower(), r["entry_b"].lower()}

    def entries(p):
        return {p["pdb1"].split(".")[0].lower(), p["pdb2"].split(".")[0].lower()}

    targets = C.read(C.TARGETS)
    meta = {(s, p["index"]): p for s in C.SPLITS for p in targets["splits"][s]["pairs"]}
    names = list(ROBUSTNESS_ROWS)
    scores = {}
    for name in names:
        entry = read_scores(C, name)["splits"]
        scores[name] = {s: np.array(entry[s]["scores"], dtype=float) for s in C.SPLITS}

    summary_rows, overlap_rows, subset_rows = [], [], []
    rng = np.random.default_rng(C.SEED + 1)
    for s in C.SPLITS:
        mine = [p for p in listing if p["split"] == s]
        y = np.array([p["tm_score"] for p in mine])
        lengths = {"sum": np.array([p["residues1"] + p["residues2"] for p in mine], dtype=float),
                   "min": np.array([min(p["residues1"], p["residues2"]) for p in mine], dtype=float),
                   "max": np.array([max(p["residues1"], p["residues2"]) for p in mine], dtype=float)}
        for name in names:
            x = scores[name][s]
            r_xy = score.spearman(x, y)
            for how, z in lengths.items():
                r_xz, r_yz = score.spearman(x, z), score.spearman(z, y)
                summary_rows.append({"row": name, "split": s, "length_summary": how, "rho": round(r_xy, 6), "rho_score_with_length": round(r_xz, 6),
                                     "rho_length_with_tm": round(r_yz, 6),
                                     "partial_rho": round(float(analyse.partial_rho(r_xy, r_xz, r_yz)), 6)})
        ids = [entries(meta[s, p["index"]]) for p in mine]
        in_trained = np.array([bool(e & trained) for e in ids])
        in_eval = np.array([bool(e & evaluated) for e in ids])
        in_04 = np.array([bool(e & panel04) for e in ids])
        overlap_rows.append({"split": s, "pairs": len(mine), "pairs_with_a_chain_in_training_caches": int(in_trained.sum()),
                             "pairs_with_both_chains_in_training_caches": int(sum(e <= trained for e in ids)),
                             "pairs_with_a_chain_in_mdcath_evaluation_set": int(in_eval.sum()),
                             "pairs_with_an_entry_in_experiment_04_panel": int(in_04.sum()),
                             "distinct_entries": len(set().union(*ids)), "distinct_entries_in_training_caches": len(set().union(*ids) & trained)})
        keep = ~in_trained
        index = np.flatnonzero(keep)
        draws = rng.integers(0, len(index), size=(C.RESAMPLES, len(index)))
        for name in names + [analyse.LENGTH]:
            x = lengths["sum"] if name == analyse.LENGTH else scores[name][s]
            value = score.spearman(x[keep], y[keep])
            low, high = analyse.interval(score.spearman_resampled(x[keep], y[keep], draws))
            full = score.spearman(x, y)
            subset_rows.append({"row": name, "split": s, "n_all": len(mine), "n_without_training_cache_pairs": int(keep.sum()),
                                "rho_all": round(full, 6), "rho_without": round(value, 6), "ci_low": round(low, 6), "ci_high": round(high, 6)})
    analyse.write_csv(C.OUT / "partial_by_length_summary.csv", summary_rows)
    analyse.write_csv(C.OUT / "training_overlap.csv", overlap_rows)
    analyse.write_csv(C.OUT / "rho_without_training_overlap.csv", subset_rows)
    for r in overlap_rows:
        print(r)
