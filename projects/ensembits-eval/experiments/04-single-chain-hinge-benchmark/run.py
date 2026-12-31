"""A single-chain hinge benchmark at one frame per structure: pairs, geometry, scores, report.

    python -I run.py geometry     # the rules that need coordinates; writes pairs_manifest.csv. No Ensembits.
    python -I run.py freeze       # records the manifest's SHA-256; scoring refuses a manifest that differs
    python -I run.py score        # Ensembits and the baselines on every pair in the frozen manifest
    python -I run.py report       # tables, CSVs and report.md from the scores

Run from the project's own interpreter, as `python -I`: the structures are
downloaded files and are untrusted. `curate.py` comes first (it needs the
network); the question, the pairing criteria, the definitions and the decision
rules are in README.md, written before any score was computed.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
import time
import warnings
from datetime import date
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
sys.path.insert(0, str(PROJECT))

from ensembits_eval import backbone, baselines, benchmark, frames, hingebench as hb, model, vendor   # noqa: E402

warnings.filterwarnings("ignore", message="All-NaN slice")      # a residue with no defined phi or psi at a chain end

NAME = "04-single-chain-hinge-benchmark"
DATA = PROJECT / "data" / "04-single-chain-hinge"
OUT = PROJECT / "results" / NAME
MANIFEST = OUT / "pairs_manifest.csv"
FROZEN = HERE / "frozen.json"
EXP03 = PROJECT / "results" / "03-baselines-and-hinge-panel"
EXP03_PDB = PROJECT / "data" / "03-hinge-panel" / "pdb"

MOVER_RMSD_MIN = 1.5            # angstrom: below it a pair is not a conformational change
CONTROL_RMSD_MAX = 2.5          # angstrom: above it a pair is not a same-state control
CONTROL_DOMAIN_MAX = 10.0       # degrees: a control has no dynamic domain turning this much
THETA = 30.0

MANIFEST_COLUMNS = [
    "pair_id", "included", "exclusion_reason", "role", "subgroup", "family", "family_cluster30", "fold_group",
    "protein", "uniprot", "entry_a", "chain_a", "label_a", "method_a", "resolution_a", "space_group_a",
    "residues_in_chain_a", "ligands_a", "entry_b", "chain_b", "label_b", "method_b", "resolution_b",
    "space_group_b", "residues_in_chain_b", "ligands_b", "residues_aligned", "coverage_of_shorter",
    "sequence_identity", "substitutions", "substitution_list", "left_out_a", "left_out_b", "breaks",
    "masked_residues", "hetatm_amino_acids_left_out", "ca_rmsd_aligned_A", "nn_changed_fraction", "domain_found",
    "domain_angle_deg", "closure_share", "n_dynamic_domains", "chain_proposed_a", "chain_proposed_b",
    "partners", "assembly_exception", "motion_note", "source", "flags", "file_a", "sha256_a", "file_b", "sha256_b"]


def sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def slug(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-")[:32]


def blank(x):
    return "" if x is None else x


# -- geometry: the rules that need coordinates --------------------------------

def geometry(arguments) -> int:
    source = DATA / "curated.json"
    if not source.is_file():
        raise SystemExit("run curate.py first: data/04-single-chain-hinge/curated.json is not there")
    curated = json.loads(source.read_text())
    rows, details = [], {}
    for item in curated:
        c = item["candidate"]
        subgroup = item.get("subgroup") or ("em" if c["method"].upper().startswith(("EM", "ELECTRON", "CRYO")) else "xray")
        row = {k: "" for k in MANIFEST_COLUMNS}
        row.update({"role": c["role"], "subgroup": subgroup, "family": c["family"], "protein": c["protein"],
                    "uniprot": c.get("uniprot", ""), "entry_a": c["entry_1"].upper(), "entry_b": c["entry_2"].upper(),
                    "chain_proposed_a": c["chain_1"], "chain_proposed_b": c["chain_2"],
                    "label_a": c.get("label_1", ""), "label_b": c.get("label_2", ""),
                    "motion_note": c.get("motion_note", ""), "source": c.get("source", ""),
                    "assembly_exception": c.get("assembly_exception", ""), "fold_group": c.get("fold_group") or c["family"],
                    "flags": " | ".join(item.get("flags", []))})
        row["pair_id"] = f"{c['role'][:3]}-{subgroup}-{slug(c['family'])}-{c['entry_1'].lower()}-{c['entry_2'].lower()}"
        if item["failed"]:
            row.update({"included": "no", "exclusion_reason": "; ".join(item["failed"])})
            for side, key in (("first", "a"), ("second", "b")):
                record = (item.get(side) or {}).get("record") or {}
                row[f"method_{key}"] = blank(record.get("method"))
                row[f"resolution_{key}"] = blank(record.get("resolution"))
            rows.append(row)
            continue
        first, second = item["first"], item["second"]
        for side, key in ((first, "a"), (second, "b")):
            record = side["record"]
            row.update({f"chain_{key}": side["chain"], f"method_{key}": record["method"],
                        f"resolution_{key}": record["resolution"], f"space_group_{key}": blank(record.get("space_group")),
                        f"residues_in_chain_{key}": side["observed_by_chain"][side["chain"]],
                        f"ligands_{key}": " ".join(side["ligands"]), f"file_{key}": side["file"],
                        f"sha256_{key}": side["sha256"]})
        row["family_cluster30"] = first["entity"]["cluster30"] or ""
        row["partners"] = " ; ".join(f"{k}: {'; '.join(side['partners'])}" for k, side in (("a", first), ("b", second))
                                     if side["partners"])
        pair = hb.build_pair(PROJECT / first["file"], first["chain"], PROJECT / second["file"], second["chain"])
        g = hb.geometry(pair, THETA)["summary"]
        a = item["alignment"]
        d = g["domains"]
        row.update({"residues_aligned": a["aligned"], "coverage_of_shorter": round(a["coverage_of_shorter"], 4),
                    "sequence_identity": round(a["identity"], 4), "substitutions": len(a["substitutions"]),
                    "substitution_list": "; ".join(f"{m[2]}{m[1]}{m[4]}" for m in a["substitutions"][:12])
                    + ("; ..." if len(a["substitutions"]) > 12 else ""),
                    "left_out_a": len(a["left_out_1"]), "left_out_b": len(a["left_out_2"]),
                    "breaks": a["breaks"], "masked_residues": a["masked_residues"],
                    "hetatm_amino_acids_left_out": sum(len(x) for x in a["hetatm_amino_acids_left_out"]),
                    "ca_rmsd_aligned_A": round(g["ca_rmsd_aligned"], 3), "nn_changed_fraction": round(g["nn_changed_fraction"], 4),
                    "domain_found": d["found"], "domain_angle_deg": blank(d["angle_deg"] and round(d["angle_deg"], 2)),
                    "closure_share": blank(d["closure_share"] and round(d["closure_share"], 1)),
                    "n_dynamic_domains": d["n_dynamic_domains"]})
        reasons = []
        if pair.residues - int((~pair.mask).sum()) < 16:
            reasons.append("fewer than 16 unmasked residues")
        if c["role"] == "mover" and g["ca_rmsd_aligned"] < MOVER_RMSD_MIN:
            reasons.append(f"Cα RMSD {g['ca_rmsd_aligned']:.2f} A is under {MOVER_RMSD_MIN} A: not a conformational change")
        if c["role"] == "control":
            if g["ca_rmsd_aligned"] > CONTROL_RMSD_MAX:
                reasons.append(f"Cα RMSD {g['ca_rmsd_aligned']:.2f} A is over {CONTROL_RMSD_MAX} A: not a same-state pair")
            if d["found"] and d["angle_deg"] >= CONTROL_DOMAIN_MAX:
                reasons.append(f"a dynamic domain turns {d['angle_deg']:.1f} deg (at least {CONTROL_DOMAIN_MAX:.0f} deg): "
                               f"not a same-state pair")
        row["included"], row["exclusion_reason"] = ("no", "; ".join(reasons)) if reasons else ("yes", "")
        details[row["pair_id"]] = {"geometry": g, "alignment": a}
        rows.append(row)

    # one pair per family, within a role and a subgroup: the best worse-of-two resolution,
    # ties by larger RMSD, then by entry ids
    groups = {}
    for row in rows:
        if row["included"] == "yes":
            key = (row["role"], row["subgroup"], row["family_cluster30"] or f"family:{row['family']}")
            groups.setdefault(key, []).append(row)
    for key, members in groups.items():
        if len(members) < 2:
            continue
        members.sort(key=lambda r: (max(float(r["resolution_a"]), float(r["resolution_b"])),
                                    -float(r["ca_rmsd_aligned_A"]), r["entry_a"], r["entry_b"]))
        for loser in members[1:]:
            loser["included"] = "no"
            loser["exclusion_reason"] = (f"same family (30% cluster {key[2]}) as {members[0]['pair_id']}, "
                                         f"which has the better resolution")
    rows.sort(key=lambda r: (r["role"] != "mover", r["subgroup"], r["family"].lower()))
    OUT.mkdir(parents=True, exist_ok=True)
    with open(MANIFEST, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    (DATA / "geometry_details.json").write_text(json.dumps(details, indent=1, default=str))
    count = lambda role, sub, yes="yes": sum(1 for r in rows if r["role"] == role and r["subgroup"] == sub  # noqa: E731
                                              and r["included"] == yes)
    print(f"\n{len(rows)} proposals: included {sum(r['included'] == 'yes' for r in rows)}, "
          f"excluded {sum(r['included'] == 'no' for r in rows)}")
    for role in ("mover", "control"):
        for sub in ("xray", "em"):
            print(f"  {role:8s} {sub:5s} included {count(role, sub):3d}   excluded {count(role, sub, 'no'):3d}")
    for r in rows:
        if r["included"] == "no":
            print(f"  excluded {r['pair_id']}: {r['exclusion_reason']}")
    print(f"\nwrote {MANIFEST.relative_to(PROJECT)}; now read it, then `run.py freeze`")
    return 0


def freeze(arguments) -> int:
    if not MANIFEST.is_file():
        raise SystemExit("run `run.py geometry` first")
    with open(MANIFEST, newline="") as handle:
        included = sum(1 for r in csv.DictReader(handle) if r["included"] == "yes")
    FROZEN.write_text(json.dumps({"manifest": "results/04-single-chain-hinge-benchmark/pairs_manifest.csv",
                                  "sha256": sha(MANIFEST), "included_pairs": included,
                                  "frozen_on": date.today().isoformat()}, indent=1) + "\n")
    print(f"frozen: {included} pairs, sha256 {sha(MANIFEST)}")
    return 0


# -- scoring -------------------------------------------------------------------

def reproduce_experiment_03(measurer) -> dict:
    """Experiment 03 measured MBP (1OMP/1ANF) and LAO (2LAO/1LST) with the code that this
    experiment re-uses; measuring them again here, from the same files, must give the same
    between-state means. A difference is a bug in what is new, so it stops the run."""
    old = json.loads((EXP03 / "panel.result.json").read_text())["panel"]
    out = {}
    for key, first, second in (("MBP", "1OMP", "1ANF"), ("LAO", "2LAO", "1LST")):
        pair = hb.build_pair(EXP03_PDB / f"{first}.pdb", "A", EXP03_PDB / f"{second}.pdb", "A")
        values = hb.measure(measurer, pair)
        theirs = old[key]["result"]["measures_between_vs_same"]
        worst = max(abs(float(values[m].mean()) - theirs[m]["between_mean"]) for m in baselines.MEASURES)
        out[key] = {"largest_difference": worst, "masked": int((~pair.mask).sum())}
        if worst > 1e-6:
            raise SystemExit(f"{key} does not reproduce experiment 03 (largest difference {worst:.2e}); "
                             f"the new pair code has a bug")
    return out


def classes_of(arrays: dict, values: dict) -> dict:
    """The two localizations and the rigid core of one pair, from the geometry classes."""
    a = hb.localisation(values, arrays["moving"], arrays["rigid"])
    b = hb.localisation(values, arrays["hinge"], arrays["unchanged"])
    return {"moving_vs_rigid": a, "hinge_vs_unchanged": b, "rigid_core": hb.rigid_core(values, arrays["rigid"])}


def score(arguments) -> int:
    if not FROZEN.is_file():
        raise SystemExit("the manifest is not frozen: run `run.py geometry`, read the manifest, then `run.py freeze`")
    frozen = json.loads(FROZEN.read_text())
    if sha(MANIFEST) != frozen["sha256"]:
        raise SystemExit(f"pairs_manifest.csv changed after it was frozen on {frozen['frozen_on']}: "
                         f"scoring a different list than the one that was written down is what the freeze is for")
    with open(MANIFEST, newline="") as handle:
        rows = [r for r in csv.DictReader(handle) if r["included"] == "yes"]
    tok = model.Tokenizer(arguments.device)
    measurer = baselines.Measurer(tok)
    gate = reproduce_experiment_03(measurer)
    print("reproduction of experiment 03 (MBP, LAO), largest difference of the five between-state means: "
          + ", ".join(f"{k} {v['largest_difference']:.1e}" for k, v in gate.items()))
    scratch = DATA / "scores"
    scratch.mkdir(exist_ok=True)
    results = {}
    started = time.time()
    for n, row in enumerate(rows, 1):
        pid = row["pair_id"]
        try:
            for key in ("a", "b"):
                if sha(PROJECT / row[f"file_{key}"]) != row[f"sha256_{key}"]:
                    raise hb.PairBuildError(f"{row[f'file_{key}']} is not the file the manifest was made from")
            pair = hb.build_pair(PROJECT / row["file_a"], row["chain_a"], PROJECT / row["file_b"], row["chain_b"])
            g = hb.geometry(pair, THETA)
            values = hb.measure(measurer, pair)
            mask = pair.mask
            result = {"role": row["role"], "subgroup": row["subgroup"], "family": row["family"],
                      "fold_group": row["fold_group"], "protein": row["protein"],
                      "same_paper": "cite the same paper" in row["flags"],
                      "cluster30": row["family_cluster30"] or f"family:{row['family']}",
                      "entries": [row["entry_a"], row["entry_b"]], "chains": [row["chain_a"], row["chain_b"]],
                      "residues": int(pair.residues), "unmasked": int(mask.sum()),
                      "whole": {m: hb.summarise(values[m], mask) for m in baselines.MEASURES},
                      "geometry": g["summary"], "status": "scored"}
            masked_values = {m: values[m] for m in baselines.MEASURES}
            arrays = {k: v for k, v in g["arrays"].items()}
            result["localisation"] = classes_of(arrays, masked_values)
            np.savez_compressed(scratch / f"{pid}.npz", numbers_a=pair.numbers_a, numbers_b=pair.numbers_b,
                                mask=mask, **{m: values[m] for m in baselines.MEASURES},
                                **{f"class_{k}": v for k, v in arrays.items() if k != "turn"}, turn=arrays["turn"])
        except (backbone.BackboneError, hb.PairBuildError, baselines.BaselineError) as error:
            result = {"role": row["role"], "subgroup": row["subgroup"], "family": row["family"],
                      "status": "incomplete", "reason": str(error)}
        results[pid] = result
        shown = result["whole"]["latent"]["mean"] if result["status"] == "scored" else result["reason"]
        print(f"[{n}/{len(rows)}] {pid}: {result['status']}  latent mean {shown if isinstance(shown, str) else f'{shown:.2f}'}",
              flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    document = {"experiment": NAME, "stage": "score", "env": frames.env_digest(PROJECT),
                "model": vendor.model(), "device": arguments.device, "ensembles": [],
                "no_frames_because": "static structures from the PDB, one frame each; not frames of a simulation",
                "definitions": {"frames_per_structure": 1, "neighbours": baselines.NEIGHBOURS, "hinge_threshold_deg": THETA,
                                "unchanged_turn_deg": hb.UNCHANGED_TURN, "margin": hb.MARGIN,
                                "bootstrap_draws": hb.BOOTSTRAPS, "seed": hb.SEED},
                "manifest_sha256": frozen["sha256"], "reproduces_experiment_03": gate,
                "seconds": round(time.time() - started, 1), "pairs": results}
    (OUT / "scores.result.json").write_text(json.dumps(document, indent=1, default=str))
    scored = sum(1 for r in results.values() if r["status"] == "scored")
    print(f"\n{scored} of {len(results)} pairs scored in {time.time() - started:.0f} s; "
          f"wrote {(OUT / 'scores.result.json').relative_to(PROJECT)}")
    return 0 if scored == len(results) else 1


def report(arguments) -> int:
    return benchmark.report(OUT, HERE, MANIFEST, FROZEN)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage", choices=("geometry", "freeze", "score", "report"))
    parser.add_argument("--device", default="cpu")
    arguments = parser.parse_args(argv)
    return {"geometry": geometry, "freeze": freeze, "score": score, "report": report}[arguments.stage](arguments)


if __name__ == "__main__":
    sys.exit(main())
