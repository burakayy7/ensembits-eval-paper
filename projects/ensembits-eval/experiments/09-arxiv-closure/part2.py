"""Part 2: other public structure tokenizers on experiment 04's 92 pairs, one frame each.

    python -I run.py tokenize NAME     # run NAME's adapter (in its own environment) on both structures of every pair -> data/09-arxiv-closure/tokens/NAME.npz
    python -I run.py tokscore          # flip and latent per pair, floors, resolution correlations, AUCs, rigid-domain and local movers

The adapters are `tokenizers/adapter_*.py`: standalone programs, run with the interpreter of the tokenizer's own environment, that
read an .npz of (L, 3, 3) backbones and write tokens (and, where the model has one, the continuous vector before quantization).
Nothing here changes a tokenizer: an adapter prepares the input, calls the authors' code and reads what it returns.
"""

from __future__ import annotations

import csv
import json
import subprocess
import time

import numpy as np

SUMMARY = "mean"                                   # the whole-protein summary experiment 04 called primary
MIN_STRUCTURES_OK = 0.95                           # a tokenizer is scored only if its adapter returned tokens for at least this share of the 184 structures


def tokenizers(C) -> dict:
    """The tokenizers this experiment uses, from the README's list: name -> {python, adapter, ...}. Written by the pre-flight, kept
    in `tokenizers/tokenizers.json` and frozen with the README by its hash."""
    return C.read(C.HERE / "tokenizers" / "tokenizers.json")


def structures_of(C):
    """The 184 structures: for each included pair of experiment 04, the aligned backbone of each side, keyed `<pair_id>__a` / `__b`,
    exactly the arrays Ensembits was given (`dump_inputs.py pairs`), and the pair's mask."""
    index = C.read(C.DATA / "pairs" / "index.json")
    out, masks = {}, {}
    for entry in index["pairs"]:
        z = np.load(C.DATA / "pairs" / f"{entry['pair_id']}.npz")
        out[f"{entry['pair_id']}__a"], out[f"{entry['pair_id']}__b"] = z["coords_a"], z["coords_b"]
        masks[entry["pair_id"]] = z["mask"]
    return index, out, masks


def tokenize(C, name: str):
    C.check_frozen()
    C.check_set("tokenizers")
    spec = tokenizers(C)[name]
    index, structures, _ = structures_of(C)
    if C.sha(C.DATA / "pairs" / "index.json") != spec.get("pairs_index_sha256", C.sha(C.DATA / "pairs" / "index.json")):
        raise SystemExit("the pair dump is not the one the adapter was frozen against")
    (C.DATA / "tokens").mkdir(parents=True, exist_ok=True)
    source = C.DATA / "tokens" / f"{name}.input.npz"
    target = C.DATA / "tokens" / f"{name}.npz"
    np.savez(source, **structures)
    command = [str(C.ROOT / spec["python"]), "-I", str(C.HERE / "tokenizers" / spec["adapter"]), "--in", str(source), "--out", str(target)]
    began = time.time()
    done = subprocess.run(command, capture_output=True, text=True)
    log = C.OUT / "tokenizers" / f"{name}_adapter_log.txt"
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_text(f"seconds {time.time() - began:.0f}\nreturncode {done.returncode}\n--- stdout\n{done.stdout}\n--- stderr\n{done.stderr}\n".replace(str(C.ROOT), "<repo>"))
    print(f"{name}: adapter finished in {time.time() - began:.0f} s, return code {done.returncode}")
    if done.returncode != 0:
        raise SystemExit(f"{name}'s adapter failed: see {log.relative_to(C.ROOT)}")
    return 0


# -- per pair --------------------------------------------------------------------------------------------------------------

def read_tokens(z, key: str):
    """(tokens (L,), latent (L, D) or None, error or None) of one structure from an adapter's output. For a tokenizer whose tokens are not
    one per residue the adapter wrote `__residue_token`: the id of the token that covers each residue, which is what is compared."""
    if f"{key}__error" in z.files:
        return None, None, str(z[f"{key}__error"])
    tokens = z[f"{key}__residue_token"] if f"{key}__residue_token" in z.files else z[f"{key}__tokens"]
    if tokens.ndim == 2:
        tokens = tokens[:, 0]
    latent = z[f"{key}__latent"] if f"{key}__latent" in z.files else None
    return np.asarray(tokens), (np.asarray(latent, dtype=np.float64) if latent is not None else None), None


def per_pair(C, name: str) -> dict:
    index, _, masks = structures_of(C)
    manifest = {r["pair_id"]: r for r in csv.DictReader(open(C.EXP04 / "pairs_manifest.csv", newline="")) if r["included"] == "yes"}
    z = np.load(C.DATA / "tokens" / f"{name}.npz", allow_pickle=False)
    out, usage = {}, {}
    for entry in index["pairs"]:
        pid, mask = entry["pair_id"], masks[entry["pair_id"]]
        ta, la, ea = read_tokens(z, f"{pid}__a")
        tb, lb, eb = read_tokens(z, f"{pid}__b")
        row = {"pair_id": pid, "role": entry["role"], "subgroup": entry["subgroup"], "residues": entry["residues"], "unmasked": int(mask.sum())}
        if ea or eb:
            row.update({"status": "incomplete", "reason": ea or eb})
        elif len(ta) != len(mask) or len(tb) != len(mask):
            row.update({"status": "incomplete", "reason": f"{len(ta)} and {len(tb)} tokens for {len(mask)} residues"})
        else:
            flip = (ta != tb).astype(float)
            row.update({"status": "scored", "flip_mean": float(flip[mask].mean()), "flip_median": float(np.median(flip[mask]))})
            if la is not None and lb is not None:
                d = np.linalg.norm(la - lb, axis=1)
                row.update({"latent_mean": float(d[mask].mean()), "latent_median": float(np.median(d[mask])), "latent_p90": float(np.percentile(d[mask], 90))})
            for t in (ta[mask], tb[mask]):
                for v, n in zip(*np.unique(t, return_counts=True)):
                    usage[int(v)] = usage.get(int(v), 0) + int(n)
            row["_flip"], row["_latent"] = flip, (np.linalg.norm(la - lb, axis=1) if la is not None else None)
        r = manifest[pid]
        try:
            row["resolution"] = max(float(r["resolution_a"]), float(r["resolution_b"]))
        except ValueError:
            row["resolution"] = None
        row["domain_found"] = r["domain_found"] in ("True", "true", "1")
        row["domain_angle_deg"] = float(r["domain_angle_deg"]) if r["domain_angle_deg"] else None
        out[pid] = row
    total = sum(usage.values())
    chance_match = float(sum((n / total) ** 2 for n in usage.values())) if total else None
    return {"pairs": out, "tokens_used": len(usage), "chance_match": chance_match, "has_latent": any(r.get("latent_mean") is not None for r in out.values())}


def rigid(row: dict) -> bool:
    return bool(row["domain_found"] and row["domain_angle_deg"] is not None and row["domain_angle_deg"] >= 20.0)


def summarise(C, name: str, scored: dict, ensembits: dict) -> dict:
    """Everything the README's Part 2 asks of one tokenizer, plus Ensembits' own stored values for the same pairs."""
    from scipy.stats import spearmanr
    from ensembits_eval import hingebench as hb

    pairs = [r for r in scored["pairs"].values() if r["status"] == "scored"]
    out = {"tokenizer": name, "pairs_scored": len(pairs), "pairs_incomplete": [{"pair_id": r["pair_id"], "reason": r["reason"]} for r in scored["pairs"].values() if r["status"] != "scored"],
           "tokens_used": scored["tokens_used"], "chance_match_of_two_tokens": scored["chance_match"], "chance_flip": (1 - scored["chance_match"]) if scored["chance_match"] is not None else None,
           "has_latent": scored["has_latent"], "groups": {}}
    kinds = [("flip", "flip_mean")] + ([("latent", "latent_mean")] if scored["has_latent"] else [])
    for label, subgroup in (("X-ray", "xray"), ("cryo-EM", "em")):
        movers = [r for r in pairs if r["role"] == "mover" and r["subgroup"] == subgroup]
        controls = [r for r in pairs if r["role"] == "control" and r["subgroup"] == subgroup]
        cell = {"movers": len(movers), "controls": len(controls), "floor": {}, "auc": {}, "resolution": {}, "motion": {}}
        for kind, key in kinds:
            v = np.array([r[key] for r in controls])
            cell["floor"][kind] = {"median": float(np.median(v)), "q1": float(np.percentile(v, 25)), "q3": float(np.percentile(v, 75)),
                                   "min": float(v.min()), "max": float(v.max()), "n": int(len(v))}
            cell["auc"][kind] = hb.auc_with_interval([r[key] for r in movers], [r[key] for r in controls])
            for tag, group in (("rigid_domain", [r for r in movers if rigid(r)]), ("local", [r for r in movers if not rigid(r)])):
                cell["motion"].setdefault(tag, {})[kind] = {**hb.auc_with_interval([r[key] for r in group], [r[key] for r in controls]), "movers_in_group": len(group)}
            if subgroup == "xray":
                for role, members in (("controls", controls), ("movers", movers)):
                    have = [r for r in members if r["resolution"] is not None]
                    if len(have) >= 8:
                        rho, p = spearmanr([r[key] for r in have], [r["resolution"] for r in have])
                        cell["resolution"].setdefault(role, {})[kind] = {"n": len(have), "rho": float(rho), "p": float(p)}
        if scored["has_latent"]:
            res = hb.auc_with_interval([r["latent_mean"] for r in movers], [r["latent_mean"] for r in controls],
                                       [r["flip_mean"] for r in movers], [r["flip_mean"] for r in controls])
            cell["latent_minus_flip"] = {**res, "verdict": hb.verdict(res)}
        # the same pairs, Ensembits' own stored values, as the paired reference (same resamples)
        e_movers = [ensembits[r["pair_id"]] for r in movers]
        e_controls = [ensembits[r["pair_id"]] for r in controls]
        cell["against_ensembits"] = {}
        for kind, key in kinds:
            for e_kind in ("flip", "latent"):
                res = hb.auc_with_interval([r[key] for r in movers], [r[key] for r in controls],
                                           [e["whole"][e_kind]["mean"] for e in e_movers], [e["whole"][e_kind]["mean"] for e in e_controls])
                cell["against_ensembits"][f"{name} {kind} \u2212 Ensembits {e_kind}"] = {**res, "verdict": hb.verdict(res)}
        out["groups"][label] = cell
    return out


def score(C, names=None):
    C.check_frozen()
    C.check_set("tokenizers")
    stored = C.read(C.EXP04 / "scores.result.json")["pairs"]
    spec = tokenizers(C)
    results = {}
    for name in (names or [n for n, s in spec.items() if s.get("use", True)]):
        if not (C.DATA / "tokens" / f"{name}.npz").exists():
            print(f"{name}: no tokens; not scored")
            continue
        scored = per_pair(C, name)
        done = sum(1 for r in scored["pairs"].values() if r["status"] == "scored")
        total = len(scored["pairs"])
        if done < MIN_STRUCTURES_OK * total:
            results[name] = {"tokenizer": name, "status": f"incomplete \u2014 {done} of {total} pairs tokenized", "pairs_incomplete":
                             [{"pair_id": r["pair_id"], "reason": r["reason"]} for r in scored["pairs"].values() if r["status"] != "scored"][:20]}
            print(f"{name}: {results[name]['status']}")
            continue
        results[name] = summarise(C, name, scored, stored)
        results[name]["status"] = "scored"
        rows = [{k: v for k, v in r.items() if not k.startswith("_")} for r in scored["pairs"].values()]
        C.write_csv(C.OUT / "tokenizers" / f"{name}_pairs.csv", rows)
        print(f"{name}: scored {done} of {total} pairs")
    C.write(C.OUT / "tokenizers.result.json", {"experiment": C.NAME, "stage": "tokscore", "ensembles": [], "readme_sha256": C.sha(C.frozen_text()),
                                               "no_frames_because": "static structures from the PDB, one frame each", "tokenizers": results})
    return 0
