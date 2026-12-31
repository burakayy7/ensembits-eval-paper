"""Experiment 14's analysis: rho per row, bootstrap intervals, paired differences, the published table. Reads scores, writes tables.

Run through `run.py analyse` in `.venvs/ensembits-eval-aminoaseed`. It refuses to run until `gate` has written `results/.../gates.json`
(README: "before any Ensembits number is read"), and it labels every table with whether the gates all held and whether the authors' own
harness reproduced the published scale (G1a). Everything here is the README's reading rules, nothing added: the bootstrap is over pairs
(10 000 resamples, seed 20261228, the same draws for every row of a split, so differences are paired), the headline contrasts are the
sixteen protocol-matched ones, Holm over those sixteen, everything else is shown and marked.
"""

from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("score", HERE / "score.py")
score = sys.modules.get("score") or importlib.util.module_from_spec(_spec)
if "score" not in sys.modules:
    sys.modules["score"] = score
    _spec.loader.exec_module(score)

ENSEMBITS = ("E-latent", "E-L0", "E-L0-vec", "E-RVQ2", "E-RVQ3")
RERUNS = ("AminoAseed-discrete", "AminoAseed-continuous", "ESM3-discrete", "ESM3-continuous")
DISCRETE = {"E-L0", "AminoAseed-discrete", "ESM3-discrete"}
LENGTH = "S2-length"                                     # the length-only baseline: rho(len1 + len2, TM-score)
HEADLINE = ([("E-L0", r) for r in ("AminoAseed-discrete", "ESM3-discrete")] +
            [(e, r) for e in ("E-latent", "E-RVQ2", "E-RVQ3") for r in ("AminoAseed-continuous", "ESM3-continuous")])


def protocol(row: str) -> str:
    return "discrete" if row.removesuffix("+S1") in DISCRETE else ("length" if row == LENGTH else "continuous")


def kind(row: str) -> str:
    base = row.removesuffix("+S1")
    if row == LENGTH:
        return "length_baseline"
    return ("ensembits" if base in ENSEMBITS else "rerun") + ("_S1" if row.endswith("+S1") else "")


def interval(values: np.ndarray) -> tuple:
    finite = values[np.isfinite(values)]
    return (float(np.percentile(finite, 2.5)), float(np.percentile(finite, 97.5))) if len(finite) else (float("nan"), float("nan"))


def bootstrap_p(difference: np.ndarray, resamples: int) -> float:
    """Two-sided: twice the smaller tail share of the resampled differences, never below 1 / resamples."""
    finite = difference[np.isfinite(difference)]
    return float(max(1.0 / resamples, 2.0 * min(np.mean(finite <= 0), np.mean(finite >= 0))))


def holm(pvalues: list, alpha: float = 0.05) -> list:
    """Holm-Bonferroni: which of the p-values are rejected, in the order given."""
    order = sorted(range(len(pvalues)), key=lambda i: pvalues[i])
    rejected = [False] * len(pvalues)
    for rank, i in enumerate(order):
        if pvalues[i] <= alpha / (len(pvalues) - rank):
            rejected[i] = True
        else:
            break
    return rejected


def partial_rho(r_xy, r_xz, r_yz):
    """Partial rank correlation of x and y given z, from the three Spearman correlations (scalars or arrays)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        return (r_xy - r_xz * r_yz) / np.sqrt((1.0 - r_xz ** 2) * (1.0 - r_yz ** 2))


def write_csv(path: Path, rows: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run(C, stages) -> None:
    C.check_frozen()
    if not C.GATES.exists():
        raise SystemExit("the gates have not been recorded: run `run.py gate` first (README: gates before any Ensembits number is read)")
    gates = C.read(C.GATES)
    published = stages.published_rho(C)
    listing = stages.pairs(C)

    names = [r for r in ENSEMBITS + RERUNS] + [r + "+S1" for r in ENSEMBITS + RERUNS]
    data = {s: {"y": np.array([p["tm_score"] for p in listing if p["split"] == s]),
                "length": np.array([p["residues1"] + p["residues2"] for p in listing if p["split"] == s], dtype=float),
                "indices": [p["index"] for p in listing if p["split"] == s]} for s in C.SPLITS}
    scores = {}
    for name in names:
        entry = stages.read_scores(C, name)["splits"]
        for s in C.SPLITS:
            assert entry[s]["indices"] == data[s]["indices"], f"{name}: the pair order differs in {s}"
        scores[name] = {s: np.array(entry[s]["scores"], dtype=float) for s in C.SPLITS}
    for s in C.SPLITS:                                    # the length-only baseline is a row like the others
        scores.setdefault(LENGTH, {})[s] = data[s]["length"]
    rows = names + [LENGTH]

    rng = np.random.default_rng(C.SEED)
    draws = {s: rng.integers(0, len(data[s]["y"]), size=(C.RESAMPLES, len(data[s]["y"]))) for s in C.SPLITS}
    rho, boots = {}, {}
    for row in rows:
        for s in C.SPLITS:
            rho[row, s] = score.spearman(scores[row][s], data[s]["y"])
            boots[row, s] = score.spearman_resampled(scores[row][s], data[s]["y"], draws[s])

    table = []
    for row in rows:
        for s in C.SPLITS:
            low, high = interval(boots[row, s])
            table.append({"row": row, "kind": kind(row), "protocol": protocol(row), "split": s, "n": len(data[s]["y"]),
                          "rho": round(rho[row, s], 6), "ci_low": round(low, 6), "ci_high": round(high, 6),
                          "rho_of_score_with_length": "" if row == LENGTH else round(score.spearman(scores[row][s], data[s]["length"]), 6)})
    write_csv(C.OUT / "rho_table.csv", table)

    # paired differences: every Ensembits row minus every re-run row and the length baseline; the headline ones are marked
    paired, headline_p = [], []
    for s in C.SPLITS:
        for suffix in ("", "+S1"):
            for a in ENSEMBITS:
                for b in RERUNS + ((LENGTH,) if suffix == "" else ()):
                    ra, rb = a + suffix, (b + suffix if b != LENGTH else LENGTH)
                    difference = boots[ra, s] - boots[rb, s]
                    low, high = interval(difference)
                    is_headline = suffix == "" and (a, b) in HEADLINE
                    matched = b != LENGTH and protocol(a) == protocol(b)
                    record = {"split": s, "a": ra, "b": rb, "protocol_matched": matched, "headline": is_headline,
                              "delta": round(rho[ra, s] - rho[rb, s], 6), "ci_low": round(low, 6), "ci_high": round(high, 6),
                              "p_bootstrap": round(bootstrap_p(difference, C.RESAMPLES), 6),
                              "interval_excludes_zero": bool(low > 0 or high < 0), "holm_rejects": ""}
                    paired.append(record)
                    if is_headline:
                        headline_p.append(record)
    for record, rejected in zip(headline_p, holm([r["p_bootstrap"] for r in headline_p])):
        record["holm_rejects"] = bool(rejected)
    write_csv(C.OUT / "paired_table.csv", paired)

    # against the published table: the published value, Ensembits' value and interval; descriptive, the published numbers have no interval
    against = []
    for s in C.SPLITS:
        for tokenizer, by_split in sorted(published.items()):
            against.append({"split": s, "tokenizer": tokenizer, "published_rho": round(by_split[s], 6), "source": "StructTokenBench Table 3 (v1, v2, PMLR), Table 12 for AIDO.st and CHEAP (v2, PMLR)",
                            **{f"{e}_minus_published": round(rho[e, s] - by_split[s], 6) for e in ENSEMBITS},
                            **{f"{e}_published_inside_ci": bool(interval(boots[e, s])[0] <= by_split[s] <= interval(boots[e, s])[1]) for e in ENSEMBITS}})
    write_csv(C.OUT / "published_table.csv", against)

    # the reproduction itself: this run's re-run of AminoAseed and ESM3 (discrete) against Table 3
    reproduction = {f"{t}/{s}": {"this_experiment": round(rho[f"{t}-discrete", s], 6), "published": round(published[t][s], 6),
                                 "difference": round(rho[f"{t}-discrete", s] - published[t][s], 6)}
                    for t in ("AminoAseed", "ESM3") for s in C.SPLITS}

    # POST HOC (written after the primary result had been read; README 'the result was read'): the rank correlation of the alignment score
    # with the TM-score that is left once the pair's summed length is taken out, with the same paired draws
    partial, partial_boots = [], {}
    for s in C.SPLITS:
        r_yz = rho[LENGTH, s]
        for row in names:
            r_xz = score.spearman(scores[row][s], data[s]["length"])
            value = float(partial_rho(rho[row, s], r_xz, r_yz))
            partial_boots[row, s] = partial_rho(boots[row, s], score.spearman_resampled(scores[row][s], data[s]["length"], draws[s]),
                                                boots[LENGTH, s])
            low, high = interval(partial_boots[row, s])
            partial.append({"row": row, "kind": kind(row), "protocol": protocol(row), "split": s, "n": len(data[s]["y"]),
                            "rho": round(rho[row, s], 6), "rho_of_score_with_length": round(r_xz, 6),
                            "partial_rho_given_length": round(value, 6), "ci_low": round(low, 6), "ci_high": round(high, 6)})
    write_csv(C.OUT / "partial_table.csv", partial)
    partial_paired = []
    for s in C.SPLITS:
        for suffix in ("", "+S1"):
            for a, b in HEADLINE:
                ra, rb = a + suffix, b + suffix
                difference = partial_boots[ra, s] - partial_boots[rb, s]
                low, high = interval(difference)
                point = float(partial_rho(rho[ra, s], score.spearman(scores[ra][s], data[s]["length"]), rho[LENGTH, s])
                              - partial_rho(rho[rb, s], score.spearman(scores[rb][s], data[s]["length"]), rho[LENGTH, s]))
                partial_paired.append({"split": s, "a": ra, "b": rb, "delta_partial_rho": round(point, 6), "ci_low": round(low, 6),
                                       "ci_high": round(high, 6), "p_bootstrap": round(bootstrap_p(difference, C.RESAMPLES), 6),
                                       "interval_excludes_zero": bool(low > 0 or high < 0)})
    write_csv(C.OUT / "partial_paired_table.csv", partial_paired)

    ensembits_meta = json.loads(str(np.load(C.ENSEMBITS, allow_pickle=False)["__meta__"]))
    result = {
        "experiment": C.NAME,
        "ensembles": [],
        "no_frames_because": "this experiment reads deposited structures (RCSB mmCIF) through the benchmark's own loader, not frames from a run of "
                             "the platform: its inputs are named by hash below",
        "readme_sha256_above_the_changes_heading": C.sha(C.frozen_text()),
        "gates": {g: gates[g]["pass"] for g in ("G1a", "G1b", "G2", "G3", "G4")},
        "all_gates_pass": gates["all_pass"],
        "on_published_scale": gates["on_published_scale"],
        "n_pairs": {s: len(data[s]["y"]) for s in C.SPLITS},
        "bootstrap": {"resamples": C.RESAMPLES, "seed": C.SEED, "interval": "95% percentile, paired draws shared by every row of a split"},
        "frames_per_structure": 1,
        "model": ensembits_meta["model"],
        "inputs_sha256": {p.name: C.sha(p) for p in (C.CHAINS, C.TARGETS, C.ENSEMBITS, C.REF / "reference_scores.json", C.PUBLISHED)},
        "reproduction_of_published_table_3": reproduction,
        "rho": {f"{row}/{s}": rho[row, s] for row in rows for s in C.SPLITS},
        "files": ["rho_table.csv", "paired_table.csv", "published_table.csv", "partial_table.csv", "partial_paired_table.csv",
                  "substitution_scores.csv", "gates.json", "partial_by_length_summary.csv", "training_overlap.csv", "rho_without_training_overlap.csv",
                  "report.md", "fig_sensitivity.png", "fig_sensitivity.svg"],
        "post_hoc": ["partial_table.csv", "partial_paired_table.csv", "substitution_scores.csv", "partial_by_length_summary.csv", "training_overlap.csv",
                     "rho_without_training_overlap.csv"],
    }
    C.write(C.OUT / "result.json", result)

    # a short print for the terminal: the headline rows and their contrasts
    print(f"gates all pass: {gates['all_pass']}; on the published scale (G1a): {gates['on_published_scale']}")
    for s in C.SPLITS:
        print(f"\n{s} (n = {len(data[s]['y'])})")
        for row in ENSEMBITS + RERUNS + (LENGTH,):
            low, high = interval(boots[row, s])
            print(f"  {row:24s} rho {rho[row, s]:+.4f}  [{low:+.4f}, {high:+.4f}]")
        for record in headline_p:
            if record["split"] == s:
                print(f"  {record['a']:10s} - {record['b']:22s} {record['delta']:+.4f} [{record['ci_low']:+.4f}, {record['ci_high']:+.4f}]  p {record['p_bootstrap']:.4f}  holm {record['holm_rejects']}")
