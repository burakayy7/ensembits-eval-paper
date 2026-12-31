"""Experiment 12b: prove the scoring and reporting pipeline on a stand-in, before any GPU hour is spent.

    .venvs/ensembits-eval/bin/python -I experiments/13-adk-1ake-largebox/standin_test.py --out <scratch dir> [--skip-score] [--keep] [--reuse]

What it does. It builds a **stand-in 12b dataset out of experiment 12's own 1AKE replicas** -- symlinks only, no copy of a byte, into
`data/13-adk-1ake-largebox/standin/` (git-ignored), removed again at the end -- and runs `extract`, `clearance`, `physical`, `freezedata`, `score` and
`report` against it, with every output in a scratch directory and marked `test_only`. Because the stand-in's six replicas are then exactly experiment
12's six replicas, **Layer A and Layer B must reproduce experiment 12's stored results with a difference of 0.0 on every shared key**, and that is what
this file checks, recursively, reporting how many keys it compared and the largest difference it saw.

It then checks the registered clearance rule against experiment 12's stored `image_check.result.json`: the windows the rule must call `incomplete`
(a frame under 1.0 nm), the ones it must call `contact_warning` (between 1.0 and 1.2 nm) and the ones it must call `clean`.

Two differences from a real run are deliberate and are the only ones:

* `--standin` skips the README freeze check (12b's README is not frozen yet) and lets `extract` past the registered production box-edge range (the
  stand-in came from experiment 12's 6.54 nm box, which is the very thing 12b exists to change).
* the scoring pass runs twice over the clearance gate: once with `--no-clearance-gate`, to compare against experiment 12, which had no gate; and once
  with the gate on, to see it withhold the windows it should.

Nothing here writes into `results/13-adk-1ake-largebox/`: `run.py` refuses `--out` pointing there.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ROOT = PROJECT.parents[1]
NAME = "13-adk-1ake-largebox"
E12_NAME = "12-adk-explicit-validation"
E12_DATA = PROJECT / "data" / E12_NAME
E12_OUT = PROJECT / "results" / E12_NAME
STANDIN = PROJECT / "data" / NAME / "standin"
PYTHON = ROOT / ".venvs" / "ensembits-eval" / "bin" / "python"
NEW = ("1AKE_r1", "1AKE_r2", "1AKE_r3")
# Shared keys whose values differ on purpose, with the reason. Everything else must agree exactly.
BY_DESIGN = {"experiment": "the experiment's own name",
             "no_frames_because": "names this experiment's hash files",
             "readme_sha256_above_the_changes_heading": "12b's README is not frozen yet, so this is null in the stand-in",
             "data_frozen": "the stand-in's own freeze record"}


def read(path: Path):
    return json.loads(Path(path).read_text())


# -- the stand-in ------------------------------------------------------------------------------------------------

def link(source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists() or target.is_symlink():
        target.unlink()
    target.symlink_to(source.resolve())


def build() -> dict:
    """Experiment 12's 1AKE replicas, in the layout the 12b runner writes. Symlinks: nothing is copied and nothing of experiment 12's can be touched."""
    if STANDIN.exists():
        remove()
    counted = 0
    for name in NEW:
        source = E12_DATA / "frames" / "raw" / f"{name}.d" / name
        for item in sorted(source.iterdir()):
            if item.is_file():
                link(item, STANDIN / "frames" / "raw" / f"{name}.d" / name / item.name)
                counted += 1
        link(E12_DATA / "frames" / "final" / f"{name}.tar", STANDIN / "frames" / "final" / f"{name}.tar")
        for suffix in (".pdb", ".xtc", "_frames.tsv"):               # so image_check reads the same frames experiment 12's image check read
            link(E12_DATA / "dataset" / f"{name}{suffix}", STANDIN / "dataset" / f"{name}{suffix}")
        counted += 4
    link(E12_DATA / "frames" / "final" / "summary.json", STANDIN / "frames" / "final" / "summary.json")
    return {"replicas": list(NEW), "links": counted + 1, "at": str(STANDIN.relative_to(PROJECT))}


DERIVED = {"frames_backbone.npz", "extract_report.json"}             # what `extract` writes into the stand-in: derived here, and nothing else's


def remove() -> None:
    """Delete the stand-in. Everything in it is a symlink or one of the two files `extract` derived; a real file other than those would mean
    something copied experiment 12's data in, and then this refuses rather than delete it."""
    if not STANDIN.exists():
        return
    real = [str(p.relative_to(STANDIN)) for p in STANDIN.rglob("*")
            if p.is_file() and not p.is_symlink() and str(p.relative_to(STANDIN)) not in DERIVED]
    if real:
        raise SystemExit(f"refusing to delete {STANDIN}: it holds real files, not symlinks: {real[:5]}")
    shutil.rmtree(STANDIN)


# -- the recursive comparison ------------------------------------------------------------------------------------

def compare(mine, theirs, path: str, state: dict) -> None:
    if isinstance(mine, dict) and isinstance(theirs, dict):
        for key in sorted(set(mine) & set(theirs)):
            compare(mine[key], theirs[key], f"{path}.{key}" if path else key, state)
        state["only_mine"] += [f"{path}.{k}" if path else k for k in sorted(set(mine) - set(theirs))]
        state["only_theirs"] += [f"{path}.{k}" if path else k for k in sorted(set(theirs) - set(mine))]
        return
    if isinstance(mine, list) and isinstance(theirs, list):
        if len(mine) != len(theirs):
            state["mismatch"].append((path, f"{len(mine)} items against {len(theirs)}"))
            return
        for i, (a, b) in enumerate(zip(mine, theirs)):
            compare(a, b, f"{path}[{i}]", state)
        return
    if any(path == k or path.endswith("." + k) or path.startswith(k + ".") or f".{k}." in path for k in BY_DESIGN):
        state["by_design"].add(path)
        return
    state["compared"] += 1
    if isinstance(mine, bool) or isinstance(theirs, bool) or not isinstance(mine, (int, float)) or not isinstance(theirs, (int, float)):
        if mine != theirs:
            state["mismatch"].append((path, f"{mine!r} against {theirs!r}"))
        return
    difference = abs(float(mine) - float(theirs))
    if difference > state["worst"]:
        state["worst"], state["worst_at"] = difference, path
    if difference != 0.0:
        state["nonzero"].append((path, difference))


def check(mine: Path, theirs: Path, title: str) -> dict:
    state = {"compared": 0, "worst": 0.0, "worst_at": None, "nonzero": [], "mismatch": [], "only_mine": [], "only_theirs": [], "by_design": set()}
    compare(read(mine), read(theirs), "", state)
    print(f"\n== {title} ==")
    print(f"  keys compared        {state['compared']}")
    print(f"  largest difference   {state['worst']:.3e}" + (f"  at {state['worst_at']}" if state["worst"] else ""))
    print(f"  non-zero differences {len(state['nonzero'])}" + (f"  first: {state['nonzero'][:3]}" if state["nonzero"] else ""))
    print(f"  value mismatches     {len(state['mismatch'])}" + (f"  first: {state['mismatch'][:5]}" if state["mismatch"] else ""))
    print(f"  only in 12b          {len(state['only_mine'])}  {sorted(set(p.split('.')[-1] for p in state['only_mine']))[:12]}")
    print(f"  only in experiment 12 {len(state['only_theirs'])}  {sorted(set(p.split('.')[-1] for p in state['only_theirs']))[:12]}")
    print(f"  shared but different by design: {len(state['by_design'])} paths, {sorted(BY_DESIGN)}")
    state["by_design"] = sorted(state["by_design"])
    return state


# -- the clearance gate against experiment 12's stored measurement -------------------------------------------------

def gate_check(out: Path) -> dict:
    """The registered rule, applied to the stand-in, against the labels experiment 12's stored image check implies for the same frames."""
    analysis = HERE / "analysis.py"
    sys.path.insert(0, str(PROJECT))
    import importlib.util
    spec = importlib.util.spec_from_file_location("e12b_analysis_for_test", analysis)
    an = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(an)
    stored = read(E12_OUT / "image_check.result.json")["replicas"]
    mine = read(out / "clearance.result.json")
    rows, worst, wrong = [], 0.0, []
    for name in an.REPLICAS:
        for window in an.HORIZONS:
            theirs_nm = stored[name]["windows"][window]["min_nm"]
            mine_nm = mine["replicas"][name]["windows"][window]["min_nm"]
            worst = max(worst, abs(theirs_nm - mine_nm))
            want, got = an.clearance_label(theirs_nm), mine["labels"][name][window]
            if want != got:
                wrong.append((name, window, want, got))
            rows.append((name, window, theirs_nm, mine_nm, got))
    counts = {k: sum(1 for r in rows if r[4] == k) for k in ("clean", "contact_warning", "incomplete", "not_measured")}
    print("\n== the registered clearance rule against experiment 12's stored image check ==")
    print(f"  windows compared              {len(rows)} (6 replicas x {len(an.HORIZONS)} windows)")
    print(f"  largest clearance difference  {worst:.4f} nm (the stand-in reads the same dataset XTC)")
    print(f"  labels disagreeing with the rule applied to experiment 12's own minima: {len(wrong)} {wrong[:5]}")
    print(f"  labels: {counts}")
    for name, window, nm, _mine_nm, got in rows:
        if window in ("H0.2", "H10", "H25", "H70"):
            print(f"    {name:8s} {window:5s} {nm:6.3f} nm -> {got}")
    return {"windows": len(rows), "worst_nm": worst, "disagreements": wrong, "counts": counts,
            "rows": [{"replica": r[0], "window": r[1], "exp12_min_nm": r[2], "standin_min_nm": r[3], "label": r[4]} for r in rows]}


# -- the run ---------------------------------------------------------------------------------------------------

def stage(name: str, out: Path, extra=(), reuse: str | None = None) -> float:
    if reuse and (out / reuse).exists() and REUSE:
        print(f"\n$ {name}: reusing {out / reuse} (--reuse)")
        return 0.0
    began = time.time()
    command = [str(PYTHON), "-I", str(HERE / "run.py"), name, "--standin", "--out", str(out), *extra]
    print(f"\n$ {' '.join(command[2:])}", flush=True)
    done = subprocess.run(command, cwd=ROOT, text=True, capture_output=True)
    print(done.stdout[-4000:])
    if done.returncode:
        print(done.stderr[-4000:])
        raise SystemExit(f"stage {name} exited {done.returncode}")
    return time.time() - began


REUSE = False


def main() -> int:
    global REUSE
    argv = sys.argv[1:]
    REUSE = "--reuse" in argv                       # a stage whose result file is already in --out is not run again (its time then reads 0.0 s)
    if "--out" not in argv:
        raise SystemExit("--out <scratch dir> is required: a stand-in never writes into this experiment's results")
    out = Path(argv[argv.index("--out") + 1]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    began, times = time.time(), {}
    built = build()
    print(f"stand-in built: {built}")
    try:
        for name, extra, made in (("extract", (), None), ("clearance", (), "clearance.result.json"),
                                  ("physical", (), "physical.result.json"), ("freezedata", ("--force",), None)):
            times[name] = stage(name, out, extra, made)
        if "--skip-score" not in argv:
            times["score"] = stage("score", out, ("--no-clearance-gate",), "scores.result.json")
            times["report"] = stage("report", out)
        summary = {"experiment": NAME, "test_only": True, "ensembles": [],
                   "no_frames_because": "a stand-in built from experiment 12's own frames by symlink; nothing here is a measurement of experiment 12b",
                   "standin": built, "seconds": times, "total_seconds": None, "comparisons": {}}
        if "--skip-score" not in argv:
            summary["comparisons"]["physical"] = check(out / "physical.result.json", E12_OUT / "physical.result.json", "Layer A: 12b on the stand-in against experiment 12")
            summary["comparisons"]["scores"] = check(out / "scores.result.json", E12_OUT / "scores.result.json", "Layer B: 12b on the stand-in against experiment 12")
            summary["comparisons"]["clearance_gate"] = gate_check(out)
            gated = out / "with_gate"                                    # the same frames and the same freeze, scored with the gate on
            gated.mkdir(parents=True, exist_ok=True)
            for item in ("clearance.result.json", "data_frozen.json"):
                shutil.copy2(out / item, gated / item)
            times["score_with_gate"] = stage("score", gated, (), "scores.result.json")
            with_gate = read(out / "with_gate" / "scores.result.json")["windows"]
            summary["gate_on"] = {h: {"layer_b": v.get("layer_b"), "clearance": v["clearance"]["status"],
                                      "incomplete_replicas": v["clearance"]["incomplete_replicas"],
                                      "contact_warning_replicas": v["clearance"]["contact_warning_replicas"],
                                      "choices_scored": len(v["choices"])} for h, v in with_gate.items()}
            print("\n== the gate on: which windows Layer B kept ==")
            for h, v in summary["gate_on"].items():
                print(f"  {h:5s} {v['layer_b']:30s} {v['clearance']:16s} incomplete {v['incomplete_replicas']} warning {v['contact_warning_replicas']}")
        summary["total_seconds"] = round(time.time() - began, 1)
        (out / "standin_test.result.json").write_text(json.dumps(summary, indent=1, default=str) + "\n")
        print(f"\nwrote {out / 'standin_test.result.json'}; total {summary['total_seconds']:.0f} s")
    finally:
        if "--keep" not in argv:
            remove()
            print(f"stand-in removed from data/{NAME}/standin")
    return 0


if __name__ == "__main__":
    sys.exit(main())
