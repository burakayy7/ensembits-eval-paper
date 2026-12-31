"""Appendix G: the result folders, by experiment.

The folder names are read from `results/`, the dates from each experiment's freeze files (the data freeze where there is
one, otherwise the pre-registration; experiments 01--03 predate freezing by hash, so their date is the commit date in
the stored table of record). Only the "what it holds" column is written here, and it names files, not numbers.
"""
from __future__ import annotations
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import importlib.util as _ilu  # the paper's helper module is loaded by path (as experiments/09 does), not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
PROJECT, RESULTS, TABLES, read_json, write_table, esc, T, md_tables = _common.PROJECT, _common.RESULTS, _common.TABLES, _common.read_json, _common.write_table, _common.esc, _common.T, _common.md_tables

EXP = PROJECT / "experiments"

HOLDS = {
    "01-smoke-crambin": "the smoke test on crambin",
    "02-adenylate-kinase-calibration": "the AdK crystal calibration",
    "03-baselines-and-hinge-panel": "the baselines on those frames and the hinge panel",
    "04-single-chain-hinge-benchmark": "the 92 single-structure pairs and their frozen manifest",
    "05-multiframe-hinge-benchmark": "the first multi-frame MD: separation, scores, verdicts, the $P$ sweep",
    "06-paper-closure": "the twelve checkpoints, slot~0, the first recomputation",
    "07-liganded-hinges": "maltose-bound MBP",
    "08-more-movers": "LIVBP, EF-Tu, ArgK, PGK; the five-protein $P$ and $\\lambda$ sweeps",
    "09-arxiv-closure": "the deeper levels, the other tokenizers, multiplicity, the second recomputation, "
                        "and the table of record for experiments 01--09",
    "10-atlas-pgk-pilot": "one ATLAS chain against the implicit-solvent floors",
    "12-adk-explicit-validation": "AdK in explicit solvent: physical layer, scores, image check, figures",
    "13-adk-1ake-largebox": "experiment 12b: the closed state in a larger box, scored merged with "
                            "experiment 12's open state; its independent check is a subfolder",
    "14-structtokenbench-sensitivity": "experiment 14: Ensembits on StructTokenBench's sensitivity metric: the gates, the $\\rho$ tables with "
                                       "intervals, the paired contrasts, the post hoc tables, the figure and the report",
}
GROUPED = ["01-smoke-crambin", "02-adenylate-kinase-calibration", "03-baselines-and-hinge-panel"]


def date_of(folder: str) -> str:
    for name in ("data_frozen.json", "preregistered.json", "frozen.json"):
        p = EXP / folder / name
        if p.exists():
            d = read_json(p)
            return (d.get("frozen_utc") or d["frozen_on"])[:10]
    table = next(t for t in md_tables(RESULTS / "09-arxiv-closure" / "paper_tables.md")
                 if t["header"][0] == "experiment" and "git" in t["header"][-1])
    row = next(r for r in table["rows"] if folder in r[0])
    return re.search(r"\d{4}-\d{2}-\d{2}", row[-1]).group(0)


def pins() -> None:
    """The pinned packages as two macros, so that the prose of the appendix carries them without a table of its own."""
    out = []
    for path in (PROJECT / "env" / "requirements.txt", PROJECT / "env" / "requirements-md.txt"):
        got = []
        for line in path.read_text().splitlines():
            m = re.match(r"^([A-Za-z0-9_.-]+)==([^\s#]+)", line.strip())
            if m and m.group(1) not in [g[0] for g in got]:
                got.append((m.group(1), m.group(2)))
        out.append(", ".join(T(a) + "~" + T(b) for a, b in got))
    (TABLES / "d_pins.tex").write_text(
        "\\providecommand{\\Dpins}{%s}%% env/requirements.txt\n"
        "\\providecommand{\\DpinsMD}{%s}%% env/requirements-md.txt\n" % tuple(out))


def main() -> None:
    pins()
    span = sorted({date_of(f) for f in GROUPED})
    rows = [[", ".join(T(f) for f in GROUPED), " to ".join(span[:1] + span[-1:][: len(span) - 1]),
             "; ".join(HOLDS[f] for f in GROUPED)]]
    for folder in sorted(HOLDS):
        if folder in GROUPED:
            continue
        rows.append([T(folder), date_of(folder), HOLDS[folder]])

    write_table(
        "d_folders",
        "The result folders; each holds the small files only.",
        "folders",
        ["folder under %s" % T("results/"), "date", "what it holds"],
        rows,
        colspec=r">{\raggedright\arraybackslash}p{0.335\textwidth}l>{\raggedright\arraybackslash}p{0.40\textwidth}",
        size="scriptsize",
        long=True,
        note=("Dates are the day the frames and code were frozen, or the pre-registration where no data were frozen; "
              "for experiments 01--03, which predate freezing by hash, the commit that added them. The folder %s is "
              "experiment 12b throughout this paper, numbered that way by a repository rule. Experiment 11, a pilot of apo 2WZB in explicit "
              "solvent, was drafted and never run: only a throughput benchmark was made, no trajectory exists, and no number of this paper "
              "comes from it, so it has no row." % T("13-adk-1ake-largebox")),
    )


if __name__ == "__main__":
    main()
