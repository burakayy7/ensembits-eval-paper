"""Appendix F: every registered prediction that came out wrong.

The rows are read out of the stored ledgers, not retyped: the prediction tables of each experiment's own
`results/NN-*/report.md`, experiment 06's two numbered lists in `experiments/06-paper-closure/README.md` (that
experiment scores its predictions in prose and not in a table), and, for experiment 12b, `predictions.json` with the
drift labels from `layer_a.csv`.

Two things in this file are editorial and are recorded as data so that they can be checked: WRONG lists which row of
which ledger came out wrong (the ledgers mark most but not all of them in words), and the `cut` field of a row, where
given, truncates the stored text at a verbatim prefix so that a registered rationale does not run into the table. No
number and no outcome wording is written here; everything in the cells is a verbatim slice of a stored file, with
markdown turned into LaTeX and the few first-person phrasings of the ledgers replaced (PERSON).
"""
from __future__ import annotations
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import importlib.util as _ilu  # the paper's helper module is loaded by path (as experiments/09 does), not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
PROJECT, RESULTS, TABLES, read_json, write_table, esc, md_tables = _common.PROJECT, _common.RESULTS, _common.TABLES, _common.read_json, _common.write_table, _common.esc, _common.md_tables

EXP = PROJECT / "experiments"

# (label, folder, row id, cut marker for the prediction cell or None)
WRONG = [
    ("04, 1", "04-single-chain-hinge-benchmark", "1", None),
    ("04, 5", "04-single-chain-hinge-benchmark", "5", None),
    ("05, 4", "05-multiframe-hinge-benchmark", "4", None),
    ("05, 7", "05-multiframe-hinge-benchmark", "7", None),
    ("05, 9", "05-multiframe-hinge-benchmark", "9", None),
    ("05, 11", "05-multiframe-hinge-benchmark", "11", None),
    ("06, 4", "06-paper-closure", "4", "The alternative"),
    ("06, 5", "06-paper-closure", "5", "A floor this high"),
    ("06, 7", "06-paper-closure", "7", "(the independent check"),
    ("07, 1", "07-liganded-hinges", "1", None),
    ("07, 4", "07-liganded-hinges", "4", None),
    ("08, 3", "08-more-movers", "3", None),
    ("08, 7", "08-more-movers", "7", None),
    ("09, 1", "09-arxiv-closure", "1", None),
    ("09, 3", "09-arxiv-closure", "3", None),
    ("09, 7", "09-arxiv-closure", "7", None),
    ("09, 8", "09-arxiv-closure", "8", None),
    ("10, 1", "10-atlas-pgk-pilot", "1", None),
    ("10, 2", "10-atlas-pgk-pilot", "2", None),
    ("10, 4", "10-atlas-pgk-pilot", "4", None),
]

PERSON = {
    "I gave it": "registered at",
    "what I wrote": "what was registered",
    " that I chose as the headline ones": "",
}

UNICODE = {
    "\u03b1": r"$\alpha$", "\u03bb": r"$\lambda$", "\u03c1": r"$\rho$", "\u0394": r"$\Delta$",
    "\u00c5": r"\AA{}", "\u00d7": r"$\times$", "\u2192": r"$\to$", "\u2212": "$-$",
    "\u2265": r"$\ge$", "\u2264": r"$\le$", "\u2248": r"$\approx$", "\u00b2": "$^2$", "\u00b3": "$^3$",
    "\u2014": "---", "\u2013": "--", "\u2019": "'", "\u201c": "``", "\u201d": "''", "\u2026": r"\dots",
}


def tex(s: str) -> str:
    """One markdown cell of a stored report as LaTeX: code spans in typewriter, emphasis dropped, everything escaped."""
    for a, b in PERSON.items():
        s = s.replace(a, b)
    s = re.sub(r"\*\*(.+?)\*\*", r"\1", s)
    s = re.sub(r"(?<!\*)\*([^*]+?)\*(?!\*)", r"\1", s)
    s = re.sub(r"\s+", " ", s).strip()
    out = []
    for i, part in enumerate(s.split("`")):
        piece = esc(part)
        for a, b in UNICODE.items():
            piece = piece.replace(esc(a), b).replace(a, b)
        out.append(r"\texttt{" + piece + "}" if i % 2 else piece)
    return "".join(out)


def ledger(path: Path, needs: str) -> dict[str, list[str]]:
    """The prediction table of a stored report, as {row id: cells}. `needs` is a word of its header."""
    for t in md_tables(path):
        head = [h.lower() for h in t["header"]]
        if any(needs in h for h in head) and len(t["rows"]) > 3:
            return {r[0].strip(): r for r in t["rows"]}
    raise SystemExit(f"no prediction table with {needs!r} in {path}")


def numbered(path: Path, heading: str) -> dict[str, str]:
    """A numbered list under a heading of a markdown file, as {item number: text} (continuation lines joined)."""
    lines = path.read_text().splitlines()
    start = next(i for i, l in enumerate(lines) if l.strip().startswith("#") and heading in l)
    items: dict[str, str] = {}
    key = None
    for line in lines[start + 1:]:
        if line.startswith("#"):
            break
        m = re.match(r"^(\d+)\.\s+(.*)$", line)
        if m:
            key, rest = m.group(1), m.group(2)
            items[key] = rest
        elif key and line.startswith(("   ", "\t")):
            items[key] += " " + line.strip()
        elif not line.strip():
            key = None
    return items


def main() -> None:
    registered = numbered(EXP / "06-paper-closure" / "README.md", "Predictions, written before any score")
    scored = numbered(EXP / "06-paper-closure" / "README.md", "The predictions, scored")

    rows: list[list[str]] = []
    for label, folder, rid, cut in WRONG:
        if folder == "06-paper-closure":
            pred, out = registered[rid], scored[rid]
        else:
            report = RESULTS / folder / "report.md"
            needs = "what i wrote" if folder.startswith("10") else "prediction"
            cells = ledger(report, needs)[rid]
            pred = cells[1]
            tail = [c for c in cells[2:] if c]
            if folder.startswith("07"):          # columns: #, prediction, stated, outcome
                out = f"{tail[1]} (registered {tail[0]})"
            else:
                out = "; ".join(tail)
        if cut:
            pred = pred.split(cut)[0]
        cell_out = tex(out) + (r" [see \cref{app:supp-b}]" if label == "06, 7" else "")   # the slot-0 check is in appendix I.1
        rows.append([label, tex(pred), cell_out])

    p12b = read_json(RESULTS / "13-adk-1ake-largebox" / "predictions.json")["predictions"]["3a_all_1AKE_hold_at_H70"]
    drift = {r["replica"]: r for r in csv.DictReader(open(RESULTS / "13-adk-1ake-largebox" / "layer_a.csv"))
             if r["horizon"] == "H70" and r["replica"].startswith("1AKE")}
    shares = ", ".join(f"{r.split('_')[1]} {drift[r]['label']} ({float(drift[r]['closer_to_own_start']):.2f} of its "
                       f"frames nearer the closed crystal, last 10 ns {float(drift[r]['tail_closer_to_other']):.2f} "
                       f"nearer the open one)" for r in sorted(drift))
    rows.append(["12b, 3a", tex(p12b["text"]),
                 tex("**false** (registered at %d%%): %s" % (round(100 * p12b["confidence"]), shares))])
    p12 = read_json(RESULTS / "12-adk-explicit-validation" / "predictions.json")["3a_all_1AKE_hold_at_H70"]

    # How many predictions were registered in the ledgers this table draws on, so that the count in the main text is
    # computed and not typed. Experiment 12's own ledger is superseded by experiment 12b's merged one and is in neither
    # count; experiment 06 is counted from its registered list, because its scored list puts three items on one line.
    total = len(registered) + len(read_json(RESULTS / "13-adk-1ake-largebox" / "predictions.json")["predictions"])
    for folder in ("04-single-chain-hinge-benchmark", "05-multiframe-hinge-benchmark", "07-liganded-hinges",
                   "08-more-movers", "09-arxiv-closure", "10-atlas-pgk-pilot"):
        needs = "what i wrote" if folder.startswith("10") else "prediction"
        total += len(ledger(RESULTS / folder / "report.md", needs))
    (TABLES / "d_counts.tex").write_text(
        "\\providecommand{\\DwrongN}{%d}%% registered predictions that came out wrong (rows of tab:wrong)\n"
        "\\providecommand{\\DpredN}{%d}%% rows registered in the ledgers those rows come from (a row can be a prediction that could not be scored)\n"
        % (len(rows), total))

    write_table(
        "d_wrong",
        "Every registered prediction that came out wrong, in the words of the ledger that scored it. The left column "
        "gives the experiment and the prediction's number in that experiment's pre-registration; the confidence, where "
        "one was registered, is quoted inside the row.",
        "wrong",
        ["\\#", "what was registered", "what happened"],
        rows,
        colspec=r">{\raggedright\arraybackslash}p{0.072\textwidth}>{\raggedright\arraybackslash}p{0.385\textwidth}"
                r">{\raggedright\arraybackslash}p{0.458\textwidth}",
        size="scriptsize",
        long=True,
        note=("Sources: the prediction table of each experiment's stored report "
              "(\\texttt{results/NN-*/report.md}); for experiment 06, which scores its predictions in prose, the two "
              "numbered lists of its README; for experiment 12b, \\texttt{predictions.json} with the drift labels of "
              "\\texttt{layer\\_a.csv}. Experiment 12's own prediction 3a (all three closed-state replicas hold for "
              "70\\,ns, registered at %d\\%%) also came out false and is not listed: that run's closed-state box was "
              "too small, so the prediction no longer tests the model and was withdrawn "
              "(\\cref{sec:explicit,app:explicit}). Experiment 12b's full nine-row ledger, including the rows that "
              "came out right and the one that is not evaluable, is in \\cref{app:explicit}."
              % round(100 * p12["p"])),
    )


if __name__ == "__main__":
    main()
