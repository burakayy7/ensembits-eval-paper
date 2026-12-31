"""Appendix E: what was frozen, and when.

Reads each experiment's pre-registration / data-freeze JSON in `experiments/NN-*/` and writes `tables/d_frozen.tex`.
Nothing is retyped: every hash and every timestamp comes out of those files. Short hashes are the first 16 hex digits,
as the manuscript gives them.
"""
from __future__ import annotations
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import importlib.util as _ilu  # the paper's helper module is loaded by path (as experiments/09 does), not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
PROJECT, read_json, write_table, esc, T = _common.PROJECT, _common.read_json, _common.write_table, _common.esc, _common.T

EXP = PROJECT / "experiments"
SHORT = 16


def short(h: str) -> str:
    return r"\texttt{" + h[:SHORT] + r"}\dots"


def when(stamp: str) -> str:
    """`2026-12-23T00:09:59Z` -> `2026-12-23 00:09:59Z`; a bare date stays a date."""
    return esc(stamp.replace("T", " "))


def main() -> None:
    rows: list[list[str]] = []

    rows.append(["01--03", "nothing (before this project froze READMEs by hash)", "--", "--"])

    m04 = read_json(EXP / "04-single-chain-hinge-benchmark" / "frozen.json")
    rows.append(["04", "the pair manifest (%d pairs)" % m04["included_pairs"], short(m04["sha256"]), when(m04["frozen_on"])])

    readme_row = "the README text above its changes heading"
    for label, folder in [("05", "05-multiframe-hinge-benchmark"), ("06", "06-paper-closure"),
                          ("07", "07-liganded-hinges"), ("08", "08-more-movers"),
                          ("09", "09-arxiv-closure"), ("10", "10-atlas-pgk-pilot"),
                          ("12", "12-adk-explicit-validation"), ("12b", "13-adk-1ake-largebox"),
                          ("14", "14-structtokenbench-sensitivity")]:
        pre = read_json(EXP / folder / "preregistered.json")
        rows.append([label, readme_row, short(pre["readme_sha256_above_the_changes_heading"]), when(pre["frozen_utc"])])
        data = EXP / folder / "data_frozen.json"
        if data.exists():
            d = read_json(data)
            keep = sorted(p for p in d["files"] if p.startswith("data/"))
            names = " and ".join(T(Path(p).name) for p in keep)
            rows.append(["", "the frames given to the tokenizer (%s)" % names,
                         short(d["files"][[p for p in keep if p.endswith(".npz")][0]]), when(d["frozen_utc"])])

    pre12b = read_json(EXP / "13-adk-1ake-largebox" / "preregistered.json")
    note = ("Short hashes are the first %d hex digits; a data-freeze row gives the hash of the array file, and the "
            "full values, the companion files and the hashes of the code that produced and reads them are in the %s "
            "and %s of each experiment directory. Experiment 12b's pre-registration records %d code and format files "
            "and the %d that define the solvated system, split into number-producing files (a later change makes "
            "scoring refuse) and documented-only files (a later change is printed and written down). The SHA-256 of "
            "every result file of experiments 01--09 is in the appendix of %s. Experiment 14's frozen text named its own git history and the "
            "retrieval time of the published table as the record of the order in which things were read; neither holds (the directory was not "
            "under version control, and the retrieval time precedes the freeze), which a dated entry under its changes heading records. What the "
            "files do show is that the frozen text contains no published value."
            % (SHORT, T("preregistered.json"), T("data_frozen.json"), len(pre12b["code_sha256"]),
               len(pre12b["systems_sha256"]), T("results/09-arxiv-closure/paper_tables.md")))

    write_table(
        "d_frozen",
        "What was frozen, and when. One row per freeze: the pre-registration of each experiment (the README text above "
        "its changes heading, or for experiment 04 the pair manifest), and, for the explicit-solvent experiments, the "
        "arrays the tokenizer was then given.",
        "frozen",
        ["experiment", "what was frozen", "SHA-256 (first 16)", "frozen (UTC)"],
        rows,
        colspec=r"l>{\raggedright\arraybackslash}p{0.42\textwidth}ll",
        note=note,
        size="scriptsize",
        long=True,
    )


if __name__ == "__main__":
    main()
