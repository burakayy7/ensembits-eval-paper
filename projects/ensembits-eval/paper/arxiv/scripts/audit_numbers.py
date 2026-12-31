"""Number audit for the paper's hand-written prose (stdlib only; run with the project interpreter, python -I).

Every decimal number and every percentage in the prose of main.tex (the text after \\begin{document}) is looked up in the stored result files (every json, csv, tsv, md
and txt file under results/ and experiments/). A prose number is MATCHED if some stored number rounds to it at the precision it is written with
(a percentage matches a stored fraction x100 as well as a stored percentage). The tables are not audited here: they are generated from the stored
files by gen/*.py and never typed.

LIMIT OF THIS CHECK: a match is weak evidence. The stored files hold ~850,000 numbers, so a three-decimal number will often match by chance; the check
catches a number that exists nowhere (a typo or an invented value) and nothing else. The real check is the per-number trace of `audit/` (done by readers
who open the cited file), and the rule that no table number is typed.

Unmatched numbers are not necessarily wrong (a difference, a ratio, a count, an experiment constant that a stored file spells differently), but each
one must be traced by hand. The report lists them with their line and context: audit/numbers_report.md.

    .venvs/ensembits-eval/bin/python -I paper/arxiv/scripts/audit_numbers.py
"""
from __future__ import annotations

import bisect
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARXIV = HERE.parent
PROJECT = ARXIV.parents[1]
NUM = re.compile(r"(?<![\w.\\])([+-]?)(\d{1,3}(?:,\d{3})+|\d+)(\.\d+)?([eE][+-]?\d+)?(\s*(?:\\%|%))?")
SKIP_ARGS = re.compile(r"\\(?:cite[pt]?|citeauthor|cref|Cref|ref|eqref|label|input|includegraphics|bibliography|bibliographystyle|url|texttt|code|M|"
                       r"begin|end|documentclass|usepackage|geometry|setlength|hspace|vspace|renewcommand|newcommand)\*?(?:\[[^\]]*\])?\{[^}]*\}")


def corpus() -> list[float]:
    values: list[float] = []
    pat = re.compile(r"[+-]?(?:\d+\.\d+|\d+)(?:[eE][+-]?\d+)?")
    for root in (PROJECT / "results", PROJECT / "experiments"):
        for path in root.rglob("*"):
            if not path.is_file() or path.suffix not in (".json", ".csv", ".tsv", ".md", ".txt", ".toml"):
                continue
            if path.stat().st_size > 60_000_000:
                continue
            try:
                text = path.read_text(errors="ignore")
            except OSError:
                continue
            for m in pat.finditer(text):
                try:
                    values.append(abs(float(m.group(0))))
                except ValueError:
                    pass
    values.sort()
    return values


def has(values: list[float], v: float, d: int) -> bool:
    tol = 0.5 * 10 ** (-d) + 1e-9
    i = bisect.bisect_left(values, v - tol)
    return i < len(values) and values[i] <= v + tol


def prose_lines() -> list[tuple[int, str]]:
    """(line number, text) of main.tex after \\begin{document}: the preamble holds layout constants, not results."""
    lines = (ARXIV / "main.tex").read_text().splitlines()
    start = next(i for i, l in enumerate(lines) if l.startswith("\\begin{document}"))
    return [(n, l) for n, l in enumerate(lines, 1) if n > start + 1]


def main() -> int:
    values = corpus()
    print(f"corpus: {len(values):,} stored numbers")
    out, total, unmatched = [], 0, 0
    for path in [ARXIV / "main.tex"]:
        for n, line in prose_lines():
            if line.lstrip().startswith("%"):
                continue
            text = SKIP_ARGS.sub(" ", line.split("%")[0] if "\\%" not in line else line)
            for m in NUM.finditer(text):
                sign, whole, frac, exp, pct = m.groups()
                whole = whole.replace(",", "")
                d = len(frac) - 1 if frac else 0
                if not frac and not pct and not exp and (float(whole) < 1000):
                    continue                                  # plain small integers: counts, section numbers, years of nothing
                v = abs(float(whole + (frac or "") + (exp or "")))
                total += 1
                ok = has(values, v, d)
                if pct:
                    ok = ok or has(values, v / 100.0, d + 2) or has(values, v, d)
                if not ok:
                    unmatched += 1
                    out.append(f"{path.name}:{n}: `{m.group(0).strip()}`  | {line.strip()[:170]}")
    rep = ARXIV / "audit"
    rep.mkdir(exist_ok=True)
    (rep / "numbers_report.md").write_text(
        f"# Number audit of the prose\n\n{total} decimal/percent/large numbers in the hand-written prose; **{total - unmatched} matched** a stored number "
        f"at the precision written, **{unmatched} unmatched** (to be traced by hand: derived differences, ratios, constants, or errors).\n\n"
        + "\n".join(f"- {x}" for x in out) + "\n")
    print(f"prose numbers {total}, matched {total - unmatched}, unmatched {unmatched} -> audit/numbers_report.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
