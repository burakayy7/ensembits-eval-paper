"""Helpers shared by the table generators. Stdlib only. Every table in the paper is written by a script under gen/ that READS a stored
result file (CSV/JSON preferred; a stored `report.md` table only when nothing else holds the numbers) and never retypes a number.

    from common import RESULTS, TABLES, FIGS, esc, T, f, pct, signed, write_table, read_csv, read_json, md_tables
"""
from __future__ import annotations
import csv, json, re, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent     # paper/arxiv/scripts
ARXIV = HERE.parent                        # paper/arxiv
PROJECT = ARXIV.parents[1]                 # projects/ensembits-eval in the working repo, the repo root in the release repo
RESULTS = PROJECT / "results"
TABLES = ARXIV / "tables"
FIGS = ARXIV / "figures"
TABLES.mkdir(exist_ok=True)
FIGS.mkdir(exist_ok=True)

_ESC = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}"}

def esc(s) -> str:
    """Escape plain text for LaTeX (not for math)."""
    return "".join(_ESC.get(c, c) for c in str(s))

def T(s) -> str:
    """A measure or file name in typewriter, safe for underscores."""
    return r"\texttt{" + esc(s) + "}"

def f(x, nd=3) -> str:
    """Fixed decimals with a real minus sign; None -> en dash."""
    if x is None or (isinstance(x, float) and x != x):
        return "--"
    return f"{x:.{nd}f}".replace("-", "$-$") if x < 0 else f"{x:.{nd}f}"

def signed(x, nd=3) -> str:
    if x is None:
        return "--"
    return (f"$+${x:.{nd}f}" if x >= 0 else f"$-${abs(x):.{nd}f}")

def pct(x, nd=0) -> str:
    return "--" if x is None else f"{100 * x:.{nd}f}\\%"

def read_csv(path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))

def read_json(path):
    with open(path) as fh:
        return json.load(fh)

def md_tables(path) -> list[dict]:
    """Every pipe table of a stored markdown report, as {'heading', 'header', 'rows'} (cells stripped, markdown emphasis kept). The fallback
    for results whose numbers exist only in a report.md written by that experiment's own report script."""
    out, heading, lines = [], "", Path(path).read_text().splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("#"):
            heading = lines[i].lstrip("# ").strip()
        if lines[i].startswith("|") and i + 1 < len(lines) and re.match(r"^\|[\s:|-]+\|$", lines[i + 1].strip()):
            cells = lambda s: [c.strip() for c in s.strip().strip("|").split("|")]
            header, rows = cells(lines[i]), []
            i += 2
            while i < len(lines) and lines[i].startswith("|"):
                rows.append(cells(lines[i])); i += 1
            out.append({"heading": heading, "header": header, "rows": rows})
            continue
        i += 1
    return out

def write_table(key, caption, label, header, rows, colspec=None, note=None, size="small", long=False, wide=False, landscape=False, align=None, placement="t"):
    """Write tables/<key>.tex: a complete table environment (caption ABOVE, label `tab:<label>`, booktabs rules). `header` and each row are lists of
    ALREADY ESCAPED LaTeX strings. `long=True` uses longtable (splits over pages; use in the appendix); `wide=True` uses table* ; `landscape=True`
    wraps it in a landscape page. `note` goes under the table in small text. `placement` is the float specifier: a table written just after a heading takes "!htbp", so that it
    cannot be printed above that heading at the top of the page the heading falls on."""
    n = len(header)
    colspec = colspec or ("l" + "r" * (n - 1))
    body = "\n".join(" & ".join(map(str, r)) + r" \\" for r in rows)
    head = " & ".join(map(str, header)) + r" \\"
    if long:
        t = (f"\\FloatBarrier\n{{\\{size}\n\\begin{{longtable}}{{{colspec}}}\n\\caption{{{caption}}}\\label{{tab:{label}}}\\\\\n\\toprule\n{head}\n\\midrule\n\\endfirsthead\n"
             f"\\toprule\n{head}\n\\midrule\n\\endhead\n\\bottomrule\n\\endfoot\n{body}\n\\end{{longtable}}\n")
        if note:   # \nopagebreak: the note stays with the last rows of the table instead of landing alone on the next page
            t += f"\\par\\nopagebreak[4]\\smallskip{{\\footnotesize {note}}}\n"
        t += "}\n"
    else:
        env = "table*" if wide else "table"
        t = (f"\\begin{{{env}}}[{placement}]\n\\centering\n\\{size}\n\\caption{{{caption}}}\\label{{tab:{label}}}\n\\begin{{tabular}}{{{colspec}}}\n\\toprule\n{head}\n\\midrule\n"
             f"{body}\n\\bottomrule\n\\end{{tabular}}\n")
        if note:
            t += f"\\par\\smallskip{{\\footnotesize {note}}}\n"
        t += f"\\end{{{env}}}\n"
    if landscape:
        t = "\\begin{landscape}\n" + t + "\\end{landscape}\n"
    (TABLES / f"{key}.tex").write_text(t)
    return TABLES / f"{key}.tex"
