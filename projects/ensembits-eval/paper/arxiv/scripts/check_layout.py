"""Layout and build check of the compiled paper (stdlib; needs poppler's `pdftotext` and `pdfinfo`; run after scripts/build.sh, with python -I).

What it asserts about build/main/ :
  1. the log has no undefined reference, no undefined citation, no multiply defined label and no Overfull box;
  2. Table and Figure captions, taken in the order they are printed (page, then line), are numbered 1, 2, 3 ... without a gap or a swap;
  3. every table and figure is printed in the section it is written in: its home is read from the .tex sources (the last \\label{sec:..} or
     \\label{app:..} before the \\input or the inline float), its place is the last heading printed before its caption;
  4. the note under a long table ("Sources: ...") is not alone at the top of a page;
  5. main.bbl is next to main.tex and, if the upload zip exists, inside it.
It prints a page map and exits 1 on the first violated assertion class (all violations are listed).
"""
from __future__ import annotations
import re
import subprocess
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
import os
BUILD = Path(os.environ["LAYOUT_BUILD"]) if os.environ.get("LAYOUT_BUILD") else ROOT / "build" / "main"   # LAYOUT_BUILD: check a build made elsewhere
PDF = BUILD / "main.pdf"


def pages_text() -> list[list[str]]:
    n = int(re.search(r"Pages:\s+(\d+)", subprocess.run(["pdfinfo", str(PDF)], capture_output=True, text=True, check=True).stdout).group(1))
    out = []
    for p in range(1, n + 1):
        txt = subprocess.run(["pdftotext", "-layout", "-f", str(p), "-l", str(p), str(PDF), "-"], capture_output=True, text=True, check=True).stdout
        out.append(txt.splitlines())
    return out


def homes() -> dict[str, str]:
    """{float label: label of the section it is written in}, by walking main.tex and what it inputs, in order."""
    home: dict[str, str] = {}
    current = ["(front)"]

    def walk(path: Path) -> None:
        if not path.exists():
            path = path.with_suffix(".tex")
        for line in path.read_text().splitlines():
            line = line.split("%")[0] if "\\%" not in line else line
            for m in re.finditer(r"\\input\{([^}]+)\}|\\label\{((?:sec|app|tab|fig):[^}]+)\}", line):
                if m.group(1):
                    walk(ROOT / m.group(1))
                elif m.group(2).startswith(("sec:", "app:")):
                    current[0] = m.group(2)
                else:
                    home[m.group(2)] = current[0]

    walk(ROOT / "main.tex")
    return home


def headings(pages: list[list[str]]) -> list[tuple[int, int, str, str]]:
    """[(page, line, label, number)] of every labelled section heading, found by its number and first word on the page the aux file gives."""
    aux = (BUILD / "main.aux").read_text()
    found = []
    for m in re.finditer(r"^\\newlabel\{((?:sec|app):[^}@]+)\}\{\{([^}]*)\}\{(\d+)\}\{(.*)\}\{((?:sub)?section\.[\d.]+|appendix\.[A-Z]|subsection\.[A-Z.\d]+)\}\{\}\}$", aux, re.M):
        label, number, page, title = m.group(1), m.group(2), int(m.group(3)), m.group(4)
        first = re.split(r"[\\{$ ]", title.strip(), maxsplit=1)[0] if title.strip()[0] not in "\\{$" else title.split()[0]
        rx = re.compile(r"^\s*" + re.escape(number) + r"\.?\s+" + re.escape(first))
        hit = [i for i, l in enumerate(pages[page - 1]) if rx.match(l)]
        if not hit:
            raise SystemExit(f"cannot find the heading {number} {title!r} on page {page}")
        found.append((page, hit[0], label, number))
    return sorted(found)


def captions(pages: list[list[str]]) -> list[tuple[int, int, str, int]]:
    rx = re.compile(r"^\s*(Table|Figure)\s+(\d+)[.:]\s")
    return sorted((p + 1, i, m.group(1), int(m.group(2))) for p, lines in enumerate(pages) for i, l in enumerate(lines) if (m := rx.match(l)))


def main() -> int:
    problems: list[str] = []
    if not PDF.exists():
        raise SystemExit("no build/main/main.pdf; run scripts/build.sh first")
    log = (BUILD / "main.log").read_text(errors="replace")
    for what, rx in (("undefined reference", r"Reference `[^']+' on page \d+ undefined"), ("undefined citation", r"Citation `[^']+' on page \d+ undefined"),
                     ("multiply defined label", r"Label `[^']+' multiply defined"), ("Overfull box", r"Overfull \\[hv]box")):
        hits = re.findall(rx, log)
        if hits:
            problems.append(f"{len(hits)} x {what} in main.log, e.g. {hits[0]}")

    pages = pages_text()
    caps = captions(pages)
    heads = headings(pages)
    home = homes()
    aux = (BUILD / "main.aux").read_text()
    number_of = {m.group(1): (m.group(2), int(m.group(3)))
                 for m in re.finditer(r"^\\newlabel\{((?:tab|fig):[^}@]+)\}\{\{(\d+)\}\{(\d+)\}", aux, re.M)}

    for kind in ("Table", "Figure"):
        seq = [(p, i, n) for p, i, k, n in caps if k == kind]
        want = list(range(1, len(seq) + 1))
        got = [n for _, _, n in seq]
        if got != want:
            problems.append(f"{kind} captions are printed in the order {got}, not {want}")
        known = [l for l in number_of if (l.startswith("tab:") if kind == "Table" else l.startswith("fig:"))]
        if len(known) != len(seq):
            problems.append(f"{len(seq)} {kind} captions found in the PDF text but {len(known)} labels in main.aux")

    pos = {(k, n): (p, i) for p, i, k, n in caps}
    for label, (num, page) in number_of.items():
        kind = "Table" if label.startswith("tab:") else "Figure"
        p, i = pos.get((kind, int(num)), (None, None))
        if p is None:
            continue
        if p != page:
            problems.append(f"{label}: the aux file says page {page}, the caption is printed on page {p}")
        before = [h for h in heads if (h[0], h[1]) <= (p, i)]
        actual = before[-1][2] if before else "(front)"
        if home.get(label) != actual:
            problems.append(f"{kind} {num} ({label}) is written in {home.get(label)} but printed under {actual}, page {p}")

    for p, lines in enumerate(pages, 1):
        body = [l for l in lines if l.strip()]
        for k, l in enumerate(body):
            if l.strip().startswith("Sources:") and k < 3:
                problems.append(f"a note beginning {l.strip()[:50]!r} is alone at the top of page {p}")

    bbl = BUILD / "main.bbl"
    if not bbl.exists():
        problems.append("build/main/main.bbl is missing")
    zips = list(ROOT.glob("*arxiv-source*.zip")) + list(ROOT.parent.parent.glob("*arxiv-source*.zip")) + list(ROOT.parent.glob("*arxiv-source*.zip"))
    for z in zips:
        names = zipfile.ZipFile(z).namelist()
        if not any(n.endswith("main.bbl") for n in names):
            problems.append(f"{z.name} does not contain main.bbl")

    print(f"{len(pages)} pages; {sum(k == 'Table' for _, _, k, _ in caps)} tables, {sum(k == 'Figure' for _, _, k, _ in caps)} figures; "
          f"{len(heads)} labelled headings; zips checked: {[z.name for z in zips]}")
    cur = None
    for p, i, k, n in caps:
        sec = [h for h in heads if (h[0], h[1]) <= (p, i)]
        name = sec[-1][3] if sec else "-"
        if name != cur:
            print(f"\n  section {name}:", end="")
            cur = name
        print(f" {k[0]}{n}@p{p}", end="")
    print("\n")
    if problems:
        print("PROBLEMS:")
        for x in problems:
            print("  -", x)
        return 1
    print("layout check passed: 0 undefined references or citations, 0 Overfull boxes, captions in order, every float under its own section")
    return 0


if __name__ == "__main__":
    sys.exit(main())
