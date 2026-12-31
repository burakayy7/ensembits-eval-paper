"""Package the paper as a self-contained source folder (and a zip) for Overleaf or the arXiv uploader. Stdlib only; run with python -I.

    python -I scripts/make_overleaf.py            # after scripts/build.sh has made build/main/main.bbl

It copies main.tex, refs.bib, the built main.bbl (arXiv wants the .bbl so that it does not depend on its own BibTeX run), and ONLY the
tables/*.tex and figures/*.pdf that main.tex uses. It writes build/upload/ (the unzipped package) and ensembits-hinges-arxiv-source.zip next
to main.tex. The generators, the audit and the notes (scripts/, audit/, notes/) are the repository's provenance, not part of the upload.
"""
from __future__ import annotations

import re
import shutil
import sys
import zipfile
from pathlib import Path

ARXIV = Path(__file__).resolve().parent.parent
OUT = ARXIV / "build" / "upload"
ZIP = ARXIV / "ensembits-hinges-arxiv-source.zip"


def inputs(text: str) -> list[str]:
    return re.findall(r"\\input\{([^}]+)\}", text)


def main() -> int:
    bbl = ARXIV / "build" / "main" / "main.bbl"
    if not bbl.exists():
        print("build/main/main.bbl is missing: run scripts/build.sh first")
        return 1
    if OUT.exists():
        shutil.rmtree(OUT)
    (OUT / "tables").mkdir(parents=True)
    (OUT / "figures").mkdir()

    seen_tex: list[str] = []
    queue = ["main"]
    while queue:                                   # main.tex, then every file it inputs (tables, and anything they input)
        name = queue.pop(0)
        if name in seen_tex:
            continue
        seen_tex.append(name)
        src = ARXIV / (name + ".tex")
        if not src.exists():
            print("missing", src.name)
            return 1
        dst = OUT / (name + ".tex")
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        queue.extend(n for n in inputs(src.read_text()) if n not in seen_tex)

    figures: set[str] = set()
    for name in seen_tex:
        text = (OUT / (name + ".tex")).read_text()
        figures.update(re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", text))
    for fig in sorted(figures):
        src = ARXIV / fig
        if not src.suffix:
            src = src.with_suffix(".pdf")
        if not src.exists():
            print("missing figure", fig)
            return 1
        target = OUT / src.relative_to(ARXIV)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, target)

    shutil.copy2(ARXIV / "refs.bib", OUT / "refs.bib")
    shutil.copy2(bbl, OUT / "main.bbl")

    if ZIP.exists():
        ZIP.unlink()
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
        for path in sorted(OUT.rglob("*")):
            if path.is_file():
                z.write(path, path.relative_to(OUT))
    n = sum(1 for p in OUT.rglob("*") if p.is_file())
    print(f"{n} files in build/upload/, {len(figures)} figures, {len([t for t in seen_tex if t.startswith('tables/')])} tables, zip {ZIP.stat().st_size:,} bytes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
