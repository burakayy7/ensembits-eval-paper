# paper/

Two folders, kept because the scripts in them find `results/` by their position in the tree.

## `arxiv-final/` — the submission version

| | |
|---|---|
| `main.tex`, `refs.bib` | the paper and its bibliography. `\repourl` (line 33) is still the placeholder `REPLACE-ME/REPLACE-ME` |
| `figures/` | the nine PDF figures `main.tex` includes |
| `scripts/make_figures.py` | draws eight of the nine from the stored files under `results/` (it writes into `figures/`, so run a copy if you want to compare) |
| `supplementary/` | Supplementary Tables S1–S24 as `S<n>.tex`, `supplement.tex` that numbers them, `supplement.pdf`, and an index in `README.md` |

`figures/h_floor.pdf` is the exception: it has no generator in this repository. It is a hand-drawn figure from the author's
blog, converted to PDF; `../arxiv/figures/README_blog_figures.md` says how, and records that 129 numbers in the six blog figures were
compared with the stored results and all matched. The script that did that comparison reads the blog's own folder and is not
included.

The paper was compiled with tectonic (a XeTeX engine); pdfLaTeX has not been tried.

## `arxiv/` — the generators of the tables

`scripts/gen/gen_*.py` read stored files under `results/` and write `.tex` tables; `tables/` holds what they wrote for the
earlier manuscript build. The supplementary tables in `arxiv-final/supplementary/` were taken from those tables: all 810 numbers
printed with three decimals in S1–S24 appear verbatim in `tables/` (checked on 2026-12-30; this shows the numbers are
there, not which generator wrote which). The generators were not re-run for this copy.

Not included: the earlier manuscript's own `main.tex` and its build, the review and audit notes, and the change logs. The two
scripts that rebuild the blog figures are left out because they read a private folder.
