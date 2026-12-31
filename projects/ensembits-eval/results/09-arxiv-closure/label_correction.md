# The `codeword` label (experiment 09, Part 4.4a)

**What was wrong.** `experiments/06-paper-closure/paper_tables.py` printed the measure `codeword` as **"codeword (sum of codes)"**. It is not a sum.
`codeword` is, per residue, the Euclidean distance between the two **level-0** codebook vectors, `||book0[token_a] − book0[token_b]||`
(`ensembits_eval/baselines.py`, the `codeword` measure; confirmed in `ensembits_eval/rvq.py`, where `cw1` is asserted equal to it bit for bit by
`checks/check_rvq.py`). The decoder reads the sum of the codebook vectors of all three levels; that sum is `cw3` (`c0+c1+c2`), which no experiment
before 09 scored.

**What it affects.** The *name* only. Every number under that name in experiments 04, 05, 06 and 08 is the level-0 codeword distance and was computed
correctly; experiment 09 reproduces them to 0.0 (gates G1 and G2). No label (`adds`, `reflects`, `loses`) moved.

**Where the old name was printed** (found by searching `sum of code` over `*.py` and `*.md` outside `vendor/` and `data/`):

| file | line | text |
|---|---|---|
| `experiments/06-paper-closure/paper_tables.py` | 49 | `"codeword": "codeword (sum of codes)"` (the `LABELS` table every table and figure takes its names from) |
| `results/06-paper-closure/paper_tables.md` | 98 | experiment 04, whole-protein AUC table |
| `results/06-paper-closure/paper_tables.md` | 122 | experiment 04, the `latent − codeword` difference |
| `results/06-paper-closure/paper_tables.md` | 146 | experiment 05, AdK held-out table |
| `results/06-paper-closure/paper_tables.md` | 158 | experiment 05, ARF6 held-out table |

`checks/check_model.py` line 8 says "the sum of codes" about what `model.py` reports (`Encoded.q`, which *is* the sum); that sentence is correct and was left alone.

**What was done.** `experiments/09-arxiv-closure/paper_tables.py` (the builder for experiments 01-09) loads experiment 06's builder and sets the label to
**"c0 (level-0 codeword distance)"** before anything is printed; `results/09-arxiv-closure/paper_tables.md` carries the corrected name and says so at its top.
Experiment 06's own `paper_tables.py` and its committed output are **left as they were**, so that its hashes still describe what was run; a dated note under
"Changes after this was frozen" in its README points here. Experiment 04's and 05's reports and tables say `codeword`, not "sum", and are unchanged.
