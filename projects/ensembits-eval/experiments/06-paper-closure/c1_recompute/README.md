# c1_recompute: the independent recomputation of experiment 05's neural outputs (Part C1)

Written 2026-12-23 by a Sonnet agent (an Opus agent given the same task was stopped by safeguards before it produced
anything). These are its files as received, except that absolute paths on this machine were replaced by `<repo>/` and `<scratch>/` (they named the local user account), kept as `.py.txt` records so the result is inspectable. They are not
part of this project's runnable code: they were run from a scratch directory, still point at that directory
(`<scratch>/`) and the repository root (`<repo>/`), import each other by bare name (`mine05`), and were not
cleaned up. The repository's layout rule (every imported module declared and rebuildable) would rightly fail on them
as `.py` files, so they are text.

- `neural06b.py.txt`: loads the authors' model with the authors' library (not `ensembits_eval/model.py`) and recomputes
  `flip`, `latent`, `codeword`, `descriptor`, `z_pool` for LAO, MBP and ARF6 at P = 1, 5, 10 from backbones dumped
  from the sealed ensembles. The dump step is not among these files.
- `mine05.py.txt`: an earlier verification agent's pair, triple, AUC and class code for experiment 05 (written for
  experiment 05's check, own numpy, not the pipeline's), reused by the others.
- `compare06b.py.txt`: compares the recomputed numbers with `results/05-multiframe-hinge-benchmark/scores.result.json`.
- `tie32_06b.py.txt`, `tiecheck06b.py.txt`: checks that the few differences above 1e-7 are float32 ties.

What it found, its summary and the row-level comparison are in `results/06-paper-closure/` (`comparison06b_summary.txt`,
`comparison06b_maxdiff.json`, `comparison06b.json.gz`, `c1_neural_run_log.txt`). Not covered: AdK, other frame choices,
derived verdicts and CSVs, the DCD to N/CA/C step. Its comparison was read before experiment 06 was pre-registered.
