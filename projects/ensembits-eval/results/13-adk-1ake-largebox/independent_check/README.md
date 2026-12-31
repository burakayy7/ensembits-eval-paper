# Independent check of experiment 12b's physical statistics (2026-12-28)

A second agent re-derived G0, R3, C1, C2, the drift labels, per-frame RMSD and Rg, and the periodic-image clearance of all six replicas of the
merged set from the raw DCD files, with its own code, writing `mine.json` / `mine.md` **before** it opened the stored results, and then compared
them with `physical.result.json`, `clearance.result.json`, `layer_a.csv`, `g0.csv` and `traces_1ns.csv` (`comparison.json`, 1,419 rows;
`report.md`). Verdict: every boolean, label, count and frame-choice set identical; 18 float rows outside the 1e-3 tolerance, all diagnosed, none
changing a verdict (see `report.md`, "Verdict", and the dated note in the experiment README).

`<REPO_ROOT>` and `<SCRATCH>` in the scripts stand for the repository checkout and the scratch folder the check ran in (local paths removed
before publication). The scripts are kept as the record of the method, not as a pipeline, with a `.txt` added to their names (the layout rules do not let a script under `results/` import a module the project has not declared; to run one, copy the set to a scratch folder and drop the `.txt`): they read the downloaded 12b and experiment 12 frames
under `data/` (git-ignored) and wrote about 90 MB of intermediate arrays that are not kept. Run with the project interpreter, `python -I`.
