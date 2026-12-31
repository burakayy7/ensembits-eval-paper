# Design review of experiment 05, summarised

Written by the author on 2026-12-23 from the report of an independent review agent. It is a
summary in the author's words, not the agent's text. The review was asked of an Opus 5 agent
twice and stopped by the model's safeguards both times (a platform message, not a finding); a
Sonnet agent then did it. It read the README and the analysis code, opened no frame of any new
run, and used AdK (`run_0118`, `run_0119`), the development scores, the start structures and
experiments 03 and 04. It edited nothing.

**What it found fine.** No arithmetic defect in `multiframe.py`, `sweep.py` or `run.py`
against the README. The reproduction gate gives the same numbers on 1, 2 and 6 CPU threads
(largest difference 7.1e-8 at P = 1, 2.8e-7 at P = 10, limit 1e-6, about 3.6 times the margin).
The per-triple verdict arithmetic equals experiment 03's to 1e-9. The frame choices, circular
means, triples, the cache key, ties and dtype handling are as the README says. The README's
quoted numbers match experiments 03 and 04, the AdK wall times and the atom counts. The two added
measures do not bias a pre-registered verdict: V1 and V2 are paired differences of independently
computed scores, `z_pool` enters only V3, `angle` only localisation.

**Blocking (all addressed in the README's "Changes after this was frozen", items 1, 2, 5, 6).**
- B1. The macro verdict for (a) was already decided by AdK, and the middle frame is a low draw.
- B2. Stay-apart C2 at 1.5 times the within-state RMSD fails proteins whose starts differ by
  3.8 to 4.7 Å if their replicas spread by more than about 3.4 to 4.2 Å; C1 is nearly vacuous.
- B3. Localisation: the hinge class is contaminated by chain ends (LAO has 4 hinge residues) and
  by MBP's distorted peptide; the raw AUC measures floppiness and the ranking reverses on the
  excess scale; the README did not say which answers the question.

**Should fix (items 3, 4, 7, 8, 9).** The brief's (a) was not implemented for the L0 tokens (V2b);
"ceiling" was backwards and not carried to the macro; the rescue label called 1.0 at both frame
counts `above`, and the criterion has no resolution on AdK (the margin was added); the "1 in 5,005"
figure was too optimistic; the sweep CSV lacked the gain from P = 1; `find_runs` stopped everything
on one bad protein; some predictions were true by construction or mixed per-protein labels with
macro gaps.

**Nits (item 10 and the code).** V3's gain equals its level gap at P = 10; C2's wording was
ambiguous; the random sets share a time index; CSV precision; the dash in status strings; memory use
of the measurer's cache.
