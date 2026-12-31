"""Experiment 09, the arXiv closure pass: the three levels of the quantizer, other tokenizers, explicit-solvent floors, the statistics.

    python -I run.py freeze                 # record the README's hash, once, before any score
    python -I run.py rvq04                  # Part 1: experiment 04's 92 pairs at depth 1, 2, 3 (gate: experiment 04's numbers, to 1e-6)
    python -I run.py rvqmd [protein ...]    # Part 1: the five stay-apart MD proteins, 29 frame choices each (gate: experiments 05 and 08)
    python -I run.py rvqcontrasts           # Part 1: verdict rows, macro verdicts, `closed` / `narrowed` / `not closed`
    python -I run.py chance                 # Part 1: the chance level of a deeper flip (added after the freeze; see the README's last heading)
    python -I run.py freezetokenizers       # Part 2: record the adapters' hashes, once, after their self-tests and before any pair is tokenized
    python -I run.py tokenize NAME          # Part 2: run one adapter on the 184 structures
    python -I run.py tokscore               # Part 2: floors, resolution correlation, AUCs, rigid-domain and local movers
    python -I run.py freezeatlas            # Part 3: record the chain list and frames' hashes, once, before any floor is scored (needs the data)
    python -I run.py atlas                  # Part 3: same-state floors in explicit solvent, and their correlation with the RMSF
    python -I run.py holm                   # Part 4: Holm-Bonferroni over the headline contrasts
    python -I run.py splits                 # Part 4: experiment 04 without the overlapping pairs; rigid-domain and local movers
    python -I run.py gapnote                # Part 4: intact against gapped chains
    python -I run.py report                 # report.md from report_text.md and the results

Run as `python -I` from the project's own interpreter. The question, the rules and the predictions are in README.md, written before
any depth-2 or depth-3 number, any other tokenizer's token or any ATLAS floor was computed; every scoring stage refuses to run if the
frozen part of it has changed.
"""

from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(name: str):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage", choices=("freeze", "freezetokenizers", "freezeatlas", "rvq04", "rvqmd", "rvqcontrasts", "chance", "tokenize", "tokscore", "atlas", "holm", "splits", "gapnote", "report"))
    parser.add_argument("names", nargs="*")
    arguments = parser.parse_args(argv)
    C = load("common")
    if arguments.stage == "freeze":
        C.freeze()
        return 0
    if arguments.stage == "freezetokenizers":
        spec = C.read(C.HERE / "tokenizers" / "tokenizers.json")
        files = [C.HERE / "tokenizers" / "tokenizers.json", C.HERE / "part2.py"] + [C.HERE / "tokenizers" / v["adapter"] for v in spec.values()]
        C.freeze_set("tokenizers", files)
        return 0
    if arguments.stage == "freezeatlas":
        listing = C.read(C.HERE / "atlas_prep" / "chains.json")
        names = [c["chain"] if isinstance(c, dict) else c for c in (listing["chains"] if isinstance(listing, dict) else listing)]
        files = [C.HERE / "atlas_prep" / n for n in ("chains.json", "select_chains.py", "extract_frames.py", "training_overlap_sets.py")] + [C.HERE / "part3.py"]
        files += [C.DATA / "atlas" / n / "frames.npz" for n in names]
        C.freeze_set("atlas", files)
        return 0
    part1, part2, part3, part4 = (load(n) for n in ("part1", "part2", "part3", "part4"))
    if arguments.stage == "rvq04":
        return part1.static(C)
    if arguments.stage == "rvqmd":
        return part1.md(C, arguments.names or None)
    if arguments.stage == "rvqcontrasts":
        return part1.contrasts(C)
    if arguments.stage == "chance":
        return part1.chance(C)
    if arguments.stage == "tokenize":
        return part2.tokenize(C, arguments.names[0])
    if arguments.stage == "tokscore":
        return part2.score(C, arguments.names or None)
    if arguments.stage == "atlas":
        return part3.run(C)
    if arguments.stage == "holm":
        return part4.holm(C)
    if arguments.stage == "splits":
        return part4.splits(C)
    if arguments.stage == "gapnote":
        return part4.gapnote(C)
    report = load("report")
    return report.build(C)


if __name__ == "__main__":
    sys.exit(main())
