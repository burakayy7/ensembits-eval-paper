"""Representation sets: what is aligned, per tokenizer and protocol, and the alignment scores of every pair.

Run in `.venvs/ensembits-eval-aminoaseed` (through `run.py align`), because it uses `score.py`. A *set* is one row of the tables: a
tokenizer's representation of every chain, and which protocol of the benchmark reads it:

    discrete    one token per residue and a codebook; the substitution matrix comes from the codebook
    continuous  one vector per residue; the substitution matrix comes from the cosines between the two chains' residues

Nothing here decides anything about Ensembits: `from_ensembits` and `from_reference` only name the arrays of the two file layouts
(`represent_ensembits.py` and `reference/run_reference.py`) as sets.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import importlib.util
import sys
from pathlib import Path

import numpy as np

_here = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("score", _here / "score.py")
score = sys.modules.get("score") or importlib.util.module_from_spec(_spec)
if "score" not in sys.modules:
    sys.modules["score"] = score
    _spec.loader.exec_module(score)


@dataclass
class RepSet:
    name: str
    protocol: str                       # "discrete" or "continuous"
    codebook: np.ndarray | None         # (K, D), discrete only
    tokens: dict = field(default_factory=dict)     # chain key -> (L,) int, discrete only
    vectors: dict = field(default_factory=dict)    # chain key -> (L, D) float32, continuous only
    source: str = ""                    # one line: where the arrays came from
    centred: bool = False


def from_ensembits(path, keys) -> dict:
    """The five Ensembits rows of the README, from `represent_ensembits.py`'s file. A chain the model refused has no arrays and is
    named in the error: that cannot happen for this benchmark (the shortest chain has 23 residues), so it stops here."""
    data = np.load(path, allow_pickle=False)
    refused = [k for k in keys if f"{k}__error" in data.files]
    if refused:
        raise SystemExit(f"Ensembits refused {len(refused)} chains, first {refused[0]}: {data[refused[0] + '__error']}")
    book = data["__codebook0"]
    sets = {"E-L0": RepSet("E-L0", "discrete", book, tokens={k: data[f"{k}__tokens"][:, 0] for k in keys},
                           source="level-0 token; codebook = level-0 codebook")}
    for name, field_ in (("E-latent", "z"), ("E-L0-vec", "c0"), ("E-RVQ2", "c01"), ("E-RVQ3", "c012")):
        sets[name] = RepSet(name, "continuous", None, vectors={k: data[f"{k}__{field_}"] for k in keys},
                            source={"z": "encoder latent z", "c0": "c0", "c01": "c0 + c1", "c012": "c0 + c1 + c2"}[field_])
    return sets


def from_reference(path, tag, keys) -> dict:
    """`<tag>-discrete` and `<tag>-continuous`, from the reference harness's file for one tokenizer."""
    data = np.load(path, allow_pickle=False)
    return {
        f"{tag}-discrete": RepSet(f"{tag}-discrete", "discrete", data["__codebook"],
                                  tokens={k: data[f"{k}__tokens"] for k in keys}, source="the authors' tokens and codebook"),
        f"{tag}-continuous": RepSet(f"{tag}-continuous", "continuous", None,
                                    vectors={k: data[f"{k}__latent"] for k in keys}, source="the authors' continuous representation"),
    }


def centre(rs: RepSet) -> RepSet:
    """The README's S1: one mean over every residue of every chain of the set, subtracted before the cosine."""
    if rs.protocol == "continuous":
        vectors, _ = score.centre(rs.vectors)
        return RepSet(rs.name + "+S1", "continuous", None, vectors=vectors, source=rs.source + ", mean-centred", centred=True)
    # discrete: the mean is over the codewords of the residues actually present, subtracted from every codebook row
    used = np.concatenate([rs.codebook[t] for t in rs.tokens.values()]).astype(np.float64)
    book = (rs.codebook.astype(np.float64) - used.mean(axis=0)).astype(np.float32)
    return RepSet(rs.name + "+S1", "discrete", book, tokens=rs.tokens, source=rs.source + ", mean-centred", centred=True)


def align(rs: RepSet, pairs: list) -> dict:
    """{split: {"indices": [...], "scores": [...]}} for every pair, in the order given. Integer alignment scores."""
    aligner = score.Aligner(rs.codebook if rs.protocol == "discrete" else None)
    out: dict = {}
    for pair in pairs:
        a, b = pair["key1"], pair["key2"]
        value = aligner.tokens(rs.tokens[a], rs.tokens[b]) if rs.protocol == "discrete" else aligner.vectors(rs.vectors[a], rs.vectors[b])
        slot = out.setdefault(pair["split"], {"indices": [], "scores": []})
        slot["indices"].append(pair["index"])
        slot["scores"].append(value)
    return out
