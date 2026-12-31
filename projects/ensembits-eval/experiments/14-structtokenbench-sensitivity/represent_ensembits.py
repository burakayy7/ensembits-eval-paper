"""Ensembits' per-residue representations of single structures, for the sensitivity benchmark. No score is computed here.

    .venvs/ensembits-eval/bin/python -I represent_ensembits.py --in chains.npz --out ensembits.npz

`chains.npz` is the contract the other tokenizers' adapters (experiments/09-arxiv-closure/tokenizers) read: one array per structure, key
-> (L, 3, 3) float32, the N, CA and C coordinates of its residues in Angstrom, in chain order. Each structure is encoded as ONE frame
(P = 1), which is what a benchmark of single deposited structures can ask and is outside the setting Ensembits was trained for (sets
of up to ten frames); the README says so.

Output `ensembits.npz`, for every structure `<key>`:
    <key>__z        float32 (L, 128)   the encoder's continuous latent, before quantization
    <key>__tokens   int64   (L, 3)     the code at each of the three levels (2048, 128, 128)
    <key>__c0       float32 (L, 128)   level-0 codebook vector
    <key>__c01      float32 (L, 128)   c0 + c1
    <key>__c012     float32 (L, 128)   c0 + c1 + c2: what the decoder reads
    <key>__error    str                a sentence, only if the model refused it (fewer than 16 residues, NaN)
and `__codebook0` (2048, 128) float32, and `__meta__` (JSON: what `Tokenizer.describe()` says about the model, hashes of the input).

Nothing is re-implemented: `Tokenizer.encode` is called and its fields are written down. The summed vectors are `Encoded.q_levels`
cumulated, which is what `Encoded.q` is at the last level; `check_sensitivity.py` holds `c012` equal to `Encoded.q`.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
sys.path.insert(0, str(PROJECT))                     # -I does not put the script's directory on the path

from ensembits_eval import model                     # noqa: E402


def represent(tokenizer, coords: np.ndarray) -> dict:
    """One structure's representations, from (L, 3, 3) coordinates, as one frame."""
    encoded = tokenizer.encode(np.asarray(coords, dtype=np.float32)[None])
    cumulative = np.cumsum(encoded.q_levels, axis=1)          # (L, 3, 128): c0, c0+c1, c0+c1+c2
    return {"z": encoded.z, "tokens": encoded.tokens,
            "c0": cumulative[:, 0], "c01": cumulative[:, 1], "c012": cumulative[:, 2]}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--in", dest="source", required=True, type=Path)
    parser.add_argument("--out", dest="target", required=True, type=Path)
    arguments = parser.parse_args(argv)

    tokenizer = model.Tokenizer()
    source = np.load(arguments.source, allow_pickle=False)
    output, refused = {}, 0
    for key in source.files:
        try:
            for name, value in represent(tokenizer, source[key]).items():
                output[f"{key}__{name}"] = value
        except model.ModelError as error:
            output[f"{key}__error"] = np.array(str(error))
            refused += 1
    output["__codebook0"] = tokenizer.codebooks[0]
    output["__meta__"] = np.array(json.dumps({
        "model": tokenizer.describe(),
        "frames_per_structure": 1,
        "structures": len(source.files), "refused": refused,
        "input_sha256": hashlib.sha256(Path(arguments.source).read_bytes()).hexdigest(),
    }, sort_keys=True))
    arguments.target.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(arguments.target, **output)
    print(f"{len(source.files) - refused} structures encoded, {refused} refused -> {arguments.target}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
