"""Read the authors' released, already-filtered splits
(`processed_structured_tm_score_{fold_switching,apo_holo}_test`) with a
RESTRICTED unpickler.

These files are a torch.save() archive whose data.pkl references only numpy
array reconstruction plus the authors' own `protein_chain.WrappedProteinChain`
(verified with scan_pickle_globals.py -- no os/subprocess/eval gadgets, and no
torch storages at all). We refuse every other global and substitute a local
stub for WrappedProteinChain, so nothing of theirs is imported or executed.

They are the authors' own answer to "which pairs survived my filtering", and
they also carry the tm_score / negrmsd_score the authors computed.

Usage: python -I read_processed.py <file> [<file> ...]
"""

import io
import json
import os
import pickle
import sys
import zipfile

import numpy as np


class StubProteinChain:
    """Stand-in for protein_chain.WrappedProteinChain; holds state only."""

    def __setstate__(self, state):
        if isinstance(state, dict):
            self.__dict__.update(state)
        else:
            self.__dict__["_state"] = state


ALLOWED = {
    ("numpy.core.multiarray", "_reconstruct"),
    ("numpy.core.multiarray", "scalar"),
    ("numpy", "ndarray"),
    ("numpy", "dtype"),
    ("_codecs", "encode"),
    ("protein_chain", "WrappedProteinChain"),
}


class RestrictedUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        if (module, name) not in ALLOWED:
            raise pickle.UnpicklingError(f"refused global {module}.{name}")
        if (module, name) == ("protein_chain", "WrappedProteinChain"):
            return StubProteinChain
        if module == "_codecs":
            import _codecs
            return _codecs.encode
        if module == "numpy":
            return getattr(np, name)
        import numpy.core.multiarray as m
        return getattr(m, name)


def load(path):
    with zipfile.ZipFile(path) as z:
        member = [n for n in z.namelist() if n.endswith("data.pkl")][0]
        blob = z.read(member)
    return RestrictedUnpickler(io.BytesIO(blob)).load()


def summarise(path):
    data = load(path)
    print("=" * 74)
    print(os.path.basename(path))
    print(f"  entries kept by the authors: {len(data)}")
    print(f"  keys per entry: {sorted(data[0].keys())}")
    rows = []
    for i, d in enumerate(data):
        c1, c2 = d["prot1_pdb_chain"], d["prot2_pdb_chain"]
        rows.append({
            "order_in_file": i,
            "prot1": f"{d['prot1_pdb_id']}.{d['prot1_chain_id']}",
            "prot2": f"{d['prot2_pdb_id']}.{d['prot2_chain_id']}",
            "prot1_residues": len(c1.residue_index),
            "prot2_residues": len(c2.residue_index),
            "prot1_seqlen": len(c1.sequence),
            "prot2_seqlen": len(c2.sequence),
            "csv_seqlen": int(d["seqlen"]),
            "tm_score": float(d["tm_score"]) if "tm_score" in d else None,
            "negrmsd_score": (float(d["negrmsd_score"])
                              if "negrmsd_score" in d else None),
            "residue_range1": d["prot1_residue_range"],
        })
    n1 = [r["prot1_residues"] for r in rows]
    n2 = [r["prot2_residues"] for r in rows]
    print(f"  prot1 residues min/max: {min(n1)}/{max(n1)}")
    print(f"  prot2 residues min/max: {min(n2)}/{max(n2)}")
    print(f"  any chain > 600 residues: "
          f"{sum(1 for r in rows if max(r['prot1_residues'], r['prot2_residues']) > 600)}")
    tms = [r["tm_score"] for r in rows if r["tm_score"] is not None]
    if tms:
        print(f"  tm_score min/mean/max: {min(tms):.4f}/"
              f"{sum(tms)/len(tms):.4f}/{max(tms):.4f}")
    return rows


if __name__ == "__main__":
    out = {}
    for p in sys.argv[1:]:
        out[os.path.basename(p)] = summarise(p)
    dest = os.path.join(os.path.dirname(os.path.abspath(sys.argv[1])),
                        "authors_kept_pairs.json")
    with open(dest, "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", dest)
