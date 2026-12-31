"""Replicate StructTokenBench's structure loading + filtering for the two
sensitivity splits, and report per-pair what happened.

Nothing of the authors' package is imported (it needs lightning/deepspeed).
Each part below mirrors specific lines of the vendored repo at commit
2681b240f6a1060291be654c743649d8bfa3985e
(projects/ensembits-eval/vendor/aminoaseed/src):

  build_pairs()       <- src/dataset/conformational_switch.py:65-83
                         (process_data_from_scratch, incl. the
                          `df.columns = ... + ["other"]` rename on line 70)
  from_cif()          <- src/protein_chain.py:48-148
                         (WrappedProteinChain.from_cif)
  get_pdb_chain()     <- src/dataset/base.py:218-226
                         (bare `except:` -> None -> pair dropped)
  filter_pairs()      <- src/dataset/conformational_switch.py:98-125
                         (the i == 2 special case on lines 104-106, then the
                          `prot1_pdb_id is None` sweep on lines 117-125)
                      <- src/dataset/conformational_switch.py:147-169
                         (sanity_check; filter_length from
                          src/script/config/data/conformational_switch.yaml:6)
                      <- src/dataset/base.py:115-132
                         (patch_due_to_protokens, len_limit 1024)
  _get_selected_indices for residue_range == [""] is np.arange(len(residue_index))
                      <- src/dataset/base.py:306-313

One deliberate deviation: protein_chain.py line 116 recomputes
`chain = atom_array[atom_array.chain_id == chain_id]` inside the per-residue
loop and only asserts on it; it is hoisted out here. It cannot change results.

Usage: python -I load_check.py <csv_dir> <mmcif_dir> <out_json>
"""

import json
import os
import sys
import traceback

import numpy as np
import pandas as pd

import biotite.structure as bs
from biotite.structure.io.pdbx import CIFFile, convert
from Bio.Data import PDBData
from esm.utils import residue_constants as RC

FILTER_LENGTH = 600      # config/data/conformational_switch.yaml:6
PROTOKENS_LIMIT = 1024   # base.py:119

SPLITS = [
    # (split name used by the authors, csv file, FOLD_SWITCHING/APO_HOLO_FILE)
    ("fold_switching_test", "codnas.csv"),
    ("apo_holo_test", "apo.csv"),
]


# ---------------------------------------------------------------- loading ---

def from_cif(path, chain_id, pdb_id):
    """Mirror of WrappedProteinChain.from_cif (src/protein_chain.py:48-148)."""
    atom_array = convert.get_structure(CIFFile.read(path), model=1,
                                      extra_fields=["b_factor"])
    used_author_fields = True
    if not (atom_array.chain_id == chain_id).any():
        atom_array = convert.get_structure(CIFFile.read(path), model=1,
                                          extra_fields=["b_factor"],
                                          use_author_fields=False)
        used_author_fields = False

    atom_array = atom_array[
        bs.filter_amino_acids(atom_array)
        & ~atom_array.hetero
        & (atom_array.chain_id == chain_id)
    ]

    sequence = "".join(
        (r if len(r := PDBData.protein_letters_3to1.get(monomer[0].res_name, "X")) == 1
         else "X")
        for monomer in bs.residue_iter(atom_array)
    )
    num_res = len(sequence)

    atom_positions = np.full([num_res, RC.atom_type_num, 3], np.nan, dtype=np.float32)
    atom_mask = np.full([num_res, RC.atom_type_num], False, dtype=bool)
    residue_index = np.full([num_res], -1, dtype=np.int64)
    insertion_code = np.full([num_res], "", dtype="<U4")

    for i, res in enumerate(bs.residue_iter(atom_array)):
        residue_index[i] = res[0].res_id
        insertion_code[i] = res[0].ins_code
        for atom in res:
            atom_name = atom.atom_name
            if atom_name == "SE" and atom.res_name == "MSE":
                atom_name = "SD"
            if atom_name in RC.atom_order:
                atom_positions[i, RC.atom_order[atom_name]] = atom.coord
                atom_mask[i, RC.atom_order[atom_name]] = True

    assert all(sequence), "Some residue name was not specified correctly"

    return {
        "id": pdb_id, "sequence": sequence, "chain_id": chain_id,
        "residue_index": residue_index, "insertion_code": insertion_code,
        "atom37_positions": atom_positions, "atom37_mask": atom_mask,
        "used_author_fields": used_author_fields,
    }


def get_pdb_chain(mmcif_dir, pdb_id, chain_id):
    """Mirror of BaseDataset.get_pdb_chain (src/dataset/base.py:218-226):
    any exception at all means the chain is unavailable and the pair dies."""
    try:
        return from_cif(os.path.join(mmcif_dir, f"{pdb_id}.cif"), chain_id, pdb_id), None
    except Exception:
        return None, traceback.format_exc(limit=3).strip().splitlines()[-1]


# ------------------------------------------------------------------ pairs ---

def build_pairs(csv_dir, csv_file):
    """Mirror of process_data_from_scratch (conformational_switch.py:65-83)."""
    df = pd.read_csv(os.path.join(csv_dir, csv_file))
    original_last_column = df.columns.values.tolist()[-1]
    df.columns = df.columns.values.tolist()[:-1] + ["other"]   # line 70
    rows = []
    for i in range(len(df)):
        rows.append({
            "prot1_pdb_id": df.iloc[i]["name"].split(".")[0],
            "prot1_chain_id": df.iloc[i]["name"].split(".")[1],
            "prot2_pdb_id": df.iloc[i]["other"].split(".")[0],
            "prot2_chain_id": df.iloc[i]["other"].split(".")[1],
            "seqlen": int(df.iloc[i]["seqlen"]),
            "prot1_seq": df.iloc[i]["seq"],       # line 80
            "prot2_seq": df.iloc[i]["seqres"],    # line 81  (see DATA_NOTES)
        })
    return rows, original_last_column


def backbone_stats(chain):
    m = chain["atom37_mask"]
    p = chain["atom37_positions"]
    n_ca_c = m[:, [RC.atom_order["N"], RC.atom_order["CA"], RC.atom_order["C"]]]
    complete = int(n_ca_c.all(axis=1).sum()) if len(m) else 0
    ca_present = int(m[:, RC.atom_order["CA"]].sum()) if len(m) else 0
    finite_bb = (int(np.isfinite(p[:, [0, 1, 2], :]).all(axis=(1, 2)).sum())
                 if len(p) else 0)
    return complete, ca_present, finite_bb


def run_split(split, csv_file, csv_dir, mmcif_dir):
    rows, original_last_column = build_pairs(csv_dir, csv_file)
    print(f"\n### {split}  ({csv_file}, last column {original_last_column!r})")
    print(f"stage 0  rows in csv                     : {len(rows)}")

    out = []
    n_load_fail = 0
    for i, r in enumerate(rows):
        rec = {"index": i, "kept_by_authors_code": True, "reason_if_dropped": None}
        chains = {}
        for idx in (1, 2):
            pid, cid = r[f"prot{idx}_pdb_id"], r[f"prot{idx}_chain_id"]
            ch, err = get_pdb_chain(mmcif_dir, pid, cid)
            chains[idx] = ch
            if ch is None:
                rec[f"chain{idx}"] = {"pdb_id": pid, "chain_id": cid,
                                      "residues": None,
                                      "residues_complete_backbone": None,
                                      "load_error": err}
            else:
                comp, ca, finite = backbone_stats(ch)
                rec[f"chain{idx}"] = {
                    "pdb_id": pid, "chain_id": cid,
                    "residues": len(ch["residue_index"]),
                    "residues_complete_backbone": comp,
                    "residues_with_ca": ca,
                    "residues_finite_ncac": finite,
                    "sequence_length": len(ch["sequence"]),
                    "used_author_fields": ch["used_author_fields"],
                    "passes_filter_length_600": len(ch["residue_index"]) <= FILTER_LENGTH,
                    "load_error": None,
                }
        rec["csv_seqlen"] = r["seqlen"]
        # sequence agreement with the CSV. `seq` and `seqres` are BOTH columns of
        # the `name` (prot1) protein; the code nonetheless assigns seqres to prot2.
        if chains[1] is not None:
            rec["chain1"]["matches_csv_seq"] = chains[1]["sequence"] == r["prot1_seq"]
            rec["chain1"]["matches_csv_seqres"] = chains[1]["sequence"] == r["prot2_seq"]
        if chains[2] is not None:
            rec["chain2"]["matches_csv_seq"] = chains[2]["sequence"] == r["prot1_seq"]
            rec["chain2"]["matches_csv_seqres"] = chains[2]["sequence"] == r["prot2_seq"]

        # ---- the authors' own filtering, in their order ----
        if chains[1] is None or chains[2] is None:
            n_load_fail += 1
            rec["kept_by_authors_code"] = False
            which = "prot1" if chains[1] is None else "prot2"
            rec["reason_if_dropped"] = (
                f"get_pdb_chain returned None for {which} "
                f"(base.py:218-226) -> NONE_RETURN_LOAD_STRUCTURE "
                f"(conformational_switch.py:137-139)")
        if split == "fold_switching_test" and i == 2:
            # conformational_switch.py:104-106, "tm_align too slow, not sure why"
            rec["kept_by_authors_code"] = False
            rec["reason_if_dropped"] = (
                "hard-coded special case: split == 'fold_switching_test' and "
                "i == 2 (conformational_switch.py:104-106)")
        if rec["kept_by_authors_code"]:
            for idx in (1, 2):
                n = rec[f"chain{idx}"]["residues"]
                if n == 0:
                    rec["kept_by_authors_code"] = False
                    rec["reason_if_dropped"] = (
                        f"sanity_check: prot{idx} has 0 selected residues "
                        f"(conformational_switch.py:161-162)")
                elif n > FILTER_LENGTH:
                    rec["kept_by_authors_code"] = False
                    rec["reason_if_dropped"] = (
                        f"sanity_check: prot{idx} has {n} residues > "
                        f"filter_length {FILTER_LENGTH} "
                        f"(conformational_switch.py:163-165)")
        if rec["kept_by_authors_code"]:
            for idx in (1, 2):
                L = rec[f"chain{idx}"]["sequence_length"]
                if L > PROTOKENS_LIMIT:
                    rec["kept_by_authors_code"] = False
                    rec["reason_if_dropped"] = (
                        f"patch_due_to_protokens: prot{idx} sequence {L} > "
                        f"{PROTOKENS_LIMIT} (base.py:115-132)")
        out.append(rec)
        if (i + 1) % 20 == 0:
            print(f"  loaded {i + 1}/{len(rows)}", flush=True)

    # stage counts
    after_load = [r for r in out if not (
        r["chain1"]["residues"] is None or r["chain2"]["residues"] is None)]
    after_special = [r for r in after_load
                     if not (split == "fold_switching_test" and r["index"] == 2)]
    if split == "fold_switching_test":
        special_in_load_fail = any(r["index"] == 2 for r in out
                                   if r["chain1"]["residues"] is None
                                   or r["chain2"]["residues"] is None)
    else:
        special_in_load_fail = False
    after_sanity = [r for r in after_special
                    if 0 < r["chain1"]["residues"] <= FILTER_LENGTH
                    and 0 < r["chain2"]["residues"] <= FILTER_LENGTH]
    kept = [r for r in out if r["kept_by_authors_code"]]
    print(f"stage 1  both chains loaded              : {len(after_load)} "
          f"({n_load_fail} pair(s) lost)")
    print(f"stage 2  after i==2 special case         : {len(after_special)}"
          f"{'  (index 2 had already failed to load)' if special_in_load_fail else ''}")
    print(f"stage 3  after sanity_check (<= 600 res) : {len(after_sanity)}")
    print(f"stage 4  after patch_due_to_protokens    : {len(kept)}")
    return {"split": split, "csv_file": csv_file,
            "csv_last_column": original_last_column,
            "rows_in_csv": len(rows),
            "stage_counts": {
                "0_rows_in_csv": len(rows),
                "1_both_chains_loaded": len(after_load),
                "2_after_index2_special_case": len(after_special),
                "3_after_sanity_check_filter_length_600": len(after_sanity),
                "4_after_patch_due_to_protokens_1024": len(kept),
            },
            "pairs": out}


def main():
    csv_dir, mmcif_dir, out_json = sys.argv[1], sys.argv[2], sys.argv[3]
    result = {}
    for split, csv_file in SPLITS:
        result[split] = run_split(split, csv_file, csv_dir, mmcif_dir)
    with open(out_json, "w") as f:
        json.dump(result, f, indent=1)
    print("\nwrote", out_json)


if __name__ == "__main__":
    main()
