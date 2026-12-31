"""Describe the two StructTokenBench sensitivity CSVs, exactly as the
authors' ConformationalSwitchDataset.process_data_from_scratch reads them
(vendor/aminoaseed/src/src/dataset/conformational_switch.py lines 65-83).

Usage: python -I describe_csv.py <csv_dir>
"""

import hashlib
import os
import sys

import pandas as pd

pd.set_option("display.width", 200)


def describe(path):
    raw = open(path, "rb").read()
    print("=" * 78)
    print(f"FILE {os.path.basename(path)}")
    print(f"  bytes      : {len(raw)}")
    print(f"  sha256     : {hashlib.sha256(raw).hexdigest()}")
    head = raw[:400].decode("utf-8", "replace").splitlines()
    print(f"  header line: {head[0]!r}")
    print(f"  first row  : {head[1][:200]!r}")

    df = pd.read_csv(path)
    print(f"  shape      : {df.shape}")
    print(f"  columns    : {df.columns.values.tolist()}")
    print(f"  last column (renamed to 'other' by the authors): "
          f"{df.columns.values.tolist()[-1]!r}")
    print(f"  dtypes     : {dict(df.dtypes.astype(str))}")
    print(f"  nulls      : {dict(df.isna().sum())}")

    # Rename as the authors do (line 70)
    df.columns = df.columns.values.tolist()[:-1] + ["other"]

    # per-column characterisation
    for col in df.columns:
        s = df[col]
        if str(s.dtype) in ("object", "str") or s.dtype.kind in "OU":
            lens = s.astype(str).str.len()
            print(f"  - {col:10s} n_unique={s.nunique():4d} "
                  f"len min/med/max={lens.min()}/{int(lens.median())}/{lens.max()} "
                  f"example={str(s.iloc[0])[:60]!r}")
        else:
            print(f"  - {col:10s} n_unique={s.nunique():4d} "
                  f"min/med/max={s.min()}/{s.median()}/{s.max()}")

    # name / other format
    for col in ("name", "other"):
        bad = df[~df[col].astype(str).str.match(
            r"^[0-9a-zA-Z]{4}\.[A-Za-z0-9]+\.pdb$")]
        print(f"  {col}: rows not matching '<4-char id>.<chain>.pdb': {len(bad)}")
        if len(bad):
            print(bad[[col]].to_string())

    # duplicates
    print(f"  duplicate full rows            : {int(df.duplicated().sum())}")
    print(f"  duplicate 'name'               : {int(df['name'].duplicated().sum())}")
    print(f"  duplicate (name, other) pairs  : "
          f"{int(df.duplicated(subset=['name', 'other']).sum())}")
    dups = df[df.duplicated(subset=['name', 'other'], keep=False)]
    if len(dups):
        print(dups[['name', 'other']].to_string())
    # unordered duplicate pairs
    key = df.apply(lambda r: tuple(sorted((r['name'], r['other']))), axis=1)
    print(f"  duplicate unordered pairs      : {int(key.duplicated().sum())}")
    print(f"  self-pairs (name == other)     : {int((df['name'] == df['other']).sum())}")

    # seq / seqres / seqlen consistency
    if {"seq", "seqres", "seqlen"} <= set(df.columns):
        print(f"  seqlen == len(seq)             : "
              f"{int((df['seqlen'] == df['seq'].astype(str).str.len()).sum())}/{len(df)}")
        print(f"  seqlen == len(seqres)          : "
              f"{int((df['seqlen'] == df['seqres'].astype(str).str.len()).sum())}/{len(df)}")
        print(f"  seq == seqres                  : "
              f"{int((df['seq'] == df['seqres']).sum())}/{len(df)}")
        print(f"  len(seq) == len(seqres)        : "
              f"{int((df['seq'].astype(str).str.len() == df['seqres'].astype(str).str.len()).sum())}/{len(df)}")
        print(f"  seqlen > 600 (filter_length)   : {int((df['seqlen'] > 600).sum())}")
        print(f"  seqlen > 1024 (ProTokens patch): {int((df['seqlen'] > 1024).sum())}")
        alpha = set("ACDEFGHIKLMNPQRSTVWYXBZUO")
        for col in ("seq", "seqres"):
            chars = set("".join(df[col].astype(str)))
            print(f"  {col} alphabet              : "
                  f"{''.join(sorted(chars))}  (non-standard: {sorted(chars - alpha)})")

    # chains / entries
    ids = pd.concat([df['name'], df['other']]).astype(str)
    entries = ids.str.split(".").str[0]
    chains = ids.str.split(".").str[1]
    print(f"  distinct PDB entries referenced : {entries.nunique()}")
    print(f"  distinct (entry, chain)         : {ids.nunique()}")
    print(f"  chain id lengths                : {sorted(set(chains.str.len()))}")
    print(f"  chain ids                       : {sorted(set(chains))}")
    return df


def main():
    d = sys.argv[1]
    out = {}
    for fn in ("codnas.csv", "apo.csv"):
        out[fn] = describe(os.path.join(d, fn))
    # cross-file overlap
    a = set(out["codnas.csv"]["name"]) | set(out["codnas.csv"]["other"])
    b = set(out["apo.csv"]["name"]) | set(out["apo.csv"]["other"])
    print("=" * 78)
    print(f"chains in both files: {len(a & b)} -> {sorted(a & b)[:20]}")


if __name__ == "__main__":
    main()
