# Extra X-ray same-state controls: how they were picked and checked

Scope: same-state X-ray control pairs taken from rigid, well-populated monomeric proteins outside the mover
families (AdK, MBP, LAO, lactoferrin, hexokinase, periplasmic binding proteins, T4 lysozyme, PGK, citrate
synthase, SERCA). Result: 22 candidate rows in `xray_controls_candidates.csv`, from 22 different 30%-identity
clusters. Chain lengths run from 124 to 1033 residues (RNase A 124, BRD4-BD1 127, HEWL 129, myoglobin 153,
MMP-12 159, CypA 165, xylanase 185, thaumatin 207, trypsin 223, CA II 260, TEM-1 263, proteinase K 279,
CPA 307, thermolysin 316, aldose reductase 316, endothiapepsin 330, P450cam 414, cholesterol oxidase 504-510,
HSA 585, POP 710, PepN 870-891, GMII 1033). The folds covered are all-alpha (Mb, BRD4, P450cam, HSA),
all-beta (thaumatin, xylanase, trypsin, CypA, endothiapepsin, CA II) and alpha/beta or alpha+beta (the rest).
One row per cluster. There are four extra rows over the target of 18, so that some can be dropped after the
geometric check.

## How it was done (scripts in `scripts_controls/`)
1. `screen.py KEY UNIPROT max_res max_n min_res` sends an RCSB search (search.rcsb.org v2) for entries with:
   the UniProt accession as an exact match, method X-RAY DIFFRACTION, `rcsb_entry_info.polymer_entity_count == 1`
   (so no peptide or DNA partners), and resolution between 1.2 and 2.3 Å (2.5 Å for PepN, 2.6 for chitinase,
   2.8 for HSA and neprilysin). Results are sorted by resolution, and the first 140 are fetched in one batch
   through the RCSB GraphQL endpoint (data.rcsb.org/graphql). It then filters for: one model, assembly 1 with
   exactly 1 polymer instance, the UniProt accession as the only one listed, chain choice (fewest
   `UNOBSERVED_RESIDUE_XYZ`), the 30% cluster (`rcsb_polymer_entity_group_membership`, cutoff 30), and the
   nonpolymer components. Entries are grouped by their "significant" nonpolymer set, which excludes a list of
   crystallisation additives, buffers and ions (`ADDITIVES`) and metals (`METALS`, recorded separately). Within
   each group it scores pairs, rewarding a different space group, no shared author names and a different
   citation, and penalising resolution gap, unobserved residues and mutations. Pairs need identity ≥ 0.98,
   coverage ≥ 0.90 and ≥ 100 aligned residues. Identity comes from `align.py`: Needleman–Wunsch with free end
   gaps on `pdbx_seq_one_letter_code_can`.
2. `show.py`, `inspect_key.py` and `ids.py` print the candidates, with RCSB titles truncated, for picking by
   hand. Titles were read only to judge ligand state, mutant or apo status, and temperature or damage series.
   Radiation-damage series, temperature series, room-temperature/XFEL datasets and mutant panels were avoided
   where an alternative existed.
3. `verify.py pairs.json` re-checks every chosen pair through the REST API, independently of the GraphQL
   screen. It checks: `entry/<id>` (method, resolution ≤ 3.0, 1 model, 1 polymer entity, space group, authors,
   branched-entity count), `assembly/<id>/1` (polymer_entity_instance_count == 1), `polymer_entity/<id>/1`
   (author chain present, UniProt, canonical sequence, 30% cluster), a HEAD request on
   files.rcsb.org/download/<id>.pdb (must be 200), a resolution gap ≤ 1.0 Å, identity ≥ 0.98, coverage ≥ 0.90,
   ≥ 100 aligned residues, and the same cluster for both entries. All 22 final pairs pass
   (`controls_work/verify_report_final.json`).
4. `build_csv.py` writes the candidates CSV from the verified pairs.

All network traffic was public PDB ids, UniProt accessions and search JSON. No coordinates were downloaded.

## What was NOT verified (please re-check)
- **Conformational sameness is inferred from metadata only.** "Same state" here means the same significant
  ligand set plus titles that say apo, native or substrate-free, with no known open/closed literature pair. I
  computed no RMSD. Your geometric check is the real test.
- **Branched (oligosaccharide) entities.** The GraphQL screen did not list them, and this hid sugar complexes
  (galectin-3 is the case that exposed it). `verify.py` now flags any entry with branched entities. None of the
  22 final pairs has one, but glycans or sugars modelled as nonpolymer NAG would be counted as ligands and
  would show in `label_x`.
- **Additives ignored for the ligand state** include SO4, PO4, GOL, EDO, PEGs, MPD, acetate, DMSO, Tris,
  citrate, IPA/methanol, halides and alkali ions, plus thioglycerol (SGL/SGM in 1QFM). Some of these sit in
  active sites: DMSO in the BRD4 Kac pocket (4IOR), acetate/DMSO in the thermolysin active site (4D91), Tris
  and K+ in 1DZ4.
- **Heme chemistry in myoglobin.** 1MBD is deoxy-Mb. The ligation state of 1U7S is not stated in the
  metadata. 2MBW (met-Mb, D122N) vs 1U7S is a verified alternative.
- **Weaker independence.** These rows come from the same lab and/or the same crystal form: CPA (1M4L/1YME,
  Shoham lab), cholesterol oxidase (1B4V/4XWR, Vrielink lab, same P21 cell), POP (1H2W/1QFM, Fülöp lab),
  GMII (6RPC/6RRH, same paper but different crystal forms), MMP-12 (3 shared author names, C2 for both).
  These are the first candidates to drop. Same crystal form but different labs: BRD4, CypA, TEM-1,
  proteinase K, aldose reductase (different cell), endothiapepsin, PepN, CA II (3MWO is a doubled cell).
- **Resolution gaps over 0.4 Å:** MMP-12 (0.66), aldose reductase (0.44), cholesterol oxidase (0.40),
  GMII (0.38). Endothiapepsin 4Y5L is 0.99 Å, below the preferred 1.0–2.2 Å window; HEWL, RNase A and CPA
  1M4L are at 1.25–1.33 Å.
- **Documented sequence differences** (all ≥ 0.992 identity): Mb alt D122N; xylanase N35E (3VZK); CA II
  residue 1 (X in 2CBA); TEM-1 I59V/V159A (deposited-sequence conflicts); proteinase K S207D; aldose
  reductase L4I; P450cam E276Q; GMII alt K877E. Construct-length differences: ChOx 504/510, PepN 870/891,
  BRD4 and others equal.
- **Cluster ids** (e.g. `20_30`) come from RCSB's weekly sequence clustering and can be renumbered between
  releases. Compare them within one snapshot (22 Dec 2026). The `rcsb_cluster_membership` field is no longer
  populated; I used `rcsb_polymer_entity_group_membership` (aggregation_method sequence_identity, cutoff 30).
- **Overlap with the mover agent's controls:** HEWL is in the same 30% cluster as human lysozyme but not
  T4 lysozyme. I did not see the other agent's cluster list, so cross-check `cluster30` against the mover
  families before merging.
- **Shared working directory:** another process uses `curation/cache/` and `curation/scripts/`. My own cache
  and logs are in `curation/controls_work/`, and my first cache in `curation/cache/` was overwritten by the
  other process. Nothing of theirs was touched.
