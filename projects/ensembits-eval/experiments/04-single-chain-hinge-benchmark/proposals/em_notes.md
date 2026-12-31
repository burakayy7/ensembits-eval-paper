# Cryo-EM subgroup: curation notes (22 Dec 2026)

## What was checked, and how
All metadata came from public RCSB endpoints (stdlib `urllib`, responses cached in
`curation/cache_em/`). Only PDB ids, UniProt accessions and search terms were sent.

- **Finding entries.** I searched `https://search.rcsb.org/rcsbsearch/v2/query` for each UniProt accession
  (`rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession`), with
  `exptl.method = ELECTRON MICROSCOPY` and `rcsb_entry_info.resolution_combined <= 4.0`
  (`scripts_em/survey.py`, outputs in `curation/survey_em/<ACC>.txt`). I found the accessions by resolving seed
  ids I remembered (`scripts_em/seeds.py`). GPCRs and soluble movers came from `full_text` searches
  ("inactive state" receptor, "inactive" GPCR, angiotensin-converting enzyme).
- **Per entry** (`scripts_em/rcsb.py: summarize`):
  - `core/entry`: method, `em_experiment.aggregation_state` (PARTICLE for every kept entry), `resolution_combined`, citation.
  - `core/polymer_entity/<id>/<n>`: canonical sequence (`pdbx_seq_one_letter_code_can`), UniProt mapping, source
    organism, `pdbx_mutation`, auth chain ids, and the 30% cluster. The cluster comes from
    `rcsb_polymer_entity_group_membership` (similarity_cutoff 30, e.g. `2176_30`), because `rcsb_cluster_membership`
    is no longer in the REST payload.
  - `core/assembly/<id>/1`: copies of the target in assembly 1 (counted over `pdbx_struct_assembly_gen.asym_id_list`).
  - `core/nonpolymer_entity`: ligand comp ids.
  - `core/polymer_entity_instance`: modelled residue count (sequence length minus `UNOBSERVED_RESIDUE_XYZ`).
  - HEAD `https://files.rcsb.org/download/<ID>.pdb`. Every kept entry returned 200.
- **Pair rules** (`scripts_em/pair_check.py`, `scripts_em/final.py`; full results in `curation/pair_checks_em.json`):
  - method, resolution <= 4.0, PDB file present, exactly one target entity, one copy in assembly 1;
  - same organism set; identity >= 0.98, >= 90% of the shorter chain aligned, >= 100 aligned;
  - control resolution gap <= 1.0 A.
  - Identity uses a semi-global Needleman-Wunsch (free end gaps; match 2, mismatch -1, gap -2) on canonical
    sequences. Substitutions are listed as `<res in entry_1><index in entry_1 entity numbering><res in entry_2>`,
    so the numbers are entity positions, not UniProt positions (VMAT2 Y418S shows as Y400S).
  - I added the difflib matching-block identity too. It hides long grafts: NTSR1 came out 0.99 with difflib and
    0.95 with NW, so use the NW number.
- `scripts_em/write_csv.py` builds `em_candidates.csv` from the JSON plus my curated notes. It asserts that no
  kept row has a non-identity failure.

## Result
- **16 mover rows** and **14 control rows**, each in a distinct 30% cluster among the movers (checked: no duplicate
  mover clusters). Several controls share an entry with that protein's mover (7A69, 6MSM, 8SC1, 8EX4, 6W5S, 6LLE).
- **Same-paper controls.** Seven controls are two separate depositions, maps and models from one paper:
  Pdr5 7P04/7P05, SERCA2b 6LLE/6LN5, OCT1 8SC1/8SC6, PepT1 7PMX/7PN1, NTCP 8HRX/8HRY, Spns2 8EX4/8EX6 and NPC1 6W5S/6W5R.
  The rest are cross-paper: P-gp 6QEX/7A69, CFTR 6MSM/7SVD, MRP1 5UJA/9LGB, ATP13A2 7N72/8IEN, VMAT2 8T69/8JTA,
  GAT1 7Y7Z/7SK2 and FPN 6WBV/8DL7.
- **Possible shared starting model.** Pdr5 7P04/7P05, PepT1 7PMX/7PN1, NPC1 6W5S/6W5R and P-gp 7A6C/7A6E (that
  last one is only an alternative) have identical modelled-residue counts, so each pair may come from one starting
  model. They could understate the noise floor. Use the cross-paper controls for the floor.

## Unverified, or needs your geometric check
1. **Motion size is unverified for every mover.** No coordinates were read, so the >= 1.5 A Calpha RMSD is not
   confirmed for any pair.
   - Likely large: P-gp, CFTR, MRP1, Pdr5, ATP13A2, SERCA2b, Spf1, Cas9.
   - Borderline, may fail: SERT 7LIA/7LI8, NTCP 7PQG/7PQQ, ferroportin 6W4S/8BZY (outward-open vs occluded) and
     MOR 7UL4/6DDE.
2. **State labels come from entry titles and the brief's literature memory, not from the papers.** This is weakest for:
   - NPC1 6W5R (the nanodisc pH is not in the metadata);
   - VMAT2 8T69/8JTA facing (taken from the ligand);
   - MRP1 runner-up 9LGF;
   - P-gp runner-up 9CTG;
   - Spf1 6XMP ("apo", taken as E1).
3. **Membrane-protein confound.** Fifteen of the 16 movers and all 14 controls are membrane proteins in
   detergent or nanodiscs. The only soluble mover is SpCas9 7Z4L/7Z4J, which carries nucleic-acid partners. If the
   X-ray arm is mostly soluble, "X-ray vs cryo-EM" is confounded with "soluble vs membrane". I found no clean
   soluble single-chain open/closed cryo-EM pair <= 4 A: searches for puromycin-sensitive aminopeptidase and
   open/closed aminopeptidase returned nothing usable, and the ACE/ACE2 entries had no documented state pair.
4. **Unknown residues and unmodelled regions.**
   - MRP1 5UJ9/5UJA/6BHU deposit TMD0 (about 120-125 residues) as UNK. Drop UNK before scoring.
   - CFTR R domain/RI and the P-gp linker are unmodelled. Modelled counts are in the notes column.
   - CFTR's extra short chains (R in 5UAK, B in 6MSM and 7SVD) are CFTR fragments modelled as UNK peptides,
     not other proteins.
5. **State-inducing partners are flagged in `partners`.** MOR: Mb6 (inactive) and Gi (active). NTCP: Nb87 and
   Mb91 are conformation-selective. FPN: Sy3. Cas9: nucleic acids. Fabs on P-gp, SERT and FPN bind
   extracellular epitopes in both states.
6. **Length preference 150-1300.** CFTR (1480), MRP1 (1530), Pdr5 (1511), Cas9 (1368) and the NPC1 construct
   (1311) are over it. They are kept but flagged, so drop them if you want strict compliance.
7. **Cluster ids such as `2176_30`** are RCSB weekly-cluster group ids and can be renumbered between releases.
8. **Target chain is not the first chain** in 6W4S (chain F), 6DDE (R), 8IEN (P) and 7Z4L/7Z4J (B). In 7PQG and
   6WBV the chain is A, but another entity is listed first.
