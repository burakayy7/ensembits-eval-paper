# X-ray mover curation: notes

Scope: single-chain X-ray **movers** plus bonus same-state **controls**, proposed and checked against
public RCSB metadata only. I downloaded no coordinates. The only file request was a HEAD on each PDB-format file.
Run with `python3 -I scripts/verify.py`. JSON responses are cached in `cache/` and the run summary is in `verify_log.txt`.

## Result
* **36 mover rows** (36 distinct 30%-identity clusters, no duplicate cluster) and **19 control rows**. Every row
  passes automatic rules 1, 2, 3, 5 and 7.
* **33 rejected entries** in `xray_rejected.csv`: seeds that fail a rule, plus the automatic failures from verify.py
  (1OEN identity, 9FMM missing its PDB-format file).
* 5 movers are marked LOWER PRIORITY in their notes. Each repeats the fold or mechanism of another row:
  epsps (MurA fold), rml (second lipase lid), pepck_rat (second PEPCK), p450bm3 (second P450), fpgs (MurD fold).
  Without them there are 31 core families.
* PBP-fold cap: mbp, lao, livbp, ggbp and glua2 (the iGluR LBD has a PBP-like fold) make 5. Lactoferrin is a
  transferrin, and each of its lobes is PBP-type-II-like, so it is flagged in case you count it. Ribose-binding
  protein 1URP/2DRI passes every rule; I left it out only because of the cap.

## How each rule was checked (scripts/rcsb.py, scripts/verify.py)
Endpoints: `data.rcsb.org/rest/v1/core/{entry,assembly/<id>/1,polymer_entity,polymer_entity_instance,nonpolymer_entity,branched_entity}`,
`search.rcsb.org/rcsbsearch/v2/query` (UniProt accession exact match + `exptl.method`=X-RAY DIFFRACTION +
`rcsb_entry_info.resolution_combined`<=3.0, used to enumerate alternatives), and HEAD `files.rcsb.org/download/<ID>.pdb`.
1. `exptl` lists only X-RAY DIFFRACTION. `resolution_combined` is <= 3.0 and `deposited_model_count` == 1.
2. Assembly 1 `rcsb_assembly_info.polymer_entity_instance_count == 1` and it holds no nucleic acid. Several classic
   seeds fail here even though their asymmetric unit is fine. 4AKE, 1GGG, 1TUI, 1IWO, 2AGV, 1QX5 and 1MRP have
   dimeric or trimeric author assemblies. 1R42/1R4L have extra peptide entities.
3. Both entries list the same UniProt id on the protein entity. The canonical sequences
   (`pdbx_seq_one_letter_code_can`) are compared with a semi-global alignment (free end gaps; match +2,
   mismatch -1, gap -2). The script reports identity over aligned columns, coverage of the shorter chain, the
   aligned count and every mismatch (in each row's notes, `AUTO:` part).
5. Every proposed entry returns HEAD 200. 9FMM returns 404 (mmCIF only), so the ACE2 pair was dropped.
6. The 30% cluster comes from `rcsb_polymer_entity_group_membership` (sequence_identity, similarity_cutoff 30).
   The old `rcsb_cluster_membership` field is empty now. No two mover families share a cluster.
   Caveat: cluster ids are assigned per entity, and RCSB puts some near-identical calmodulin entities into
   different 30% clusters (893_30 vs 368_30). Cluster ids are a weak family key, so check folds by eye too
   (the LOWER PRIORITY flags above).
7. The chain picked is the copy of the matched entity with the fewest residues in `UNOBSERVED_RESIDUE_XYZ`
   features of `polymer_entity_instance`. Ties go to the copy that is in assembly 1, then alphabetical.
   The notes give per-copy counts. 3MDJ has about 100 unobserved residues in every copy.

Rule 4 (a documented state difference) is **not machine-checked**. Labels come from entry titles, primary-citation
titles (RCSB `rcsb_primary_citation`, copied into the `source` column) and ligand content. The
"context (curator, from memory)" text in `notes` is my own recollection. I corrected it against the RCSB
citations where they disagreed, but treat it as unverified.

## Items to double-check geometrically (unverified states / motion size)
* **adk 4X8H**: the open state of apo P177A is from my memory of Kovermann 2015. The WT open 4AKE cannot be used
  (rule 2). Runner-up is 6S36 (R119K apo) / 1AKE; 6S36's state is also unverified.
* **pepck_ec 6V2N**: apo K254S-mutant entry, assumed open because it has no nucleotide. The classic 1OEN fails
  identity: 15 Ala/Gly in its deposited sequence, 97.2%. 6V2N matches the closed entries at 98.5%, with the same
  8 positions differing from all of them.
* **dpp3 5EGY**: closed, but it is an engineered variant with 6 substitutions (E451A plus cysteine changes).
* **eftu**: both entries have GDPNP. 2BVN also carries the antibiotic enacyloxin. 6EZE is explicitly the
  open conformation in its paper title.
* **src, bgt, arf6**: the size of the motion is not documented in what I checked.
* **Probably near or below 2 A global Calpha RMSD** (still useful for the small bin, or to drop): pmm_pgm, dapf,
  rhodopsin, p450cam, p450bm3, crl, rml (lid only), arf6.
* **pai1** is a serpin latency transition (a topological strand insertion), not a hinge. It is kept as its own
  mechanics class.
* **hsa**: chosen by the worse-of-two resolution rule (3JRY/8RCP). The classic pair is 1AO6/1BJ5.
* Non-standard polymer residues are HETATM in PDB format, so ATOM-only parsing drops them. Expect a
  missing-residue mismatch here: 1EJC/3LTH/4EII IAS, 1K35 MSE+SEP, 1P5D SEP, 2UAG/3UAG/1JBW KCX, 2SRC PTR,
  1U19/2ZBG ACE (an N-terminal cap, harmless).
* Ligand-bound sugars in MBP and GGBP-type entries are *branched* entities in mmCIF. They are still HETATM in the
  PDB file, and the ligand lists label them `br:`.

## Controls
These 19 are proposed under rules 1-3, 5 and 7. Both entries hold the same ligand set (ions and buffers
ignored), and their resolutions are within 1.0 A of each other. Weak controls, as noted in their rows:
mura (same lab, one entry is a mutant), murd (same deposition series), dapf (same crystal form; 1GQZ may be new
data on the 1BWZ form), lao, lactoferrin and pepck_ec (same space group, possibly the same crystal form). There
is no clean control for livbp, eef2, usha, erap1, dpp3, crl, rml, pmm_pgm, bgt, eftu, src, arf6 or fluc.
Note: another agent's files (`xray_controls_*`, `em_*`) are in this folder. I did not read or change them.

## Summary table (from xray_candidates.csv)
| role | family | pair (chains) | res | cluster30 | motion |
|---|---|---|---|---|---|
| mover | adk | 4X8H:A / 4X8L:A | 2.5 / 1.7 | 407_30 | hinge; LID+NMP-binding domain closure (large) |
| mover | mbp | 1OMP:A / 1ANF:A | 1.8 / 1.67 | 1059_30 | hinge-twist closure (PBP type II) |
| mover | lao | 2LAO:A / 1LST:A | 1.9 / 1.8 | 1431_30 | hinge closure (PBP type II) |
| mover | livbp | 1Z15:A / 1Z16:A | 1.7 / 1.72 | 4912_30 | hinge closure (PBP type I), large rotation |
| mover | ggbp | 2FW0:A / 2FVY:A | 1.55 / 0.92 | 8733_30 | hinge closure (PBP type I) |
| mover | glua2 | 1FTO:A / 1FTJ:B | 2.0 / 1.9 | 207_30 | clamshell closure (PBP-like iGluR LBD) |
| mover | lactoferrin | 1CB6:A / 1LFG:A | 2.0 / 2.2 | 664_30 | lobe/domain closure (N-lobe ~50 deg rotation) |
| mover | pgk | 2XE6:A / 2WZB:A | 1.74 / 1.47 | 1635_30 | hinge-bending domain closure |
| mover | serca | 1SU4:A / 3N5K:A | 2.4 / 2.2 | 1002_30 | multi-domain rearrangement (A-domain rotation, N/P closure,  |
| mover | argk | 3M10:A / 1M15:A | 1.727 / 1.2 | 2548_30 | domain closure + loop folding (guanidino kinase) |
| mover | hsa | 3JRY:A / 8RCP:A | 2.3 / 1.9 | 590_30 | inter-domain rotation (domains I and III vs II) on fatty-aci |
| mover | mura | 1EJC:A / 3LTH:A | 1.8 / 1.75 | 145_30 | domain closure (inside-out alpha/beta barrel) + loop 115 clo |
| mover | epsps | 1EPS:A / 1G6S:A | 3.0 / 1.5 | 496_30 | domain closure (inside-out alpha/beta barrel) |
| mover | myosin2 | 1FMV:A / 1VOM:A | 2.1 / 1.9 | 513_30 | converter/lever rotation (~60-70 deg) + switch II/relay; ver |
| mover | eef2 | 1N0V:C / 1N0U:A | 2.85 / 2.12 | 713_30 | large multi-domain rearrangement (domains III-V) |
| mover | usha | 1USH:A / 1HPU:A | 1.73 / 1.85 | 10434_30 | very large domain rotation (~96 deg) of C-terminal domain |
| mover | erap1 | 3MDJ:B / 2YD0:A | 2.95 / 2.7 | 1388_30 | domain IV swing (open vs closed), large |
| mover | dpp3 | 3FVY:A / 5EGY:A | 1.9 / 2.741 | 6469_30 | very large interlobe closure |
| mover | pai1 | 3Q02:B / 1LJ5:A | 2.3 / 1.8 | 4259_30 | serpin latency transition: RCL inserts as strand s4A (topolo |
| mover | crl | 1CRL:A / 1TRH:A | 2.06 / 2.1 | 7677_30 | lid (flap) opening |
| mover | rml | 3TGL:A / 4TGL:A | 1.9 / 2.6 | 24719_30 | lid opening (alpha-helical lid ~ residues 82-96) |
| mover | pmm_pgm | 1K35:A / 1P5D:X | 2.2 / 1.6 | 3419_30 | small domain-4 rotation on ligand binding |
| mover | dapf | 1GQZ:A / 2GKE:A | 1.75 / 1.35 | 791_30 | domain closure (two alpha/beta domains) |
| mover | pepck_ec | 6V2N:A / 1AYL:A | 1.65 / 1.8 | 622_30 | domain closure (~20 deg) on nucleotide/substrate binding |
| mover | pepck_rat | 2QEW:A / 3DT4:C | 1.8 / 1.45 | 1026_30 | omega-loop lid closure + domain closure |
| mover | bgt | 1JEJ:A / 1J39:A | 2.5 / 1.87 | 10698_30 | GT-B interdomain closure (induced fit) |
| mover | rhodopsin | 1U19:A / 5TE3:A | 2.2 / 2.7 | 516_30 | TM5/TM6 outward tilt (small global RMSD expected) |
| mover | p450cam | 3L61:A / 3L63:A | 1.5 / 1.5 | 1413_30 | F/G helix-loop opening |
| mover | p450bm3 | 2HPD:A / 1JPZ:B | 2.0 / 1.65 | 796_30 | F/G helix closure |
| mover | tgak | 1LIO:A / 1LII:A | 2.5 / 1.73 | 4414_30 | lid-domain hinge closure (~30 deg) |
| mover | murd | 1EEH:A / 2UAG:A | 1.9 / 1.7 | 1175_30 | C-terminal domain rotation (Mur ligase closure) |
| mover | fpgs | 1FGS:A / 1JBW:A | 2.4 / 1.85 | 8512_30 | domain closure (Mur-ligase-like fold) |
| mover | eftu | 6EZE:A / 2BVN:A | 2.47 / 2.3 | 31_30 | very large domain-1 rotation (~90 deg) relative to domains 2 |
| mover | src | 2SRC:A / 1Y57:A | 1.5 / 1.91 | 485_30 | kinase activation: alphaC/activation loop + SH2/SH3 repositi |
| mover | arf6 | 1E0S:A / 2J5X:A | 2.28 / 2.8 | 2942_30 | switch I/II + interswitch beta-hairpin register shift (toggl |
| mover | fluc | 1LCI:A / 4G36:B | 2.0 / 2.624 | 311_30 | C-terminal domain rotation (ANL domain alternation) |
| control | adk | 1AKE:A / 3HPQ:A | 2.0 / 2.0 | 407_30 | same-state control |
| control | mbp | 1ANF:A / 7MQ7:A | 1.67 / 1.95 | 1059_30 | same-state control |
| control | lao | 1LAF:E / 6MLE:E | 2.06 / 1.858 | 1431_30 | same-state control |
| control | ggbp | 2FVY:A / 2HPH:A | 0.92 / 1.33 | 8733_30 | same-state control |
| control | glua2 | 1FTJ:B / 2I3V:A | 1.9 / 2.4 | 207_30 | same-state control |
| control | lactoferrin | 1LFG:A / 1SQY:A | 2.2 / 2.5 | 664_30 | same-state control |
| control | pgk | 2XE6:A / 3C39:A | 1.74 / 1.85 | 1635_30 | same-state control |
| control | serca | 3N5K:A / 2ZBG:A | 2.2 / 2.55 | 1002_30 | same-state control |
| control | argk | 1M15:A / 5J99:A | 1.2 / 1.7 | 2548_30 | same-state control |
| control | hsa | 1AO6:A / 1E78:A | 2.5 / 2.6 | 590_30 | same-state control |
| control | mura | 1EJC:A / 4EII:A | 1.8 / 1.95 | 145_30 | same-state control |
| control | myosin2 | 1FMV:A / 6Z7T:B | 2.1 / 1.88 | 513_30 | same-state control |
| control | pai1 | 1LJ5:A / 1DVN:A | 1.8 / 2.1 | 4259_30 | same-state control |
| control | dapf | 1GQZ:A / 1BWZ:A | 1.75 / 2.72 | 791_30 | same-state control |
| control | pepck_ec | 1AQ2:A / 1OS1:A | 1.9 / 1.8 | 622_30 | same-state control |
| control | rhodopsin | 1U19:A / 3C9L:A | 2.2 / 2.646 | 516_30 | same-state control |
| control | p450cam | 3L63:A / 2CPP:A | 1.5 / 1.63 | 1413_30 | same-state control |
| control | tgak | 1LIK:A / 1DGM:A | 2.55 / 1.8 | 4414_30 | same-state control |
| control | murd | 2UAG:A / 3UAG:A | 1.7 / 1.77 | 1175_30 | same-state control |
