"""Check every proposed pair against the PDB's own records, and fetch what passes.

    python -I curate.py            # network: RCSB metadata and PDB files

Run as `python -I` from the project's own interpreter: what comes back from the
PDB is untrusted. Only public PDB ids go out. Each entry's file is saved in a
directory of its own, `data/04-single-chain-hinge/<ID>/`, and its metadata beside
it in `data/04-single-chain-hinge/meta/`.

`candidates.csv` holds *proposals*, with where each came from. This script does
not trust one of them: it re-reads the entry, the entity, assembly 1 and the file,
applies every rule of the README that needs no geometry (method, resolution,
monomer, same protein, chain choice, sequence identity and coverage), and writes
`data/04-single-chain-hinge/curated.json` with, for each proposal, what it found
and the rule that failed, if one did. Nothing is dropped here: `run.py geometry`
reads that file, applies the rules that need coordinates, and writes the manifest
with the excluded rows in it.

Chain rule: of the copies of the target entity in the file, the chain with the
most residues that have N, CA and C (ties: the first by chain id).
"""

from __future__ import annotations

import csv
import hashlib
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
sys.path.insert(0, str(PROJECT))

from ensembits_eval import backbone, hingebench   # noqa: E402

DATA = PROJECT / "data" / "04-single-chain-hinge"
META = DATA / "meta"
CANDIDATES = HERE / "candidates.csv"
API = "https://data.rcsb.org/rest/v1/core"
FILES = "https://files.rcsb.org/download"
AGENT = "simulations-benchmark-curation/1"            # a generic client name, no contact details

LIMITS = {"xray": {"method": "X-RAY DIFFRACTION", "resolution": 3.0},
          "em": {"method": "ELECTRON MICROSCOPY", "resolution": 4.0}}
CONTROL_RESOLUTION_GAP = 1.0                          # a flag, not a rule: "where the PDB offers a choice"


def get(url: str, retries: int = 3):
    """The body of a URL as bytes, or None for a 404. Other failures raise after retries."""
    for attempt in range(retries):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": AGENT})
            with urllib.request.urlopen(request, timeout=60) as response:
                return response.read()
        except urllib.error.HTTPError as error:
            if error.code == 404:
                return None
            if attempt == retries - 1:
                raise
        except (urllib.error.URLError, TimeoutError):
            if attempt == retries - 1:
                raise
        time.sleep(1.5 * (attempt + 1))


def fetch_json(url: str, cache: Path):
    if cache.is_file():
        return json.loads(cache.read_text())
    body = get(url)
    time.sleep(0.1)
    if body is None:
        return None
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_bytes(body)
    return json.loads(body)


def paper_of(citation: dict):
    """An identifier for the primary citation: its DOI, else its PubMed id, else its title,
    whichever the record has (the key names differ in case between records)."""
    lowered = {k.lower(): v for k, v in citation.items()}
    for key in ("pdbx_database_id_doi", "pdbx_database_id_pubmed", "title"):
        if lowered.get(key):
            return str(lowered[key]).strip().lower()
    return None


def entry_record(entry_id: str) -> dict:
    """What the PDB says about one entry, boiled down to what the rules read."""
    entry_id = entry_id.upper()
    raw = fetch_json(f"{API}/entry/{entry_id}", META / entry_id / "entry.json")
    if raw is None:
        return {"id": entry_id, "error": "the PDB has no such entry"}
    info = raw.get("rcsb_entry_info") or {}
    resolution = (info.get("resolution_combined") or [None])[0]
    if resolution is None and raw.get("em_3d_reconstruction"):
        resolution = raw["em_3d_reconstruction"][0].get("resolution")
    entities = []
    for entity_id in (raw.get("rcsb_entry_container_identifiers") or {}).get("polymer_entity_ids", []):
        entity = fetch_json(f"{API}/polymer_entity/{entry_id}/{entity_id}",
                            META / entry_id / f"entity_{entity_id}.json")
        if entity is None:
            continue
        ids = entity.get("rcsb_polymer_entity_container_identifiers") or {}
        uniprot = set(ids.get("uniprot_ids") or [])
        for reference in ids.get("reference_sequence_identifiers") or []:
            if reference.get("database_name") == "UniProt":
                uniprot.add(reference["database_accession"])
        # the 30%-identity cluster: the PDB's sequence-identity group at that cutoff (the older
        # `rcsb_cluster_membership` field is empty in current records, and read as a fallback)
        clusters = {c.get("identity"): c.get("cluster_id") for c in entity.get("rcsb_cluster_membership") or []}
        for group in entity.get("rcsb_polymer_entity_group_membership") or []:
            if group.get("aggregation_method") == "sequence_identity" and float(group.get("similarity_cutoff", 0)) == 30.0:
                clusters[30] = group.get("group_id")
        organism = (entity.get("rcsb_entity_source_organism") or [{}])[0].get("scientific_name")
        entities.append({
            "entity": str(entity_id),
            "type": (entity.get("entity_poly") or {}).get("rcsb_entity_polymer_type"),
            "description": (entity.get("rcsb_polymer_entity") or {}).get("pdbx_description"),
            "molecules": (entity.get("rcsb_polymer_entity") or {}).get("pdbx_number_of_molecules"),
            "chains": ids.get("auth_asym_ids") or [],
            "uniprot": sorted(uniprot), "cluster30": clusters.get(30),
            "organism": organism,
            "length": (entity.get("entity_poly") or {}).get("rcsb_sample_sequence_length")})
    assembly = fetch_json(f"{API}/assembly/{entry_id}/1", META / entry_id / "assembly_1.json")
    assembly_info = (assembly or {}).get("rcsb_assembly_info") or {}
    return {"id": entry_id,
            "title": (raw.get("struct") or {}).get("title"),
            "method": ((raw.get("exptl") or [{}])[0]).get("method"),
            "resolution": resolution,
            "space_group": ((raw.get("symmetry") or {}).get("space_group_name_h_m")),
            "deposited": (raw.get("rcsb_accession_info") or {}).get("deposit_date"),
            "polymer_entities": entities,
            "assembly1_polymer_chains": assembly_info.get("polymer_entity_instance_count"),
            "assembly1_polymer_entities": assembly_info.get("polymer_entity_count"),
            "doi": paper_of(raw.get("rcsb_primary_citation") or {})}


def download(entry_id: str):
    """Path of the entry's PDB-format file in a directory of its own, or None if the PDB has none."""
    entry_id = entry_id.upper()
    path = DATA / entry_id / f"{entry_id}.pdb"
    if path.is_file():
        return path
    body = get(f"{FILES}/{entry_id}.pdb")
    time.sleep(0.1)
    if body is None:
        return None
    path.parent.mkdir(parents=True, exist_ok=False)
    path.write_bytes(body)
    return path


def hetero_names(path: Path) -> list:
    """Residue names of the HETATM records, water left out: the ligand state, as the file says it."""
    names = {}
    for line in open(path, errors="replace"):
        if line.startswith("HETATM"):
            name = line[17:20].strip()
            if name != "HOH":
                names[name] = names.get(name, 0) + 1
    return sorted(names)


def choose_chain(path: Path, entity: dict, proposed: str):
    """The copy of the target entity with the most residues having N, CA and C."""
    best = None
    seen = {}
    refused = []
    for chain in sorted(entity["chains"]):
        try:
            observed = len(backbone.read_pdb(path, chain).numbers)
        except backbone.BackboneError as error:
            refused.append(str(error).split(": ", 1)[-1])
            continue
        seen[chain] = observed
        if best is None or observed > seen[best]:
            best = chain
    return best, seen, refused[0] if refused and best is None else ""


def target_entity(record: dict, chain: str):
    for entity in record.get("polymer_entities", []):
        if chain in entity["chains"]:
            return entity
    return None


def side(entry_id: str, proposed_chain: str, subgroup: str, exception: str = "") -> dict:
    """Everything about one entry of a pair that the rules need, and the rules it fails.
    `exception` is the documented reason the assembly rule is waived for this proposal
    (README, "Added after"): the rule becomes a flag and the reason is carried."""
    failed = []
    record = entry_record(entry_id)
    flags = []
    out = {"entry": entry_id.upper(), "proposed_chain": proposed_chain, "record": record,
           "failed": failed, "flags": flags}
    if record.get("error"):
        failed.append(record["error"])
        return out
    limits = LIMITS[subgroup]
    if record["method"] != limits["method"]:
        failed.append(f"method is {record['method']}, not {limits['method']}")
    if record["resolution"] is None or float(record["resolution"]) > limits["resolution"]:
        failed.append(f"resolution {record['resolution']} A, at most {limits['resolution']} A needed")
    entity = target_entity(record, proposed_chain)
    if entity is None:
        failed.append(f"chain {proposed_chain} is not a polymer chain of the entry "
                      f"(chains: {sorted(c for e in record['polymer_entities'] for c in e['chains'])})")
        return out
    out["entity"] = entity
    if entity["type"] != "Protein":
        failed.append(f"the chain is {entity['type']}, not a protein")
    if subgroup == "xray" and record["assembly1_polymer_chains"] != 1:
        message = f"assembly 1 holds {record['assembly1_polymer_chains']} polymer chains, not 1"
        if exception:
            flags.append(f"{message}; waived: {exception}")
        else:
            failed.append(message)
    if subgroup == "em" and entity["molecules"] != 1:
        failed.append(f"the target entity has {entity['molecules']} copies in the entry, not 1")
    path = download(entry_id)
    if path is None:
        failed.append("the PDB has no PDB-format file for this entry (mmCIF only)")
        return out
    out["file"] = str(path.relative_to(PROJECT))
    out["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    out["ligands"] = hetero_names(path)
    chain, observed, why = choose_chain(path, entity, proposed_chain)
    if chain is None:
        failed.append(f"the strict reader refuses every copy of the target entity: {why}")
        return out
    out["chain"], out["observed_by_chain"] = chain, observed
    out["partners"] = [f"{e['description']} ({e['type']}, chains {','.join(e['chains'])})"
                       for e in record["polymer_entities"] if e is not entity]
    return out


def evaluate(row: dict) -> dict:
    subgroup = "em" if row["method"].upper().startswith(("EM", "ELECTRON", "CRYO")) else "xray"
    exception = (row.get("assembly_exception") or "").strip()
    first = side(row["entry_1"], row["chain_1"], subgroup, exception)
    second = side(row["entry_2"], row["chain_2"], subgroup, exception)
    failed = [f"{first['entry']}: {m}" for m in first["failed"]] + \
             [f"{second['entry']}: {m}" for m in second["failed"]]
    if (row.get("manual_exclusion") or "").strip():
        failed.insert(0, "excluded by a decision recorded in the README: " + row["manual_exclusion"].strip())
    result = {"candidate": row, "subgroup": subgroup, "first": first, "second": second}
    if first["entry"] == second["entry"]:
        failed.append("both states are the same PDB entry")
    if not failed:
        a, b = first["entity"], second["entity"]
        if not set(a["uniprot"]) & set(b["uniprot"]):
            failed.append(f"no shared UniProt entry ({a['uniprot']} against {b['uniprot']})")
        if a["cluster30"] is not None and b["cluster30"] is not None and a["cluster30"] != b["cluster30"]:
            failed.append(f"different 30%-identity clusters ({a['cluster30']} and {b['cluster30']})")
    if not failed:
        try:
            pair = hingebench.build_pair(PROJECT / first["file"], first["chain"],
                                         PROJECT / second["file"], second["chain"])
        except (backbone.BackboneError, hingebench.PairBuildError) as error:
            failed.append(f"the pair cannot be built: {error}")
        else:
            result["alignment"] = {
                "aligned": int(pair.residues), "length_1": pair.length_a,
                "length_2": pair.length_b, "identity": pair.aligned.identity,
                "coverage_of_shorter": pair.coverage, "substitutions": [list(m) for m in pair.aligned.mismatches],
                "unknown_residues": pair.aligned.unknown,
                "left_out_1": list(pair.aligned.only_first), "left_out_2": list(pair.aligned.only_second),
                "numbering_offsets": {str(k): v for k, v in pair.aligned.offsets.items()},
                "breaks": pair.notes["breaks"], "masked_residues": pair.notes["masked_residues"],
                "hetatm_amino_acids_left_out": [pair.notes["first"]["hetatm_amino_acids_left_out"],
                                                pair.notes["second"]["hetatm_amino_acids_left_out"]],
                "incomplete_backbone_left_out": [pair.notes["first"]["incomplete_backbone_left_out"],
                                                 pair.notes["second"]["incomplete_backbone_left_out"]]}
    flags = [f"{side_['entry']}: {m}" for side_ in (first, second) for m in side_["flags"]]
    if not failed and row["role"] == "control":
        gap = abs(float(first["record"]["resolution"]) - float(second["record"]["resolution"]))
        if gap > CONTROL_RESOLUTION_GAP:
            flags.append(f"the two resolutions differ by {gap:.1f} A (more than {CONTROL_RESOLUTION_GAP} A)")
        if first["record"].get("doi") and first["record"].get("doi") == second["record"].get("doi"):
            flags.append("the two entries cite the same paper")
    if not failed and first["chain"] != row["chain_1"]:
        flags.append(f"entry 1: chain {first['chain']} used, not the proposed {row['chain_1']} "
                     f"(most residues with N, CA, C: {first['observed_by_chain']})")
    if not failed and second["chain"] != row["chain_2"]:
        flags.append(f"entry 2: chain {second['chain']} used, not the proposed {row['chain_2']} "
                     f"(most residues with N, CA, C: {second['observed_by_chain']})")
    result["failed"] = failed
    result["flags"] = flags
    return result


def main(argv=None) -> int:
    source = Path(argv[0]) if argv else CANDIDATES
    if not source.is_file():
        raise SystemExit(f"{source} is not there: it is the list of proposals this checks")
    with open(source, newline="") as handle:
        rows = list(csv.DictReader(handle))
    DATA.mkdir(parents=True, exist_ok=True)
    out = []
    for n, row in enumerate(rows, 1):
        label = f"{row['role']:7s} {row['family'][:28]:28s} {row['entry_1']}/{row['entry_2']}"
        try:
            result = evaluate(row)
        except Exception as error:                    # a network or parse failure is a result, not a crash
            result = {"candidate": row, "failed": [f"could not be checked: {type(error).__name__}: {error}"],
                      "flags": []}
        out.append(result)
        verdict = "ok" if not result["failed"] else "EXCLUDED: " + "; ".join(result["failed"])
        print(f"[{n}/{len(rows)}] {label}  {verdict}", flush=True)
        for flag in result.get("flags", []):
            print(f"      flag: {flag}")
    target = DATA / ("curated.json" if not argv else "curated_trial.json")
    target.write_text(json.dumps(out, indent=1, default=str))
    passed = sum(1 for r in out if not r["failed"])
    print(f"\n{passed} of {len(out)} proposals pass the rules that need no coordinates; "
          f"written to {target.relative_to(PROJECT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
