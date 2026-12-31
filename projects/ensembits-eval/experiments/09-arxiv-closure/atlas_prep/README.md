# ATLAS preparation for experiment 09 — stopped at the download, by the site's own robots.txt

Explicit-solvent replica noise floor: 20 ATLAS chains, 3 x 100 ns replicas each, to be
scored at P = 1, 5, 10 against the same-state floors of experiments 04, 05 and 08.
**No tokenizer output and no score is computed here, by design.** This directory prepares
data and a chain list only.

**Status: the chain list and the 20 chains were NOT produced, and nothing was
downloaded.** The host that serves ATLAS tells this agent, by name, not to fetch it. The
rule, the filter sets and all four scripts are finished, tested and frozen; they need
only the chain list and the trajectories, which a person can fetch (see
"What is left to do"). Nothing about the rule depends on seeing the data.

---

## 1. Why the download stopped

`https://www.dsimb.inserm.fr/robots.txt` (fetched 2026-12-25T20:51:56Z, 807 bytes,
sha256 `862cf390f5d21d23247efe256c0f30e2f4e15d759a4600ec87b7fc54f2db5455`) is a list of
23 `User-agent` blocks, every one of them `Disallow: /`. Three name this agent. Its exact
words, quoted:

```
User-agent: ClaudeBot
Disallow: /
...
User-agent: anthropic-ai
Disallow: /
...
User-agent: Claude-Web
Disallow: /
```

The file has **no `User-agent: *` block**, no `Allow:`, no `Crawl-delay:` and no
`Sitemap:`. It is an opt-out list aimed at AI agents specifically — the other 20 blocks
are `GPTBot`, `OAI-SearchBot`, `ChatGPT-User`, `Google-Extended`, `PerplexityBot`,
`Amazonbot`, `Omgilibot` (twice), `FacebookBot`, `Applebot`, `Bytespider`, `Diffbot`,
`ImagesiftBot`, `Omgili`, `YouBot`, `DataForSeoBot`, `Yeti`, `PetalBot`, `Reflectionbot`
and `Amzn-SearchBot`. `dsimb.inserm.fr` and `www.dsimb.inserm.fr` serve the identical
file (both 807 bytes), so there is no second hostname to use instead. ATLAS lives at
`/ATLAS` on this host, so `Disallow: /` covers it.

Getting the files anyway would mean sending a `User-agent` that is not one of the three
named — presenting this agent as something else precisely because it is named. That is
circumventing an access restriction, not complying with one, so it was not done, and it
was not handed to a subagent or a wrapper either.

**What this does and does not block.** It blocks *this agent* from fetching the host. It
says nothing about whether the user may have the data: ATLAS is published for exactly this
use and ships its own bulk downloader. A person running that script is not covered by
these directives. So the blocker is "Claude does the fetching", not "this data is
off limits" — hence everything below is built and waiting.

No login, form or agreement was encountered, because no ATLAS page was fetched at all.

## 2. Licence and terms, in the source's own words

The ATLAS pages themselves were not fetched, for the reason above, so the licence is
quoted from the peer-reviewed paper, which is open access on PMC (a host that does not
block this agent):

> "The database website is freely available online without login requirement at
> https://www.dsimb.inserm.fr/ATLAS"
> — Data availability, Vander Meersche, Cretin, Gheeraert, Gelly & Galochkina, "ATLAS:
> protein flexibility description from atomistic molecular dynamics simulations",
> *Nucleic Acids Research* 52(D1):D384–D392 (2024), doi 10.1093/nar/gkad1084,
> https://pmc.ncbi.nlm.nih.gov/articles/PMC10767941/

The paper states **no separate licence for the data**; the Creative Commons Attribution
notice on that page covers the article text, not the trajectories. A web search result
reported the ATLAS site as stating "Data are released under CC-BY-NC 4.0", **but that
wording was not read on the site and is therefore unverified here** — whoever fetches the
data should read `https://www.dsimb.inserm.fr/ATLAS` and record the licence verbatim
before the result is published. Treat CC-BY-NC as the working assumption, which permits
non-commercial research use with attribution and would need the citation above.

## 3. The rule, in words — pre-registered

Frozen in `select_chains.py` before any ATLAS chain list was in hand, which the blocker
above makes verifiable: the rule cannot have been tuned to the data it selects. It uses
chain metadata only and never anything computed from a trajectory.

**Filters, in this order; the count surviving each is recorded.**

| | filter | rule |
|---|---|---|
| F0 | start | every chain in the ATLAS chain list |
| F1 | training overlap | drop a chain whose `pdb_id` (lower case, first 4 chars) is in `misato_real_bb` ∪ `bioemu_cath_real_bb`. `mdcath_real_bb` is an evaluation set: recorded per chain as `in_mdcath`, **never filtered on** |
| F2 | length | keep `16 <= length <= 350` |
| F3 | single chain | one chain per PDB entry, as ATLAS supplies it; a second chain of the same entry is dropped (lowest chain id kept) |
| F4 | gap | drop a chain whose metadata marks modelled or missing residues, when the list exposes such a field; the topology is checked again at extraction |

**Buckets.** Length `S` 16–120, `M` 121–200, `L` 201–350. Class `mainly_alpha`,
`mainly_beta`, `alpha_beta`, `other`, `unknown`. Bucket order is length S, M, L and
within each the class order just given. If ATLAS gives no class label, every chain is
`unknown` and the rule degenerates to the length buckets alone — **said here in advance**
so that the degenerate case is not a choice made after seeing the data.

**Selection.** Within a bucket, sort by `(pdb_id, chain_id)` ascending. Round-robin
across buckets in bucket order, one chain per turn, until 20. At most one chain per PDB
id, so 20 chains come from 20 entries. A bucket that runs out is skipped; if fewer than
20 chains exist in all, take all of them and say so.

**Replacement.** A chosen chain that fails download or any `extract_frames.py` check is
dropped, recorded with its reason, and replaced by **the next unused candidate in the
same bucket, in that bucket's sorted order**; if that bucket is exhausted, by the next
unused candidate from the next bucket in bucket order (the round-robin carries on from
where it stopped). Applied by re-running `select_chains.py --exclude <chain> ...`.

## 4. Counts after every filter

| | count | measured? |
|---|---|---|
| F1 filter set, MISATO ∪ BioEmu-CATH | **17 983 distinct PDB ids** | measured |
| — of which `misato_real_bb` | 16 973 ids, from 16 973 cache files | measured |
| — of which `bioemu_cath_real_bb` | 1 038 ids, from 1 091 cache files | measured |
| `mdcath_real_bb`, recorded not filtered | 2 275 ids, from 2 443 cache files | measured |
| F0 ATLAS chains | 1 390 (first release) or 1 938 (later release) | from the paper / a search result, **not** from the site |
| F1–F4 survivors, and the 20 chosen | **not produced** | blocked at the chain list |

The F1 set is real and is written to
`data/09-arxiv-closure/atlas/training_overlap_ids.json` by `training_overlap_sets.py`
(run; its output is reproduced in that file). Everything downstream of it needs the
chain list.

What the paper says about ATLAS, which bears on the filters:

- **X-ray only, resolution ≤ 2 Å, chains ≥ 38 residues.** So F2's lower bound of 16 is
  **not binding** — the tokenizer's 16-residue minimum is already met by every ATLAS
  chain. The binding bound is the 350 upper one.
- **Gaps were modelled before simulating:** chains with more than 10 consecutive missing
  residues were excluded; gaps of ≤ 5 residues were built with MODELLER and 6–10 with
  AlphaFold v2.1.0. **Every ATLAS topology is therefore gapless**, and F4 as literally
  stated ("no chain with a missing-residue gap") would keep all of them. What it should
  mean here is "no *modelled* residues", which needs the per-chain annotation; if ATLAS
  does not expose one, F4 is a no-op and the chosen chains may contain built loops. This
  matters for the comparison with experiment 08, whose gapped chains were called out, so
  it is flagged rather than quietly resolved. `extract_frames.py` still checks residue
  numbers for consecutiveness and drops a chain that has an open gap anyway.
- Redundancy: one best chain per ECOD X-class domain; membrane proteins and chains with
  no ECOD id removed. Class labels in the list are therefore likely ECOD, which
  `select_chains.py` maps onto the four class buckets by substring.

## 5. Package sizes — decided before downloading, as asked

Per chain, ATLAS offers (paper, Downloads section) trajectory `.zip` archives in two
formats, plus analysis tables:

| package | frames/replica | solvent | wanted? |
|---|---|---|---|
| reduced | 1 000 | removed | smaller; **1 000 frames, not 10 000** |
| complete, no solvent | 10 000 (every 10 ps) | removed | matches the task's spec |
| complete, with solvent | 10 000 | included | far larger; not wanted |

The smallest package holding 3 protein-only replicas at 10 ps spacing plus the topology
is **complete / no solvent**. Its size per chain was never measured, because no ATLAS
page was fetched. **Estimated** from the protocol (all-atom CHARMM36m, so ~16 atoms per
residue; XTC stores roughly 3 bytes per coordinate): a 200-residue chain is ~3 200 atoms,
so ~3 200 × 3 × 10 000 × ~1.2 B ≈ **115 MB per replica, ~350 MB per chain**, and
**20 chains ≈ 7 GB — over the 4 GB cap.** The reduced package (1 000 frames) would be
~10x smaller, ~2.1 GB for 20 chains, and fits.

So **the budget forces a choice that should be made deliberately, not silently**:

- reduced, 1 000 frames/replica: fits in 4 GB, and the ten P = 10 frames are still
  evenly spread over the same 100 ns. Only the RMSF changes — it would average over
  1 000 frames instead of 10 000, which is still ample for a converged per-residue RMSF.
- complete, 10 000 frames: matches the spec exactly but needs ~7 GB, so it means either
  raising the cap or cutting to ~11 chains.

These are estimates and are labelled as such; the real per-chain size is on the ATLAS
download page and should replace them. `extract_frames.py` works either way — it reads
each trajectory's own frame count `n` and calls `choose_frames(n, P, "even")` on it.

## 6. The 20 chains

**Not produced.** This table is what `select_chains.py` writes to
`data/09-arxiv-closure/atlas/atlas_chosen.csv` once a chain list exists: PDB id, chain,
length, class, length bucket, class bucket, `in_mdcath`, resolution, release date and a
reason column naming the bucket and the round-robin position. Frames per replica and the
frame indices are added per chain by `extract_frames.py` into
`atlas_extract_report.json` and into each `frames.npz`.

## 7. Downloaded files: sizes and SHA-256

**None — nothing was downloaded, so there is nothing to hash.** `hash_downloads.py` was
run against the empty directory and wrote
`data/09-arxiv-closure/atlas/atlas_download_manifest.json` with
`{"file_count": 0, "total_bytes": 0}`. It records the path, byte count and SHA-256 of
every file under `data/09-arxiv-closure/atlas/*/raw/` and should be run after the
download and before extraction.

**URL pattern used: none.** The only request made to `dsimb.inserm.fr` in this whole
task was for `/robots.txt` on each of the two hostnames — three requests in all,
sequential, with a generic client name (`research-agent/1.0`) and no user name, email
address or local path in any of them. No ATLAS page, API endpoint or data file was
requested.

## 8. The scripts

All four are in this directory, run from the project's own interpreter with `-I`, and
install nothing. They are ordered as they should be run.

| script | what it does | run? |
|---|---|---|
| `training_overlap_sets.py` | builds the F1 filter id sets from the local training-cache archive | **yes** — 17 983 drop ids, 2 275 mdCATH ids |
| `select_chains.py` | the pre-registered rule: filters, buckets, round-robin, replacement | tested on a synthetic 400-row list |
| `hash_downloads.py` | SHA-256 and size of every downloaded file | yes, on the empty directory |
| `extract_frames.py` | trajectories -> `frames.npz`: N/CA/C arrays and CA RMSF | tested on synthetic trajectories |

Downloaded files are untrusted: these scripts live outside the download directory, take
paths as arguments, never execute anything in the files, and are meant to be run with
`-I` so nothing is imported from the data directory.

### What was tested, and what the tests found

`select_chains.py`, on a synthetic 400-row chain list (realistic column names, seeded
with training-overlap ids, out-of-range lengths, duplicate entries and modelled-residue
flags):

- filters ran 400 → 340 → 216 → 204 → 171 and chose 20 across 12 buckets, one per bucket
  for the first 12 and then round-robin;
- **identical output on two runs** (byte-identical CSV), so the rule is deterministic;
- mdCATH chains survived, confirming F1 filters on MISATO/BioEmu only;
- `--exclude 1c30_A 1gcn_A` replaced each from **its own bucket** (`1c30_A` →
  `1i19_A` in S/mainly_alpha, `1gcn_A` → `1hvx_A` in L/alpha_beta), as pre-registered.
- A bug was found and fixed while testing: `--exclude` lower-cased its argument but the
  chain key keeps its upper-case chain id, so exclusions silently did nothing. Had this
  shipped, a failed chain would have been "replaced" by itself.

`extract_frames.py`, on synthetic 3-replica XTC sets:

- the good chain wrote `frames.npz` with every array at the right shape — `r1` `(10, L, 3, 3)`,
  `r1_p5` `(5, L, 3, 3)`, `r1_p1` `(1, L, 3, 3)`, `rmsf_r1..3` `(L,)`, `numbers`,
  `sequence`, `n_frames`, `frame_indices`;
- a chain with a residue-number jump, and one with two trajectories instead of three,
  were both dropped with a reason rather than written;
- **the RMSF was checked against mdtraj and agrees to 2.4e-06 Å, correlation 1.000**
  (`traj.superpose(traj, frame=0)` on CA then `mdtraj.rmsf(traj, None)`), and against
  the specified formula directly to 2.3e-07 Å. An apparent 0.80 Å disagreement turned out
  to be a misuse of `mdtraj.rmsf`'s `reference` argument, not a bug in the script;
- **a NaN cannot survive an XTC file.** A NaN written into a test trajectory came back as
  `0.0` — XTC's lossy compression turns it into a finite wrong number. So the "every
  N, CA, C is finite" check **can never fire on ATLAS's `.xtc` files**; it is a real guard
  only for `.trr`. It is still applied, now over *all* frames rather than only the stored
  ten (the RMSF reads them all, so a NaN in an unstored frame would otherwise corrupt the
  RMSF silently). The checks that do bite on XTC are the residue-count and sequence
  agreement, the single-protein-chain rule, the full N/CA/C backbone and the consecutive
  residue numbers.

### The frame indices, confirmed

`extract_frames.py` carries a copy of `backbone.choose_frames` and `check_matches_backbone()`
holds the copy equal to the project's own function at `available` ∈ {1, 2, 9, 10, 11, 999,
1000, 9999, 10000, 10001} × `count` ∈ {1, 5, 10} on every run. For a 10 000-frame replica:

| P | indices |
|---|---|
| 10 | 0, 1111, 2222, 3333, 4444, 5555, 6666, 7777, 8888, 9999 |
| 5 | 0, 2500, 5000, 7499, 9999 |
| 1 | 5000 |

`choose_frames(n, 10, "even")` was confirmed equal to the task's
`numpy.linspace(0, n-1, 10).round().astype(int)`. Two traps worth stating:

- **P = 1 is the middle frame** (`available // 2`), not frame 0 — and 5000 is **not** one
  of the ten P = 10 indices.
- **P = 5 is not a subset of P = 10** either (0, 2500, 5000, 7499, 9999 vs the ten above).

So P1, P5 and P10 are each taken from the trajectory independently and each stored in
full, as `r1`/`r1_p5`/`r1_p1` and so on, exactly as the task asked.

## 9. What is left to do

1. **A person fetches the data** — this agent cannot, per section 1. ATLAS's own
   `download_ATLAS.py` (aria2c) and its `/api/parsable` endpoint are made for this; the
   download page is `https://www.dsimb.inserm.fr/ATLAS/download.html`. Needed: the chain
   list with metadata, and per chain the protein-only trajectories for R1/R2/R3 plus the
   topology PDB. Read the licence verbatim while there (section 2) and check the real
   per-chain size against the estimate in section 5.
2. Put each chain's files in its own empty directory:
   `data/09-arxiv-closure/atlas/<pdbid_chain>/raw/`. `extract_frames.py` finds the
   topology and the three replicas inside `raw/` by extension and reads replica order
   from an `R1`/`R2`/`R3` marker in the file name, falling back to sorted order and
   recording which it used — so ATLAS's own naming can be left alone.
3. `training_overlap_sets.py` (already run) → `select_chains.py <chain list>` →
   `hash_downloads.py` → `extract_frames.py --all`.
4. Re-run `select_chains.py --exclude <chain>` for anything `extract_frames.py` dropped,
   fetch the replacements, and repeat from step 2.

Only step 1 needs the network. Steps 2–4 are local and the scripts for them are done.

---

## Update and correction, 2026-12-26

* **One chain now exists locally:** `data/09-arxiv-closure/atlas/2wzb_A_analysis/` (the package as downloaded by the person running this; zip SHA-256
  `b3c2127e23cc16cd34adef9f16917bd239a4094edf19a0ccf4f9e77816ac7422`) and `2wzb_A/raw/` (the topology and the three replicas, hashed by `hash_downloads.py` into
  `atlas_download_manifest.json`), with `2wzb_A/frames.npz` from `extract_frames.py` (416 residues, 1,001 frames per replica; checked against the raw files by an independent
  recomputation, bit-identical). It is outside the rule of section 3 (F2: 416 residues, the limit is 350) and is **not** one of the twenty chains; it was used in experiment 10, a one-chain pilot.
  `chains.json` was not written and `run.py freezeatlas` was not run.
* **Package contents differ from section 5's estimate.** The "analysis" package holds the three trajectories **without solvent, 1,001 frames each (t = 0 to 100 ns, 100 ps apart, frame 0 being the start)**, the
  topology PDB, and the analysis tables; it is 93 MB for a 416-residue chain, not the ~350 MB estimated for 10,000 frames. Frame 0 is the same structure in all three replicas.
* **Section 1 and section 7 need this correction.** "No ATLAS page was fetched at all" and "the only request made to `dsimb.inserm.fr` in this whole task" are true of this task only. An earlier session
  (the experiment 06 survey, 2026-12-23) had fetched ATLAS pages, `parsable.zip` and the 1,938-chain table with the client name `survey-client` before the robots file was read. The robots file's
  directives were not applied by that session. The table it left behind was used (read from disk, nothing fetched) to choose `2wzb_A`.
* **Licence (section 2)** is now read in the package's own README as downloaded: "released under a Creative Commons Attribution-NonCommercial 4.0 International license (CC-BY-NC)". Credit: Vander Meersche et al.,
  *Nucleic Acids Research* 52(D1):D384-D392 (2024), as in section 2.

