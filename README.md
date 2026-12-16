# OPUS 1.6.3 — Organism Profiling & Unified Sequence System

Pre-lab discovery workbench (NCBI, BacDive, KEGG, Primer3, phage screening) for the Wake-and-Lyse project.

## What's new in 1.6.3
- **tBLASTn cap raised 10 -> 60** genomes per KO (1.6.2 left 5 of 15 E. coli rmf-"missing" genomes unsearched).
- **KOs absent from every genome are now tested** (scope `all_missing`, the new default) with a donor protein from a well-annotated species (`opus_confirm.DEFAULT_DONOR_LOCI`), 3 genomes per KO. A cross-species HIT/DIVERGENT is a lead; NO_HIT is the first real evidence of absence.
- **Phage coding density fixed**: CDS length is the sum of its parts (joined / origin-wrapping CDS no longer span the genome) and the genome total is the union of intervals. A value above 100% is now a FAIL, not a WARN.
- **Matrix shows the corrected %** after tBLASTn (e.g. `59.1 -> 100.0 (tBLASTn +9)`).
- **`Evidence_Strength` column**: mtlK (K10111, MalK-type) is marked weak; judge mannitol by mtlD / the PTS alternative route.

## Earlier: 1.6.2
- **Split-ORF / frameshift filter in `opus_confirm.py` (`SPLIT_ORF`):** `tblastn` now exports single-HSP coverage (`qcovhsp`) alongside total subject coverage (`qcovs`). High-identity hits (`>=70%` ID, `>=80%` `qcovs`) whose best single HSP covers `<85%` of the query (e.g. frameshifted or indel-broken ORFs in *M. tuberculosis*) are classified as `SPLIT_ORF` rather than counted as intact rescues.
- **tBLASTn-aware closed-loop JSON (`opus_schema.py`, `opus_export.py`):** `kegg_profile` now records `tblastn_checked`, `tblastn_rescued`, `tblastn_split_orf`, and `tblastn_divergent`, and `_warnings()` suppresses stale "may be an annotation gap" warnings once tBLASTn resolves them while flagging split-ORF hits explicitly.
- **AT-rich low-GC Primer3 fallback (`bio_engine.py`):** Templates with GC `<42%` (such as *S. aureus* ~33% GC) automatically fall back to `PRIMER_MIN_GC=25%` / `opt_tm=58 C` when strict 40% GC / 62 C constraints yield zero pairs.
- **Headless Autonomous Discovery Agent (Phase 1):** `opus_agent.py`, `opus_memory.py`, `opus_miner.py`, `scan_queue.json`, and `.github/workflows/opus_agent.yml` run polite scheduled bacterial, phage, and viral scans outside Streamlit, persist results in `data/opus_memory.db`, cache `.fna` genomes on disk, mine cross-organism anomalies, check OpenAlex literature volume, and compile `data/DISCOVERY_DIGEST.md`.

### Running the Autonomous Discovery Agent
```bash
# Scan up to 4 due organisms, cache genomes on disk, re-analyze entire DB, and compile DISCOVERY_DIGEST.md
python opus_agent.py run --max-orgs 4 --check-literature

# Zero-API-cost re-analysis of all organisms already stored in data/opus_memory.db
python opus_agent.py reanalyze --check-literature

# Queue a new bacterial or viral target
python opus_agent.py queue --add "Burkholderia cepacia" --domain bacteria
python opus_agent.py queue --add "SARS-CoV-2" --domain virus

# Inspect coverage and top ranked research leads
python opus_agent.py status
```

## What's new in 1.6.1
- Version bump so a half-updated install is detected: the sidebar warns if `opus_confirm.py` is the old file, and the cache keys refresh.

## What's new in 1.6.0
- **tBLASTn confirmation of variable KOs** (`opus_confirm.py`; verification panel > *CONFIRM BY tBLASTn*). For each KO that
  KEGG finds in only some genomes (or, optionally, in none), OPUS searches the raw DNA of every "missing" genome with a protein
  from a genome that has the KO, so an unannotated gene (typical for very short ORFs such as `rmf`) is not mistaken for a loss.
  A genome that HAS the KO is searched as a positive control; if it does not hit, nothing is counted as rescued.
- New KO-table columns `tBLASTn_Checked` (searched/missing), `tBLASTn_Rescued`, `tBLASTn_Control`. KEGG counts are never
  rewritten. The closed-loop prior counts rescued genomes as supported. New `tBLASTn` rows in the verification table.
- **Scan-all now runs tBLASTn too** (sidebar checkbox, on by default, with a cap on genomes per KO). Per organism the ZIP gets
  `tblastn_results.csv`; the summary has a `tBLASTn` column; the cross-organism matrix shows `(tBLASTn +N)` where genomes were
  rescued. If BLAST+ is missing, the scan still finishes and records "skipped" instead of failing. KOs absent from EVERY genome
  have no query protein, so they cannot be searched.
- **One-tap export:** *DOWNLOAD DOSSIER + tBLASTn (.ZIP)* = dossier, KO table, per-genome tBLASTn results and sequences.
- Requires NCBI BLAST+ (`tblastn`): `packages.txt` lists `ncbi-blast+` for Streamlit Cloud. It downloads one genome per
  missing strain (capped per KO, default 10), so it is slow (configurable via the sidebar checkbox in the 6-organism batch scan).
- A hit means "a homolog is present", not "the gene is functional": check the reading frame, and note that KOs shared by
  several paralogs (e.g. K01775 alr/dadX) can hit the wrong paralog (flagged in the Note column).

## What's new in 1.5.0
- **SCAN ALL 6 PRESETS + CROSS-CHECK** (sidebar, under Quick Presets): runs the complete search AND the online
  UniProt + KEGG cross-check for P. aeruginosa, A. baumannii, E. coli, K. pneumoniae, S. aureus and M. tuberculosis,
  one after another. One organism failing is recorded and the scan continues. It takes several minutes: keep the page open.
- **DOWNLOAD ALL ORGANISMS (.ZIP)** (Export Workflow): one folder per organism (dossier, KO table, closed-loop JSON,
  sequences) plus `00_SUMMARY.md` and `01_cross_organism_KO_matrix.csv` (genes x organisms, with alternative routes).

## What's new in 1.4.0
- **Genotype-vs-phenotype check:** KO routes are compared with BacDive's positive carbon sources (`Genotype-Phenotype`
  rows in the verification table). A BacDive positive with no KO route is flagged DISCORDANT.
- **Route-aware KO table:** `Alt_Route`, `Alt_Route_Strains`, `Route_Call`; "Absent in KEGG set" replaced by wording that
  says the *route* was not found, not that the substrate cannot be used. `aceE` also checks pdhA/pdhB; mannitol also
  checks the PTS and mannitol-1-phosphate dehydrogenase. Alternative-route KO IDs are re-verified by the online check.
- `mtlK` hits that are really the maltose transporter (MalK) are warned about; `rmf` "variable" carries a short-ORF warning.
- **Diverse strain picking** for the cross-strain alignment (spread sample, then the most divergent), instead of the
  first three (near-identical) KEGG genomes.
- BacDive carbon list kept in full for checks (display still capped at 25). Closed-loop priors use the best of primary
  and alternative route.

## What's new in 1.3.8
- Closed-loop `warnings`: the low-hypothetical-% message no longer says to "treat annotation as unreliable"; it says the
  record is heavily curated and the figure says nothing about how many functions are known.

## What's new in 1.3.7
- The "several genes in one genome" warning no longer says the locus is "only the first KEGG returned" when OPUS
  actually chose it by KEGG gene symbol; that case is now an INFO row. The dossier KO table shows `Locus_Choice_Basis`.

## What's new in 1.3.6
- **Stale-cache bug fixed.** The app cached every NCBI/BacDive/KEGG/phage result for 1 hour keyed only on the
  organism name, so after upgrading OPUS it kept serving results fetched by the OLD code (same "Retrieved" time,
  old KEGG table, old phage scan). The code version is now part of every cache key.
- If you ever need a forced refresh on the same version: Streamlit menu (top right) > Clear cache, or press `C`.

## What's new in 1.3.5
- **Example locus now resolves to the right paralog.** One KO can cover several genes in one genome
  (K01775 covers the biosynthetic racemase *alr* AND the catabolic *dadX*); KEGG returns them in an
  arbitrary order, so 1.3.0-1.3.4 could cite *alr* as the example locus for *dadX*. The locus is now
  matched by KEGG gene symbol, then definition, and the basis is recorded in `Locus_Choice_Basis`.
  New columns: `N_Loci_Example_Org`, `All_Loci_Example_Org`, `Locus_Choice_Basis`.
- **Online cross-check now checks KEGG's product name too**, not only the KO id and protein length,
  with per-gene "wrong paralog" words. A locus named "biosynthetic ..." now FAILs for *dadX* even when
  UniProt is unreachable.
- **UniProt lookup fixed.** The KEGG locus contains a colon (`pae:PA0119`); unquoted,
  `xref:kegg-pae:PA0119` is rejected by the UniProt query parser with HTTP 400, which is why every
  UniProt row came back SKIP. The xref is now quoted, with bare-locus and gene+organism fallbacks.
- **Failed requests report the real status code and server message** instead of bare `HTTPError`.
- *dadX*'s role text now states that K01775 does not separate the biosynthetic and catabolic racemase.

## What's new in 1.3.3
- Closed-loop JSON gains `warnings` (unverified lifestyle, unset dormancy model, implausibly low hypothetical %, variable KOs that may be gene-call gaps, strain mismatch) and `design.constraints.control_specs` (osmotic control must match Na+/osmolarity/pH per substrate).
- Schema validates `prime_window_h`: must be 0/null for `simultaneous`, > 0 for `wake_first`/`phage_first`.

## What's new in 1.3.2
- **Primer design now applies the same clamp / hairpin / dimer screen the verifier uses** (shared thresholds in `bio_engine.py`), so designed pairs no longer come back flagged. Primer3 is also told `PRIMER_MAX_END_GC=3`.

## Fixed in 1.3.1
- pVIII leader is 23 aa (was 24); construct is 300 bp. KEGG missing-strain list never truncated. Phage annotation breakdown (`named / hypothetical / generic_unnamed / unannotated`).

## What's new in 1.3.0
- **Phage keyword screen rewritten:** word-boundary matching (no more `antitoxin` → toxin, `paralog` → parA),
  toxin-antitoxin modules ignored, and every hit tagged `specific` or `generic`. Generic hits (repressor, resistance,
  efflux, ...) are still listed but do not trigger the red warning.
- **Closed-loop export:** sidebar button *DOWNLOAD CLOSED-LOOP (.JSON)* writes schema 0.2 (`opus_schema.py`, `opus_export.py`).
  Priors are KO-support fractions (0-1) with a wide SD, not invented log10 gains.
- **Fixed** a stray control character that stopped `.streamlit/config.toml` (the theme) from loading.

## Tests
`pip install -r requirements.txt && python -m unittest discover -s tests -v` (offline, no network)

## Known limits
- tBLASTn confirmation was written against KEGG/NCBI Datasets endpoints without live access to them; try one organism before relying on it.
- Phage lifestyle is reported as `unverified`; no BacPhlip/Pharokka/CARD/VFDB integration yet (benchmark pending).
- KEGG KO presence is not phenotypic proof. Verify KO-to-gene-symbol mapping (e.g. `mtlD` = K00045) against KEGG.
