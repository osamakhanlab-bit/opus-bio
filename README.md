# Gnoto v2.0.0 — Genome-Confirmed Ortholog & Pathway Verification Workbench

Pre-lab discovery workbench (NCBI Datasets v2, BacDive v2, KEGG REST, local `tblastn`, Primer3, preliminary phage CDS screen) for confirming ortholog presence and auditing pathway-absence calls.

## What's new in Gnoto v2.0.0
- **Fixed the legacy `DIVERGENT` chromosome-summing bug (`gnoto_confirm.py`):**
  - Search stays sensitive (`tblastn -evalue 10 -word_size 2 -seg no -comp_based_stats 0`).
  - `DIVERGENT` now gates on **single-HSP `qcovhsp >= 35%` + `evalue <= 1e-3`** (`35% <= pident < 70%`), removing the legacy `qcovs >= 80%` summed-coverage rule that caused `808/825` draft-vs-complete artefacts and split *A. baumannii* `mtlK` (`abaa`/`abab` vs. `abad`).
  - E-value ceiling (`<= 1e-3`) also applies to `INTACT_SHORT_ORF` (`<100 aa`), eliminating all 7 cross-species `rmf` noise hits (`E = 0.022–2.0`).
- **11-column `BLAST_OUTFMT` (`qlen`, `slen` added) & 7 outcomes:**
  - `INTACT_SHORT_ORF` (`<100 aa`, `>=70%` ID, `>=85%` best-HSP cov, `E <= 1e-3`) — rescued (`Call="HIT"`)
  - `INTACT_STANDARD_ORF` (`>=100 aa`, `>=70%` ID, `>=85%` best-HSP cov) — rescued (`Call="HIT"`)
  - `CONTIG_BREAK` (`>=70%` ID, `<85%` best-HSP cov, `<=75 bp` from either contig end; strand-agnostic) — not rescued
  - `SPLIT_ORF` (`>=70%` ID, `>=80%` `qcovs`, `<85%` best-HSP cov) — not rescued (precedence: `SPLIT_ORF > CONTIG_BREAK`)
  - `DIVERGENT` (`35–70%` ID, `qcovhsp >= 35%`, `E <= 1e-3`) — not rescued
  - `WEAK_HIT` — filtered noise / low identity / failed E-value ceiling
  - `NO_HIT` — no alignment returned
- **One click runs everything.** `RUN EVERYTHING (SEARCH + CROSS-CHECK + tBLASTn)` in the top bar runs the complete
  search across all tabs, then the KEGG + UniProt cross-check, then the tBLASTn confirmation of every variable or
  absent KO, in a single pass — the dossier comes out complete with no further clicks. Untick **Include tBLASTn
  confirmation** in the sidebar to stop before the genome downloads. The two manual panels are now refresh-only
  (`RE-RUN ONLINE CROSS-CHECK`, `RE-RUN tBLASTn`) for re-checking one or two genes. The batch scanner calls
  `run_complete_pipeline` with both stages off because it stages them itself, so nothing runs twice.
- **Branding:** all "formerly OPUS 1.6.3" strings removed from the UI, footer, docstrings and HTTP User-Agent. The
  audit columns were renamed `OPUS_163_Call` -> `Legacy_Call` and `Reclassified_vs_163` -> `Reclassified_vs_Legacy`;
  `gnoto_memory` still reads the old names so stored rows and older CSVs keep loading. The closed-loop JSON keeps
  `former_name: "OPUS"` and the schema keeps `reclassified_vs_163`, because both are data-contract fields that earlier
  221-genome pilot exports are matched on.
- **tBLASTn filter results embedded in `dossier.md` + new ZIP file (`tblastn_filter_report.csv`):**
  - `dossier.md` Section 2b now includes active filter rules, positive-control pass count, 7-outcome breakdown, per-gene summary table, and every row reclassified vs. the legacy classifier.
  - **Section 2b is unconditional.** It previously rendered only when tBLASTn had already run, so a dossier produced without the confirmation step carried no sign the step existed and a KEGG absence could be read as gene loss. It now reports one of three states — results, `NOT RUN` (listing every gene and genome still awaiting confirmation), or `NOT APPLICABLE` (no variable or absent KO).
  - **The full per-row filter audit is inline.** Every column of `tblastn_filter_report.csv` (`Passed_Rescue`, `Filter_Status`, `Filter_Reason`, `Cov_Gap_pp`, `Edge_Dist_bp`, ...) now appears in Section 2b, so the CSV is a machine-readable copy rather than the only place the audit exists. The duplicate raw confirmation table was removed; the audit is its strict superset.
  - **New Section 2c — Cross-Checks**, broken out of the Section 0 table: `2c-i` the KEGG + UniProt recomputation with its own PASS/WARN/FAIL counts (or an explicit `NOT RUN` stating that Section 2 is single-source), and `2c-ii` cross-species tBLASTn provenance naming the donor protein, with the sub-70% identity caveat that makes such a hit a lead rather than a confirmed ortholog.
  - Per-organism ZIP (`Gnoto_v2.0.0_<org>_<date>.zip`) now bundles: `dossier.md`, `ko_table.csv`, `tblastn_results.csv`, **`tblastn_filter_report.csv`**, **`closedloop.json`**, and `sequences.fasta`.
  - All-organism batch ZIP adds `03_tblastn_filter_summary.csv` plus per-organism `tblastn_filter_report.csv`.
- **Streamlit hot-reload guard (`app.py`):** Explicitly reloads `gnoto_confirm.py`, `gnoto_export.py`, `gnoto_verify.py`, and `bio_engine.py` when version/feature attributes are stale.
- **Schema `0.3` (`gnoto_schema.py`):** Adds `gnoto_version`, `former_name`, `tblastn_contig_break`, and `tblastn_bucket`.

## File Migration Map
| Previous module | Gnoto v2.0.0 |
|---|---|
| `opus_confirm.py` | `gnoto_confirm.py` |
| `opus_export.py` | `gnoto_export.py` |
| `opus_verify.py` | `gnoto_verify.py` |
| `opus_schema.py` | `gnoto_schema.py` |
| `opus_memory.py` | `gnoto_memory.py` (`data/gnoto_memory.db`) |
| `opus_miner.py` | `gnoto_miner.py` |
| `opus_agent.py` | `gnoto_agent.py` |
| `config.toml` | `.streamlit/config.toml` |

*(If you run a scheduled GitHub Actions workflow, update its command from `python opus_agent.py ...` to `python gnoto_agent.py ...` and remove the old `opus_*.py` files from the repo root.)*

## Running Tests & Autonomous Agent
```bash
pip install -r requirements.txt
python -m unittest discover -s tests -v

# Headless discovery agent
python gnoto_agent.py run --max-orgs 4 --check-literature
python gnoto_agent.py reanalyze --check-literature
python gnoto_agent.py status
```

## Notes on Scope & Provenance
- Gnoto KO tables report KEGG Ortholog presence across complete genomes in KEGG, not phenotypic proof.
- tBLASTn hits confirm DNA sequence presence, not expression or enzyme activity.
- Phage screening uses preliminary GenBank text matching; confirm independently with Pharokka, CheckV, CARD, and VFDB.
- Historical dossiers from the previous build (221 genomes across 6 pathogens) remain valid for all 39 intact rescues and 5 *M. tuberculosis* `SPLIT_ORF` flags; Gnoto v2.0.0 reclassifies only the 7 cross-species `rmf` noise hits (`DIVERGENT -> WEAK_HIT`) and harmonizes *A. baumannii* `mtlK` (`abad` -> `DIVERGENT`).
