# Gnoto v2.0.0 — Genome-Confirmed Ortholog & Pathway Verification Workbench

*(Formerly **OPUS 1.6.3**. Clean Option B migration: all internal modules renamed `opus_*.py` -> `gnoto_*.py`, closed-loop schema bumped `0.2` -> `0.3` with `former_name: "OPUS"` provenance preserved so earlier 221-genome pilot exports remain traceable.)*

Pre-lab discovery workbench (NCBI Datasets v2, BacDive v2, KEGG REST, local `tblastn`, Primer3, preliminary phage CDS screen) for confirming ortholog presence and auditing pathway-absence calls.

## What's new in Gnoto v2.0.0
- **Fixed the OPUS 1.6.3 `DIVERGENT` chromosome-summing bug (`gnoto_confirm.py`):**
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
- **tBLASTn filter results embedded in `dossier.md` + new ZIP file (`tblastn_filter_report.csv`):**
  - `dossier.md` Section 2b now includes active filter rules, positive-control pass count, 7-outcome breakdown, per-gene summary table, and every row reclassified vs. OPUS 1.6.3.
  - Per-organism ZIP (`Gnoto_v2.0.0_<org>_<date>.zip`) now bundles: `dossier.md`, `ko_table.csv`, `tblastn_results.csv`, **`tblastn_filter_report.csv`**, **`closedloop.json`**, and `sequences.fasta`.
  - All-organism batch ZIP adds `03_tblastn_filter_summary.csv` plus per-organism `tblastn_filter_report.csv`.
- **Streamlit hot-reload guard (`app.py`):** Explicitly reloads `gnoto_confirm.py`, `gnoto_export.py`, `gnoto_verify.py`, and `bio_engine.py` when version/feature attributes are stale.
- **Schema `0.3` (`gnoto_schema.py`):** Adds `gnoto_version`, `former_name`, `tblastn_contig_break`, and `tblastn_bucket`.

## File Migration Map (OPUS 1.6.3 -> Gnoto v2.0.0)
| OPUS 1.6.3 | Gnoto v2.0.0 |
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
- Historical OPUS 1.6.3 dossiers (221 genomes across 6 pathogens) remain valid for all 39 intact rescues and 5 *M. tuberculosis* `SPLIT_ORF` flags; Gnoto v2.0.0 reclassifies only the 7 cross-species `rmf` noise hits (`DIVERGENT -> WEAK_HIT`) and harmonizes *A. baumannii* `mtlK` (`abad` -> `DIVERGENT`).
