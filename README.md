# OPUS 1.3.2 — Organism Profiling & Unified Sequence System

Pre-lab discovery workbench (NCBI, BacDive, KEGG, Primer3, phage screening) for the Wake-and-Lyse project.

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
- Phage lifestyle is reported as `unverified`; no BacPhlip/Pharokka/CARD/VFDB integration yet (benchmark pending).
- KEGG KO presence is not phenotypic proof. Verify KO-to-gene-symbol mapping (e.g. `mtlD` = K00045) against KEGG.
