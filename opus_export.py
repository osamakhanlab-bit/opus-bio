"""Build the OPUS -> post-lab closed-loop JSON (schema 0.2) from an OPUS session.

No Streamlit import here, so it can be unit-tested offline. `state` is any mapping with the
same keys as st.session_state.
"""
from __future__ import annotations
import datetime
import re

import bio_engine as be
from opus_schema import Round, SCHEMA_VERSION

DEFAULT_CONTROLS = ["untreated_dormant", "phage_only", "metabolite_only", "osmotic_control"]
# Support is the mean KO conservation of the genes that serve each substrate. Ribosome
# axes are dormancy markers, not substrates, so they go to kegg_profile only.
_SUBSTRATE_AXES_EXCLUDED = {"Ribosome Dormancy", "Ribosome Rescue"}
_PRIOR_SD = 0.5   # deliberately wide: KO presence is weak evidence of wake response


def _slug(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", (text or "organism").lower()).strip("-")[:40] or "organism"


def _kegg_profile(wake_df, total):
    rows = []
    if wake_df is None or wake_df.empty:
        return rows
    for _, r in wake_df.iterrows():
        n_present = int(str(r["Strains"]).split("/")[0])
        rows.append({
            "gene": r["Gene"], "ko": r["KO_ID"], "axis": r["Substrate_or_Axis"],
            "n_present": n_present, "n_total": int(total or 0),
            "conservation_pct": float(r["Conservation_%"]),
        })
    return rows


def _wake_priors(wake_df, isolate_id):
    priors = []
    if wake_df is None or wake_df.empty:
        return priors
    for substrate, grp in wake_df.groupby("Substrate_or_Axis", sort=False):
        if substrate in _SUBSTRATE_AXES_EXCLUDED:
            continue
        support = round(float(grp["Conservation_%"].mean()) / 100.0, 3)
        priors.append({
            "isolate_id": isolate_id,
            "substrates": [{"name": substrate, "ko_basis": [str(k) for k in grp["KO_ID"]]}],
            "scale": "ko_support_fraction",
            "prior_mean": support,
            "prior_sd": _PRIOR_SD,
            "evidence_tier": "computational",
        })
    return priors


def _phage_entry(ps):
    flags = []
    df = ps.get("flagged_df")
    if df is not None and not df.empty:
        for _, r in df.iterrows():
            flags.append({
                "type": str(r["Category"]).replace("Safety Flag — ", ""),
                "protein_id": str(r["Protein_ID"]),
                "locus_tag": str(r["Locus_Tag"]),
                "coordinates_bp": str(r["Coordinates_bp"]),
                "method": "keyword",
                "confidence": r.get("Confidence"),
                "confirmed": False,
                "note": str(r["GenBank_Product"]),
            })
    return {
        "phage_id": ps["accession"],
        "length_bp": int(ps["length_bp"]),
        "hypothetical_cds_pct": float(ps["hypothetical_pct"]),
        "lifestyle": {"call": "unverified", "method": "none (no lifestyle predictor run)"},
        "dormancy_phenotype": "unknown",
        "flags": flags,
    }


def build_round(state, *, parent_run_id=None, iteration=1) -> dict:
    """Return a schema-0.2 dict, validated. Raises ValueError if there is nothing to export."""
    organism = state.get("wake_organism") or state.get("target_organism") or ""
    wake_df = state.get("wake_df")
    ncbi, bd = state.get("atlas_ncbi"), state.get("atlas_bacdive")
    ps = state.get("phage_scan")
    have_wake = wake_df is not None and not wake_df.empty
    if not (have_wake or ps or ncbi):
        raise ValueError("Nothing to export yet: run the complete search first.")

    isolates = []
    iso_id = "REFERENCE-" + _slug(organism)
    if ncbi and not ncbi.get("error"):
        match = None
        if bd and bd.get("found"):
            match, _ = be.check_strain_match(ncbi.get("genome_strain", ""), bd.get("strain_designation", ""))
        isolates.append({
            "isolate_id": iso_id, "type": "reference", "species": ncbi.get("organism") or organism,
            "source": {"biosample": ncbi.get("biosample")},
            "genome": {"accession": ncbi.get("accession"), "strain": ncbi.get("genome_strain"),
                       "method": "public", "ncbi_bacdive_strain_match": match},
        })
    else:
        isolates.append({"isolate_id": iso_id, "type": "reference", "species": organism,
                         "genome": {"method": "public"}})

    now = datetime.datetime.now(datetime.timezone.utc)
    stamp = now.strftime("%Y-%m-%d")
    snaps = {}
    if ncbi:
        snaps["ncbi"] = str(ncbi.get("retrieved_utc", stamp))
    if bd and bd.get("found"):
        snaps["bacdive"] = str(bd.get("retrieved_utc", stamp))
    if have_wake:
        snaps["kegg"] = stamp
    if not snaps:
        snaps["opus"] = stamp

    doc = {
        "schema_version": SCHEMA_VERSION,
        "run_id": f"opus-{_slug(organism)}-{now.strftime('%Y%m%dT%H%M%SZ')}",
        "parent_run_id": parent_run_id,
        "iteration": iteration,
        "opus_version": be.OPUS_VERSION,
        "created_utc": now.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "db_snapshots": snaps,
        "isolates": isolates,
        "phages": [_phage_entry(ps)] if ps else [],
        "kegg_profile": _kegg_profile(wake_df, state.get("wake_total_strains")),
        "wake_priors": _wake_priors(wake_df, iso_id),
        "design": {
            "objective": {"metric": "net_log10_reduction_vs_phage_only", "direction": "maximize", "timepoint_h": 24},
            "factors": [
                {"name": "conc_mM", "type": "continuous", "range": [0, 50]},
                {"name": "prime_window_h", "type": "continuous", "range": [0, 6]},
                {"name": "moi", "type": "log_continuous", "range": [0.01, 10]},
                {"name": "dosing_order", "type": "categorical",
                 "values": ["wake_first", "simultaneous", "phage_first"]},
            ],
            "constraints": {"max_total_metabolite_mM": 50, "required_controls": DEFAULT_CONTROLS},
            "suggested_runs": [],
        },
    }
    return Round.model_validate(doc).model_dump(mode="json")
