"""Build Gnoto v2.0.0 closed-loop JSON (schema 0.3) and ZIP bundles (formerly OPUS `opus_export.py`).

No Streamlit import here, so it can be unit-tested offline. `state` is any mapping with the
same keys as st.session_state.
"""
from __future__ import annotations
import datetime
import io
import re
import zipfile

import pandas as pd

import bio_engine as be
import gnoto_confirm as gc
from gnoto_schema import Round, SCHEMA_VERSION

DEFAULT_CONTROLS = ["untreated_dormant", "phage_only", "metabolite_only", "osmotic_control"]
_SUBSTRATE_AXES_EXCLUDED = {"Ribosome Dormancy", "Ribosome Rescue"}
DEFAULT_CONTROL_SPECS = {
    "untreated_dormant": "Dormant cells, vehicle only; verify dormancy at t0 (e.g. ATP, regrowth lag) before dosing.",
    "phage_only": "Same phage, MOI and timing as the treatment arm, no metabolite.",
    "metabolite_only": "Same substrate, concentration and window as the treatment arm, no phage.",
    "osmotic_control": "Match each treatment arm's osmolarity, Na+ load and pH (NaCl / non-metabolisable osmolyte, buffered); one per substrate.",
}
_PRIOR_SD = 0.5   # deliberately wide: KO presence is weak evidence of wake response


def _slug(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", (text or "organism").lower()).strip("-")[:40] or "organism"


def _kegg_profile(wake_df, total):
    rows = []
    if wake_df is None or wake_df.empty:
        return rows
    for _, r in wake_df.iterrows():
        n_present = int(str(r["Strains"]).split("/")[0])
        chk = str(r.get("tBLASTn_Checked", "") or "").strip() or None
        bkt = str(r.get("tBLASTn_Bucket", "") or "").strip() or None
        rows.append({
            "gene": r["Gene"], "ko": r["KO_ID"], "axis": r["Substrate_or_Axis"],
            "n_present": n_present, "n_total": int(total or 0),
            "conservation_pct": float(r["Conservation_%"]),
            "tblastn_checked": chk,
            "tblastn_rescued": int(r.get("tBLASTn_Rescued", 0) or 0),
            "tblastn_split_orf": int(r.get("tBLASTn_Split_ORF", 0) or 0),
            "tblastn_contig_break": int(r.get("tBLASTn_Contig_Break", 0) or 0),
            "tblastn_divergent": int(r.get("tBLASTn_Divergent", 0) or 0),
            "tblastn_bucket": bkt,
        })
    return rows


def _effective_support(r) -> float:
    """Fraction of genomes with the primary KO OR a recorded alternative route, whichever is higher."""
    primary = float(r["Conservation_%"])
    alt = str(r.get("Alt_Route_Strains", "") or "")
    try:
        a, b = alt.split("/")
        alt_pct = 100.0 * int(a) / int(b) if int(b) else 0.0
    except ValueError:
        alt_pct = 0.0
    best = max(primary, alt_pct)
    try:
        resc = int(r.get("tBLASTn_Rescued", 0) or 0)
        tot = int(str(r.get("Strains", "")).split("/")[1])
        if resc > 0 and tot > 0:
            best = max(best, min(100.0, primary + 100.0 * resc / tot))
    except (ValueError, IndexError, TypeError):
        pass
    return best


def _wake_priors(wake_df, isolate_id):
    priors = []
    if wake_df is None or wake_df.empty:
        return priors
    for substrate, grp in wake_df.groupby("Substrate_or_Axis", sort=False):
        if substrate in _SUBSTRATE_AXES_EXCLUDED:
            continue
        support = round(float(grp.apply(_effective_support, axis=1).mean()) / 100.0, 3)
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


def _warnings(doc: dict) -> list:
    """Plain-language list of inputs the downstream optimiser should not over-trust."""
    w = []
    for p in doc["phages"]:
        if p["lifestyle"].get("call") == "unverified":
            w.append(f"{p['phage_id']}: lifestyle unverified (no predictor run); a temperate phage would invalidate the wake-then-lyse premise.")
        hp = p.get("hypothetical_cds_pct")
        if hp is not None and hp < 10:
            w.append(f"{p['phage_id']}: only {hp}% of CDS are hypothetical/unnamed because the GenBank record is heavily curated; this says nothing about how many functions are actually known (re-annotate with Pharokka/PHROGs).")
        if p.get("dormancy_phenotype") == "unknown":
            w.append(f"{p['phage_id']}: ability to infect dormant cells is unknown.")
    for i in doc["isolates"]:
        if not i.get("dormancy_model"):
            w.append(f"{i['isolate_id']}: dormancy_model not set; define and verify how dormant cells are made.")
        if i.get("genome", {}).get("ncbi_bacdive_strain_match") is False:
            w.append(f"{i['isolate_id']}: NCBI genome strain != BacDive strain; BacDive phenotypes may not describe this genome.")
    for k in doc["kegg_profile"]:
        if 0 < k["conservation_pct"] < 100:
            chk = k.get("tblastn_checked")
            resc = int(k.get("tblastn_rescued") or 0)
            spl = int(k.get("tblastn_split_orf") or 0)
            brk = int(k.get("tblastn_contig_break") or 0)
            div = int(k.get("tblastn_divergent") or 0)
            if not chk:
                w.append(f"{k['gene']} ({k['ko']}) present in {k['n_present']}/{k['n_total']} genomes: may be an annotation/gene-call gap, not true loss.")
            else:
                if spl > 0:
                    w.append(f"{k['gene']} ({k['ko']}): tBLASTn found {spl} split/truncated ORF hit(s) (best HSP <85% query coverage) — probable frameshift/indel or pseudogene; not counted as intact rescue.")
                if brk > 0:
                    w.append(f"{k['gene']} ({k['ko']}): tBLASTn found {brk} contig-break hit(s) (<=75 bp from contig edge) — probable assembly break, not gene loss; not counted as intact rescue.")
                if div > 0:
                    w.append(f"{k['gene']} ({k['ko']}): tBLASTn found {div} single-HSP divergent homolog(s) (35-70% ID, qcovhsp>=35%, E<=1e-3); probable paralog, not counted as rescued.")
                if k["n_present"] + resc < k["n_total"] and spl == 0 and brk == 0 and div == 0:
                    w.append(f"{k['gene']} ({k['ko']}) remains absent in {k['n_total'] - k['n_present'] - resc}/{k['n_total']} genomes even after tBLASTn ({chk}): consistent with true lineage-level loss.")
    if doc["kegg_profile"]:
        n = doc["kegg_profile"][0]["n_total"]
        w.append(f"KEGG profile is species-level over {n} genomes; presence of a catabolic KO is not proof the substrate wakes dormant cells.")
    if doc["wake_priors"]:
        w.append("Priors are KO-support fractions, not effect sizes; substrate concentrations are unset (conc_mM null) and must be chosen in suggested_runs.")
    return w


def build_round(state, *, parent_run_id=None, iteration=1) -> dict:
    """Return a schema-0.3 dict, validated. Raises ValueError if there is nothing to export."""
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
        snaps["gnoto"] = stamp

    doc = {
        "schema_version": SCHEMA_VERSION,
        "run_id": f"gnoto-{_slug(organism)}-{now.strftime('%Y%m%dT%H%M%SZ')}",
        "parent_run_id": parent_run_id,
        "iteration": iteration,
        "gnoto_version": be.GNOTO_VERSION,
        "former_name": "OPUS",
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
            "constraints": {"max_total_metabolite_mM": 50, "required_controls": DEFAULT_CONTROLS,
                            "control_specs": DEFAULT_CONTROL_SPECS},
            "suggested_runs": [],
        },
    }
    doc["warnings"] = _warnings(doc)
    return Round.model_validate(doc).model_dump(mode="json")


# ------------------------------------------------------------------------------------------------
# tBLASTn Filter Report helpers (new downloadable file in ZIP)
# ------------------------------------------------------------------------------------------------
def build_tblastn_filter_csv(confirm_df: pd.DataFrame) -> str:
    """Serialize the machine-readable tBLASTn filter audit report CSV."""
    if confirm_df is None or confirm_df.empty:
        return "tBLASTn confirmation has not been run for this organism.\n"
    rep = gc.build_filter_report_df(confirm_df)
    return rep.to_csv(index=False)


# ------------------------------------------------------------------------------------------------
# All-organism batch export
# ------------------------------------------------------------------------------------------------
def cross_organism_long(results: list) -> pd.DataFrame:
    """One row per organism x KO gene, from every successful run."""
    rows = []
    for r in results:
        wdf = r.get("wake_df")
        if wdf is None or len(wdf) == 0:
            continue
        for _, x in wdf.iterrows():
            rows.append({
                "Organism": r.get("organism", r.get("label", "")),
                "Substrate_or_Axis": x["Substrate_or_Axis"], "Gene": x["Gene"], "KO_ID": x["KO_ID"],
                "Strains": x["Strains"], "Conservation_%": x["Conservation_%"],
                "Route_Call": x.get("Route_Call", ""), "Alt_Route_Strains": x.get("Alt_Route_Strains", ""),
                "tBLASTn_Checked": x.get("tBLASTn_Checked", ""),
                "tBLASTn_Rescued": x.get("tBLASTn_Rescued", 0),
                "tBLASTn_Split_ORF": x.get("tBLASTn_Split_ORF", 0),
                "tBLASTn_Contig_Break": x.get("tBLASTn_Contig_Break", 0),
                "tBLASTn_Divergent": x.get("tBLASTn_Divergent", 0),
                "tBLASTn_Bucket": x.get("tBLASTn_Bucket", ""),
            })
    return pd.DataFrame(rows)


def cross_organism_matrix(results: list) -> pd.DataFrame:
    """Genes as rows, organisms as columns, cell = % of KEGG genomes with the primary KO,
    plus '(alt N%)' and tBLASTn rescue / split / contig-break adjustments."""
    long = cross_organism_long(results)
    if long.empty:
        return pd.DataFrame()

    def cell(x):
        txt = f"{float(x['Conservation_%']):g}"
        alt = str(x.get("Alt_Route_Strains", "") or "")
        if "/" in alt:
            a, b = alt.split("/")
            if b.isdigit() and int(b) and a.isdigit() and int(a):
                txt += f" (alt {100.0 * int(a) / int(b):.0f})"
        try:
            resc = int(x.get("tBLASTn_Rescued", 0) or 0)
        except (ValueError, TypeError):
            resc = 0
        try:
            spl = int(x.get("tBLASTn_Split_ORF", 0) or 0)
        except (ValueError, TypeError):
            spl = 0
        try:
            brk = int(x.get("tBLASTn_Contig_Break", 0) or 0)
        except (ValueError, TypeError):
            brk = 0
        adj = ""
        try:
            have, tot = (int(v) for v in str(x.get("Strains", "")).split("/"))
            if resc > 0 and tot:
                adj = f"{100.0 * min(have + resc, tot) / tot:.1f}"
        except (ValueError, TypeError):
            pass
        base = f"{txt} -> {adj}" if adj else txt
        tags = []
        if resc > 0:
            tags.append(f"+{resc}")
        if spl > 0:
            tags.append(f"{spl} split")
        if brk > 0:
            tags.append(f"{brk} break")
        if tags:
            return f"{base} (tBLASTn {', '.join(tags)})"
        return base

    long = long.drop_duplicates(subset=["Organism", "Substrate_or_Axis", "Gene"], keep="first").copy()
    long["cell"] = long.apply(cell, axis=1)
    order = list(dict.fromkeys(zip(long["Substrate_or_Axis"], long["Gene"])))
    mat = long.pivot(index=["Substrate_or_Axis", "Gene"], columns="Organism", values="cell")
    mat = mat.reindex(pd.MultiIndex.from_tuples(order, names=["Substrate_or_Axis", "Gene"]))
    cols = list(dict.fromkeys(long["Organism"]))
    return mat[cols].fillna("n/a").reset_index()


def batch_summary_markdown(results: list, version: str, stamp: str) -> str:
    lines = [
        f"# Gnoto {version} — all-organism scan",
        f"- **Provenance:** Formerly OPUS 1.6.3 (Gnoto v{version} applies single-HSP `DIVERGENT` `qcovhsp >= 35%`, `E <= 1e-3`, and 7-outcome `CONTIG_BREAK` filtering).",
        f"- Generated: {stamp}",
        "- Each organism ran the complete search (all tabs) followed by the online UniProt + KEGG cross-check.",
        "- Where BLAST+ was available, KOs that KEGG finds in only some (or zero) genomes were searched by tBLASTn in raw DNA (per-genome results in `tblastn_results.csv`; filter audit in `tblastn_filter_report.csv` and embedded in each `dossier.md` Section 2b).",
        "- PASS = no contradiction found by an independent check; it is not experimental proof.", "",
        "| Organism | FAIL | WARN | PASS | INFO | SKIP | Online cross-check | tBLASTn | Note |",
        "|:--|--:|--:|--:|--:|--:|:--|:--|:--|",
    ]
    for r in results:
        name = r.get("organism") or r.get("label", "?")
        if r.get("error"):
            lines.append(f"| {name} | - | - | - | - | - | not run | not run | FAILED: {r['error']} |")
            continue
        c = r.get("counts", {})
        note = "; ".join(r.get("notes", [])) or ""
        lines.append(f"| {name} | {c.get('FAIL', 0)} | {c.get('WARN', 0)} | {c.get('PASS', 0)} | {c.get('INFO', 0)} | "
                     f"{c.get('SKIP', 0)} | {'yes' if r.get('online_ran') else 'no'} | {r.get('confirm_status', 'no')} | {note} |")
    lines += [
        "",
        "Files: `01_cross_organism_KO_matrix.csv` (read this first), `02_cross_organism_KO_long.csv`, "
        "`03_tblastn_filter_summary.csv` (consolidated tBLASTn filter audit across organisms), and one folder per organism "
        "with `dossier.md` (Section 2b includes tBLASTn filter results), `ko_table.csv`, `tblastn_results.csv`, "
        "`tblastn_filter_report.csv`, `closedloop.json`, and `sequences.fasta`.",
        "",
        "Read FAIL rows first, then WARN rows, in each organism's dossier (section 0).",
    ]
    return "\n".join(lines) + "\n"


def _combined_filter_summary(results: list) -> str:
    frames = []
    for r in results:
        if r.get("error"):
            continue
        fcsv = r.get("tblastn_filter_csv", "")
        if not fcsv or "has not been run" in fcsv:
            continue
        try:
            df = pd.read_csv(io.StringIO(fcsv))
            if not df.empty:
                df.insert(0, "Organism", r.get("organism") or r.get("label", ""))
                frames.append(df)
        except Exception:
            continue
    if not frames:
        return "No tBLASTn filter audit rows recorded.\n"
    return pd.concat(frames, ignore_index=True).to_csv(index=False)


def build_batch_zip(results: list, version: str, stamp: str) -> bytes:
    """Zip of every organism's dossier/table/tBLASTn/filter-report/JSON/FASTA plus cross-organism summaries."""
    root = f"Gnoto_v{version}_AllOrganisms_{stamp[:10]}"
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr(f"{root}/00_SUMMARY.md", batch_summary_markdown(results, version, stamp))
        mat = cross_organism_matrix(results)
        z.writestr(f"{root}/01_cross_organism_KO_matrix.csv", mat.to_csv(index=False) if not mat.empty else "No successful runs\n")
        long = cross_organism_long(results)
        z.writestr(f"{root}/02_cross_organism_KO_long.csv", long.to_csv(index=False) if not long.empty else "No successful runs\n")
        z.writestr(f"{root}/03_tblastn_filter_summary.csv", _combined_filter_summary(results))
        used = set()
        for r in results:
            if r.get("error"):
                continue
            slug = _slug(r.get("organism") or r.get("label"))
            while slug in used:
                slug += "-2"
            used.add(slug)
            z.writestr(f"{root}/{slug}/dossier.md", r.get("dossier_md", ""))
            if r.get("table_csv"):
                z.writestr(f"{root}/{slug}/ko_table.csv", r["table_csv"])
            if r.get("tblastn_csv"):
                z.writestr(f"{root}/{slug}/tblastn_results.csv", r["tblastn_csv"])
            if r.get("tblastn_filter_csv"):
                z.writestr(f"{root}/{slug}/tblastn_filter_report.csv", r["tblastn_filter_csv"])
            elif r.get("tblastn_csv"):
                try:
                    cdf = pd.read_csv(io.StringIO(r["tblastn_csv"]))
                    z.writestr(f"{root}/{slug}/tblastn_filter_report.csv", build_tblastn_filter_csv(cdf))
                except Exception:
                    pass
            if r.get("json_text"):
                z.writestr(f"{root}/{slug}/closedloop.json", r["json_text"])
            if r.get("fasta"):
                z.writestr(f"{root}/{slug}/sequences.fasta", r["fasta"])
    return buf.getvalue()


def build_organism_zip(
    organism: str,
    version: str,
    stamp: str,
    dossier_md: str,
    ko_csv: str = "",
    tblastn_csv: str = "",
    tblastn_filter_csv: str = "",
    json_text: str = "",
    fasta: str = "",
) -> bytes:
    """One-tap package for the CURRENT organism:
    dossier.md (includes tBLASTn filter results in Section 2b), ko_table.csv, tblastn_results.csv,
    tblastn_filter_report.csv (new dedicated filter audit CSV), closedloop.json, sequences.fasta.
    """
    root = f"Gnoto_v{version}_{_slug(organism)}_{stamp[:10]}"
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr(f"{root}/dossier.md", dossier_md)
        if ko_csv:
            z.writestr(f"{root}/ko_table.csv", ko_csv)
        z.writestr(f"{root}/tblastn_results.csv",
                   tblastn_csv if tblastn_csv else "tBLASTn confirmation has not been run for this organism.\n")
        if tblastn_filter_csv:
            filter_payload = tblastn_filter_csv
        elif tblastn_csv:
            try:
                cdf = pd.read_csv(io.StringIO(tblastn_csv))
                filter_payload = build_tblastn_filter_csv(cdf)
            except Exception:
                filter_payload = "Could not derive filter report from tblastn_results.csv.\n"
        else:
            filter_payload = "tBLASTn confirmation has not been run for this organism.\n"
        z.writestr(f"{root}/tblastn_filter_report.csv", filter_payload)
        if json_text:
            z.writestr(f"{root}/closedloop.json", json_text)
        if fasta:
            z.writestr(f"{root}/sequences.fasta", fasta)
    return buf.getvalue()
