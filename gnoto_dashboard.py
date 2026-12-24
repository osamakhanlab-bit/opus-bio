"""Gnoto v2.2.0 — Obsidian Black Research Summary Visual Board Engine.

Aggregates multi-species Gnoto sweeps (from live session/batch runs, uploaded Gnoto
ZIP/CSV exports, or the verified 6-pathogen 221-genome baseline) alongside Phase 2
synthetic control scorecards into publication-grade KPIs, Obsidian-Black Plotly figures,
styled dark HTML summary tables, Sheet 1 protocol logs, and an executive Markdown summary.

Zero Streamlit dependency so every calculation and chart builder is unit-testable offline.
"""
from __future__ import annotations

import html
import io
import zipfile
from typing import Optional

import pandas as pd
import plotly.express as px
import plotly.graph_objects as go

DASHBOARD_VERSION = "2.2.0"

# Cleanroom Light Palette (used when dark_mode=False, e.g. Tab 06 light mode)
BUCKET_COLORS_LIGHT = {
    "INTACT_SHORT_ORF": "#1d4ed8",      # Deep blue — short-ORF annotation rescue
    "INTACT_STANDARD_ORF": "#0284c7",   # Cyan-blue — standard-ORF rescue
    "SPLIT_ORF": "#d97706",             # Amber — frameshift / internal stop
    "CONTIG_BREAK": "#ea580c",          # Orange — assembly contig edge break
    "DIVERGENT": "#7c3aed",             # Violet — paralog / divergent homolog excluded
    "WEAK_HIT": "#94a3b8",              # Slate — noise / below-threshold
    "NO_HIT": "#cbd5e1",                # Light slate — true absence
}

# Luminous Obsidian Dark Palette (default for Tab 07 pitch-black Research Summary)
BUCKET_COLORS_DARK = {
    "INTACT_SHORT_ORF": "#38bdf8",      # Electric sky-cyan — short-ORF rescue
    "INTACT_STANDARD_ORF": "#10b981",   # Luminous emerald — standard-ORF rescue
    "SPLIT_ORF": "#f59e0b",             # Warm amber — frameshift / internal stop
    "CONTIG_BREAK": "#fb7185",          # Coral rose — assembly contig edge break
    "DIVERGENT": "#a78bfa",             # Soft neon violet — paralog excluded
    "WEAK_HIT": "#475569",              # Graphite slate — filtered noise
    "NO_HIT": "#1e293b",                # Deep charcoal — true absence
}

# Backward-compatible alias
BUCKET_COLORS = BUCKET_COLORS_DARK

DARK_HEATMAP_SCALE = [
    [0.00, "#0b0d14"],
    [0.20, "#111b2e"],
    [0.50, "#0c4a6e"],
    [0.80, "#0284c7"],
    [1.00, "#38bdf8"],
]

DARK_CM_SCALE = [
    [0.00, "#0b0d14"],
    [0.30, "#12263f"],
    [0.65, "#0369a1"],
    [1.00, "#38bdf8"],
]

BUCKET_ORDER = [
    "INTACT_SHORT_ORF",
    "INTACT_STANDARD_ORF",
    "SPLIT_ORF",
    "CONTIG_BREAK",
    "DIVERGENT",
    "WEAK_HIT",
    "NO_HIT",
]

TOOLCHAIN_ITEMS = [
    {"Tool": "NCBI Datasets v2", "Role": "Reference genomes, accessions & FASTA downloads", "Layer": "Genomics", "Accent": "#38bdf8"},
    {"Tool": "KEGG REST API", "Role": "Ortholog (KO) conservation across complete genomes", "Layer": "Pathways", "Accent": "#60a5fa"},
    {"Tool": "BacDive API v2", "Role": "Strain-tagged morphology, BSL & carbon phenotypes", "Layer": "Phenotype", "Accent": "#10b981"},
    {"Tool": "NCBI BLAST+ (tBLASTn)", "Role": "Six-frame DNA rescue & 7-bucket filter audit", "Layer": "Confirmation", "Accent": "#22d3ee"},
    {"Tool": "UniProt Cross-Check", "Role": "Independent locus product & length verification", "Layer": "Audit", "Accent": "#a78bfa"},
    {"Tool": "Phase 2 Controls", "Role": "In-silico perturbation sensitivity & specificity", "Layer": "Validation", "Accent": "#f59e0b"},
    {"Tool": "Primer3", "Role": "GC-balanced wet-lab PCR validation assays", "Layer": "Wet-Lab", "Accent": "#fb7185"},
]

# Verified 6-Pathogen 221-Genome Baseline (Gnoto v2.0.0 sweep, 2026-12-23 17:10 UTC)
BASELINE_SPECIES_SUMMARY = [
    {
        "Organism": "Pseudomonas aeruginosa", "KEGG_Genomes": 22, "All_Complete": "Yes (structural 0)",
        "KOs_Variable": 3, "KOs_Absent": 0, "Missing_Searched": 11, "Controls_Passed": "3/3",
        "INTACT_SHORT_ORF": 9, "INTACT_STANDARD_ORF": 0, "CONTIG_BREAK": 0, "SPLIT_ORF": 0,
        "DIVERGENT": 2, "WEAK_HIT": 0, "NO_HIT": 0, "Reclassified_vs_Legacy": 0,
        "FAIL": 0, "WARN": 4, "PASS": 74, "Rescued_Genes": "rmf (+9)",
    },
    {
        "Organism": "Acinetobacter baumannii", "KEGG_Genomes": 22, "All_Complete": "Yes (structural 0)",
        "KOs_Variable": 1, "KOs_Absent": 3, "Missing_Searched": 10, "Controls_Passed": "4/4",
        "INTACT_SHORT_ORF": 0, "INTACT_STANDARD_ORF": 0, "CONTIG_BREAK": 0, "SPLIT_ORF": 0,
        "DIVERGENT": 4, "WEAK_HIT": 6, "NO_HIT": 0, "Reclassified_vs_Legacy": 4,
        "FAIL": 0, "WARN": 6, "PASS": 57, "Rescued_Genes": "None",
    },
    {
        "Organism": "Escherichia coli", "KEGG_Genomes": 64, "All_Complete": "Mostly complete (1 scaffold)",
        "KOs_Variable": 2, "KOs_Absent": 1, "Missing_Searched": 19, "Controls_Passed": "3/3",
        "INTACT_SHORT_ORF": 15, "INTACT_STANDARD_ORF": 1, "CONTIG_BREAK": 0, "SPLIT_ORF": 0,
        "DIVERGENT": 3, "WEAK_HIT": 0, "NO_HIT": 0, "Reclassified_vs_Legacy": 0,
        "FAIL": 0, "WARN": 4, "PASS": 69, "Rescued_Genes": "rmf (+15), dctA (+1)",
    },
    {
        "Organism": "Klebsiella pneumoniae", "KEGG_Genomes": 26, "All_Complete": "Yes (structural 0)",
        "KOs_Variable": 1, "KOs_Absent": 1, "Missing_Searched": 12, "Controls_Passed": "2/2",
        "INTACT_SHORT_ORF": 9, "INTACT_STANDARD_ORF": 0, "CONTIG_BREAK": 0, "SPLIT_ORF": 0,
        "DIVERGENT": 3, "WEAK_HIT": 0, "NO_HIT": 0, "Reclassified_vs_Legacy": 0,
        "FAIL": 0, "WARN": 5, "PASS": 67, "Rescued_Genes": "rmf (+9)",
    },
    {
        "Organism": "Staphylococcus aureus", "KEGG_Genomes": 53, "All_Complete": "Yes (structural 0)",
        "KOs_Variable": 0, "KOs_Absent": 6, "Missing_Searched": 18, "Controls_Passed": "6/6",
        "INTACT_SHORT_ORF": 0, "INTACT_STANDARD_ORF": 0, "CONTIG_BREAK": 0, "SPLIT_ORF": 0,
        "DIVERGENT": 6, "WEAK_HIT": 12, "NO_HIT": 0, "Reclassified_vs_Legacy": 1,
        "FAIL": 0, "WARN": 5, "PASS": 42, "Rescued_Genes": "None",
    },
    {
        "Organism": "Mycobacterium tuberculosis", "KEGG_Genomes": 34, "All_Complete": "Yes (case studies)",
        "KOs_Variable": 4, "KOs_Absent": 5, "Missing_Searched": 25, "Controls_Passed": "9/9",
        "INTACT_SHORT_ORF": 0, "INTACT_STANDARD_ORF": 5, "CONTIG_BREAK": 0, "SPLIT_ORF": 5,
        "DIVERGENT": 3, "WEAK_HIT": 12, "NO_HIT": 0, "Reclassified_vs_Legacy": 3,
        "FAIL": 0, "WARN": 7, "PASS": 47, "Rescued_Genes": "dctA (+4), dadX (+1)",
    },
]

# Verified 6-pathogen x 9-gene conservation & rescue matrix (Gnoto v2.0.0)
BASELINE_GENE_MATRIX = [
    ("Pseudomonas aeruginosa", "dctA", 100.0, 0, 0),
    ("Pseudomonas aeruginosa", "aceE", 100.0, 0, 0),
    ("Pseudomonas aeruginosa", "dadX", 100.0, 0, 0),
    ("Pseudomonas aeruginosa", "dadA", 100.0, 0, 0),
    ("Pseudomonas aeruginosa", "mtlK", 95.5, 0, 0),
    ("Pseudomonas aeruginosa", "mtlD", 95.5, 0, 0),
    ("Pseudomonas aeruginosa", "hpf", 100.0, 0, 0),
    ("Pseudomonas aeruginosa", "rmf", 59.1, 9, 0),
    ("Pseudomonas aeruginosa", "hflX", 100.0, 0, 0),
    ("Acinetobacter baumannii", "dctA", 95.5, 0, 0),
    ("Acinetobacter baumannii", "aceE", 100.0, 0, 0),
    ("Acinetobacter baumannii", "dadX", 100.0, 0, 0),
    ("Acinetobacter baumannii", "dadA", 100.0, 0, 0),
    ("Acinetobacter baumannii", "mtlK", 0.0, 0, 0),
    ("Acinetobacter baumannii", "mtlD", 0.0, 0, 0),
    ("Acinetobacter baumannii", "hpf", 100.0, 0, 0),
    ("Acinetobacter baumannii", "rmf", 0.0, 0, 0),
    ("Acinetobacter baumannii", "hflX", 100.0, 0, 0),
    ("Escherichia coli", "dctA", 98.4, 1, 0),
    ("Escherichia coli", "aceE", 100.0, 0, 0),
    ("Escherichia coli", "dadX", 100.0, 0, 0),
    ("Escherichia coli", "dadA", 100.0, 0, 0),
    ("Escherichia coli", "mtlK", 100.0, 0, 0),
    ("Escherichia coli", "mtlD", 0.0, 0, 0),
    ("Escherichia coli", "hpf", 100.0, 0, 0),
    ("Escherichia coli", "rmf", 76.6, 15, 0),
    ("Escherichia coli", "hflX", 100.0, 0, 0),
    ("Klebsiella pneumoniae", "dctA", 100.0, 0, 0),
    ("Klebsiella pneumoniae", "aceE", 100.0, 0, 0),
    ("Klebsiella pneumoniae", "dadX", 100.0, 0, 0),
    ("Klebsiella pneumoniae", "dadA", 100.0, 0, 0),
    ("Klebsiella pneumoniae", "mtlK", 100.0, 0, 0),
    ("Klebsiella pneumoniae", "mtlD", 0.0, 0, 0),
    ("Klebsiella pneumoniae", "hpf", 100.0, 0, 0),
    ("Klebsiella pneumoniae", "rmf", 65.4, 9, 0),
    ("Klebsiella pneumoniae", "hflX", 100.0, 0, 0),
    ("Staphylococcus aureus", "dctA", 0.0, 0, 0),
    ("Staphylococcus aureus", "aceE", 0.0, 0, 0),
    ("Staphylococcus aureus", "dadX", 100.0, 0, 0),
    ("Staphylococcus aureus", "dadA", 0.0, 0, 0),
    ("Staphylococcus aureus", "mtlK", 0.0, 0, 0),
    ("Staphylococcus aureus", "mtlD", 0.0, 0, 0),
    ("Staphylococcus aureus", "hpf", 100.0, 0, 0),
    ("Staphylococcus aureus", "rmf", 0.0, 0, 0),
    ("Staphylococcus aureus", "hflX", 100.0, 0, 0),
    ("Mycobacterium tuberculosis", "dctA", 79.4, 4, 3),
    ("Mycobacterium tuberculosis", "aceE", 97.1, 0, 1),
    ("Mycobacterium tuberculosis", "dadX", 97.1, 1, 0),
    ("Mycobacterium tuberculosis", "dadA", 0.0, 0, 0),
    ("Mycobacterium tuberculosis", "mtlK", 0.0, 0, 0),
    ("Mycobacterium tuberculosis", "mtlD", 0.0, 0, 0),
    ("Mycobacterium tuberculosis", "hpf", 0.0, 0, 0),
    ("Mycobacterium tuberculosis", "rmf", 0.0, 0, 0),
    ("Mycobacterium tuberculosis", "hflX", 97.1, 0, 1),
]


def load_verified_baseline() -> dict:
    """Return the pre-loaded 6-pathogen, 221-genome Gnoto baseline dataset."""
    sp_df = pd.DataFrame(BASELINE_SPECIES_SUMMARY)
    gm_df = pd.DataFrame(
        BASELINE_GENE_MATRIX,
        columns=["Organism", "Gene", "KEGG_Conservation_%", "tBLASTn_Rescued", "tBLASTn_Split_ORF"],
    )
    gen_map = dict(zip(sp_df["Organism"], sp_df["KEGG_Genomes"]))
    gm_df["Effective_%"] = gm_df.apply(
        lambda r: round(min(100.0, r["KEGG_Conservation_%"] + 100.0 * r["tBLASTn_Rescued"] / max(gen_map.get(r["Organism"], 1), 1)), 1),
        axis=1,
    )
    return {
        "source_label": "Verified 6-Pathogen Baseline (Gnoto v2.0.0, 2026-12-23)",
        "species_df": sp_df,
        "gene_df": gm_df,
    }


def _parse_bucket_counts_from_filter_df(fdf: pd.DataFrame) -> dict[str, dict]:
    """Summarize a consolidated `03_tblastn_filter_summary.csv` or per-organism filter CSV."""
    out: dict[str, dict] = {}
    if fdf is None or fdf.empty:
        return out
    df = fdf.copy()
    if "Organism" not in df.columns:
        df["Organism"] = "Active Organism"
    for org, grp in df.groupby("Organism", sort=False):
        ctl = grp[grp["Role"] == "control"] if "Role" in grp.columns else pd.DataFrame()
        ctl_pass = int((ctl["Call"] == "HIT").sum()) if not ctl.empty and "Call" in ctl.columns else 0
        miss = grp[(grp["Role"] == "missing") & (~grp["Call"].isin(["NOT_SEARCHED", "ERROR", "NO_ASSEMBLY"]))] if "Role" in grp.columns else grp
        bcol = "Bucket" if "Bucket" in miss.columns else "Call"
        counts = {b: int((miss[bcol] == b).sum()) for b in BUCKET_ORDER}
        reclass = int(miss["Reclassified_vs_Legacy"].fillna(False).astype(bool).sum()) if "Reclassified_vs_Legacy" in miss.columns else 0
        resc_sub = miss[miss["Call"] == "HIT"] if "Call" in miss.columns else pd.DataFrame()
        if not resc_sub.empty and "Gene" in resc_sub.columns:
            gcounts = resc_sub["Gene"].value_counts()
            resc_str = ", ".join(f"{g} (+{c})" for g, c in gcounts.items())
        else:
            resc_str = "None"
        out[str(org)] = {
            "Missing_Searched": int(len(miss)),
            "Controls_Passed": f"{ctl_pass}/{len(ctl)}" if len(ctl) else "n/a",
            **counts,
            "Reclassified_vs_Legacy": reclass,
            "Rescued_Genes": resc_str,
        }
    return out


def parse_uploaded_exports(
    *,
    zip_bytes: Optional[bytes] = None,
    ko_long_df: Optional[pd.DataFrame] = None,
    filter_summary_df: Optional[pd.DataFrame] = None,
) -> dict:
    """Ingest a Gnoto AllOrganisms ZIP or individual CSVs into the Research Summary schema."""
    if zip_bytes:
        with zipfile.ZipFile(io.BytesIO(zip_bytes)) as zf:
            names = zf.namelist()
            if ko_long_df is None:
                kl = [n for n in names if n.endswith("02_cross_organism_KO_long.csv") or n.endswith("ko_table.csv")]
                if kl:
                    frames = [pd.read_csv(io.BytesIO(zf.read(n))) for n in kl]
                    ko_long_df = pd.concat(frames, ignore_index=True)
            if filter_summary_df is None:
                fs = [n for n in names if n.endswith("03_tblastn_filter_summary.csv")]
                if fs:
                    filter_summary_df = pd.read_csv(io.BytesIO(zf.read(fs[0])))
                else:
                    per_org = [n for n in names if n.endswith("tblastn_filter_report.csv")]
                    if per_org:
                        frames = []
                        for n in per_org:
                            d = pd.read_csv(io.BytesIO(zf.read(n)))
                            if "Organism" not in d.columns:
                                parts = n.split("/")
                                d["Organism"] = parts[-2] if len(parts) >= 2 else "Organism"
                            frames.append(d)
                        filter_summary_df = pd.concat(frames, ignore_index=True)

    return build_summary_from_tables(
        ko_long_df=ko_long_df,
        filter_summary_df=filter_summary_df,
        source_label="Uploaded Gnoto Export",
    )


def build_summary_from_tables(
    ko_long_df: Optional[pd.DataFrame] = None,
    filter_summary_df: Optional[pd.DataFrame] = None,
    batch_results: Optional[list] = None,
    source_label: str = "Live Gnoto Session",
) -> dict:
    """Build normalized `species_df` and `gene_df` from live session tables or uploaded CSVs."""
    filter_map = _parse_bucket_counts_from_filter_df(filter_summary_df)
    verify_map: dict[str, dict] = {}
    if batch_results:
        for r in batch_results:
            if r.get("error"):
                continue
            org = str(r.get("organism") or r.get("label") or "")
            c = r.get("counts") or {}
            verify_map[org] = {"FAIL": int(c.get("FAIL", 0)), "WARN": int(c.get("WARN", 0)), "PASS": int(c.get("PASS", 0))}

    sp_rows = []
    gene_rows = []

    if ko_long_df is not None and not ko_long_df.empty:
        df = ko_long_df.copy()
        if "Organism" not in df.columns:
            df["Organism"] = "Active Organism"
        for org, grp in df.groupby("Organism", sort=False):
            org_s = str(org)
            tot_g = 0
            if "Strains" in grp.columns:
                for val in grp["Strains"].dropna().astype(str):
                    if "/" in val and val.split("/")[1].isdigit():
                        tot_g = max(tot_g, int(val.split("/")[1]))
            pcts = pd.to_numeric(grp["Conservation_%"], errors="coerce").fillna(0.0)
            kos_var = int(((pcts > 0.0) & (pcts < 100.0)).sum())
            kos_abs = int((pcts == 0.0).sum())

            fm = filter_map.get(org_s, {})
            vm = verify_map.get(org_s, {})

            intact_short = fm.get("INTACT_SHORT_ORF", 0)
            intact_std = fm.get("INTACT_STANDARD_ORF", 0)
            split_orf = fm.get("SPLIT_ORF", int(pd.to_numeric(grp.get("tBLASTn_Split_ORF", 0), errors="coerce").fillna(0).sum()))
            contig_brk = fm.get("CONTIG_BREAK", int(pd.to_numeric(grp.get("tBLASTn_Contig_Break", 0), errors="coerce").fillna(0).sum()))
            divergent = fm.get("DIVERGENT", int(pd.to_numeric(grp.get("tBLASTn_Divergent", 0), errors="coerce").fillna(0).sum()))
            weak_hit = fm.get("WEAK_HIT", 0)
            no_hit = fm.get("NO_HIT", 0)

            if not fm and "tBLASTn_Bucket" in grp.columns:
                for txt in grp["tBLASTn_Bucket"].dropna().astype(str):
                    for part in txt.split(","):
                        if ":" in part:
                            k, v = part.strip().split(":", 1)
                            if v.strip().isdigit():
                                iv = int(v.strip())
                                if k == "INTACT_SHORT_ORF":
                                    intact_short += iv
                                elif k == "INTACT_STANDARD_ORF":
                                    intact_std += iv
                                elif k == "WEAK_HIT":
                                    weak_hit += iv
                                elif k == "NO_HIT":
                                    no_hit += iv

            resc_genes = fm.get("Rescued_Genes")
            if not resc_genes:
                parts = []
                for _, rr in grp.iterrows():
                    rc = int(pd.to_numeric(rr.get("tBLASTn_Rescued", 0), errors="coerce") or 0)
                    if rc > 0:
                        parts.append(f"{rr['Gene']} (+{rc})")
                resc_genes = ", ".join(parts) if parts else "None"

            sp_rows.append({
                "Organism": org_s,
                "KEGG_Genomes": tot_g,
                "All_Complete": "Check assembly_level",
                "KOs_Variable": kos_var,
                "KOs_Absent": kos_abs,
                "Missing_Searched": fm.get("Missing_Searched", intact_short + intact_std + split_orf + contig_brk + divergent + weak_hit + no_hit),
                "Controls_Passed": fm.get("Controls_Passed", "n/a"),
                "INTACT_SHORT_ORF": intact_short,
                "INTACT_STANDARD_ORF": intact_std,
                "CONTIG_BREAK": contig_brk,
                "SPLIT_ORF": split_orf,
                "DIVERGENT": divergent,
                "WEAK_HIT": weak_hit,
                "NO_HIT": no_hit,
                "Reclassified_vs_Legacy": fm.get("Reclassified_vs_Legacy", 0),
                "FAIL": vm.get("FAIL", 0),
                "WARN": vm.get("WARN", 0),
                "PASS": vm.get("PASS", 0),
                "Rescued_Genes": resc_genes,
            })

            for _, rr in grp.iterrows():
                kegg_p = float(pd.to_numeric(rr.get("Conservation_%", 0.0), errors="coerce") or 0.0)
                rc = int(pd.to_numeric(rr.get("tBLASTn_Rescued", 0), errors="coerce") or 0)
                sp_c = int(pd.to_numeric(rr.get("tBLASTn_Split_ORF", 0), errors="coerce") or 0)
                eff = round(min(100.0, kegg_p + (100.0 * rc / tot_g if tot_g else 0.0)), 1)
                gene_rows.append({
                    "Organism": org_s,
                    "Gene": str(rr["Gene"]),
                    "KEGG_Conservation_%": kegg_p,
                    "tBLASTn_Rescued": rc,
                    "tBLASTn_Split_ORF": sp_c,
                    "Effective_%": eff,
                })

    return {
        "source_label": source_label,
        "species_df": pd.DataFrame(sp_rows),
        "gene_df": pd.DataFrame(gene_rows),
    }


def compute_board_kpis(species_df: pd.DataFrame) -> dict:
    if species_df is None or species_df.empty:
        return {
            "n_species": 0, "total_genomes": 0, "total_searched": 0,
            "total_rescued": 0, "short_orf_rescued": 0, "std_orf_rescued": 0,
            "split_orf": 0, "contig_break": 0, "divergent": 0, "weak_hit": 0, "no_hit": 0,
            "reclassified": 0, "total_fail": 0, "total_warn": 0, "total_pass": 0,
        }
    s = lambda col: int(pd.to_numeric(species_df[col], errors="coerce").fillna(0).sum()) if col in species_df.columns else 0
    short_r = s("INTACT_SHORT_ORF")
    std_r = s("INTACT_STANDARD_ORF")
    return {
        "n_species": int(len(species_df)),
        "total_genomes": s("KEGG_Genomes"),
        "total_searched": s("Missing_Searched"),
        "total_rescued": short_r + std_r,
        "short_orf_rescued": short_r,
        "std_orf_rescued": std_r,
        "split_orf": s("SPLIT_ORF"),
        "contig_break": s("CONTIG_BREAK"),
        "divergent": s("DIVERGENT"),
        "weak_hit": s("WEAK_HIT"),
        "no_hit": s("NO_HIT"),
        "reclassified": s("Reclassified_vs_Legacy"),
        "total_fail": s("FAIL"),
        "total_warn": s("WARN"),
        "total_pass": s("PASS"),
    }


# ---------------------------------------------------------------------------
# Plotly Chart Builders (Obsidian Black by default for Tab 07; Light optional)
# ---------------------------------------------------------------------------
def _theme_tokens(dark_mode: bool) -> dict:
    if dark_mode:
        return {
            "paper_bg": "#0b0c10",
            "plot_bg": "#06070a",
            "font_color": "#e2e8f0",
            "title_color": "#f8fafc",
            "grid_color": "rgba(148, 163, 184, 0.12)",
            "palette": BUCKET_COLORS_DARK,
            "hm_scale": DARK_HEATMAP_SCALE,
            "cm_scale": DARK_CM_SCALE,
            "pie_line": "#06070a",
            "bar_text": "#050507",
        }
    return {
        "paper_bg": "rgba(255,255,255,0.82)",
        "plot_bg": "rgba(248,250,252,0.88)",
        "font_color": "#0f172a",
        "title_color": "#0f172a",
        "grid_color": "rgba(148, 163, 184, 0.28)",
        "palette": BUCKET_COLORS_LIGHT,
        "hm_scale": "Blues",
        "cm_scale": "Blues",
        "pie_line": "#ffffff",
        "bar_text": "#ffffff",
    }


def build_outcomes_by_species_fig(species_df: pd.DataFrame, dark_mode: bool = True) -> go.Figure:
    fig = go.Figure()
    if species_df is None or species_df.empty:
        return fig
    t = _theme_tokens(dark_mode)
    df = species_df.copy()
    for bucket in BUCKET_ORDER:
        if bucket in df.columns and df[bucket].sum() > 0:
            txt_col = "#f8fafc" if (dark_mode and bucket in ("WEAK_HIT", "NO_HIT")) else t["bar_text"]
            fig.add_trace(go.Bar(
                y=df["Organism"],
                x=df[bucket],
                name=bucket,
                orientation="h",
                marker=dict(color=t["palette"][bucket], line=dict(color=t["plot_bg"], width=0.8)),
                text=df[bucket].map(lambda v: str(int(v)) if v > 0 else ""),
                textposition="inside",
                insidetextfont=dict(color=txt_col, size=11, family="JetBrains Mono, monospace"),
            ))
    fig.update_layout(
        barmode="stack",
        title=dict(text="tBLASTn Missing-Genome Resolution by Species (7-Bucket Audit)", font=dict(color=t["title_color"], size=14)),
        paper_bgcolor=t["paper_bg"],
        plot_bgcolor=t["plot_bg"],
        font=dict(family="IBM Plex Sans, sans-serif", color=t["font_color"]),
        height=400,
        margin=dict(l=16, r=16, t=52, b=46),
        xaxis=dict(title="Missing Genomes Evaluated by tBLASTn", gridcolor=t["grid_color"], zerolinecolor=t["grid_color"]),
        yaxis=dict(autorange="reversed", gridcolor="rgba(0,0,0,0)"),
        legend=dict(orientation="h", y=-0.24, x=0.0, font=dict(size=10, color=t["font_color"])),
    )
    return fig


def build_conservation_heatmap_fig(gene_df: pd.DataFrame, show_post_rescue: bool = True, dark_mode: bool = True) -> go.Figure:
    if gene_df is None or gene_df.empty:
        return go.Figure()
    t = _theme_tokens(dark_mode)
    val_col = "Effective_%" if (show_post_rescue and "Effective_%" in gene_df.columns) else "KEGG_Conservation_%"
    piv = gene_df.pivot_table(index="Organism", columns="Gene", values=val_col, aggfunc="first")
    text_piv = pd.DataFrame("", index=piv.index, columns=piv.columns)
    for _, r in gene_df.iterrows():
        org, g = r["Organism"], r["Gene"]
        if org in text_piv.index and g in text_piv.columns:
            val = r[val_col]
            lbl = f"{val:.0f}%"
            if show_post_rescue and int(r.get("tBLASTn_Rescued", 0)) > 0:
                lbl += f" (+{int(r['tBLASTn_Rescued'])})"
            elif int(r.get("tBLASTn_Split_ORF", 0)) > 0:
                lbl += f" ({int(r['tBLASTn_Split_ORF'])}S)"
            text_piv.loc[org, g] = lbl

    fig = go.Figure(data=go.Heatmap(
        z=piv.values,
        x=list(piv.columns),
        y=list(piv.index),
        text=text_piv.values,
        texttemplate="%{text}",
        textfont=dict(size=10, family="JetBrains Mono, monospace"),
        colorscale=t["hm_scale"],
        zmin=0,
        zmax=100,
        xgap=2,
        ygap=2,
        colorbar=dict(title=dict(text="%", font=dict(color=t["font_color"])), tickfont=dict(color=t["font_color"])),
    ))
    title = (
        "Species x Gene Presence After tBLASTn Rescue (+N Rescued, S = Split ORF)"
        if show_post_rescue
        else "Species x Gene Baseline KEGG Annotation Presence (%)"
    )
    fig.update_layout(
        title=dict(text=title, font=dict(color=t["title_color"], size=14)),
        paper_bgcolor=t["paper_bg"],
        plot_bgcolor=t["plot_bg"],
        font=dict(family="IBM Plex Sans, sans-serif", color=t["font_color"]),
        height=400,
        margin=dict(l=16, r=16, t=52, b=28),
        yaxis=dict(autorange="reversed"),
    )
    return fig


def build_mechanism_donut_fig(kpis: dict, dark_mode: bool = True) -> go.Figure:
    t = _theme_tokens(dark_mode)
    labels = []
    values = []
    colors = []
    mapping = [
        ("INTACT_SHORT_ORF", kpis.get("short_orf_rescued", 0)),
        ("INTACT_STANDARD_ORF", kpis.get("std_orf_rescued", 0)),
        ("SPLIT_ORF", kpis.get("split_orf", 0)),
        ("CONTIG_BREAK", kpis.get("contig_break", 0)),
        ("DIVERGENT", kpis.get("divergent", 0)),
        ("WEAK_HIT", kpis.get("weak_hit", 0)),
        ("NO_HIT", kpis.get("no_hit", 0)),
    ]
    for lbl, val in mapping:
        if val > 0:
            labels.append(lbl)
            values.append(val)
            colors.append(t["palette"][lbl])
    fig = go.Figure(data=[go.Pie(
        labels=labels,
        values=values,
        hole=0.58,
        marker=dict(colors=colors, line=dict(color=t["pie_line"], width=2.5)),
        textinfo="label+value",
        textfont=dict(size=11, color=t["font_color"], family="JetBrains Mono, monospace"),
    )])
    fig.update_layout(
        title=dict(text=f"Mechanism Breakdown Across {kpis.get('total_searched', 0)} Evaluated Missing Calls", font=dict(color=t["title_color"], size=14)),
        paper_bgcolor=t["paper_bg"],
        font=dict(family="IBM Plex Sans, sans-serif", color=t["font_color"]),
        height=370,
        margin=dict(l=16, r=16, t=50, b=20),
        showlegend=False,
        annotations=[dict(
            text=f"<b>{kpis.get('total_rescued', 0)}</b><br><span style='font-size:11px'>RESCUED</span>",
            x=0.5, y=0.5, showarrow=False,
            font=dict(size=20, color="#38bdf8" if dark_mode else "#1d4ed8", family="Chakra Petch, sans-serif"),
        )],
    )
    return fig


def build_confusion_matrix_fig(cm_df: pd.DataFrame, dark_mode: bool = False) -> go.Figure:
    if cm_df is None or cm_df.empty:
        return go.Figure()
    t = _theme_tokens(dark_mode)
    fig = px.imshow(
        cm_df,
        text_auto=True,
        color_continuous_scale=t["cm_scale"],
        labels=dict(x="Actual Gnoto Call", y="Expected Control Bucket", color="Cases"),
        title="Phase 2 Synthetic Controls — Confusion Matrix",
    )
    fig.update_traces(xgap=2, ygap=2, textfont=dict(family="JetBrains Mono, monospace", size=12))
    fig.update_layout(
        title=dict(font=dict(color=t["title_color"], size=14)),
        paper_bgcolor=t["paper_bg"],
        plot_bgcolor=t["plot_bg"],
        font=dict(family="IBM Plex Sans, sans-serif", color=t["font_color"]),
        coloraxis_colorbar=dict(title=dict(text="Cases", font=dict(color=t["font_color"])), tickfont=dict(color=t["font_color"])),
        height=370,
        margin=dict(l=16, r=16, t=50, b=20),
    )
    return fig


def render_dark_species_table_html(species_df: pd.DataFrame) -> str:
    """Render an aesthetic obsidian-black HTML table for Tab 07 (avoids white dataframe clash)."""
    if species_df is None or species_df.empty:
        return '<div class="dark-callout">No species summary rows loaded.</div>'

    cols = [
        ("Organism", "Organism"),
        ("KEGG_Genomes", "Genomes"),
        ("All_Complete", "Assembly Level"),
        ("Missing_Searched", "Audited"),
        ("INTACT_SHORT_ORF", "Short Resc."),
        ("INTACT_STANDARD_ORF", "Std Resc."),
        ("SPLIT_ORF", "Split ORF"),
        ("CONTIG_BREAK", "Contig Brk"),
        ("DIVERGENT", "Divergent"),
        ("WEAK_HIT", "Weak Hit"),
        ("Controls_Passed", "Controls"),
        ("Rescued_Genes", "Rescued Genes"),
        ("FAIL", "FAIL"),
        ("WARN", "WARN"),
    ]
    present = [(k, lbl) for k, lbl in cols if k in species_df.columns]

    th_cells = "".join(f"<th>{html.escape(lbl)}</th>" for _, lbl in present)
    body_rows = []
    for _, r in species_df.iterrows():
        tds = []
        for k, _ in present:
            val = r.get(k, "")
            txt = html.escape(str(val))
            if k == "Organism":
                tds.append(f'<td class="org-cell"><i>{txt}</i></td>')
            elif k in ("INTACT_SHORT_ORF", "INTACT_STANDARD_ORF"):
                iv = int(pd.to_numeric(val, errors="coerce") or 0)
                cls = "pill-cyan" if (iv > 0 and k == "INTACT_SHORT_ORF") else ("pill-emerald" if iv > 0 else "num-zero")
                tds.append(f'<td class="num-cell"><span class="{cls}">{iv}</span></td>')
            elif k == "SPLIT_ORF":
                iv = int(pd.to_numeric(val, errors="coerce") or 0)
                cls = "pill-amber" if iv > 0 else "num-zero"
                tds.append(f'<td class="num-cell"><span class="{cls}">{iv}</span></td>')
            elif k == "CONTIG_BREAK":
                iv = int(pd.to_numeric(val, errors="coerce") or 0)
                cls = "pill-rose" if iv > 0 else "num-zero"
                tds.append(f'<td class="num-cell"><span class="{cls}">{iv}</span></td>')
            elif k == "DIVERGENT":
                iv = int(pd.to_numeric(val, errors="coerce") or 0)
                cls = "pill-violet" if iv > 0 else "num-zero"
                tds.append(f'<td class="num-cell"><span class="{cls}">{iv}</span></td>')
            elif k == "FAIL":
                iv = int(pd.to_numeric(val, errors="coerce") or 0)
                cls = "pill-rose" if iv > 0 else "pill-emerald"
                tds.append(f'<td class="num-cell"><span class="{cls}">{iv}</span></td>')
            elif k == "Rescued_Genes":
                cls = "resc-active" if txt not in ("None", "", "nan") else "num-zero"
                tds.append(f'<td class="{cls}">{txt}</td>')
            elif k in ("KEGG_Genomes", "Missing_Searched", "WEAK_HIT", "WARN"):
                tds.append(f'<td class="num-cell">{txt}</td>')
            else:
                tds.append(f"<td>{txt}</td>")
        body_rows.append("<tr>" + "".join(tds) + "</tr>")

    return (
        '<div class="dark-table-wrap">'
        '<table class="dark-summary-table">'
        f"<thead><tr>{th_cells}</tr></thead>"
        f"<tbody>{''.join(body_rows)}</tbody>"
        "</table></div>"
    )


def export_sheet1_species_log_csv(species_df: pd.DataFrame, run_date: str = "") -> str:
    """Export Sheet 1 (Species run log) matching the exact columns in the thesis protocol."""
    cols = [
        "species", "run_date", "kegg_genomes_n", "all_complete_yn", "kos_variable", "kos_absent",
        "missing_searched", "controls_passed", "intact_short", "intact_std", "contig_break",
        "split_orf", "divergent", "weak_hit", "no_hit", "warn_rows", "warn_resolved", "zip_saved_path",
    ]
    if species_df is None or species_df.empty:
        return ",".join(cols) + "\n"
    rows = []
    for _, r in species_df.iterrows():
        rows.append({
            "species": r.get("Organism", ""),
            "run_date": run_date,
            "kegg_genomes_n": r.get("KEGG_Genomes", 0),
            "all_complete_yn": r.get("All_Complete", ""),
            "kos_variable": r.get("KOs_Variable", 0),
            "kos_absent": r.get("KOs_Absent", 0),
            "missing_searched": r.get("Missing_Searched", 0),
            "controls_passed": r.get("Controls_Passed", ""),
            "intact_short": r.get("INTACT_SHORT_ORF", 0),
            "intact_std": r.get("INTACT_STANDARD_ORF", 0),
            "contig_break": r.get("CONTIG_BREAK", 0),
            "split_orf": r.get("SPLIT_ORF", 0),
            "divergent": r.get("DIVERGENT", 0),
            "weak_hit": r.get("WEAK_HIT", 0),
            "no_hit": r.get("NO_HIT", 0),
            "warn_rows": r.get("WARN", 0),
            "warn_resolved": "",
            "zip_saved_path": "",
        })
    return pd.DataFrame(rows, columns=cols).to_csv(index=False)


def build_research_summary_markdown(
    species_df: pd.DataFrame,
    source_label: str,
    control_scorecard: Optional[dict] = None,
) -> str:
    kpis = compute_board_kpis(species_df)
    lines = [
        "# Gnoto Research Summary Board",
        f"- **Dataset Source:** {source_label}",
        f"- **Species Audited:** `{kpis['n_species']}` | **Total KEGG Genomes:** `{kpis['total_genomes']}`",
        f"- **Missing-Genome Calls Evaluated by tBLASTn:** `{kpis['total_searched']}`",
        f"- **Genes Rescued (Intact Single-Frame Hits):** `{kpis['total_rescued']}` (`{kpis['short_orf_rescued']}` short-ORF `<100 aa`, `{kpis['std_orf_rescued']}` standard-ORF `>=100 aa`)",
        f"- **Non-Rescue Outcomes:** `SPLIT_ORF`: {kpis['split_orf']} | `CONTIG_BREAK`: {kpis['contig_break']} (structural zero on complete KEGG genomes) | `DIVERGENT`: {kpis['divergent']} | `WEAK_HIT`: {kpis['weak_hit']} | `NO_HIT`: {kpis['no_hit']}",
        f"- **Verification Checks:** `FAIL`: {kpis['total_fail']} | `WARN`: {kpis['total_warn']} | `PASS`: {kpis['total_pass']} | **Reclassified vs. Legacy:** {kpis['reclassified']}",
        "",
        "## Toolchain Used",
        "- " + " | ".join(f"**{t['Tool']}** ({t['Role']})" for t in TOOLCHAIN_ITEMS),
        "",
        "## Per-Species Breakdown",
    ]
    if species_df is not None and not species_df.empty:
        try:
            lines.append(species_df.to_markdown(index=False))
        except Exception:
            lines.append(species_df.to_string(index=False))
    if control_scorecard and control_scorecard.get("n_cases", 0) > 0:
        lines += [
            "",
            "## Phase 2 Synthetic Controls Summary",
            f"- **Cases:** `{control_scorecard['n_cases']}` | **Exact Accuracy:** `{control_scorecard['exact_accuracy_pct']}%` | "
            f"**Rescue Sensitivity:** `{control_scorecard['rescue_sensitivity_pct']}%` | **Rescue Specificity:** `{control_scorecard['rescue_specificity_pct']}%`",
        ]
        if control_scorecard.get("rule_of_three_upper_95_pct") is not None:
            lines.append(f"- **Rule-of-Three Upper 95% False-Rescue Bound:** `< {control_scorecard['rule_of_three_upper_95_pct']}%`")
    return "\n".join(lines) + "\n"
