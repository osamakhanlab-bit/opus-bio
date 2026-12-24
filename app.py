import datetime
import importlib
import inspect
import io
import re
import zipfile
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import bio_engine as be
import gnoto_export
import gnoto_verify
import gnoto_confirm
import gnoto_controls
import gnoto_dashboard

# Force reload of helper modules if Streamlit Cloud kept older versions in sys.modules
if getattr(be, "GNOTO_VERSION", "") != "2.0.0":
    be = importlib.reload(be)
if getattr(gnoto_confirm, "CONFIRM_VERSION", "") != "2.1.1" or not hasattr(gnoto_confirm, "DIVERGENT_MIN_HSP_COV"):
    gnoto_confirm = importlib.reload(gnoto_confirm)
if not hasattr(gnoto_export, "build_batch_zip") or not hasattr(gnoto_export, "build_tblastn_filter_csv"):
    gnoto_export = importlib.reload(gnoto_export)
if not hasattr(gnoto_verify, "verify_concordance"):
    gnoto_verify = importlib.reload(gnoto_verify)
if getattr(gnoto_controls, "CONTROLS_VERSION", "") != "2.1.1":
    gnoto_controls = importlib.reload(gnoto_controls)
if getattr(gnoto_dashboard, "DASHBOARD_VERSION", "") != "2.2.0":
    gnoto_dashboard = importlib.reload(gnoto_dashboard)

_STALE_MODULES = []
if not hasattr(gnoto_confirm, "DIVERGENT_MIN_HSP_COV"):
    _STALE_MODULES.append("gnoto_confirm.py (missing 2.0.0 single-HSP DIVERGENT filter)")
if not hasattr(gnoto_confirm, "CONTIG_EDGE_BP"):
    _STALE_MODULES.append("gnoto_confirm.py (missing 2.0.0 CONTIG_BREAK edge-aware filter)")
if not hasattr(gnoto_export, "build_tblastn_filter_csv"):
    _STALE_MODULES.append("gnoto_export.py (missing build_tblastn_filter_csv)")
if not hasattr(gnoto_export, "build_organism_zip"):
    _STALE_MODULES.append("gnoto_export.py (missing build_organism_zip)")
if getattr(be, "GNOTO_VERSION", "") != "2.0.0":
    _STALE_MODULES.append(f"bio_engine.py (loaded {getattr(be, 'GNOTO_VERSION', 'unknown')}, expected 2.0.0)")
if not hasattr(gnoto_export, "build_batch_zip"):
    _STALE_MODULES.append("gnoto_export.py (missing build_batch_zip — fallback active)")
if not hasattr(gnoto_verify, "verify_concordance"):
    _STALE_MODULES.append("gnoto_verify.py (missing verify_concordance)")


def _safe_fetch_kegg_orthologs(loci, max_count: int = 3, max_len: int = 4000, diverse: bool = True):
    params = inspect.signature(be.fetch_kegg_ortholog_records).parameters
    if "diverse" in params:
        return be.fetch_kegg_ortholog_records(loci, max_count=max_count, max_len=max_len, diverse=diverse)
    return be.fetch_kegg_ortholog_records(loci, max_count=max_count, max_len=max_len)


def _fallback_build_batch_zip(results: list, version: str, stamp: str) -> bytes:
    """Exact 1.5.0 batch ZIP builder used automatically if an older gnoto_export.py is still on disk."""
    def _slug(text: str) -> str:
        return re.sub(r"[^a-z0-9]+", "-", (text or "organism").lower()).strip("-")[:40] or "organism"

    long_rows = []
    for r in results:
        wdf = r.get("wake_df")
        if wdf is None or len(wdf) == 0:
            continue
        for _, x in wdf.iterrows():
            long_rows.append({
                "Organism": r.get("organism", r.get("label", "")),
                "Substrate_or_Axis": x["Substrate_or_Axis"], "Gene": x["Gene"], "KO_ID": x["KO_ID"],
                "Strains": x["Strains"], "Conservation_%": x["Conservation_%"],
                "Route_Call": x.get("Route_Call", ""), "Alt_Route_Strains": x.get("Alt_Route_Strains", ""),
            })
    long_df = pd.DataFrame(long_rows)

    if long_df.empty:
        mat_df = pd.DataFrame()
    else:
        def _cell(x):
            txt = f"{float(x['Conservation_%']):g}"
            alt = str(x.get("Alt_Route_Strains", "") or "")
            if "/" in alt:
                a, b = alt.split("/")
                if b.isdigit() and int(b) and a.isdigit() and int(a):
                    txt += f" (alt {100.0 * int(a) / int(b):.0f})"
            return txt
        dedup = long_df.drop_duplicates(subset=["Organism", "Substrate_or_Axis", "Gene"], keep="first").copy()
        dedup["cell"] = dedup.apply(_cell, axis=1)
        order = list(dict.fromkeys(zip(dedup["Substrate_or_Axis"], dedup["Gene"])))
        mat = dedup.pivot(index=["Substrate_or_Axis", "Gene"], columns="Organism", values="cell")
        mat = mat.reindex(pd.MultiIndex.from_tuples(order, names=["Substrate_or_Axis", "Gene"]))
        cols = list(dict.fromkeys(dedup["Organism"]))
        mat_df = mat[cols].fillna("n/a").reset_index()

    lines = [
        f"# Gnoto {version} - all-organism scan", f"- Generated: {stamp}",
        "- Each organism ran the complete search (all tabs) followed by the online UniProt + KEGG cross-check.",
        "- PASS = no contradiction found by an independent check; it is not experimental proof.", "",
        "| Organism | FAIL | WARN | PASS | INFO | SKIP | Online cross-check | Note |",
        "|:--|--:|--:|--:|--:|--:|:--|:--|",
    ]
    for r in results:
        name = r.get("organism") or r.get("label", "?")
        if r.get("error"):
            lines.append(f"| {name} | - | - | - | - | - | not run | FAILED: {r['error']} |")
            continue
        c = r.get("counts", {})
        note = "; ".join(r.get("notes", [])) or ""
        lines.append(
            f"| {name} | {c.get('FAIL', 0)} | {c.get('WARN', 0)} | {c.get('PASS', 0)} | "
            f"{c.get('INFO', 0)} | {c.get('SKIP', 0)} | {'yes' if r.get('online_ran') else 'no'} | {note} |"
        )
    lines += [
        "", "Files: `01_cross_organism_KO_matrix.csv` (read this first), `02_cross_organism_KO_long.csv`, "
        "and one folder per organism with dossier, KO table, tBLASTn results, filter report, closed-loop JSON and sequences.",
        "", "Read FAIL rows first, then WARN rows, in each organism's dossier (section 0).",
    ]
    summary_md = "\n".join(lines) + "\n"

    root = f"Gnoto_v{version}_AllOrganisms_{stamp[:10]}"
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr(f"{root}/00_SUMMARY.md", summary_md)
        z.writestr(f"{root}/01_cross_organism_KO_matrix.csv", mat_df.to_csv(index=False) if not mat_df.empty else "No successful runs\n")
        z.writestr(f"{root}/02_cross_organism_KO_long.csv", long_df.to_csv(index=False) if not long_df.empty else "No successful runs\n")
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
            if r.get("json_text"):
                z.writestr(f"{root}/{slug}/closedloop.json", r["json_text"])
            if r.get("fasta"):
                z.writestr(f"{root}/{slug}/sequences.fasta", r["fasta"])
    return buf.getvalue()


def _safe_build_batch_zip(results: list, version: str, stamp: str) -> bytes:
    fn = getattr(gnoto_export, "build_batch_zip", None)
    if callable(fn):
        return fn(results, version, stamp)
    return _fallback_build_batch_zip(results, version, stamp)


# ------------------------------------------------------------------------------
# PAGE CONFIG (ZERO EMOJIS)
# ------------------------------------------------------------------------------
st.set_page_config(
    page_title=f"Gnoto {be.GNOTO_VERSION} — Genome-Confirmed Ortholog & Pathway Verification Workbench",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ------------------------------------------------------------------------------
# CLEANROOM GLASS + CHAKRA PETCH + UNIFIED GPU-ANIMATED SVG BACKGROUND
# ------------------------------------------------------------------------------
CLEANROOM_CSS = """
<style>
@import url('https://fonts.googleapis.com/css2?family=Chakra+Petch:wght@500;600;700&family=IBM+Plex+Sans:wght@400;500;600&family=JetBrains+Mono:wght@400;500;600&display=swap');

html, body {
    background-color: #edf2f7 !important;
    font-family: 'IBM Plex Sans', sans-serif;
    color: #0f172a;
}

[class*="css"] {
    font-family: 'IBM Plex Sans', sans-serif;
    color: #0f172a;
}

h1, h2, h3, h4, h5, .gnoto-title, .metric-label, .metric-value,
.stTabs [data-baseweb="tab"], div.stButton > button, div.stDownloadButton > button {
    font-family: 'Chakra Petch', sans-serif !important;
}

code, pre {
    font-family: 'JetBrains Mono', monospace !important;
}

.stApp {
    background-color: transparent !important;
    background-image:
        radial-gradient(circle at 82% 16%, rgba(59, 130, 246, 0.11) 0%, transparent 42%),
        radial-gradient(circle at 18% 85%, rgba(14, 165, 233, 0.08) 0%, transparent 44%),
        linear-gradient(to right, rgba(148, 163, 184, 0.10) 1px, transparent 1px),
        linear-gradient(to bottom, rgba(148, 163, 184, 0.10) 1px, transparent 1px);
    background-size: 100% 100%, 100% 100%, 36px 36px, 36px 36px;
    background-attachment: fixed;
}

[data-testid="stHeader"],
[data-testid="stAppViewContainer"],
[data-testid="stMain"] {
    background: transparent !important;
}

[data-testid="stAppViewContainer"] {
    position: relative;
    z-index: 2;
}

section[data-testid="stSidebar"] {
    background: rgba(248, 250, 252, 0.86) !important;
    backdrop-filter: blur(18px);
    -webkit-backdrop-filter: blur(18px);
    border-right: 1px solid rgba(148, 163, 184, 0.35);
    z-index: 3;
}
section[data-testid="stSidebar"] > div:first-child {
    overflow-y: auto !important;
    max-height: 100vh !important;
}

/* Unified GPU-Animated Background (Zero Iframe, Zero Reruns/Hangs) */
#gnoto-bg-layer {
    position: fixed;
    inset: 0;
    z-index: 0;
    pointer-events: none;
    overflow: hidden;
    opacity: 0.42;
}
#gnoto-bg-layer svg {
    width: 100vw;
    height: 100vh;
}
@keyframes gnotoDashFlow {
    from { stroke-dashoffset: 120; }
    to { stroke-dashoffset: 0; }
}
@keyframes gnotoPulse {
    0%, 100% { opacity: 0.25; transform: scale(0.96); }
    50% { opacity: 0.72; transform: scale(1.06); }
}
@keyframes gnotoScan {
    0% { transform: translateX(0px); }
    50% { transform: translateX(460px); }
    100% { transform: translateX(0px); }
}
@keyframes gnotoFloat {
    0%, 100% { transform: translateY(0px); }
    50% { transform: translateY(-9px); }
}
.gnoto-flow { stroke-dasharray: 7 7; animation: gnotoDashFlow 7s linear infinite; }
.gnoto-pulse { transform-box: fill-box; transform-origin: center; animation: gnotoPulse 4.5s ease-in-out infinite; }
.gnoto-scan { animation: gnotoScan 14s ease-in-out infinite; }
.gnoto-float { animation: gnotoFloat 6s ease-in-out infinite; }

/* Frosted Cleanroom Header */
.gnoto-header {
    background: rgba(255, 255, 255, 0.80);
    backdrop-filter: blur(16px);
    -webkit-backdrop-filter: blur(16px);
    border: 1px solid rgba(148, 163, 184, 0.38);
    border-radius: 14px;
    padding: 16px 24px;
    margin-bottom: 14px;
    display: flex;
    justify-content: space-between;
    align-items: center;
    box-shadow: 0 8px 28px rgba(15, 23, 42, 0.06);
}
.gnoto-title {
    font-size: 1.9rem;
    font-weight: 700;
    letter-spacing: 0.8px;
    color: #1e3a8a;
    margin: 0;
    line-height: 1.1;
}
.gnoto-sub {
    color: #475569;
    font-size: 0.86rem;
    margin-top: 4px;
}
.gnoto-pill {
    background: rgba(241, 245, 249, 0.92);
    border: 1px solid rgba(148, 163, 184, 0.45);
    color: #1e293b;
    padding: 5px 12px;
    border-radius: 6px;
    font-family: 'Chakra Petch', sans-serif;
    font-size: 0.74rem;
    font-weight: 600;
    letter-spacing: 0.5px;
    text-transform: uppercase;
}

/* Frosted Glass KPI Cards */
.metric-card {
    background: rgba(255, 255, 255, 0.78);
    backdrop-filter: blur(14px);
    -webkit-backdrop-filter: blur(14px);
    border: 1px solid rgba(148, 163, 184, 0.36);
    border-radius: 12px;
    padding: 14px 16px;
    min-height: 108px;
    box-shadow: 0 4px 18px rgba(15, 23, 42, 0.05);
}
.metric-label {
    color: #64748b;
    font-size: 0.72rem;
    text-transform: uppercase;
    letter-spacing: 0.9px;
    font-weight: 600;
}
.metric-value {
    color: #0f172a;
    font-size: 1.24rem;
    font-weight: 700;
    margin-top: 6px;
    letter-spacing: 0.3px;
}
.metric-sub {
    color: #1d4ed8;
    font-family: 'JetBrains Mono', monospace;
    font-size: 0.72rem;
    margin-top: 5px;
}

/* Toolchain Cards (Tab 07 Summary Board) */
.tool-card {
    background: rgba(255, 255, 255, 0.82);
    border: 1px solid rgba(148, 163, 184, 0.36);
    border-left: 3px solid #2563eb;
    border-radius: 9px;
    padding: 10px 12px;
    margin-bottom: 8px;
}
.tool-layer {
    font-family: 'JetBrains Mono', monospace;
    font-size: 0.68rem;
    color: #2563eb;
    text-transform: uppercase;
    letter-spacing: 0.6px;
}
.tool-name {
    font-family: 'Chakra Petch', sans-serif;
    font-size: 0.92rem;
    font-weight: 700;
    color: #0f172a;
    margin-top: 2px;
}
.tool-role {
    font-size: 0.78rem;
    color: #475569;
    margin-top: 2px;
}

/* Status Badges */
.badge-neutral {
    display: inline-block; padding: 5px 11px; border-radius: 6px;
    background: rgba(219, 234, 254, 0.85); border: 1px solid rgba(59, 130, 246, 0.45);
    color: #1e40af; font-family: 'Chakra Petch', sans-serif; font-size: 0.78rem;
    font-weight: 600; letter-spacing: 0.4px; margin: 3px 8px 3px 0; text-transform: uppercase;
}
.badge-amber {
    display: inline-block; padding: 5px 11px; border-radius: 6px;
    background: rgba(254, 243, 199, 0.9); border: 1px solid rgba(217, 119, 6, 0.45);
    color: #92400e; font-family: 'Chakra Petch', sans-serif; font-size: 0.78rem;
    font-weight: 600; letter-spacing: 0.4px; margin: 3px 8px 3px 0; text-transform: uppercase;
}
.badge-red {
    display: inline-block; padding: 5px 11px; border-radius: 6px;
    background: rgba(254, 226, 226, 0.9); border: 1px solid rgba(220, 38, 38, 0.45);
    color: #991b1b; font-family: 'Chakra Petch', sans-serif; font-size: 0.78rem;
    font-weight: 600; letter-spacing: 0.4px; margin: 3px 8px 3px 0; text-transform: uppercase;
}

/* Buttons */
div.stButton > button[kind="primary"] {
    background: linear-gradient(135deg, #1e3a8a, #2563eb) !important;
    color: #ffffff !important;
    border: 1px solid #1d4ed8 !important;
    border-radius: 8px !important;
    font-weight: 600 !important;
    letter-spacing: 0.6px !important;
    text-transform: uppercase !important;
    box-shadow: 0 4px 14px rgba(37, 99, 235, 0.25);
}
div.stButton > button:not([kind="primary"]), div.stDownloadButton > button {
    background: rgba(255, 255, 255, 0.88) !important;
    color: #0f172a !important;
    border: 1px solid rgba(148, 163, 184, 0.5) !important;
    border-radius: 8px !important;
    font-weight: 600 !important;
    letter-spacing: 0.4px !important;
}

/* Tabs */
.stTabs [data-baseweb="tab-list"] {
    gap: 6px;
    background: rgba(255, 255, 255, 0.78);
    backdrop-filter: blur(14px);
    padding: 6px 8px;
    border-radius: 10px;
    border: 1px solid rgba(148, 163, 184, 0.35);
    flex-wrap: wrap;
}
.stTabs [data-baseweb="tab"] {
    border-radius: 6px;
    color: #475569;
    font-weight: 600;
    letter-spacing: 0.45px;
    text-transform: uppercase;
    font-size: 0.80rem;
    padding: 8px 12px;
}
.stTabs [aria-selected="true"] {
    background: rgba(219, 234, 254, 0.78) !important;
    color: #1d4ed8 !important;
    border-bottom: 2px solid #1d4ed8 !important;
}

div[data-testid="stDataFrame"], div[data-testid="stExpander"] {
    background: rgba(255, 255, 255, 0.80);
    backdrop-filter: blur(12px);
    border-radius: 10px;
}

/* ==========================================================================
   TAB 07 — OBSIDIAN PITCH-BLACK AESTHETIC RESEARCH SUMMARY BOARD (SCOPED)
   Leaves Tabs 01-06 in Cleanroom Light Glass; renders Tab 07 in Matte Black.
   ========================================================================== */
.stTabs [data-baseweb="tab"]:nth-of-type(7)[aria-selected="true"] {
    background: #07080c !important;
    color: #38bdf8 !important;
    border: 1px solid rgba(56, 189, 248, 0.45) !important;
    border-bottom: 2px solid #38bdf8 !important;
    box-shadow: 0 4px 16px rgba(0, 0, 0, 0.35);
}

[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) {
    background:
        radial-gradient(circle at 12% 8%, rgba(56, 189, 248, 0.11) 0%, transparent 34%),
        radial-gradient(circle at 88% 14%, rgba(16, 185, 129, 0.08) 0%, transparent 32%),
        radial-gradient(circle at 50% 96%, rgba(167, 139, 250, 0.08) 0%, transparent 40%),
        #050507 !important;
    border: 1px solid rgba(255, 255, 255, 0.10) !important;
    border-radius: 18px !important;
    padding: 24px 26px 30px 26px !important;
    margin-top: 10px !important;
    box-shadow: 0 24px 64px rgba(0, 0, 0, 0.55) !important;
    color: #f1f5f9 !important;
}

[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) h1,
[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) h2,
[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) h3,
[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) h4,
[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) h5 {
    color: #f8fafc !important;
    letter-spacing: 0.7px;
}

[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) p,
[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) label,
[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) li,
[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) [data-testid="stWidgetLabel"] * {
    color: #cbd5e1 !important;
}

[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) [data-testid="stCaptionContainer"] p {
    color: #94a3b8 !important;
}

[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) [data-testid="stPlotlyChart"] {
    background: #0b0c10 !important;
    border: 1px solid rgba(255, 255, 255, 0.08) !important;
    border-radius: 14px !important;
    padding: 6px !important;
    box-shadow: 0 10px 30px rgba(0, 0, 0, 0.45);
}

[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) div.stDownloadButton > button {
    background: linear-gradient(135deg, #0d1017, #131824) !important;
    color: #f8fafc !important;
    border: 1px solid rgba(56, 189, 248, 0.38) !important;
    border-radius: 10px !important;
    box-shadow: 0 6px 20px rgba(0, 0, 0, 0.45) !important;
}
[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) div.stDownloadButton > button:hover {
    border-color: #38bdf8 !important;
    background: linear-gradient(135deg, #0f172a, #162236) !important;
    color: #ffffff !important;
}

[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) [data-testid="stFileUploader"] section {
    background: #0b0c10 !important;
    border: 1px dashed rgba(56, 189, 248, 0.35) !important;
    border-radius: 12px !important;
    color: #cbd5e1 !important;
}
[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) [data-testid="stFileUploader"] button {
    background: #141824 !important;
    color: #f8fafc !important;
    border: 1px solid rgba(255, 255, 255, 0.16) !important;
}
[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) [data-testid="stExpander"] {
    background: #0b0c10 !important;
    border: 1px solid rgba(255, 255, 255, 0.10) !important;
    border-radius: 12px !important;
}
[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) [data-testid="stExpander"] summary,
[data-baseweb="tab-panel"]:has(.gnoto-dark-board-anchor) [data-testid="stExpander"] summary * {
    color: #e2e8f0 !important;
}

/* Obsidian Executive Hero Banner */
.dark-hero {
    background: linear-gradient(135deg, rgba(14, 17, 25, 0.96), rgba(7, 8, 12, 0.98));
    border: 1px solid rgba(255, 255, 255, 0.10);
    border-top: 2px solid #38bdf8;
    border-radius: 14px;
    padding: 20px 24px;
    margin-bottom: 18px;
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 12px;
    box-shadow: 0 12px 34px rgba(0, 0, 0, 0.50);
}
.dark-hero-kicker {
    font-family: 'JetBrains Mono', monospace;
    font-size: 0.70rem;
    letter-spacing: 1.4px;
    text-transform: uppercase;
    color: #38bdf8;
    margin-bottom: 4px;
}
.dark-hero-title {
    font-family: 'Chakra Petch', sans-serif;
    font-size: 1.62rem;
    font-weight: 700;
    letter-spacing: 0.8px;
    color: #ffffff;
    margin: 0;
    line-height: 1.15;
}
.dark-hero-sub {
    color: #94a3b8;
    font-size: 0.84rem;
    margin-top: 5px;
}
.dark-hero-pills {
    display: flex;
    gap: 8px;
    flex-wrap: wrap;
}
.dark-pill {
    font-family: 'JetBrains Mono', monospace;
    font-size: 0.72rem;
    font-weight: 600;
    padding: 5px 11px;
    border-radius: 999px;
    background: rgba(56, 189, 248, 0.10);
    border: 1px solid rgba(56, 189, 248, 0.35);
    color: #7dd3fc;
    text-transform: uppercase;
    letter-spacing: 0.5px;
}
.dark-pill-emerald {
    background: rgba(16, 185, 129, 0.12);
    border-color: rgba(16, 185, 129, 0.40);
    color: #6ee7b7;
}

/* Obsidian KPI Cards */
.dark-kpi-card {
    background: linear-gradient(180deg, #0d0f15 0%, #08090d 100%);
    border: 1px solid rgba(255, 255, 255, 0.09);
    border-top: 2px solid var(--kpi-accent, #38bdf8);
    border-radius: 13px;
    padding: 15px 17px;
    min-height: 114px;
    box-shadow: 0 10px 28px rgba(0, 0, 0, 0.48);
    transition: border-color 0.2s ease, transform 0.2s ease;
}
.dark-kpi-card:hover {
    border-color: rgba(255, 255, 255, 0.22);
    transform: translateY(-2px);
}
.dark-kpi-label {
    font-family: 'Chakra Petch', sans-serif;
    color: #94a3b8;
    font-size: 0.71rem;
    text-transform: uppercase;
    letter-spacing: 1.0px;
    font-weight: 600;
}
.dark-kpi-value {
    font-family: 'Chakra Petch', sans-serif;
    color: #ffffff;
    font-size: 1.48rem;
    font-weight: 700;
    margin-top: 7px;
    letter-spacing: 0.4px;
}
.dark-kpi-sub {
    color: var(--kpi-accent, #38bdf8);
    font-family: 'JetBrains Mono', monospace;
    font-size: 0.72rem;
    margin-top: 6px;
}

/* Obsidian Toolchain Cards */
.dark-tool-card {
    background: #0a0b10;
    border: 1px solid rgba(255, 255, 255, 0.08);
    border-left: 3px solid var(--tool-accent, #38bdf8);
    border-radius: 10px;
    padding: 11px 13px;
    min-height: 92px;
    margin-bottom: 8px;
    box-shadow: 0 6px 18px rgba(0, 0, 0, 0.35);
}
.dark-tool-layer {
    font-family: 'JetBrains Mono', monospace;
    font-size: 0.65rem;
    color: var(--tool-accent, #38bdf8);
    text-transform: uppercase;
    letter-spacing: 0.8px;
}
.dark-tool-name {
    font-family: 'Chakra Petch', sans-serif;
    font-size: 0.90rem;
    font-weight: 700;
    color: #f8fafc;
    margin-top: 3px;
}
.dark-tool-role {
    font-size: 0.75rem;
    color: #94a3b8;
    margin-top: 4px;
    line-height: 1.35;
}

/* Obsidian Callout & Status Cards */
.dark-callout {
    background: rgba(14, 18, 28, 0.92);
    border: 1px solid rgba(56, 189, 248, 0.25);
    border-left: 3px solid #38bdf8;
    border-radius: 11px;
    padding: 13px 16px;
    margin: 12px 0 18px 0;
    font-size: 0.84rem;
    color: #cbd5e1;
    line-height: 1.5;
}
.dark-callout b, .dark-callout strong {
    color: #f8fafc;
}
.dark-callout code {
    background: rgba(56, 189, 248, 0.14);
    color: #7dd3fc;
    padding: 1px 6px;
    border-radius: 4px;
    font-size: 0.80rem;
}
.dark-callout-amber {
    border-color: rgba(245, 158, 11, 0.32);
    border-left-color: #f59e0b;
}
.dark-callout-amber code {
    background: rgba(245, 158, 11, 0.15);
    color: #fcd34d;
}
.dark-section-label {
    font-family: 'Chakra Petch', sans-serif;
    font-size: 0.82rem;
    font-weight: 700;
    letter-spacing: 1.2px;
    text-transform: uppercase;
    color: #94a3b8;
    margin: 18px 0 10px 0;
    padding-bottom: 6px;
    border-bottom: 1px solid rgba(255, 255, 255, 0.08);
}

/* Obsidian Executive Table */
.dark-table-wrap {
    width: 100%;
    overflow-x: auto;
    background: #090a0f;
    border: 1px solid rgba(255, 255, 255, 0.10);
    border-radius: 13px;
    box-shadow: 0 10px 30px rgba(0, 0, 0, 0.45);
    margin-bottom: 14px;
}
.dark-summary-table {
    width: 100%;
    border-collapse: collapse;
    font-family: 'IBM Plex Sans', sans-serif;
    font-size: 0.82rem;
    color: #e2e8f0;
}
.dark-summary-table thead th {
    background: #0f121a;
    color: #94a3b8;
    font-family: 'Chakra Petch', sans-serif;
    font-size: 0.72rem;
    letter-spacing: 0.7px;
    text-transform: uppercase;
    text-align: left;
    padding: 11px 12px;
    border-bottom: 1px solid rgba(255, 255, 255, 0.10);
    white-space: nowrap;
}
.dark-summary-table tbody td {
    padding: 10px 12px;
    border-bottom: 1px solid rgba(255, 255, 255, 0.05);
    white-space: nowrap;
}
.dark-summary-table tbody tr:hover {
    background: rgba(56, 189, 248, 0.06);
}
.dark-summary-table .org-cell {
    color: #ffffff;
    font-weight: 600;
}
.dark-summary-table .num-cell {
    font-family: 'JetBrains Mono', monospace;
    text-align: center;
}
.dark-summary-table .num-zero {
    color: #475569;
    font-family: 'JetBrains Mono', monospace;
}
.dark-summary-table .resc-active {
    color: #7dd3fc;
    font-family: 'JetBrains Mono', monospace;
    font-size: 0.78rem;
}
.pill-cyan, .pill-emerald, .pill-amber, .pill-rose, .pill-violet {
    display: inline-block;
    min-width: 24px;
    padding: 2px 8px;
    border-radius: 999px;
    font-family: 'JetBrains Mono', monospace;
    font-size: 0.74rem;
    font-weight: 600;
    text-align: center;
}
.pill-cyan    { background: rgba(56, 189, 248, 0.16); color: #38bdf8; border: 1px solid rgba(56, 189, 248, 0.40); }
.pill-emerald { background: rgba(16, 185, 129, 0.16); color: #34d399; border: 1px solid rgba(16, 185, 129, 0.40); }
.pill-amber   { background: rgba(245, 158, 11, 0.16); color: #fbbf24; border: 1px solid rgba(245, 158, 11, 0.40); }
.pill-rose    { background: rgba(251, 113, 133, 0.16); color: #fb7185; border: 1px solid rgba(251, 113, 133, 0.40); }
.pill-violet  { background: rgba(167, 139, 250, 0.16); color: #c4b5fd; border: 1px solid rgba(167, 139, 250, 0.40); }
</style>

"""
st.markdown(CLEANROOM_CSS, unsafe_allow_html=True)

UNIFIED_BG_SVG = (
    '<div id="gnoto-bg-layer"><svg viewBox="0 0 1440 820" preserveAspectRatio="xMidYMid slice" xmlns="http://www.w3.org/2000/svg">'
    '<g stroke="#2563eb" stroke-width="1.8" fill="none">'
    '<path class="gnoto-flow" d="M120 190 L290 140 L470 210 L650 150"/>'
    '<path class="gnoto-flow" d="M140 310 L320 270 L470 210"/>'
    '<path class="gnoto-flow" d="M180 430 L360 360 L540 300 L650 150"/>'
    '</g>'
    '<g fill="#ffffff" stroke="#1d4ed8" stroke-width="2">'
    '<circle class="gnoto-pulse" cx="120" cy="190" r="8"/><circle cx="290" cy="140" r="7"/>'
    '<circle class="gnoto-pulse" cx="140" cy="310" r="8"/><circle cx="320" cy="270" r="7"/>'
    '<circle class="gnoto-pulse" cx="180" cy="430" r="8"/><circle cx="470" cy="210" r="9"/>'
    '<circle class="gnoto-pulse" cx="650" cy="150" r="10"/>'
    '</g>'
    '<g font-family="JetBrains Mono, monospace" font-size="11" fill="#1e3a8a" opacity="0.72">'
    '<text x="134" y="185">Fumarate / dctA</text><text x="154" y="305">Pyruvate / aceE</text>'
    '<text x="194" y="425">L-Alanine / dadX-A</text><text x="484" y="206">TCA Flux</text>'
    '</g>'
    '<g class="gnoto-float" transform="translate(960,175)">'
    '<ellipse cx="70" cy="70" rx="58" ry="38" fill="rgba(219,234,254,0.55)" stroke="#1d4ed8" stroke-width="2.2"/>'
    '<ellipse cx="70" cy="116" rx="44" ry="26" fill="rgba(186,230,253,0.55)" stroke="#0284c7" stroke-width="2"/>'
    '<path class="gnoto-flow" d="M-20 112 Q70 96 185 112" fill="none" stroke="#0284c7" stroke-width="2.4"/>'
    '<text x="20" y="168" font-family="JetBrains Mono, monospace" font-size="12" fill="#1e3a8a">100S/hpf -&gt; hflX -&gt; 70S Active</text>'
    '</g>'
    '<g transform="translate(210,610)" font-family="JetBrains Mono, monospace" font-size="13" fill="#1d4ed8" opacity="0.62">'
    '<rect class="gnoto-scan" x="0" y="-22" width="170" height="92" rx="6" fill="rgba(219,234,254,0.45)" stroke="#1d4ed8" stroke-width="1.6"/>'
    '<text x="12" y="0">ATGCGCTACCCGATTCCCGAGCTGACCGTACGTTGGCAATCGATGCTAGCCGATTCGGAACCTGATCGTACG</text>'
    '<text x="12" y="24">ATGCGCTACCCGATTCCGGAGCTGACCGTACGTTGGCAATCAATGCTAGCCGATTCGGAACCTGATCGTACG</text>'
    '<text x="12" y="48">ATGCGCTACCCGAATCCCGAGCTGACCGTACGTTGGCGATCGATGCTAGCCGATTCGGAACCTGATCGTACG</text>'
    '</g></svg></div>'
)


# ------------------------------------------------------------------------------
# CACHED API WRAPPERS (1-HOUR TTL)
# ------------------------------------------------------------------------------
@st.cache_data(ttl=3600, show_spinner=False)
def _c_resolve_org(org: str, email: str, ver: str):
    return be.resolve_organism_name(org, email=email)


@st.cache_data(ttl=3600, show_spinner=False)
def _c_ncbi_summary(org: str, email: str, ver: str):
    return be.fetch_ncbi_genome_summary(org, email)


@st.cache_data(ttl=3600, show_spinner=False)
def _c_bacdive(org: str, ver: str):
    return be.fetch_bacdive_profile(org)


@st.cache_data(ttl=3600, show_spinner=False)
def _c_kegg_pathways(org: str, ver: str):
    return be.fetch_kegg_organism_pathways(org)


@st.cache_data(ttl=3600, show_spinner=False)
def _c_wake_conservation(org: str, ver: str):
    return be.run_wake_and_lyse_conservation(org)


@st.cache_data(ttl=3600, show_spinner=False)
def _c_phage_search(host: str, email: str, ver: str):
    return be.search_genbank_phages(host, retmax=10, email=email)


@st.cache_data(ttl=3600, show_spinner=False)
def _c_phage_scan(acc: str, email: str, ver: str):
    return be.scan_phage_genbank(acc, email)


def cached_resolve_org(org, email):
    return _c_resolve_org(org, email, be.GNOTO_VERSION)


def cached_ncbi_summary(org, email):
    return _c_ncbi_summary(org, email, be.GNOTO_VERSION)


def cached_bacdive(org):
    return _c_bacdive(org, be.GNOTO_VERSION)


def cached_kegg_pathways(org):
    return _c_kegg_pathways(org, be.GNOTO_VERSION)


def cached_wake_conservation(org):
    return _c_wake_conservation(org, be.GNOTO_VERSION)


def cached_phage_search(host, email):
    return _c_phage_search(host, email, be.GNOTO_VERSION)


def cached_phage_scan(acc, email):
    return _c_phage_scan(acc, email, be.GNOTO_VERSION)


# ------------------------------------------------------------------------------
# SESSION STATE
# ------------------------------------------------------------------------------
PRESET_ORGANISMS = [
    ("P. aeruginosa", "Pseudomonas aeruginosa"),
    ("A. baumannii", "Acinetobacter baumannii"),
    ("E. coli", "Escherichia coli"),
    ("K. pneumoniae", "Klebsiella pneumoniae"),
    ("S. aureus", "Staphylococcus aureus"),
    ("M. tuberculosis", "Mycobacterium tuberculosis"),
]

defaults = {
    "batch_results": [],
    "batch_zip": None,
    "target_organism": "Pseudomonas aeruginosa",
    "ncbi_email": "osamakhan.lab@gmail.com",
    "show_bg_anim": True,
    "atlas_ncbi": None,
    "atlas_bacdive": None,
    "atlas_kegg_orgs": {},
    "atlas_kegg_pathways": pd.DataFrame(),
    "wake_organism": "",
    "wake_total_strains": 0,
    "wake_df": pd.DataFrame(),
    "wake_loci_map": {},
    "phage_host_query": "Pseudomonas aeruginosa",
    "phage_search_df": pd.DataFrame(),
    "phage_acc_input": "",
    "phage_scan": None,
    "align_acc_input": "",
    "align_matrix": pd.DataFrame(),
    "align_pairs": pd.DataFrame(),
    "align_fasta": "",
    "fusion_result": None,
    "primer_locus_input": "pae:PA4463",
    "primer_df": pd.DataFrame(),
    "primer_template": "",
    "verify_online_df": None,
    "confirm_df": None,
    "confirm_error": "",
    "batch_confirm": True,
    "batch_max_genomes": 60,
    "last_full_run_summary": "",
    "controls_df": pd.DataFrame(),
    "controls_source_label": "",
    "summary_uploaded_bundle": None,
}
for k, v in defaults.items():
    if k not in st.session_state:
        st.session_state[k] = v
if st.session_state["batch_zip"] is None:
    try:
        with open("/tmp/gnoto_last_batch.zip", "rb") as _zf:
            st.session_state["batch_zip"] = _zf.read()
    except Exception:
        pass


def reset_organism_outputs(new_org: str):
    """Clear stale outputs from any previous organism so records never bleed across species."""
    st.session_state["target_organism"] = new_org
    st.session_state["atlas_ncbi"] = None
    st.session_state["atlas_bacdive"] = None
    st.session_state["atlas_kegg_orgs"] = {}
    st.session_state["atlas_kegg_pathways"] = pd.DataFrame()
    st.session_state["wake_organism"] = new_org
    st.session_state["wake_total_strains"] = 0
    st.session_state["wake_df"] = pd.DataFrame()
    st.session_state["wake_loci_map"] = {}
    st.session_state["phage_host_query"] = new_org
    st.session_state["phage_search_df"] = pd.DataFrame()
    st.session_state["phage_acc_input"] = ""
    st.session_state["phage_scan"] = None
    st.session_state["align_acc_input"] = ""
    st.session_state["align_matrix"] = pd.DataFrame()
    st.session_state["align_pairs"] = pd.DataFrame()
    st.session_state["align_fasta"] = ""
    st.session_state["primer_df"] = pd.DataFrame()
    st.session_state["primer_template"] = ""
    st.session_state["verify_online_df"] = None
    st.session_state["confirm_df"] = None
    st.session_state["confirm_error"] = ""


def run_complete_pipeline(
    raw_org: str,
    *,
    with_crosscheck: bool = False,
    with_tblastn: bool = False,
    scope: str = "all_missing",
    max_genomes: int = gnoto_confirm.DEFAULT_MAX_GENOMES,
):
    """End-to-end search across ALL 5 Gnoto modules for ANY organism."""
    email = st.session_state["ncbi_email"]
    n_steps = 6 + int(with_crosscheck) + int(with_tblastn)
    step = lambda i: f"Step {i}/{n_steps}"
    with st.status(f"Running complete Gnoto {be.GNOTO_VERSION} pipeline for '{raw_org}'...", expanded=True) as status:
        st.write(f"{step(1)} — Resolving canonical scientific name via NCBI Taxonomy...")
        resolved_org = cached_resolve_org(raw_org, email)
        if not resolved_org:
            status.update(label="Please enter a valid organism name.", state="error")
            return
        reset_organism_outputs(resolved_org)
        if resolved_org.lower() != raw_org.strip().lower():
            st.write(f"Resolved `{raw_org.strip()}` -> **`{resolved_org}`**")

        st.write(f"{step(2)} — Fetching NCBI Datasets v2, BacDive v2, and KEGG Pathways for {resolved_org}...")
        st.session_state["atlas_ncbi"] = cached_ncbi_summary(resolved_org, email)
        st.session_state["atlas_bacdive"] = cached_bacdive(resolved_org)
        orgs, pways = cached_kegg_pathways(resolved_org)
        st.session_state["atlas_kegg_orgs"] = orgs
        st.session_state["atlas_kegg_pathways"] = pways

        st.write(f"{step(3)} — Running live universal KEGG KO conservation scan for {resolved_org}...")
        tot, wdf, loci_map = cached_wake_conservation(resolved_org)
        st.session_state["wake_organism"] = resolved_org
        st.session_state["wake_total_strains"] = tot
        st.session_state["wake_df"] = wdf
        st.session_state["wake_loci_map"] = loci_map
        st.session_state["confirm_df"] = None

        chosen_locus = ""
        for preferred_gene in ("hpf", "hflX", "dctA", "aceE", "dadX", "dadA", "mtlK", "mtlD", "rmf"):
            if loci_map.get(preferred_gene):
                chosen_locus = loci_map[preferred_gene][0]
                break
        if chosen_locus:
            st.session_state["primer_locus_input"] = chosen_locus

        st.write(f"{step(4)} — Searching GenBank for complete bacteriophages targeting {resolved_org}...")
        pdf_phages = cached_phage_search(resolved_org, email)
        st.session_state["phage_search_df"] = pdf_phages
        if not pdf_phages.empty:
            top_acc = str(pdf_phages.iloc[0]["Accession"])
            st.session_state["phage_acc_input"] = top_acc
            st.write(f"Scanning top discovered phage `{top_acc}` for safety flags and functional modules...")
            try:
                st.session_state["phage_scan"] = cached_phage_scan(top_acc, email)
            except Exception as e:
                st.write(f"Phage scan warning for `{top_acc}`: {e}")
        else:
            st.write(f"No complete GenBank phage genomes matched `{resolved_org}`.")

        st.write(f"{step(5)} — Computing Pairwise Matrix Diff (cross-strain orthologs or discovered phages)...")
        aligned_done = False
        for preferred_gene in ("hpf", "dctA", "aceE", "hflX", "dadX"):
            loci = loci_map.get(preferred_gene, [])
            if len(loci) >= 2:
                recs = _safe_fetch_kegg_orthologs(loci, max_count=3, max_len=4000, diverse=True)
                if len(recs) >= 2:
                    mat, pair_df = be.compute_pairwise_identity_matrix(recs, mode="global", max_len=4000)
                    st.session_state["align_matrix"] = mat
                    st.session_state["align_pairs"] = pair_df
                    st.session_state["align_fasta"] = "\n".join(f">{r['id']}\n{r['seq']}" for r in recs)
                    aligned_done = True
                    st.write(f"Aligned {len(recs)} `{preferred_gene}` strain orthologs from KEGG for {resolved_org} (most divergent of a spread sample).")
                    break

        if not aligned_done and len(pdf_phages) >= 2:
            top_accs = [str(x) for x in pdf_phages["Accession"].head(3).tolist()]
            st.session_state["align_acc_input"] = ", ".join(top_accs)
            recs = []
            for a in top_accs:
                r = be.fetch_fasta_by_accession(a, email, max_len=4000)
                if r:
                    recs.append(r)
            if len(recs) >= 2:
                mat, pair_df = be.compute_pairwise_identity_matrix(recs, mode="global", max_len=4000)
                st.session_state["align_matrix"] = mat
                st.session_state["align_pairs"] = pair_df
                st.session_state["align_fasta"] = "\n".join(f">{r['id']}\n{r['seq']}" for r in recs)
                aligned_done = True
                st.write(f"Aligned top {len(recs)} discovered phages ({', '.join(top_accs)}).")

        st.write(f"{step(6)} — Refreshing Vector Sandbox & Designing Primer3 PCR Assays...")
        if st.session_state["fusion_result"] is None:
            default_scaf = list(be.M13_COAT_SCAFFOLDS.keys())[0]
            default_pep_key = list(be.TUMOR_PEPTIDE_PRESETS.keys())[0]
            default_lnk = list(be.LINKERS.keys())[0]
            pinfo = be.TUMOR_PEPTIDE_PRESETS[default_pep_key]
            st.session_state["fusion_result"] = be.engineer_cancer_phage_fusion(
                default_scaf, pinfo["seq"], be.LINKERS[default_lnk], include_signal=True, peptide_provenance=pinfo["provenance"]
            )

        if chosen_locus:
            try:
                ntseq = be.fetch_kegg_ntseq(chosen_locus)
                pr_df, pr_err = be.design_pcr_primers(chosen_locus, ntseq, min_prod=120, max_prod=380, opt_tm=62.0, num_return=3)
                if not pr_err:
                    st.session_state["primer_df"] = pr_df
                    st.session_state["primer_template"] = ntseq
                    st.write(f"Designed Primer3 assays for `{chosen_locus}`.")
            except Exception as e:
                st.write(f"Primer3 KEGG fetch skipped: {e}")
        elif st.session_state["fusion_result"]:
            fr_dna = st.session_state["fusion_result"]["codon_opt_dna"]
            pr_df, pr_err = be.design_pcr_primers("M13_Fusion_Construct", fr_dna, min_prod=120, max_prod=380, opt_tm=60.0, num_return=3)
            if not pr_err:
                st.session_state["primer_df"] = pr_df
                st.session_state["primer_template"] = fr_dna
                st.write("Designed Primer3 assays on M13 Fusion DNA (organism not in KEGG prokaryotic loci).")

        cross_note = "not requested"
        if with_crosscheck:
            st.write(f"{step(7)} — Cross-checking every KO locus against KEGG REST and UniProt...")
            try:
                on_df = gnoto_verify.run_online(
                    st.session_state["wake_df"],
                    taxon=str((st.session_state.get("atlas_ncbi") or {}).get("tax_id") or ""),
                )
            except Exception as e:
                on_df, cross_note = pd.DataFrame(), f"failed ({e})"
                st.write(f"Cross-check failed, continuing with the rest of the pipeline: {e}")
            if on_df is not None and not on_df.empty:
                st.session_state["verify_online_df"] = on_df
                cross_note = ", ".join(f"{k} {v}" for k, v in on_df["Status"].value_counts().items())
                st.write(f"Cross-check complete — {cross_note}.")
            elif cross_note == "not requested":
                cross_note = "nothing to cross-check (no KEGG KO rows)"
                st.write("Nothing to cross-check: this organism returned no KEGG KO rows.")

        confirm_note = "not requested"
        if with_tblastn:
            n = 6 + int(with_crosscheck) + 1
            st.session_state["confirm_error"] = ""
            targets = gnoto_confirm.select_targets(st.session_state["wake_df"], scope)
            if not gnoto_confirm.blast_available():
                confirm_note = "skipped: BLAST+ (tblastn) not installed"
                st.write(
                    f"{step(n)} — tBLASTn skipped: `tblastn` was not found on PATH. Install NCBI BLAST+ "
                    "(`apt install ncbi-blast+` or `conda install -c bioconda blast`). Section 2b of the "
                    "dossier will list every call still awaiting confirmation."
                )
            elif targets is None or targets.empty:
                confirm_note = "nothing to confirm (no variable or absent KO)"
                st.write(f"{step(n)} — tBLASTn not needed: every KO is present in all complete KEGG genomes.")
            else:
                st.write(
                    f"{step(n)} — tBLASTn on {len(targets)} KO(s) across their missing genomes "
                    "(downloads assemblies from NCBI; this is the slow step)..."
                )
                prog = st.progress(0.0, text="Starting tBLASTn...")
                try:
                    cdf = run_confirmation_current(
                        scope, max_genomes, genes=None,
                        progress=lambda msg, i, n: prog.progress(min(1.0, (i + 1) / max(n, 1)), text=msg),
                    )
                except Exception as e:
                    cdf, confirm_note = pd.DataFrame(), f"failed ({e})"
                    st.session_state["confirm_error"] = str(e)
                    st.write(f"tBLASTn failed, continuing: {e}")
                finally:
                    prog.empty()
                if cdf is not None and not cdf.empty:
                    miss = cdf[cdf["Role"] == "missing"]
                    rescued = int((miss["Call"] == "HIT").sum())
                    confirm_note = f"{rescued}/{len(miss)} genome(s) rescued"
                    st.write(f"tBLASTn complete — {confirm_note}. Filter audit is in dossier Section 2b.")

        st.session_state["last_full_run_summary"] = (
            f"Complete search finished for {resolved_org} at {be.utc_now_str()} — "
            f"KEGG Genomes: {tot} | Phages Found: {len(pdf_phages)} | Primer Target: {chosen_locus or 'Fusion DNA'}"
            + (f" | Cross-check: {cross_note}" if with_crosscheck else "")
            + (f" | tBLASTn: {confirm_note}" if with_tblastn else "")
        )
        _done = "Complete Gnoto search finished"
        if with_crosscheck or with_tblastn:
            _done += " (cross-check" + (" + tBLASTn" if with_tblastn else "") + " included)"
        status.update(label=f"{_done} for {resolved_org}!", state="complete", expanded=False)


# ------------------------------------------------------------------------------
# PROVENANCE-AWARE MARKDOWN DOSSIER BUILDER
# ------------------------------------------------------------------------------
def current_verification() -> "pd.DataFrame":
    """Offline checks + (if the user ran them) the cached online cross-check, over the live session state."""
    st_ = st.session_state
    df = gnoto_verify.run_offline({
        "atlas_ncbi": st_["atlas_ncbi"], "atlas_bacdive": st_["atlas_bacdive"],
        "wake_df": st_["wake_df"], "wake_total_strains": st_["wake_total_strains"],
        "phage_scan": st_["phage_scan"], "align_pairs": st_["align_pairs"], "align_matrix": st_["align_matrix"],
        "fusion_result": st_["fusion_result"], "primer_df": st_["primer_df"], "primer_template": st_["primer_template"],
    })
    online = st_.get("verify_online_df")
    if online is not None and not online.empty:
        df = pd.concat([df, online], ignore_index=True)
        df = df.sort_values("Status", key=lambda c: c.map(gnoto_verify._ORDER), kind="stable").reset_index(drop=True)
    return df


def verification_markdown() -> str:
    df = current_verification()
    md = gnoto_verify.to_markdown(df)
    if st.session_state.get("verify_online_df") is None:
        md += "\n> Online UniProt/KEGG cross-check has not been run in this session (SKIP). Run it from the verification panel.\n"
    return md


def _dossier_tblastn_section() -> list:
    """Section 2b. Always rendered: an un-run tBLASTn step is stated, never silently omitted."""
    cdf = st.session_state.get("confirm_df")
    head = ["## 2b. tBLASTn Confirmation & Filter Results (per genome)"]

    if cdf is not None and not cdf.empty:
        return head + [
            "> **Interpretation:** `INTACT_SHORT_ORF` (<100 aa, E<=1e-3) & `INTACT_STANDARD_ORF` (>=100 aa) = intact single-frame match (>=70% ID, >=85% best-HSP cov; rescued). "
            "`CONTIG_BREAK` = >=70% ID, <85% best-HSP cov within <=75 bp of a contig edge (assembly break, not rescued). "
            "`SPLIT_ORF` = >=70% ID, >=80% `qcovs`, <85% best-HSP cov (probable frameshift/indel/pseudogene, not rescued). "
            "`DIVERGENT` = 35-70% ID, single-HSP `qcovhsp >= 35%`, E<=1e-3 (probable paralog, not rescued). "
            "A hit shows sequence presence, not expression or function.",
            "",
            gnoto_confirm.filter_summary_markdown(cdf),
        ]

    wdf = st.session_state.get("wake_df")
    try:
        targets = gnoto_confirm.select_targets(wdf, "all_missing") if wdf is not None and not wdf.empty else pd.DataFrame()
    except Exception:
        targets = pd.DataFrame()

    if targets is None or targets.empty:
        return head + [
            "- **Status:** `NOT APPLICABLE` — no variable or absent KO in this organism's KEGG set, so there is "
            "nothing for tBLASTn to confirm. Every KO above is present in all complete genomes KEGG holds.",
            "",
        ]

    have_blast = False
    try:
        have_blast = gnoto_confirm.blast_available()
    except Exception:
        pass
    err = str(st.session_state.get("confirm_error", "") or "")
    if err:
        status, reason = "FAILED", (
            f"tBLASTn started but raised an error, so no genome was confirmed: `{err}`. "
            "This is a software fault, not a result: it says nothing about whether these genes are present.")
    elif not have_blast:
        status, reason = "NOT RUN", "BLAST+ (`tblastn`) is not installed or not on `PATH` in this environment."
    else:
        status, reason = "NOT RUN", "The confirmation step was not run in this session; start it from the tBLASTn panel."

    rows = []
    for _, r in targets.iterrows():
        rows.append({
            "Gene": r.get("Gene", ""),
            "KO_ID": r.get("KO_ID", ""),
            "Conservation_%": r.get("Conservation_%", ""),
            "Status_in_KEGG": r.get("Status", ""),
            "Genomes_Awaiting_tBLASTn": r.get("Missing_Strains", ""),
        })

    return head + [
        f"- **Status:** `{status}` — {reason}",
        "- **Consequence:** Every KO marked *variable* or *absent* in Section 2 is an **unconfirmed annotation call**. "
        "A KO missing from KEGG may be a true gene loss or an annotation gap, and the two cannot be told apart from "
        "the KO table alone. Short ORFs (<100 aa) are the ones annotation pipelines miss most often, so a short-ORF "
        "absence is the least safe of all to quote.",
        "- **Do not** cite any absence below as gene loss until this section carries a filter result for it.",
        "",
        "#### Calls Awaiting tBLASTn Confirmation",
        be.df_to_md(pd.DataFrame(rows)),
        "",
    ]


def _dossier_crosscheck_section() -> list:
    """Section 2c. The cross-checks, broken out of the Section 0 table so they are readable on their own."""
    lines = ["## 2c. Cross-Checks (independent recomputation against second sources)"]

    online = st.session_state.get("verify_online_df")
    lines.append("### 2c-i. Online KEGG + UniProt Cross-Check")
    if online is not None and not online.empty:
        counts = online["Status"].value_counts().to_dict()
        lines += [
            "- **Method:** Each KEGG example locus is re-fetched from KEGG REST and its UniProt record, then the KO "
            "assignment, product name and protein length are compared between the two. A `PASS` means the two sources "
            "do not contradict each other; it is not experimental proof of function.",
            "- **Result:** " + " | ".join(f"`{k}`: **{v}**" for k, v in counts.items()),
            "",
            be.df_to_md(online[[c for c in ["Module", "Check", "Status", "Detail"] if c in online.columns]]),
            "",
        ]
    else:
        lines += [
            "- **Status:** `NOT RUN` — KEGG/UniProt cross-check has not been run in this session. KO assignments, "
            "product names and protein lengths in Section 2 are therefore single-source (KEGG only) and unverified.",
            "",
        ]

    lines.append("### 2c-ii. Cross-Species tBLASTn Provenance")
    cdf = st.session_state.get("confirm_df")
    xs = pd.DataFrame()
    if cdf is not None and not cdf.empty and "Note" in cdf.columns:
        xs = cdf[cdf["Note"].fillna("").astype(str).str.contains("cross-species", case=False, na=False)]
    if not xs.empty:
        lines += [
            "- **Method:** For a KO absent from every genome in this organism's KEGG set, no same-species query protein "
            "exists, so a verified donor protein from another organism was used as the tBLASTn query.",
            "- **Caveat:** Identity below 70% is expected across species. Treat `HIT` and `DIVERGENT` from a cross-species "
            "query as a lead to check by hand, not as a confirmed ortholog.",
            "",
            be.df_to_md(xs[[c for c in ["Gene", "KO_ID", "Kegg_Org", "Assembly", "Role", "Call", "Bucket",
                                        "Identity_%", "Best_HSP_Cov_%", "Evalue", "Note"] if c in xs.columns]]),
            "",
        ]
    else:
        lines += [
            "- **Status:** No cross-species query was used — every confirmed gene had a same-species KEGG locus "
            "available as the tBLASTn query, so identities are directly comparable."
            if (cdf is not None and not cdf.empty) else
            "- **Status:** `NOT RUN` — depends on the tBLASTn step in Section 2b.",
            "",
        ]
    return lines


def build_gnoto_dossier() -> str:
    lines = [
        f"# Gnoto {be.GNOTO_VERSION} — Verified Provenance Research Dossier",
        f"- **Generated:** {be.utc_now_str()}",
        f"- **Active Organism Query:** {st.session_state['target_organism']}",
        "- **Evidence Standard:** Every output below is tagged with its source record and evidence tier. Computational/database outputs require independent verification before thesis or publication use.",
        "",
    ]
    lines.append(verification_markdown())

    ncbi = st.session_state["atlas_ncbi"]
    bd = st.session_state["atlas_bacdive"]
    if ncbi or (bd and bd["found"]):
        lines.append("## 1. Organism Atlas (Separated Genomic vs. Phenotypic Provenance)")
        if ncbi:
            lines += [
                "### 1A. Reference Genome Record `[NCBI Datasets v2]`",
                f"- **Organism:** {ncbi['organism']} (TaxID: `{ncbi['tax_id']}`)",
                f"- **Reference Genome Strain:** `{ncbi['genome_strain']}`",
                f"- **Assembly Accession:** `{ncbi['accession']}` ({ncbi['assembly_level']}) | **BioSample:** `{ncbi['biosample']}`",
                f"- **Metrics:** Size `{ncbi['genome_mb']} Mbp` | GC `{ncbi['gc_percent']}%` | Genes `{ncbi['gene_count']}`",
                f"- **Record URL:** {ncbi['source_url'] or 'N/A'} (Retrieved: {ncbi['retrieved_utc']})",
                f"- **Lineage:** {ncbi['lineage']}",
            ]
        if bd and bd["found"]:
            lines += [
                "### 1B. Phenotypic Reference Record `[BacDive API v2]`",
                f"- **Phenotypic Reference Strain:** `{bd['strain_designation']}` (BacDive ID: `{bd['bacdive_id']}` | Type strain: `{bd['is_type_strain']}`)",
                f"- **Record URL:** {bd['record_url']} (Retrieved: {bd['retrieved_utc']})",
                f"- **Morphology & Safety:** {bd['gram_stain']} | {bd['cell_shape']} | {bd['motility']} | {bd['oxygen_tolerance']} | {bd['spore_formation']} | **{bd['biosafety_level']}**",
                f"- **Growth Optima:** Temp `{bd['optimal_temp_c']}` | pH `{bd['optimal_ph']}`",
                f"- **Culture Media:** {', '.join(bd['culture_media']) if bd['culture_media'] else 'Not listed'}",
                f"- **Positive Carbon Utilization (Strain-Specific):** {', '.join(bd['carbon_substrates']) if bd['carbon_substrates'] else 'Not listed'}",
            ]
        if ncbi and bd and bd["found"]:
            _, match_note = be.check_strain_match(ncbi["genome_strain"], bd["strain_designation"])
            lines.append(f"- **Strain Provenance Check:** {match_note}")
        lines.append("")

    if not st.session_state["wake_df"].empty:
        worg = st.session_state["wake_organism"] or st.session_state["target_organism"]
        cols_keep = [c for c in ["Organism", "Substrate_or_Axis", "Gene", "Example_Locus", "Locus_Choice_Basis", "KO_ID", "Strains", "Conservation_%", "Alt_Route", "Alt_Route_Strains", "Biological_Role", "Status", "tBLASTn_Checked", "tBLASTn_Rescued", "tBLASTn_Split_ORF", "tBLASTn_Contig_Break", "tBLASTn_Divergent", "tBLASTn_Bucket"] if c in st.session_state["wake_df"].columns]
        lines += [
            f"## 2. Wake-and-Lyse KEGG Ortholog (KO) Presence — {worg} (`{st.session_state['wake_total_strains']}` Complete Genomes in KEGG)",
            "> **Scope Note:** Measures universal KEGG KO presence across complete genomes in KEGG only—does NOT prove universal substrate utilization or physiological awakening in unsequenced clinical MDR isolates.",
            be.df_to_md(st.session_state["wake_df"][cols_keep]),
            "",
        ]

    lines += _dossier_tblastn_section()
    lines += _dossier_crosscheck_section()
    ps = st.session_state["phage_scan"]
    if ps:
        lines += [
            f"## 3. Phage Preliminary GenBank Screen (`{ps['accession']}`)",
            f"- **Source:** {ps['source_url']} (Retrieved: {ps['retrieved_utc']})",
            f"- **Title:** {ps['description']}",
            f"- **Genome:** {ps['length_bp']:,} bp | **GC:** {ps['gc_percent']}% | **Total CDS:** {ps['cds_count']} | **Hypothetical/Uncharacterized CDS:** {ps['hypothetical_count']} ({ps['hypothetical_pct']}%)",
            f"- **Classification `[Preliminary Text Screen]`:** {ps['classification']}",
            f"- **Keyword Flag Counts:** Lysogeny={len(ps['flags']['integrase_lysogeny'])}, Toxin/Virulence={len(ps['flags']['toxin_virulence'])}, AMR={len(ps['flags']['amr_genes'])} (specific={ps.get('n_specific_flags', 0)}, generic={ps.get('n_generic_flags', 0)}; generic = common words, verify with CARD/VFDB)",
            f"- **Annotated Functional Assets (Unverified):** Lysis={len(ps['useful']['lysis_endolysin'])}, Tail/RBP={len(ps['useful']['tail_fiber_rbp'])}, Depolymerase={len(ps['useful']['depolymerase'])}",
        ]
        if not ps["flagged_df"].empty:
            lines += ["### Flagged GenBank CDS Requiring Manual Review", be.df_to_md(ps["flagged_df"])]
        lines.append("")

    if not st.session_state["align_matrix"].empty:
        lines += [
            "## 4. Pairwise Sequence Comparison `[Browser Alignment — Check Truncation & Coverage]`",
            be.df_to_md(st.session_state["align_matrix"].reset_index().rename(columns={"index": "Sequence"})),
            "",
            "### Alignment Telemetry (Coverage, Gaps & Truncation Status)",
            be.df_to_md(
                st.session_state["align_pairs"][
                    [
                        "Seq_A", "Seq_B", "Mode", "Full_Len_A", "Full_Len_B",
                        "Truncated", "Aligned_Cols", "Gaps", "Identity_%",
                        "Query_Cov_Full_%", "Subject_Cov_Full_%", "Duplicate_Check",
                    ]
                ]
            ),
            "",
        ]

    fr = st.session_state["fusion_result"]
    if fr:
        lines += [
            "## 5. Cancer-Phage Engineered Fusion Construct `[In Silico Estimate Only]`",
            f"- **Scaffold:** {fr['scaffold_name']}",
            f"- **Peptide:** `{fr['peptide']}` | **Provenance:** {fr['peptide_provenance']}",
            f"- **Linker:** `{fr['linker']}` | **Total Insert Size:** `{fr['insert_aa_length']} aa`",
            f"- **Display Feasibility Check:** **{fr['display_risk_level']}** — {fr['display_feasibility']}",
            f"- **Length Reconciliation:** {fr['length_breakdown']}",
            f"- **Mature Protein Biophysics:** MW `{fr['mw_kda']} kDa` | pI `{fr['pI']}` | Charge pH 6.5 `{fr['charge_pH_6_5']:+.2f}` | Charge pH 7.4 `{fr['charge_pH_7_4']:+.2f}` | Instability `{fr['instability_index']}` ({fr['stability_label']})",
            f"- **Cloning DNA:** `{fr['dna_length_bp']} bp` (GC `{fr['dna_gc_percent']}%`) | Restriction Sites: {', '.join(fr['internal_restriction_sites'])}",
            "- **Caveat:** Computational metrics do not establish phage assembly, display stability, tumor specificity, or efficacy.",
            "",
        ]

    if not st.session_state["primer_df"].empty:
        lines += [
            "## 6. Primer3 PCR Assays `[Single-Template Thermodynamics — Run NCBI Primer-BLAST]`",
            be.df_to_md(st.session_state["primer_df"]),
            "",
        ]

    if st.session_state.get("controls_df") is not None and not st.session_state["controls_df"].empty:
        lines += ["", gnoto_controls.scorecard_markdown(st.session_state["controls_df"])]

    return "\n".join(lines)


def collect_fasta() -> str:
    parts = []
    if st.session_state["phage_scan"]:
        parts.append(st.session_state["phage_scan"]["fasta"])
    if st.session_state["fusion_result"]:
        parts.append(st.session_state["fusion_result"]["colabfold_fasta"])
        parts.append(st.session_state["fusion_result"]["dna_fasta"])
    if st.session_state["align_fasta"]:
        parts.append(st.session_state["align_fasta"])
    return "\n".join(parts)


def run_confirmation_current(scope: str, max_genomes: int, genes=None, progress=None):
    """tBLASTn confirmation for the organism currently in the session; stores results and annotates the KO table."""
    wdf = st.session_state["wake_df"]
    cdf = gnoto_confirm.confirm_variable_kos(wdf, scope=scope, max_genomes=int(max_genomes), genes=genes or None, progress=progress)
    if not cdf.empty:
        st.session_state["confirm_df"] = cdf
        st.session_state["wake_df"] = gnoto_confirm.apply_confirmation(wdf, cdf)
    return cdf


def snapshot_current_run(label: str, online_ran: bool, confirm_status: str = "no") -> dict:
    """Freeze everything the current session holds for one organism (dossier, table, JSON, FASTA)."""
    import json as _j
    st_ = st.session_state
    vdf = current_verification()
    wdf = st_["wake_df"]
    notes = []
    if wdf is None or wdf.empty:
        notes.append("no KEGG KO data")
    if not st_["phage_scan"]:
        notes.append("no phage scanned")
    try:
        json_text = _j.dumps(gnoto_export.build_round(st_), indent=2)
    except Exception as e:
        json_text = None
        notes.append(f"closed-loop JSON skipped ({e})")
    return {
        "label": label, "organism": st_["target_organism"], "counts": vdf["Status"].value_counts().to_dict(),
        "online_ran": online_ran, "confirm_status": confirm_status, "notes": notes, "dossier_md": build_gnoto_dossier(),
        "tblastn_csv": (st_["confirm_df"].to_csv(index=False) if st_.get("confirm_df") is not None and not st_["confirm_df"].empty else ""),
        "tblastn_filter_csv": (gnoto_export.build_tblastn_filter_csv(st_["confirm_df"]) if st_.get("confirm_df") is not None and not st_["confirm_df"].empty else ""),
        "table_csv": wdf.to_csv(index=False) if wdf is not None and not wdf.empty else "",
        "json_text": json_text, "fasta": collect_fasta(), "wake_df": wdf.copy() if wdf is not None else pd.DataFrame(),
    }


_BATCH_ZIP_CACHE = "/tmp/gnoto_last_batch.zip"


def _persist_batch_progress(results: list):
    """Save batch results + ZIP incrementally after every organism so an early click or reconnect never loses data."""
    zip_bytes = _safe_build_batch_zip(results, be.GNOTO_VERSION, be.utc_now_str())
    st.session_state["batch_results"] = list(results)
    st.session_state["batch_zip"] = zip_bytes
    try:
        with open(_BATCH_ZIP_CACHE, "wb") as _f:
            _f.write(zip_bytes)
    except Exception:
        pass


def run_batch_scan(presets: list):
    """Complete search + online cross-check + (optional) tBLASTn confirmation for every preset."""
    results = []
    st.session_state["batch_results"] = []
    st.session_state["batch_zip"] = None
    bar = st.progress(0.0, text="Starting all-organism scan — keep this tab open and do not click buttons until 100%...")
    for i, (label, full) in enumerate(presets):
        bar.progress(i / len(presets), text=f"[{i + 1}/{len(presets)}] {full}: complete search (do not click away yet)")
        try:
            run_complete_pipeline(full)
            _bd = st.session_state["atlas_bacdive"]
            if st.session_state["wake_df"].empty and st.session_state["atlas_ncbi"] is None and not (_bd and _bd.get("found")):
                raise RuntimeError("search returned no data (name not resolved or databases unreachable)")
            bar.progress((i + 0.65) / len(presets), text=f"[{i + 1}/{len(presets)}] {full}: online UniProt + KEGG cross-check...")
            try:
                on = gnoto_verify.run_online(
                    st.session_state["wake_df"],
                    taxon=str((st.session_state.get("atlas_ncbi") or {}).get("tax_id") or ""),
                )
            except Exception:
                on = pd.DataFrame()
            st.session_state["verify_online_df"] = on if not on.empty else None
            confirm_status = "not requested"
            if st.session_state.get("batch_confirm", True):
                if not gnoto_confirm.blast_available():
                    confirm_status = "skipped: BLAST+ (tblastn) not installed"
                elif gnoto_confirm.select_targets(st.session_state["wake_df"], "all_missing").empty:
                    confirm_status = "nothing to confirm (no variable KOs)"
                else:
                    bar.progress((i + 0.8) / len(presets), text=f"[{i + 1}/{len(presets)}] {full}: tBLASTn confirmation (downloads genomes, slow)...")
                    try:
                        cdf = run_confirmation_current("all_missing", st.session_state.get("batch_max_genomes", 60))
                        if cdf.empty:
                            confirm_status = "no result"
                        else:
                            n_err = int(cdf["Call"].isin(["ERROR", "NO_ASSEMBLY"]).sum())
                            confirm_status = "yes" + (f" ({n_err} genome(s) errored)" if n_err else "")
                    except Exception as ce:
                        confirm_status = f"failed: {type(ce).__name__}: {ce}"[:160]
            results.append(snapshot_current_run(label, online_ran=not on.empty, confirm_status=confirm_status))
        except Exception as e:
            results.append({"label": label, "organism": full, "error": f"{type(e).__name__}: {e}"})
        _persist_batch_progress(results)
    bar.progress(1.0, text="All 6 organisms finished! Download the ZIP below or from EXPORT WORKFLOW (sidebar).")


# ------------------------------------------------------------------------------
# LEFT SIDEBAR
# ------------------------------------------------------------------------------
with st.sidebar:
    if _STALE_MODULES:
        st.warning("Outdated file(s) detected on disk: " + "; ".join(_STALE_MODULES) + ". Update these in GitHub root and reboot Streamlit Cloud.")
    st.markdown("### ANALYSIS CONFIGURATION")
    st.session_state["ncbi_email"] = st.text_input(
        "NCBI API Email (Required by NCBI)",
        value=st.session_state["ncbi_email"],
        help="Required by NCBI Entrez usage policy. Never stored externally.",
    )

    st.markdown("**QUICK PRESETS (CLICK TO LOAD)**")
    for _i in range(0, len(PRESET_ORGANISMS), 2):
        for _col, (_label, _full) in zip(st.columns(2), PRESET_ORGANISMS[_i:_i + 2]):
            if _col.button(_label, use_container_width=True):
                st.session_state["target_organism"] = _full
    st.session_state["batch_confirm"] = st.checkbox(
        "Include tBLASTn confirmation", value=st.session_state.get("batch_confirm", True),
        help="After the cross-check, searches the raw DNA of KEGG genomes that lack a variable KO. Needs BLAST+ (tblastn); "
             "downloads genomes, so the scan takes noticeably longer.")
    st.session_state["batch_max_genomes"] = int(st.number_input(
        "Max missing genomes per KO (tBLASTn)", min_value=1, max_value=60, value=int(st.session_state.get("batch_max_genomes", 60)), step=1))
    if st.button(
        "SCAN ALL 6 PRESETS + CROSS-CHECK + tBLASTn", type="primary", use_container_width=True,
        help="Runs the complete search, the online UniProt + KEGG cross-check and (if ticked) the tBLASTn confirmation "
             "for every preset, then offers one ZIP with all dossiers and tBLASTn results. Takes many minutes: keep this page open.",
    ):
        st.session_state["_run_batch"] = True
    if st.session_state.get("batch_results"):
        st.caption(
            f"Last all-organism scan: {sum(1 for r in st.session_state['batch_results'] if not r.get('error'))}"
            f"/{len(st.session_state['batch_results'])} organisms succeeded. Download is under EXPORT WORKFLOW."
        )

    st.divider()
    st.markdown("### VISUAL BACKDROP")
    st.session_state["show_bg_anim"] = st.toggle(
        "Animated Molecular Backdrop",
        value=st.session_state["show_bg_anim"],
        help="Turn off for static cleanroom screenshots.",
    )

    st.divider()
    st.markdown("### AUTO-VERIFICATION")
    _vdf = current_verification()
    st.caption(gnoto_verify.summarize(_vdf))
    if st.button(
        "RE-RUN ONLINE CROSS-CHECK (UniProt + KEGG)", use_container_width=True,
        help="Already included in RUN EVERYTHING. Use this only to refresh the cross-check on its own.",
    ):
        with st.spinner("Cross-checking KO loci against KEGG records and UniProt..."):
            _on = gnoto_verify.run_online(
                st.session_state["wake_df"],
                taxon=str((st.session_state.get("atlas_ncbi") or {}).get("tax_id") or ""),
            )
            if _on.empty:
                st.warning("Nothing to cross-check yet: run the Wake-and-Lyse KO analysis first.")
            else:
                st.session_state["verify_online_df"] = _on
                _vdf = current_verification()
                st.caption(gnoto_verify.summarize(_vdf))
    st.markdown("##### tBLASTn CONFIRMATION OF VARIABLE KOs")
    st.caption(
        "Already included in **RUN EVERYTHING** — this panel is for re-running one or two genes on their own. "
        "Searches the raw DNA of every KEGG genome that lacks a KO, using a protein from a genome that has it, so a gene "
        "that was never annotated (typical for very short ORFs such as rmf) is not mistaken for a deletion. "
        "Counts a genome as rescued only for an intact single-frame hit (>=70% ID, >=85% best-HSP cov; short ORFs <100 aa also require E<=1e-3). Flags CONTIG_BREAK (<=75 bp from contig edge) and SPLIT_ORF (<85% best-HSP cov). DIVERGENT uses single-HSP qcovhsp>=35% and E<=1e-3 (no qcovs summing). Needs BLAST+ (tblastn)."
    )
    _cc1, _cc2, _cc3 = st.columns([1.2, 1, 1])
    _scope = _cc1.selectbox(
        "KOs to check", ["variable", "all_missing"], index=1,
        help="'variable' = present in some genomes only. 'all_missing' (the default) also checks KOs absent from every genome, using a donor protein from another species.",
    )
    _maxg = _cc2.number_input("Max missing genomes per KO", min_value=1, max_value=60, value=60, step=1)
    _wdf_now = st.session_state["wake_df"]
    _targets = gnoto_confirm.select_targets(_wdf_now, _scope)
    _gene_pick = _cc3.multiselect("Genes (blank = all)", list(_targets["Gene"]) if len(_targets) else [])
    if st.button(
        "RE-RUN tBLASTn", use_container_width=True, disabled=_wdf_now.empty or _targets.empty,
        help="Already included in RUN EVERYTHING. Use this to re-check selected genes.",
    ):
        if not gnoto_confirm.blast_available():
            st.error("tblastn was not found. Install NCBI BLAST+ (apt: ncbi-blast+, conda: blast) and restart Gnoto.")
        else:
            _bar = st.progress(0.0, text="Starting...")
            def _prog(msg, i, n):
                _bar.progress(min(1.0, (i + 1) / max(n, 1)), text=msg)
            with st.spinner("Downloading genomes and running tBLASTn..."):
                _cdf = run_confirmation_current(_scope, int(_maxg), _gene_pick or None, _prog)
            _bar.empty()
            if _cdf.empty:
                st.warning("Nothing to confirm for this selection.")
            else:
                _vdf = current_verification()
                st.caption(gnoto_verify.summarize(_vdf))
    if st.session_state.get("confirm_df") is not None and not st.session_state["confirm_df"].empty:
        _cdf_sb = st.session_state["confirm_df"]
        _frep_sb = gnoto_confirm.build_filter_report_df(_cdf_sb)
        with st.expander("tBLASTn results & filter audit (per genome)"):
            st.dataframe(_frep_sb, use_container_width=True, hide_index=True)
            st.download_button(
                "DOWNLOAD tBLASTn RESULTS (.CSV)", data=_cdf_sb.to_csv(index=False),
                file_name=f"Gnoto_tBLASTn_{datetime.date.today()}.csv", mime="text/csv",
            )
            st.download_button(
                "DOWNLOAD tBLASTn FILTER REPORT (.CSV)", data=_frep_sb.to_csv(index=False),
                file_name=f"Gnoto_tBLASTn_FilterReport_{datetime.date.today()}.csv", mime="text/csv",
            )
    with st.expander("Show verification checks"):
        st.dataframe(_vdf, use_container_width=True, hide_index=True)

    st.divider()
    st.markdown("### EXPORT WORKFLOW")
    dossier_md = build_gnoto_dossier()

    if st.session_state.get("batch_zip"):
        st.download_button(
            "DOWNLOAD ALL ORGANISMS (.ZIP)",
            data=st.session_state["batch_zip"],
            file_name=f"Gnoto_v{be.GNOTO_VERSION}_AllOrganisms_{datetime.date.today()}.zip",
            mime="application/zip",
            use_container_width=True,
            help="Every preset organism: dossier (with tBLASTn filter results), KO table, tBLASTn results, tBLASTn filter report, closed-loop JSON, sequences, plus cross-organism summaries.",
        )

    _cdf_now = st.session_state.get("confirm_df")
    _wdf_exp = st.session_state["wake_df"]
    _json_for_zip = ""
    try:
        import json as _json_zip
        _json_for_zip = _json_zip.dumps(gnoto_export.build_round(st.session_state), indent=2)
    except Exception:
        _json_for_zip = ""
    _tb_csv_now = _cdf_now.to_csv(index=False) if _cdf_now is not None and not _cdf_now.empty else ""
    _tb_flt_now = gnoto_export.build_tblastn_filter_csv(_cdf_now) if _cdf_now is not None and not _cdf_now.empty else ""
    st.download_button(
        "DOWNLOAD DOSSIER + tBLASTn + FILTER (.ZIP)",
        data=gnoto_export.build_organism_zip(
            st.session_state["target_organism"], be.GNOTO_VERSION, be.utc_now_str(), dossier_md,
            ko_csv=_wdf_exp.to_csv(index=False) if not _wdf_exp.empty else "",
            tblastn_csv=_tb_csv_now,
            tblastn_filter_csv=_tb_flt_now,
            json_text=_json_for_zip,
            fasta=collect_fasta(),
        ),
        file_name=f"Gnoto_v{be.GNOTO_VERSION}_{re.sub(r'[^a-z0-9]+', '-', st.session_state['target_organism'].lower()).strip('-')}_{datetime.date.today()}.zip",
        mime="application/zip",
        use_container_width=True,
        help="One file: dossier (.md, with tBLASTn filter results in Section 2b), KO table (.csv), tBLASTn results (.csv), "
             "tBLASTn filter report (.csv), closed-loop JSON (.json), and sequences (.fasta).",
    )
    if _cdf_now is not None and not _cdf_now.empty:
        st.download_button(
            "DOWNLOAD tBLASTn FILTER REPORT (.CSV)",
            data=_tb_flt_now.encode("utf-8"),
            file_name=f"Gnoto_v{be.GNOTO_VERSION}_tBLASTn_FilterReport_{datetime.date.today()}.csv",
            mime="text/csv",
            use_container_width=True,
            key="export_filter_report_btn",
        )

    st.download_button(
        "DOWNLOAD DOSSIER (.MD)",
        data=dossier_md.encode("utf-8"),
        file_name=f"Gnoto_v{be.GNOTO_VERSION}_Dossier_{datetime.date.today()}.md",
        mime="text/markdown",
        use_container_width=True,
    )

    csv_export = (
        st.session_state["wake_df"].to_csv(index=False)
        if not st.session_state["wake_df"].empty
        else st.session_state["phage_scan"]["flagged_df"].to_csv(index=False)
        if st.session_state["phage_scan"] and not st.session_state["phage_scan"]["flagged_df"].empty
        else st.session_state["primer_df"].to_csv(index=False)
        if not st.session_state["primer_df"].empty
        else "Module,Status\nGnoto,Run any tab to populate CSV\n"
    )
    st.download_button(
        "DOWNLOAD TABLE (.CSV)",
        data=csv_export.encode("utf-8"),
        file_name=f"Gnoto_Data_{datetime.date.today()}.csv",
        mime="text/csv",
        use_container_width=True,
    )

    _fasta_txt = collect_fasta()
    st.download_button(
        "EXPORT SEQUENCES (.FASTA)",
        data=(_fasta_txt if _fasta_txt else ">Gnoto_Empty\n").encode("utf-8"),
        file_name=f"Gnoto_Sequences_{datetime.date.today()}.fasta",
        mime="text/plain",
        use_container_width=True,
    )

    try:
        _loop_doc = gnoto_export.build_round(st.session_state)
        import json as _json
        st.download_button(
            "DOWNLOAD CLOSED-LOOP (.JSON)",
            data=_json.dumps(_loop_doc, indent=2).encode("utf-8"),
            file_name=f"Gnoto_v{be.GNOTO_VERSION}_closedloop_{datetime.date.today()}.json",
            mime="application/json",
            use_container_width=True,
            help="Schema 0.3 contract for the post-lab tool: reference isolate, KEGG KO profile, "
                 "KO-support priors, phage flags, and an empty experiment design.",
        )
    except ValueError:
        st.caption("Closed-loop JSON appears after you run a search.")
    except Exception as _exc:
        st.caption(f"Closed-loop JSON unavailable: {_exc}")

    with st.expander("1-CLICK COPY DOSSIER (.MD)", expanded=False):
        st.code(dossier_md, language="markdown")

if st.session_state["show_bg_anim"]:
    st.markdown(UNIFIED_BG_SVG, unsafe_allow_html=True)


# ------------------------------------------------------------------------------
# TOP HEADER BAR + UNIVERSAL 1-CLICK COMPLETE SEARCH BAR
# ------------------------------------------------------------------------------
st.markdown(
    f"""
    <div class="gnoto-header">
        <div>
            <div class="gnoto-title">Gnoto {be.GNOTO_VERSION}</div>
            <div class="gnoto-sub">Genome-Confirmed Ortholog &amp; Pathway Verification Workbench</div>
        </div>
        <div style="display:flex; gap:8px; align-items:center; flex-wrap:wrap;">
            <span class="gnoto-pill">Active: {st.session_state['target_organism']}</span>
            <span class="gnoto-pill">{datetime.date.today()}</span>
        </div>
    </div>
    """,
    unsafe_allow_html=True,
)

cmd1, cmd2, cmd3 = st.columns([3.2, 1.8, 1.3])
global_org_input = cmd1.text_input(
    "Universal Organism Search (Works across ALL tabs)",
    value=st.session_state["target_organism"],
    label_visibility="collapsed",
    placeholder="Type ANY organism (e.g., Acinetobacter baumannii, Pseudomonas aeruginosa, Staphylococcus aureus, Aspergillus niger...)",
)
run_all_clicked = cmd2.button(
    "RUN EVERYTHING (SEARCH + CROSS-CHECK + tBLASTn)", type="primary", use_container_width=True,
    help="One click runs the complete search across all tabs, then the KEGG + UniProt cross-check, then the "
         "tBLASTn confirmation of every variable or absent KO. The dossier comes out complete. Untick "
         "'Include tBLASTn confirmation' in the sidebar to stop before the slow genome downloads.",
)
run_atlas_clicked = cmd3.button("ATLAS ONLY", use_container_width=True)

if run_all_clicked and global_org_input.strip():
    run_complete_pipeline(
        global_org_input.strip(),
        with_crosscheck=True,
        with_tblastn=bool(st.session_state.get("batch_confirm", True)),
        scope="all_missing",
        max_genomes=int(st.session_state.get("batch_max_genomes", gnoto_confirm.DEFAULT_MAX_GENOMES)),
    )
    st.rerun()

if st.session_state.pop("_run_batch", False):
    run_batch_scan(PRESET_ORGANISMS)
    st.rerun()

if st.session_state.get("batch_zip"):
    _n_res = len(st.session_state.get("batch_results") or [])
    _n_ok = sum(1 for _r in (st.session_state.get("batch_results") or []) if not _r.get("error"))
    _label_zip = (
        f"DOWNLOAD ALL ORGANISMS (.ZIP) — {_n_ok}/{_n_res} PACKAGED"
        if _n_res else "DOWNLOAD LAST ALL-ORGANISM SCAN (.ZIP)"
    )
    st.download_button(
        _label_zip,
        data=st.session_state["batch_zip"],
        file_name=f"Gnoto_v{be.GNOTO_VERSION}_AllOrganisms_{datetime.date.today()}.zip",
        mime="application/zip",
        type="primary",
        use_container_width=True,
        key="main_batch_zip_btn",
    )
if st.session_state.get("batch_results"):
    with st.expander("Last all-organism scan", expanded=True):
        _rows = []
        for _r in st.session_state["batch_results"]:
            _c = _r.get("counts", {})
            _rows.append({
                "Organism": _r.get("organism"), "FAIL": _c.get("FAIL", 0), "WARN": _c.get("WARN", 0),
                "PASS": _c.get("PASS", 0), "INFO": _c.get("INFO", 0), "SKIP": _c.get("SKIP", 0),
                "Cross-check": "yes" if _r.get("online_ran") else "no",
                "Note": _r.get("error") or "; ".join(_r.get("notes", [])),
            })
        st.dataframe(pd.DataFrame(_rows), use_container_width=True, hide_index=True)

if run_atlas_clicked and global_org_input.strip():
    resolved = cached_resolve_org(global_org_input.strip(), st.session_state["ncbi_email"])
    reset_organism_outputs(resolved)
    with st.spinner(f"Querying NCBI Datasets v2, BacDive v2, and KEGG for {resolved}..."):
        st.session_state["atlas_ncbi"] = cached_ncbi_summary(resolved, st.session_state["ncbi_email"])
        st.session_state["atlas_bacdive"] = cached_bacdive(resolved)
        orgs, pways = cached_kegg_pathways(resolved)
        st.session_state["atlas_kegg_orgs"] = orgs
        st.session_state["atlas_kegg_pathways"] = pways
    st.rerun()

if st.session_state["last_full_run_summary"]:
    st.caption(st.session_state["last_full_run_summary"])


# ------------------------------------------------------------------------------
# MAIN 7-TAB WORKBENCH (5 CORE MODULES + SYNTHETIC CONTROLS + RESEARCH SUMMARY)
# ------------------------------------------------------------------------------
tab1, tab2, tab3, tab4, tab5, tab6, tab7 = st.tabs([
    "01 ORGANISM ATLAS",
    "02 MATRIX DIFF",
    "03 PHAGE SCREEN",
    "04 VECTOR SANDBOX",
    "05 PRIMER3",
    "06 SYNTHETIC CONTROLS",
    "07 RESEARCH SUMMARY",
])


# ==============================================================================
# TAB 1: ORGANISM ATLAS + UNIVERSAL LIVE KEGG KO CONSERVATION SCAN
# ==============================================================================
with tab1:
    ncbi = st.session_state["atlas_ncbi"]
    bd = st.session_state["atlas_bacdive"]

    if ncbi:
        if ncbi.get("error"):
            st.warning(ncbi["error"])

        if bd and bd["found"]:
            is_match, match_note = be.check_strain_match(ncbi["genome_strain"], bd["strain_designation"])
            if is_match:
                st.info(f"PROVENANCE CHECK: {match_note}")
            else:
                st.warning(f"PROVENANCE WARNING: {match_note}")

        st.markdown(f"##### NCBI REFERENCE GENOME RECORD — {ncbi['organism'].upper()}")
        g1, g2, g3, g4 = st.columns(4)
        g1.markdown(
            f'<div class="metric-card"><div class="metric-label">Reference Genome Strain</div>'
            f'<div class="metric-value">{ncbi["genome_strain"]}</div>'
            f'<div class="metric-sub">TaxID: {ncbi["tax_id"]} | {ncbi["accession"]}</div></div>',
            unsafe_allow_html=True,
        )
        g2.markdown(
            f'<div class="metric-card"><div class="metric-label">Genome Size</div>'
            f'<div class="metric-value">{ncbi["genome_mb"] if ncbi["genome_mb"] else "N/A"} Mbp</div>'
            f'<div class="metric-sub">Level: {ncbi["assembly_level"]}</div></div>',
            unsafe_allow_html=True,
        )
        g3.markdown(
            f'<div class="metric-card"><div class="metric-label">GC Content</div>'
            f'<div class="metric-value">{ncbi["gc_percent"] if ncbi["gc_percent"] else "N/A"}%</div>'
            f'<div class="metric-sub">Annotated Genes: {ncbi["gene_count"] if ncbi["gene_count"] else "N/A"}</div></div>',
            unsafe_allow_html=True,
        )
        g4.markdown(
            f'<div class="metric-card"><div class="metric-label">BioSample &amp; Timestamp</div>'
            f'<div class="metric-value" style="font-size:1.05rem;">{ncbi["biosample"]}</div>'
            f'<div class="metric-sub">{ncbi["retrieved_utc"]}</div></div>',
            unsafe_allow_html=True,
        )

        st.markdown("##### BACDIVE PHENOTYPIC REFERENCE RECORD")
        if bd and bd["found"]:
            p1, p2, p3, p4 = st.columns(4)
            p1.markdown(
                f'<div class="metric-card"><div class="metric-label">Phenotypic Reference Strain</div>'
                f'<div class="metric-value" style="font-size:1.02rem;">{bd["strain_designation"]}</div>'
                f'<div class="metric-sub">BacDive: {bd["bacdive_id"]} | Type: {bd["is_type_strain"]}</div></div>',
                unsafe_allow_html=True,
            )
            p2.markdown(
                f'<div class="metric-card"><div class="metric-label">Biosafety Level</div>'
                f'<div class="metric-value">{bd["biosafety_level"]}</div>'
                f'<div class="metric-sub">Source: BacDive {bd["bacdive_id"]}</div></div>',
                unsafe_allow_html=True,
            )
            p3.markdown(
                f'<div class="metric-card"><div class="metric-label">Optimum Temp / pH</div>'
                f'<div class="metric-value">{bd["optimal_temp_c"]}</div>'
                f'<div class="metric-sub">pH: {bd["optimal_ph"]}</div></div>',
                unsafe_allow_html=True,
            )
            p4.markdown(
                f'<div class="metric-card"><div class="metric-label">Morphology &amp; Oxygen</div>'
                f'<div class="metric-value" style="font-size:1.0rem;">{bd["gram_stain"]} | {bd["cell_shape"]}</div>'
                f'<div class="metric-sub">{bd["motility"]} | {bd["oxygen_tolerance"]} | {bd["spore_formation"]}</div></div>',
                unsafe_allow_html=True,
            )
        else:
            st.info("No BacDive v2 strain record returned (BacDive covers Bacteria and Archaea only).")

        st.markdown("")
        col_l, col_r = st.columns([1.15, 1])
        with col_l:
            st.markdown("#### STRAIN-SPECIFIC CULTURE & CARBON PROFILE (BACDIVE V2)")
            if bd and bd["found"]:
                st.caption(f"Source record: [{bd['record_url']}]({bd['record_url']}) — applies to `{bd['strain_designation']}`, not automatically to all clinical isolates.")
                st.write(f"**Culture Media:** {', '.join(bd['culture_media']) if bd['culture_media'] else 'Not listed'}")
                st.write(f"**Positive Carbon Utilization:** {', '.join(bd['carbon_substrates']) if bd['carbon_substrates'] else 'Not listed in primary strain'}")
                st.write(f"**Isolation Habitats:** {', '.join(bd['isolation_sources']) if bd['isolation_sources'] else 'Not listed'}")
            st.caption(f"**NCBI Lineage:** {ncbi['lineage']}")

        with col_r:
            st.markdown("#### REFERENCE ASSEMBLIES (NCBI DATASETS V2)")
            if not ncbi["recent_assemblies"].empty:
                st.dataframe(ncbi["recent_assemblies"], use_container_width=True, hide_index=True)
            if not st.session_state["atlas_kegg_pathways"].empty:
                with st.expander(f"KEGG PATHWAYS ({len(st.session_state['atlas_kegg_orgs'])} COMPLETE GENOMES FOUND)"):
                    st.dataframe(st.session_state["atlas_kegg_pathways"], use_container_width=True, hide_index=True)
    else:
        st.info("Type ANY organism in the search bar above and click **RUN EVERYTHING** or **ATLAS ONLY**.")

    st.divider()
    st.markdown("#### UNIVERSAL WAKE-AND-LYSE KEGG ORTHOLOG (KO) CONSERVATION SCAN (ANY BACTERIUM)")
    cw1, cw2 = st.columns([3.2, 1.5])
    kegg_org_in = cw1.text_input(
        "Organism for Live KEGG KO Scan",
        value=st.session_state["target_organism"],
        help="Queries universal KEGG Ortholog IDs (dctA, aceE, dadX, dadA, mtlK, mtlD, hpf, rmf, hflX) across all complete KEGG genomes of this organism.",
    )
    if cw2.button("RUN LIVE KEGG KO SCAN", type="primary", use_container_width=True):
        resolved_kegg_org = cached_resolve_org(kegg_org_in, st.session_state["ncbi_email"])
        with st.spinner(f"Querying KEGG REST for complete {resolved_kegg_org} genomes & universal KOs..."):
            tot, wdf, loci_map = cached_wake_conservation(resolved_kegg_org)
            st.session_state["wake_organism"] = resolved_kegg_org
            st.session_state["wake_total_strains"] = tot
            st.session_state["wake_df"] = wdf
            st.session_state["wake_loci_map"] = loci_map
            st.session_state["confirm_df"] = None
            if tot == 0:
                st.warning(f"No complete KEGG genomes found for '{resolved_kegg_org}'. Check spelling or try a bacterial species in KEGG.")

    if not st.session_state["wake_df"].empty:
        wdf = st.session_state["wake_df"]
        worg = st.session_state["wake_organism"] or st.session_state["target_organism"]
        wc1, wc2 = st.columns([1.45, 1])
        with wc1:
            st.dataframe(wdf, use_container_width=True, hide_index=True)
        with wc2:
            fig_cons = px.bar(
                wdf.sort_values("Conservation_%"),
                x="Conservation_%",
                y="Gene",
                color="Category",
                orientation="h",
                text="Strains",
                title=f"{worg} — KEGG KO Presence ({st.session_state['wake_total_strains']} Genomes)",
                color_discrete_sequence=["#1e3a8a", "#1d4ed8", "#2563eb", "#0284c7", "#0369a1"],
            )
            fig_cons.update_layout(
                paper_bgcolor="rgba(255,255,255,0.78)",
                plot_bgcolor="rgba(248,250,252,0.85)",
                font=dict(family="IBM Plex Sans, sans-serif", color="#0f172a"),
                height=380,
                margin=dict(l=12, r=12, t=42, b=12),
                xaxis=dict(range=[0, 116], gridcolor="rgba(148,163,184,0.3)"),
            )
            st.plotly_chart(fig_cons, use_container_width=True, key="tab1_kegg_bar")


# ==============================================================================
# TAB 2: MATRIX DIFF & ALIGNMENT (ANY ACCESSIONS, KEGG ORTHOLOGS, OR FASTA)
# ==============================================================================
with tab2:
    st.markdown("#### MULTI-SEQUENCE PAIRWISE ALIGNMENT & TELEMETRY")
    st.caption(
        "Compare ANY 2–5 NCBI accessions, cross-strain KEGG orthologs for your active organism, or custom FASTA sequences. "
        "Reports alignment mode, full vs. compared length, truncation status, gaps, and full-length query/subject coverage."
    )

    opt1, opt2, opt3 = st.columns([1.7, 0.9, 1.0])
    mode_align = opt1.radio(
        "Input Source",
        ["Fetch NCBI Accessions", "Organism KEGG Orthologs", "Paste Custom FASTA"],
        horizontal=True,
    )
    aln_mode = opt2.selectbox("Alignment Mode", ["global", "local"])
    max_bp = opt3.number_input("Browser Length Cap (bp/aa)", min_value=500, max_value=12000, value=4000, step=1000)

    records_to_align = []
    if mode_align == "Fetch NCBI Accessions":
        default_accs = st.session_state["align_acc_input"] or "QB273229, QB273228, QB369010"
        acc_str = st.text_input(
            "Enter 2-5 comma-separated GenBank nucleotide or protein accessions",
            value=default_accs,
            help="Type ANY NCBI accessions (phage genomes, genes, or proteins).",
        )
        if st.button("FETCH & ALIGN ACCESSIONS", type="primary"):
            st.session_state["align_acc_input"] = acc_str
            accs = [a.strip() for a in acc_str.split(",") if a.strip()][:5]
            if len(accs) < 2:
                st.warning("Enter at least 2 accessions separated by commas.")
            else:
                with st.spinner("Fetching FASTA records from NCBI and computing pairwise alignments..."):
                    for a in accs:
                        rec = be.fetch_fasta_by_accession(a, st.session_state["ncbi_email"], max_len=int(max_bp))
                        if rec:
                            records_to_align.append(rec)
                        else:
                            st.error(f"Could not fetch accession: `{a}`")

    elif mode_align == "Organism KEGG Orthologs":
        loci_map = st.session_state["wake_loci_map"]
        avail_genes = [g for g, lst in loci_map.items() if len(lst) >= 2]
        if avail_genes:
            kc1, kc2 = st.columns([2, 1])
            sel_gene = kc1.selectbox(
                f"Select conserved gene in {st.session_state['wake_organism'] or st.session_state['target_organism']}",
                avail_genes,
            )
            n_strains = kc2.slider("Number of strains to compare", min_value=2, max_value=min(5, len(loci_map[sel_gene])), value=min(3, len(loci_map[sel_gene])))
            if st.button("FETCH & ALIGN KEGG ORTHOLOGS", type="primary"):
                with st.spinner(f"Fetching {n_strains} strain sequences for `{sel_gene}` from KEGG..."):
                    records_to_align = _safe_fetch_kegg_orthologs(loci_map[sel_gene], max_count=n_strains, max_len=int(max_bp), diverse=True)
        else:
            st.info("Run **RUN EVERYTHING** or **RUN LIVE KEGG KO SCAN** on Tab 1 first to populate organism-specific KEGG orthologs, or enter manual KEGG loci below.")
        manual_kegg = st.text_input("Or type 2-5 comma-separated KEGG loci (e.g., abau:ABAYE0001, abn:AB57_0001)", value="")
        if st.button("ALIGN MANUAL KEGG LOCI", type="primary") and manual_kegg.strip():
            loci_in = [x.strip() for x in manual_kegg.split(",") if x.strip()][:5]
            with st.spinner("Fetching nucleotide sequences from KEGG..."):
                records_to_align = be.fetch_kegg_ortholog_records(loci_in, max_count=5, max_len=int(max_bp))

    else:
        fasta_raw = st.text_area(
            "Paste 2-5 FASTA sequences",
            height=170,
            value=">M13_pVIII_WT\nAEGDDPAKAAFNSLQASATEYIGYAWAMVVVIVGATIGIKLFKKFTSKAS\n>M13_pVIII_RGD4C\nACDCRGDCFCGGGGGAEGDDPAKAAFNSLQASATEYIGYAWAMVVVIVGATIGIKLFKKFTSKAS",
        )
        if st.button("ALIGN CUSTOM FASTA", type="primary"):
            cur_id, cur_seq = None, []
            for line in fasta_raw.splitlines():
                line = line.strip()
                if line.startswith(">"):
                    if cur_id:
                        full_s = "".join(cur_seq).upper()
                        records_to_align.append({
                            "id": cur_id, "description": cur_id,
                            "seq": full_s[:int(max_bp)], "full_length": len(full_s),
                            "compared_length": min(len(full_s), int(max_bp)),
                            "truncated": len(full_s) > int(max_bp),
                        })
                    cur_id = line[1:].split()[0]
                    cur_seq = []
                elif line:
                    cur_seq.append(line)
            if cur_id:
                full_s = "".join(cur_seq).upper()
                records_to_align.append({
                    "id": cur_id, "description": cur_id,
                    "seq": full_s[:int(max_bp)], "full_length": len(full_s),
                    "compared_length": min(len(full_s), int(max_bp)),
                    "truncated": len(full_s) > int(max_bp),
                })

    if len(records_to_align) >= 2:
        mat, pair_df = be.compute_pairwise_identity_matrix(records_to_align, mode=aln_mode, max_len=int(max_bp))
        st.session_state["align_matrix"] = mat
        st.session_state["align_pairs"] = pair_df
        st.session_state["align_fasta"] = "\n".join(f">{r['id']}\n{r['seq']}" for r in records_to_align)

    if not st.session_state["align_matrix"].empty:
        pdf = st.session_state["align_pairs"]
        if (pdf["Truncated"] != "No").any():
            st.warning(
                "TRUNCATION WARNING: One or more sequences exceeded the browser length cap and were aligned on their "
                f"leading prefix ({int(max_bp)} bp/aa) only. Do NOT report this as whole-genome identity."
            )
        if (pdf["Identity_%"] == 100.0).any():
            st.info("DUPLICATE CHECK: At least one pair showed 100.0% identity — verify whether entries are identical alleles or duplicate submissions.")

        am1, am2 = st.columns([1, 1.25])
        with am1:
            st.markdown("**PAIRWISE IDENTITY MATRIX (%)**")
            st.dataframe(st.session_state["align_matrix"], use_container_width=True)
            fig_hm = px.imshow(
                st.session_state["align_matrix"],
                text_auto=True,
                color_continuous_scale="Blues",
                zmin=0,
                zmax=100,
                title="Pairwise Identity Heatmap (%)",
            )
            fig_hm.update_layout(
                paper_bgcolor="rgba(255,255,255,0.78)",
                font=dict(family="IBM Plex Sans, sans-serif", color="#0f172a"),
                height=320,
                margin=dict(l=10, r=10, t=40, b=10),
            )
            st.plotly_chart(fig_hm, use_container_width=True, key="tab2_align_heatmap")

        with am2:
            st.markdown("**ALIGNMENT TELEMETRY (COVERAGE, GAPS & COMPLETENESS)**")
            st.dataframe(
                pdf[
                    [
                        "Seq_A", "Seq_B", "Mode", "Full_Len_A", "Full_Len_B",
                        "Truncated", "Aligned_Cols", "Gaps", "Identity_%",
                        "Query_Cov_Full_%", "Subject_Cov_Full_%", "Duplicate_Check",
                    ]
                ],
                use_container_width=True,
                hide_index=True,
            )
            for _, row in pdf.iterrows():
                with st.expander(f"{row['Seq_A']} vs {row['Seq_B']} | {row['Identity_%']}% ID | Full Cov: {row['Query_Cov_Full_%']}% / {row['Subject_Cov_Full_%']}%"):
                    st.code(row["Preview"], language="text")


# ==============================================================================
# TAB 3: EVIDENCE-AWARE PHAGE SAFETY & MODULE SCREEN (ANY HOST / ANY ACCESSION)
# ==============================================================================
with tab3:
    st.markdown("#### BACTERIOPHAGE PRELIMINARY GENBANK SCREEN (EVIDENCE-AWARE)")
    st.caption(
        "Discover and screen bacteriophages for ANY host organism. Absence of keyword hits does NOT prove an obligately lytic or safe phage — "
        "always confirm independently with Pharokka, CheckV, CARD, and VFDB."
    )
    col_ph1, col_ph2 = st.columns([1, 1.45])

    with col_ph1:
        st.markdown("**1. DISCOVER COMPLETE PHAGES IN GENBANK**")
        host_kw = st.text_input(
            "Target Host Organism or Genus",
            value=st.session_state["phage_host_query"] or st.session_state["target_organism"],
        )
        if st.button("SEARCH GENBANK PHAGES", use_container_width=True):
            resolved_host = cached_resolve_org(host_kw, st.session_state["ncbi_email"])
            st.session_state["phage_host_query"] = resolved_host
            with st.spinner(f"Mining complete {resolved_host} phages from NCBI GenBank..."):
                st.session_state["phage_search_df"] = cached_phage_search(resolved_host, st.session_state["ncbi_email"])
                if not st.session_state["phage_search_df"].empty:
                    st.session_state["phage_acc_input"] = str(st.session_state["phage_search_df"].iloc[0]["Accession"])
        if not st.session_state["phage_search_df"].empty:
            st.dataframe(st.session_state["phage_search_df"], use_container_width=True, hide_index=True, height=300)

    with col_ph2:
        st.markdown("**2. RUN PRELIMINARY GENBANK CDS SCREEN**")
        if not st.session_state["phage_search_df"].empty:
            disc_accs = st.session_state["phage_search_df"]["Accession"].astype(str).tolist()
            picked_acc = st.selectbox("Quick-Pick Discovered Phage Accession", disc_accs)
            acc_default = picked_acc
        else:
            acc_default = st.session_state["phage_acc_input"] or "PX753235"

        acc_in = st.text_input("Or Enter Any GenBank Phage Accession", value=acc_default)
        if st.button("RUN SAFETY & MODULE SCREEN", type="primary", use_container_width=True):
            st.session_state["phage_acc_input"] = acc_in.strip()
            with st.spinner(f"Downloading & auditing GenBank CDS features for {acc_in.strip()}..."):
                try:
                    st.session_state["phage_scan"] = cached_phage_scan(acc_in.strip(), st.session_state["ncbi_email"])
                except Exception as e:
                    st.error(f"Could not scan `{acc_in}`: {e}")

        ps = st.session_state["phage_scan"]
        if ps:
            st.markdown(
                f"**Record:** [`{ps['accession']}`]({ps['source_url']}) — {ps['description']}  \n"
                f"**Genome:** {ps['length_bp']:,} bp | **GC:** {ps['gc_percent']}% | **Total CDS:** {ps['cds_count']} | "
                f"**Hypothetical / Uncharacterized:** `{ps['hypothetical_count']} ({ps['hypothetical_pct']}%)`"
            )

            fdf = ps["flagged_df"]

            def _split(cat):
                if fdf.empty:
                    return 0, 0
                sub = fdf[fdf["Category"] == cat]
                return int((sub["Confidence"] == "specific").sum()), int((sub["Confidence"] == "generic").sum())

            def _badge(label, cat):
                sp, ge = _split(cat)
                if sp:
                    return f'<span class="badge-red">{label}: {sp} specific, {ge} generic (Manual Review)</span>'
                if ge:
                    return f'<span class="badge-amber">{label}: {ge} generic only (likely benign; verify)</span>'
                return f'<span class="badge-neutral">{label}: 0 (Unverified)</span>'

            b_lys = _badge("Lysogeny Keywords", "Safety Flag — Lysogeny Keyword")
            b_tox = _badge("Toxin Keywords", "Safety Flag — Toxin/Virulence Keyword")
            b_amr = _badge("AMR Keywords", "Safety Flag — AMR Keyword")
            b_hyp = f'<span class="badge-amber">Hypothetical Blind Spot: {ps["hypothetical_pct"]}% CDS</span>'
            st.markdown(f"{b_lys}{b_tox}{b_amr}{b_hyp}", unsafe_allow_html=True)

            if ps.get("n_specific_flags", 0) > 0:
                st.warning(ps["classification"])
            else:
                st.info(ps["classification"])

            if not ps["flagged_df"].empty:
                st.markdown("**FLAGGED GENBANK FEATURES (TRACEABLE COORDINATES & PROTEIN IDS)**")
                st.dataframe(ps["flagged_df"], use_container_width=True, hide_index=True)

            mdf = ps["modules_df"]
            annotated = mdf[mdf["Category"] != "Hypothetical / Other"]
            if not annotated.empty:
                color_map = {
                    "Structural / Capsid": "#1d4ed8",
                    "Tail Fiber / RBP": "#4f46e5",
                    "Depolymerase": "#7c3aed",
                    "Lysis Cassette": "#d97706",
                    "DNA Replication / Packaging": "#0284c7",
                    "Safety Flag — Lysogeny Keyword": "#dc2626",
                    "Safety Flag — Toxin/Virulence Keyword": "#b91c1c",
                    "Safety Flag — AMR Keyword": "#ea580c",
                }
                fig_gen = go.Figure()
                for cat, grp in annotated.groupby("Category"):
                    fig_gen.add_trace(go.Bar(
                        y=["Genome"] * len(grp),
                        x=grp["Length_bp"],
                        base=grp["Start_bp"],
                        orientation="h",
                        name=cat,
                        marker_color=color_map.get(cat, "#64748b"),
                        hovertext=grp["Product"] + " [" + grp["Protein_ID"] + "] (" + grp["Start_bp"].astype(str) + "-" + grp["End_bp"].astype(str) + " bp)",
                        hoverinfo="text+name",
                    ))
                fig_gen.update_layout(
                    barmode="overlay",
                    title="Annotated GenBank Features Map (Excluding Hypothetical CDS)",
                    paper_bgcolor="rgba(255,255,255,0.78)",
                    plot_bgcolor="rgba(248,250,252,0.85)",
                    font=dict(family="IBM Plex Sans, sans-serif", color="#0f172a"),
                    height=230,
                    margin=dict(l=12, r=12, t=42, b=20),
                    xaxis_title="Genome Coordinate (bp)",
                    yaxis=dict(showticklabels=False),
                    legend=dict(orientation="h", y=-0.4),
                )
                st.plotly_chart(fig_gen, use_container_width=True, key="tab3_phage_map")

            with st.expander("VIEW ALL ANNOTATED FEATURES & CANDIDATE FUNCTIONAL ASSETS"):
                st.write(f"**Lysis-Associated ({len(ps['useful']['lysis_endolysin'])}):** {', '.join(ps['useful']['lysis_endolysin'][:8]) or 'None annotated'}")
                st.write(f"**Tail Fibers / RBPs ({len(ps['useful']['tail_fiber_rbp'])}):** {', '.join(ps['useful']['tail_fiber_rbp'][:8]) or 'None annotated'}")
                st.write(f"**Depolymerases ({len(ps['useful']['depolymerase'])}):** {', '.join(ps['useful']['depolymerase'][:8]) or 'None annotated'}")
                st.dataframe(annotated, use_container_width=True, hide_index=True)


# ==============================================================================
# TAB 4: CANCER-PHAGE SANDBOX (CUSTOM PEPTIDE, CUSTOM LINKER, STERIC GUARD)
# ==============================================================================
with tab4:
    st.markdown("#### CANCER-PHAGE PEPTIDE & M13 CHIMERIC VECTOR SANDBOX (IN SILICO EXPLORATORY)")
    st.caption(
        "Enter any tumor-homing peptide and preset or custom spacer linker. Computes theoretical biophysical properties on the mature cleaved coat protein "
        "while exporting full cloning DNA (optional periplasmic signal leader + stop codon)."
    )

    fc1, fc2, fc3 = st.columns([1.4, 1.3, 1])
    scaffold_choice = fc1.selectbox("Filamentous Phage Coat Scaffold", list(be.M13_COAT_SCAFFOLDS.keys()))
    pep_preset = fc2.selectbox("Tumor-Homing Peptide Preset", list(be.TUMOR_PEPTIDE_PRESETS.keys()))
    linker_choice = fc3.selectbox("Spacer Linker Preset", list(be.LINKERS.keys()))

    preset_info = be.TUMOR_PEPTIDE_PRESETS[pep_preset]
    fc4, fc5, fc6 = st.columns([1.6, 1.2, 1])
    custom_pep = fc4.text_input("Peptide Sequence (1-letter AA)", value=preset_info["seq"])
    custom_lnk = fc5.text_input("Linker Sequence (editable)", value=be.LINKERS[linker_choice])
    inc_sig = fc6.checkbox("Include Periplasmic Signal Leader", value=True)
    prov_text = preset_info["provenance"] if custom_pep.strip().upper() == preset_info["seq"] else "Custom user-entered peptide (verify literature provenance)."

    if st.button("SYNTHESIZE IN SILICO CHIMERIC CONSTRUCT", type="primary"):
        st.session_state["fusion_result"] = be.engineer_cancer_phage_fusion(
            scaffold_choice, custom_pep, custom_lnk, include_signal=inc_sig, peptide_provenance=prov_text
        )

    fr = st.session_state["fusion_result"]
    if fr:
        if "HIGH RISK" in fr["display_risk_level"]:
            st.warning(f"DISPLAY FEASIBILITY — {fr['display_risk_level']}: {fr['display_feasibility']}")
        else:
            st.info(f"DISPLAY FEASIBILITY — {fr['display_risk_level']}: {fr['display_feasibility']}")

        m1, m2, m3, m4 = st.columns(4)
        m1.markdown(
            f'<div class="metric-card"><div class="metric-label">Est. Charge (Tumor pH 6.5)</div>'
            f'<div class="metric-value">{fr["charge_pH_6_5"]:+.2f}</div>'
            f'<div class="metric-sub">Blood pH 7.4: {fr["charge_pH_7_4"]:+.2f}</div></div>',
            unsafe_allow_html=True,
        )
        m2.markdown(
            f'<div class="metric-card"><div class="metric-label">Mature Protein pI / MW</div>'
            f'<div class="metric-value">{fr["pI"]} / {fr["mw_kda"]} kDa</div>'
            f'<div class="metric-sub">Mature: {fr["aa_length"]} aa (Insert: {fr["insert_aa_length"]} aa)</div></div>',
            unsafe_allow_html=True,
        )
        m3.markdown(
            f'<div class="metric-card"><div class="metric-label">Instability Index</div>'
            f'<div class="metric-value">{fr["instability_index"]}</div>'
            f'<div class="metric-sub">{fr["stability_label"]} | GRAVY: {fr["gravy"]}</div></div>',
            unsafe_allow_html=True,
        )
        m4.markdown(
            f'<div class="metric-card"><div class="metric-label">Cloning DNA Total</div>'
            f'<div class="metric-value">{fr["dna_length_bp"]} bp</div>'
            f'<div class="metric-sub">GC: {fr["dna_gc_percent"]}% | Signal: {fr["signal_bp"]} bp</div></div>',
            unsafe_allow_html=True,
        )

        st.markdown("")
        st.markdown(
            f"**Exact Sequence Accounting:** {fr['length_breakdown']}  \n"
            f"**Peptide Provenance:** {fr['peptide_provenance']}  \n"
            f"**Internal Restriction Sites:** {', '.join(fr['internal_restriction_sites'])}"
        )

        sc1, sc2 = st.columns(2)
        with sc1:
            st.markdown("**MATURE CHIMERIC COAT PROTEIN (ALPHAFOLD / COLABFOLD READY)**")
            st.code(fr["colabfold_fasta"], language="text")
        with sc2:
            st.markdown("**E. COLI CODON-OPTIMIZED CLONING DNA (SIGNAL LEADER + TAA STOP)**")
            st.code(fr["dna_fasta"], language="text")


# ==============================================================================
# TAB 5: PRIMER3 PCR DESIGNER (ANY ORGANISM KEGG LOCUS, NCBI ACCESSION, OR DNA)
# ==============================================================================
with tab5:
    st.markdown("#### PRIMER3 GC-OPTIMIZED PCR DESIGNER")
    st.caption(
        "Design primers for ANY organism's KEGG locus (auto-populated from your active organism's KEGG scan), ANY NCBI nucleotide accession, "
        "or custom/engineered DNA. Mandatory check: verify genome-wide specificity on NCBI Primer-BLAST before ordering."
    )

    pmode = st.radio(
        "DNA Template Source",
        ["KEGG Gene Locus", "NCBI Nucleotide Accession", "Paste Custom DNA (or Fusion DNA)"],
        horizontal=True,
    )
    pcol1, pcol2, pcol3 = st.columns([2.2, 1, 1])

    kegg_locus = ""
    ncbi_primer_acc = ""
    custom_dna = ""

    if pmode == "KEGG Gene Locus":
        discovered_options = []
        for g, lst in st.session_state["wake_loci_map"].items():
            if lst:
                discovered_options.append(f"{g} — {lst[0]}")
        default_loc = st.session_state["primer_locus_input"] or "pae:PA4463"
        if discovered_options:
            picked_opt = pcol1.selectbox(
                f"Discovered Loci for {st.session_state['wake_organism'] or st.session_state['target_organism']}",
                discovered_options,
            )
            default_loc = picked_opt.split(" — ")[-1].strip()
        kegg_locus = pcol1.text_input("Or Type Any KEGG Locus ID", value=default_loc)
        seq_id = kegg_locus.strip()
    elif pmode == "NCBI Nucleotide Accession":
        ncbi_primer_acc = pcol1.text_input("NCBI Nucleotide Accession (Gene / CDS / Amplicon)", value="")
        seq_id = ncbi_primer_acc.strip()
    else:
        default_dna = st.session_state["fusion_result"]["codon_opt_dna"] if st.session_state["fusion_result"] else ""
        seq_id = pcol1.text_input("Target Name", value="Gnoto_Custom_Target")
        custom_dna = st.text_area("Paste DNA Template (>=120 bp)", value=default_dna, height=120)

    opt_tm = pcol2.number_input("Optimal Tm (C)", min_value=52.0, max_value=68.0, value=62.0, step=0.5)
    max_amp = pcol3.number_input("Max Amplicon (bp)", min_value=150, max_value=1200, value=380, step=20)

    if st.button("DESIGN PCR PRIMERS", type="primary"):
        with st.spinner("Designing GC-balanced primers via Primer3..."):
            try:
                if pmode == "KEGG Gene Locus":
                    st.session_state["primer_locus_input"] = kegg_locus.strip()
                    dna_template = be.fetch_kegg_ntseq(kegg_locus.strip())
                elif pmode == "NCBI Nucleotide Accession":
                    rec = be.fetch_fasta_by_accession(ncbi_primer_acc.strip(), st.session_state["ncbi_email"], max_len=25000)
                    if not rec:
                        raise ValueError(f"Could not fetch nucleotide FASTA for '{ncbi_primer_acc}'.")
                    dna_template = rec["seq"]
                else:
                    dna_template = custom_dna

                pdf, err = be.design_pcr_primers(seq_id, dna_template, min_prod=120, max_prod=int(max_amp), opt_tm=opt_tm, num_return=3)
                if err:
                    st.error(err)
                else:
                    st.session_state["primer_df"] = pdf
                    st.session_state["primer_template"] = dna_template
            except Exception as e:
                st.error(f"Could not fetch or design primers: {e}")

    if not st.session_state["primer_df"].empty:
        st.dataframe(st.session_state["primer_df"], use_container_width=True, hide_index=True)
        st.caption("Verify off-target binding on [NCBI Primer-BLAST](https://www.ncbi.nlm.nih.gov/tools/primer-blast/) before wet-lab synthesis.")


# ==============================================================================
# TAB 6: PHASE 2 SYNTHETIC PERTURBATION CONTROLS & THRESHOLD VALIDATION
# ==============================================================================
with tab6:
    st.markdown("#### PHASE 2 — IN-SILICO PERTURBATION CONTROLS & CLASSIFIER BENCHMARK")
    st.caption(
        "Empirical threshold validation directly on Gnoto's live `gnoto_confirm.py` classifier. "
        "Auto-locates intact CDS loci in raw DNA, applies known perturbations (clean deletion, truncation, "
        "contig-edge split, 1 bp frameshift, and divergent homolog), and measures sensitivity, specificity, and bucket confusion."
    )

    ctrl_mode = st.radio(
        "Control Mode",
        [
            "Interactive Live Test (Active Organism KEGG Genes)",
            "Custom FASTA Perturbation Test (Upload Genome + Query Protein)",
            "Load 300-Case Batch Benchmark (.CSV from CLI / Colab)",
        ],
        horizontal=True,
    )

    with st.expander("Classifier Thresholds Under Test (Default = Gnoto v2.0.0 Production Rules)", expanded=False):
        tc1, tc2, tc3, tc4 = st.columns(4)
        test_min_id = tc1.number_input("Identity Floor (%)", min_value=40.0, max_value=95.0, value=float(gnoto_confirm.HIT_MIN_ID), step=5.0)
        test_min_hsp = tc2.number_input("Best-HSP Cov Floor (%)", min_value=50.0, max_value=99.0, value=float(gnoto_confirm.SPLIT_MIN_HSP_COV), step=5.0)
        test_edge_bp = tc3.number_input("Contig-Edge Limit (bp)", min_value=10, max_value=300, value=int(gnoto_confirm.CONTIG_EDGE_BP), step=5)
        test_pad_bp = tc4.number_input("Synthetic Edge Break Pad (bp)", min_value=0, max_value=150, value=20, step=5)
        st.caption("Stress-test values either side of 70% ID, 85% best-HSP coverage, and 75 bp edge distance to justify thresholds empirically.")

    if ctrl_mode == "Interactive Live Test (Active Organism KEGG Genes)":
        wdf_ctrl = st.session_state.get("wake_df")
        avail_ctrl_genes = []
        if wdf_ctrl is not None and not wdf_ctrl.empty and "Example_Locus" in wdf_ctrl.columns:
            avail_ctrl_genes = [
                str(r["Gene"]) for _, r in wdf_ctrl.iterrows()
                if ":" in str(r.get("Example_Locus", ""))
            ]
        if not avail_ctrl_genes:
            st.info(
                "Run **RUN EVERYTHING** or **RUN LIVE KEGG KO SCAN** (Tab 01) first to populate example loci for your active organism, "
                "or switch to **Custom FASTA** / **Load 300-Case Batch Benchmark** above."
            )
        else:
            c1, c2 = st.columns([1.3, 1.7])
            default_pick = [g for g in ("rmf", "dctA") if g in avail_ctrl_genes] or avail_ctrl_genes[:2]
            picked_genes = c1.multiselect(
                f"Select 1-3 Genes from {st.session_state['wake_organism'] or st.session_state['target_organism']} (keep small for fast browser run)",
                avail_ctrl_genes,
                default=default_pick,
            )
            picked_conds = c2.multiselect(
                "Perturbation Conditions to Run",
                gnoto_controls.ALL_SUPPORTED_CONDITIONS,
                default=gnoto_controls.DEFAULT_CONDITIONS,
            )
            fs_col, div_col = st.columns(2)
            fs_mode = fs_col.selectbox("Frameshift Indel Type (at 40% CDS)", ["del", "ins"], format_func=lambda x: "1 bp Deletion" if x == "del" else "1 bp Insertion")
            div_id = div_col.slider("Synthetic Divergent Target AA Identity", min_value=0.40, max_value=0.65, value=0.52, step=0.02)

            if st.button("RUN LIVE SYNTHETIC CONTROLS", type="primary", disabled=not (picked_genes and picked_conds)):
                if not gnoto_confirm.blast_available():
                    st.error("BLAST+ (`tblastn`) is not installed on PATH in this environment.")
                else:
                    bar_c = st.progress(0.0, text="Starting synthetic perturbation suite...")
                    def _cprog(msg, i, n):
                        bar_c.progress(min(1.0, (i + 1) / max(n, 1)), text=msg)
                    try:
                        with st.spinner("Downloading reference assembly, generating perturbed genomes, and running tBLASTn..."):
                            res_df = gnoto_controls.run_live_session_controls(
                                wdf_ctrl,
                                organism=st.session_state["wake_organism"] or st.session_state["target_organism"],
                                genes=picked_genes,
                                conditions=picked_conds,
                                frameshift_mode=fs_mode,
                                edge_pad_bp=int(test_pad_bp),
                                divergent_target_id=float(div_id),
                                min_id=float(test_min_id),
                                min_hsp_cov=float(test_min_hsp),
                                contig_edge_bp=int(test_edge_bp),
                                progress=_cprog,
                            )
                        st.session_state["controls_df"] = res_df
                        st.session_state["controls_source_label"] = (
                            f"Live Gnoto Control Run ({st.session_state['wake_organism'] or st.session_state['target_organism']}, "
                            f"{len(picked_genes)} gene(s) x {len(picked_conds)} conditions)"
                        )
                    except Exception as exc:
                        st.error(f"Synthetic control run failed: {exc}")
                    finally:
                        bar_c.empty()

    elif ctrl_mode == "Custom FASTA Perturbation Test (Upload Genome + Query Protein)":
        up1, up2 = st.columns(2)
        up_genome = up1.file_uploader("Upload Genome DNA FASTA (.fna / .fa / .fasta)", type=["fna", "fa", "fasta", "txt"], key="ctrl_up_genome")
        up_query = up2.file_uploader("Upload Query Protein FASTA (.faa / .fasta)", type=["faa", "fa", "fasta", "txt"], key="ctrl_up_query")
        up_paralog = st.file_uploader("Optional: Known Paralog DNA FASTA (otherwise synthesizes ~52% AA divergent control)", type=["fna", "fa", "fasta", "txt"], key="ctrl_up_paralog")
        cf1, cf2, cf3 = st.columns([1.2, 1.2, 1.6])
        custom_org = cf1.text_input("Organism Label", value=st.session_state["target_organism"])
        custom_gene = cf2.text_input("Gene Label", value="rmf")
        custom_conds = cf3.multiselect("Conditions", gnoto_controls.ALL_SUPPORTED_CONDITIONS, default=gnoto_controls.DEFAULT_CONDITIONS, key="custom_conds")

        if st.button("PERTURB & EVALUATE UPLOADED GENOME", type="primary", disabled=not (up_genome and up_query and custom_conds)):
            if not gnoto_confirm.blast_available():
                st.error("BLAST+ (`tblastn`) is not installed on PATH.")
            else:
                try:
                    g_recs = gnoto_controls.parse_fasta_records(up_genome.getvalue().decode("utf-8", errors="replace"))
                    q_recs = gnoto_controls.parse_fasta_records(up_query.getvalue().decode("utf-8", errors="replace"))
                    p_dna = ""
                    if up_paralog is not None:
                        p_recs = gnoto_controls.parse_fasta_records(up_paralog.getvalue().decode("utf-8", errors="replace"))
                        if p_recs:
                            p_dna = p_recs[0][1]
                    if not g_recs or not q_recs:
                        st.error("Uploaded FASTA files must contain at least one sequence record.")
                    else:
                        with st.spinner("Auto-locating intact CDS and scoring synthetic perturbations..."):
                            rows = gnoto_controls.evaluate_single_target(
                                organism=custom_org.strip() or "Custom",
                                genome_id=up_genome.name,
                                gene=custom_gene.strip() or "target",
                                query_header=q_recs[0][0],
                                query_protein_seq=q_recs[0][1],
                                genome_records=g_recs,
                                conditions=custom_conds,
                                paralog_dna=p_dna,
                                edge_pad_bp=int(test_pad_bp),
                                min_id=float(test_min_id),
                                min_hsp_cov=float(test_min_hsp),
                                contig_edge_bp=int(test_edge_bp),
                            )
                        st.session_state["controls_df"] = pd.DataFrame(rows)
                        st.session_state["controls_source_label"] = f"Custom FASTA Control ({up_genome.name} / {custom_gene})"
                except Exception as exc:
                    st.error(f"Custom control run failed: {exc}")

    else:
        st.info(
            "Run the full 300-case benchmark unattended on Colab or locally using the exact same module: "
            "`python gnoto_controls.py run-manifest --targets targets.csv --outdir phase2_results`, "
            "then upload `phase2_predictions.csv` below to inspect and populate Tab 07 (Research Summary)."
        )
        up_csv = st.file_uploader("Upload phase2_predictions.csv", type=["csv"], key="ctrl_up_batch_csv")
        if up_csv is not None:
            try:
                loaded_df = pd.read_csv(up_csv)
                st.session_state["controls_df"] = loaded_df
                st.session_state["controls_source_label"] = f"Uploaded Batch Benchmark ({up_csv.name}, n={len(loaded_df)})"
            except Exception as exc:
                st.error(f"Could not read CSV: {exc}")

    cdf_ctrl = st.session_state.get("controls_df")
    if cdf_ctrl is not None and not cdf_ctrl.empty:
        st.divider()
        sc = gnoto_controls.compute_control_scorecard(cdf_ctrl)
        st.caption(f"**Active Control Dataset:** {st.session_state.get('controls_source_label', 'Loaded')}")

        k1, k2, k3, k4 = st.columns(4)
        k1.markdown(
            f'<div class="metric-card"><div class="metric-label">Synthetic Cases</div>'
            f'<div class="metric-value">{sc["n_cases"]}</div>'
            f'<div class="metric-sub">{sc["n_positive_controls"]} intact | {sc["n_negative_controls"]} damaged/absent</div></div>',
            unsafe_allow_html=True,
        )
        k2.markdown(
            f'<div class="metric-card"><div class="metric-label">Rescue Sensitivity</div>'
            f'<div class="metric-value">{sc["rescue_sensitivity_pct"]}%</div>'
            f'<div class="metric-sub">Intact CDS found as INTACT_*</div></div>',
            unsafe_allow_html=True,
        )
        r3_txt = (
            f"Rule of 3 (95% CI): &lt;{sc['rule_of_three_upper_95_pct']}%"
            if sc["rule_of_three_upper_95_pct"] is not None
            else f"False rescues: {sc['false_rescues']}"
        )
        k3.markdown(
            f'<div class="metric-card"><div class="metric-label">Rescue Specificity</div>'
            f'<div class="metric-value">{sc["rescue_specificity_pct"]}%</div>'
            f'<div class="metric-sub">{r3_txt}</div></div>',
            unsafe_allow_html=True,
        )
        k4.markdown(
            f'<div class="metric-card"><div class="metric-label">Exact 7-Bucket Accuracy</div>'
            f'<div class="metric-value">{sc["exact_accuracy_pct"]}%</div>'
            f'<div class="metric-sub">Discrepant cases: {len(sc["failures"])}</div></div>',
            unsafe_allow_html=True,
        )

        st.markdown("")
        cm_col, met_col = st.columns([1.05, 1.15])
        with cm_col:
            st.plotly_chart(gnoto_dashboard.build_confusion_matrix_fig(sc["confusion_matrix"]), use_container_width=True, key="tab6_confusion_matrix")
        with met_col:
            st.markdown("**PER-BUCKET SENSITIVITY, SPECIFICITY & PRECISION**")
            st.dataframe(sc["bucket_metrics"], use_container_width=True, hide_index=True)
            st.caption(
                "Methodological notes: (1) Gnoto v2.1.1 evaluates `CONTIG_BREAK` (<=75 bp from a contig edge) BEFORE `SPLIT_ORF` so "
                "unrelated background hits on long contigs cannot inflate `qcovs` and hijack real contig-edge breaks. "
                "(2) Under `-evalue 10` on a multi-Mbp chromosome, a `clean_deletion` typically returns filtered noise (`WEAK_HIT`) or unmasks a native "
                "genome paralog (`DIVERGENT`, e.g., PAO1 `dctA` 50%-ID paralog) rather than literal 0 BLAST rows (`NO_HIT`); both are correctly excluded from rescue."
            )

        if not sc["failures"].empty:
            with st.expander(f"Inspect Discrepant Cases ({len(sc['failures'])}) — Report These Honestly in Thesis", expanded=True):
                st.dataframe(sc["failures"], use_container_width=True, hide_index=True)

        with st.expander("Full Per-Case Synthetic Predictions Table", expanded=False):
            st.dataframe(cdf_ctrl, use_container_width=True, hide_index=True)

        dl1, dl2, dl3 = st.columns(3)
        dl1.download_button(
            "DOWNLOAD PREDICTIONS (.CSV)",
            data=cdf_ctrl.to_csv(index=False).encode("utf-8"),
            file_name=f"Gnoto_Phase2_Predictions_{datetime.date.today()}.csv",
            mime="text/csv",
            use_container_width=True,
            key="tab6_dl_predictions",
        )
        dl2.download_button(
            "DOWNLOAD CONFUSION MATRIX (.CSV)",
            data=sc["confusion_matrix"].to_csv().encode("utf-8"),
            file_name=f"Gnoto_Phase2_ConfusionMatrix_{datetime.date.today()}.csv",
            mime="text/csv",
            use_container_width=True,
            key="tab6_dl_cm",
        )
        dl3.download_button(
            "DOWNLOAD PHASE 2 REPORT (.MD)",
            data=gnoto_controls.scorecard_markdown(cdf_ctrl).encode("utf-8"),
            file_name=f"Gnoto_Phase2_ControlReport_{datetime.date.today()}.md",
            mime="text/markdown",
            use_container_width=True,
            key="tab6_dl_report",
        )


# ==============================================================================
# TAB 7: OBSIDIAN BLACK RESEARCH SUMMARY BOARD
# ==============================================================================
with tab7:
    st.markdown('<div class="gnoto-dark-board-anchor"></div>', unsafe_allow_html=True)

    src_col1, src_col2 = st.columns([1.85, 1.15])
    board_source = src_col1.radio(
        "Summary Data Source",
        [
            "Verified 6-Pathogen Baseline (221 Genomes, Dec 23 Sweep)",
            "Live Session / Current Batch Scan",
            "Upload Gnoto Export (.ZIP or .CSV)",
        ],
        horizontal=True,
        key="tab7_board_source",
    )
    show_post_rescue_hm = src_col2.toggle("Heatmap: Post-tBLASTn Rescue View", value=True, key="tab7_post_rescue_toggle")

    board_bundle = None
    if board_source == "Verified 6-Pathogen Baseline (221 Genomes, Dec 23 Sweep)":
        board_bundle = gnoto_dashboard.load_verified_baseline()

    elif board_source == "Live Session / Current Batch Scan":
        br = st.session_state.get("batch_results") or []
        if br:
            ko_frames = []
            flt_frames = []
            for r in br:
                if r.get("error"):
                    continue
                if r.get("wake_df") is not None and not r["wake_df"].empty:
                    w = r["wake_df"].copy()
                    if "Organism" not in w.columns:
                        w["Organism"] = r.get("organism", r.get("label", ""))
                    ko_frames.append(w)
                if r.get("tblastn_filter_csv"):
                    f = pd.read_csv(io.StringIO(r["tblastn_filter_csv"]))
                    if "Organism" not in f.columns:
                        f["Organism"] = r.get("organism", r.get("label", ""))
                    flt_frames.append(f)
            board_bundle = gnoto_dashboard.build_summary_from_tables(
                ko_long_df=pd.concat(ko_frames, ignore_index=True) if ko_frames else pd.DataFrame(),
                filter_summary_df=pd.concat(flt_frames, ignore_index=True) if flt_frames else pd.DataFrame(),
                batch_results=br,
                source_label=f"Live Batch Scan ({len(br)} organisms)",
            )
        elif not st.session_state["wake_df"].empty:
            w_cur = st.session_state["wake_df"].copy()
            if "Organism" not in w_cur.columns:
                w_cur["Organism"] = st.session_state["wake_organism"] or st.session_state["target_organism"]
            c_cur = st.session_state.get("confirm_df")
            f_cur = gnoto_confirm.build_filter_report_df(c_cur) if (c_cur is not None and not c_cur.empty) else pd.DataFrame()
            if not f_cur.empty and "Organism" not in f_cur.columns:
                f_cur["Organism"] = st.session_state["wake_organism"] or st.session_state["target_organism"]
            v_cur = current_verification()["Status"].value_counts().to_dict()
            board_bundle = gnoto_dashboard.build_summary_from_tables(
                ko_long_df=w_cur,
                filter_summary_df=f_cur,
                batch_results=[{"organism": st.session_state["wake_organism"] or st.session_state["target_organism"], "counts": v_cur}],
                source_label=f"Active Single-Organism Session ({st.session_state['target_organism']})",
            )
        else:
            st.markdown(
                '<div class="dark-callout">No live scan in this session yet — run <b>RUN EVERYTHING</b>, '
                '<b>SCAN ALL 6 PRESETS</b>, or switch to the <b>Verified 6-Pathogen Baseline</b> above.</div>',
                unsafe_allow_html=True,
            )

    else:
        u1, u2, u3 = st.columns(3)
        up_zip = u1.file_uploader("Upload AllOrganisms (.ZIP)", type=["zip"], key="dash_up_zip")
        up_ko = u2.file_uploader("Or 02_cross_organism_KO_long.csv", type=["csv"], key="dash_up_ko")
        up_flt = u3.file_uploader("And 03_tblastn_filter_summary.csv", type=["csv"], key="dash_up_flt")
        if up_zip is not None:
            board_bundle = gnoto_dashboard.parse_uploaded_exports(zip_bytes=up_zip.getvalue())
            st.session_state["summary_uploaded_bundle"] = board_bundle
        elif up_ko is not None or up_flt is not None:
            board_bundle = gnoto_dashboard.parse_uploaded_exports(
                ko_long_df=pd.read_csv(up_ko) if up_ko is not None else None,
                filter_summary_df=pd.read_csv(up_flt) if up_flt is not None else None,
            )
            st.session_state["summary_uploaded_bundle"] = board_bundle
        elif st.session_state.get("summary_uploaded_bundle") is not None:
            board_bundle = st.session_state["summary_uploaded_bundle"]
        else:
            st.markdown(
                '<div class="dark-callout">Upload a Gnoto export <code>.ZIP</code> or summary <code>.CSV</code> '
                'files above to render your custom obsidian research board.</div>',
                unsafe_allow_html=True,
            )

    if board_bundle and not board_bundle["species_df"].empty:
        sp_df = board_bundle["species_df"]
        gm_df = board_bundle["gene_df"]
        kpis = gnoto_dashboard.compute_board_kpis(sp_df)

        # Obsidian Executive Hero Banner
        st.markdown(
            f"""
            <div class="dark-hero">
                <div>
                    <div class="dark-hero-kicker">GNOTO RESEARCH COMMAND BOARD &bull; {board_bundle["source_label"]}</div>
                    <div class="dark-hero-title">MULTI-SPECIES GENOME AUDIT &amp; RESCUE SUMMARY</div>
                    <div class="dark-hero-sub">
                        Consolidated overview of species audited, bioinformatics toolchain, genes rescued, rescue mechanisms, and Phase 2 control validation.
                    </div>
                </div>
                <div class="dark-hero-pills">
                    <span class="dark-pill">{kpis["n_species"]} Species</span>
                    <span class="dark-pill">{kpis["total_genomes"]} Genomes</span>
                    <span class="dark-pill dark-pill-emerald">{kpis["total_rescued"]} Rescued</span>
                    <span class="dark-pill dark-pill-emerald">{kpis["total_fail"]} FAIL</span>
                </div>
            </div>
            """,
            unsafe_allow_html=True,
        )

        # Executive KPI Ribbon (5 Obsidian Cards with Luminous Top Accents)
        b1, b2, b3, b4, b5 = st.columns(5)
        b1.markdown(
            f'<div class="dark-kpi-card" style="--kpi-accent:#38bdf8;">'
            f'<div class="dark-kpi-label">Species Audited</div>'
            f'<div class="dark-kpi-value">{kpis["n_species"]}</div>'
            f'<div class="dark-kpi-sub">{kpis["total_genomes"]} KEGG genomes</div></div>',
            unsafe_allow_html=True,
        )
        b2.markdown(
            f'<div class="dark-kpi-card" style="--kpi-accent:#60a5fa;">'
            f'<div class="dark-kpi-label">Missing Calls Audited</div>'
            f'<div class="dark-kpi-value">{kpis["total_searched"]}</div>'
            f'<div class="dark-kpi-sub">Reclassified vs legacy: {kpis["reclassified"]}</div></div>',
            unsafe_allow_html=True,
        )
        b3.markdown(
            f'<div class="dark-kpi-card" style="--kpi-accent:#10b981;">'
            f'<div class="dark-kpi-label">Genes Rescued</div>'
            f'<div class="dark-kpi-value">{kpis["total_rescued"]}</div>'
            f'<div class="dark-kpi-sub">Short ORF: {kpis["short_orf_rescued"]} | Std: {kpis["std_orf_rescued"]}</div></div>',
            unsafe_allow_html=True,
        )
        b4.markdown(
            f'<div class="dark-kpi-card" style="--kpi-accent:#f59e0b;">'
            f'<div class="dark-kpi-label">Split / Edge / Paralog</div>'
            f'<div class="dark-kpi-value">{kpis["split_orf"]} / {kpis["contig_break"]} / {kpis["divergent"]}</div>'
            f'<div class="dark-kpi-sub">SPLIT | CONTIG_BREAK | DIVERGENT</div></div>',
            unsafe_allow_html=True,
        )
        b5.markdown(
            f'<div class="dark-kpi-card" style="--kpi-accent:#a78bfa;">'
            f'<div class="dark-kpi-label">Verification Gate</div>'
            f'<div class="dark-kpi-value">{kpis["total_fail"]} FAIL / {kpis["total_warn"]} WARN</div>'
            f'<div class="dark-kpi-sub">{kpis["total_pass"]} PASS checks</div></div>',
            unsafe_allow_html=True,
        )

        if kpis["contig_break"] == 0:
            st.markdown(
                '<div class="dark-callout">'
                '<b>STRUCTURAL ZERO NOTE:</b> <code>CONTIG_BREAK = 0</code> across complete KEGG assemblies reflects the absence of contig '
                'fragmentation in single-replicon genomes rather than evidence against assembly breaks. Validate edge-break sensitivity in '
                '<b>Tab 06 (Synthetic Controls)</b> and measure real fragmentation on draft/complete BioSample pairs in Phase 4.'
                '</div>',
                unsafe_allow_html=True,
            )

        # Toolchain Strip
        st.markdown('<div class="dark-section-label">Integrated Bioinformatics Toolchain</div>', unsafe_allow_html=True)
        tcols = st.columns(len(gnoto_dashboard.TOOLCHAIN_ITEMS))
        for col, item in zip(tcols, gnoto_dashboard.TOOLCHAIN_ITEMS):
            col.markdown(
                f'<div class="dark-tool-card" style="--tool-accent:{item["Accent"]};">'
                f'<div class="dark-tool-layer">{item["Layer"]}</div>'
                f'<div class="dark-tool-name">{item["Tool"]}</div>'
                f'<div class="dark-tool-role">{item["Role"]}</div>'
                f'</div>',
                unsafe_allow_html=True,
            )

        # Visual Row 1: Outcomes by Species + Species x Gene Heatmap (Obsidian Dark Mode)
        st.markdown('<div class="dark-section-label">Rescue Landscapes &amp; Mechanism Distribution</div>', unsafe_allow_html=True)
        v1, v2 = st.columns([1.05, 1.15])
        with v1:
            st.plotly_chart(
                gnoto_dashboard.build_outcomes_by_species_fig(sp_df, dark_mode=True),
                use_container_width=True,
                key="tab7_outcomes_species",
            )
        with v2:
            if not gm_df.empty:
                st.plotly_chart(
                    gnoto_dashboard.build_conservation_heatmap_fig(gm_df, show_post_rescue=show_post_rescue_hm, dark_mode=True),
                    use_container_width=True,
                    key="tab7_conservation_heatmap",
                )

        # Visual Row 2: Mechanism Donut + Phase 2 Synthetic Controls Live Link (Obsidian Dark Mode)
        v3, v4 = st.columns([1.0, 1.15])
        with v3:
            st.plotly_chart(
                gnoto_dashboard.build_mechanism_donut_fig(kpis, dark_mode=True),
                use_container_width=True,
                key="tab7_mechanism_donut",
            )
        with v4:
            ctrl_df_dash = st.session_state.get("controls_df")
            ctrl_sc = gnoto_controls.compute_control_scorecard(ctrl_df_dash) if (ctrl_df_dash is not None and not ctrl_df_dash.empty) else None
            if ctrl_sc and ctrl_sc["n_cases"] > 0:
                st.plotly_chart(
                    gnoto_dashboard.build_confusion_matrix_fig(ctrl_sc["confusion_matrix"], dark_mode=True),
                    use_container_width=True,
                    key="tab7_confusion_matrix",
                )
                r3_msg = f" | Rule-of-3 95% Bound: &lt;{ctrl_sc['rule_of_three_upper_95_pct']}%" if ctrl_sc["rule_of_three_upper_95_pct"] is not None else ""
                st.markdown(
                    f'<div class="dark-callout" style="margin-top:8px;">'
                    f'<b>Phase 2 Controls ({ctrl_sc["n_cases"]} cases):</b> '
                    f'Rescue Sensitivity <code>{ctrl_sc["rescue_sensitivity_pct"]}%</code> | '
                    f'Rescue Specificity <code>{ctrl_sc["rescue_specificity_pct"]}%</code> | '
                    f'Exact 7-Bucket Accuracy <code>{ctrl_sc["exact_accuracy_pct"]}%</code>{r3_msg}'
                    f'</div>',
                    unsafe_allow_html=True,
                )
            else:
                st.markdown(
                    '<div class="dark-callout dark-callout-amber" style="margin-top:0; min-height:370px; display:flex; flex-direction:column; justify-content:center;">'
                    '<div style="font-family:Chakra Petch,sans-serif; font-size:0.95rem; font-weight:700; color:#fbbf24; letter-spacing:0.8px; margin-bottom:10px;">'
                    'PHASE 2 THRESHOLD VALIDATION — AWAITING CONTROL RUN</div>'
                    '<p style="margin:0 0 12px 0; color:#cbd5e1;">No Phase 2 synthetic control dataset is loaded in this session yet. '
                    'Open <b>Tab 06 (SYNTHETIC CONTROLS)</b> to run a live perturbation check or upload your 300-case '
                    '<code>phase2_predictions.csv</code> — the obsidian confusion matrix and sensitivity/specificity scorecard will appear here automatically.</p>'
                    '<div style="font-family:JetBrains Mono,monospace; font-size:0.76rem; color:#94a3b8; line-height:1.7;">'
                    '&bull; Active Thresholds: <code>&ge;70%</code> ID &bull; <code>&ge;85%</code> Best-HSP Cov &bull; <code>&le;75 bp</code> Contig Edge (before SPLIT_ORF) &bull; <code>E &le; 1e-3</code><br>'
                    '&bull; Perturbations: Intact &bull; Clean Deletion &bull; 30%/60% Truncation &bull; Contig-Edge Break &bull; 1 bp Frameshift &bull; Divergent Paralog'
                    '</div></div>',
                    unsafe_allow_html=True,
                )

        # Obsidian Styled Per-Species Audit Table
        st.markdown('<div class="dark-section-label">Per-Species Audit &amp; Rescue Ledger</div>', unsafe_allow_html=True)
        st.markdown(gnoto_dashboard.render_dark_species_table_html(sp_df), unsafe_allow_html=True)

        with st.expander("Open Raw Interactive Data Table (Sort / Copy)", expanded=False):
            st.dataframe(sp_df, use_container_width=True, hide_index=True)

        ex1, ex2 = st.columns(2)
        summary_md_txt = gnoto_dashboard.build_research_summary_markdown(
            sp_df, board_bundle["source_label"], control_scorecard=ctrl_sc
        )
        ex1.download_button(
            "DOWNLOAD RESEARCH SUMMARY BOARD (.MD)",
            data=summary_md_txt.encode("utf-8"),
            file_name=f"Gnoto_Research_Summary_{datetime.date.today()}.md",
            mime="text/markdown",
            use_container_width=True,
            key="tab7_dl_summary_md",
        )
        sheet1_csv_txt = gnoto_dashboard.export_sheet1_species_log_csv(sp_df, run_date=str(datetime.date.today()))
        ex2.download_button(
            "DOWNLOAD SHEET 1 — SPECIES RUN LOG (.CSV)",
            data=sheet1_csv_txt.encode("utf-8"),
            file_name=f"Sheet1_Species_Run_Log_{datetime.date.today()}.csv",
            mime="text/csv",
            use_container_width=True,
            key="tab7_dl_sheet1_csv",
        )

st.markdown(
    f'<div style="text-align:center; color:#475569; font-family:\'Chakra Petch\',sans-serif; font-size:0.76rem; letter-spacing:0.6px; margin-top:26px; text-transform:uppercase;">'
    f'Gnoto {be.GNOTO_VERSION} &bull; Multi-Organism Edition &bull; NCBI Datasets v2 &bull; Entrez GenBank &bull; BacDive v2 &bull; KEGG REST &bull; Primer3 &bull; Synthetic Controls'
    f'</div>',
    unsafe_allow_html=True,
)
