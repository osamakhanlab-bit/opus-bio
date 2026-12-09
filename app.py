import datetime
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import bio_engine as be

# ------------------------------------------------------------------------------
# PAGE CONFIG & AESTHETIC OBSIDIAN MOLECULAR GLASSMORPHISM CSS
# ------------------------------------------------------------------------------
st.set_page_config(
    page_title="OPUS 1.0 — Organism Profiling & Unified Sequence System",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

AESTHETIC_CSS = """
<style>
@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&family=JetBrains+Mono:wght@400;500&display=swap');

html, body, [class*="css"] {
    font-family: 'Inter', sans-serif;
}

/* Aesthetic obsidian background with glowing bio-teal nebula + subtle molecular lattice */
.stApp {
    background-color: #050b14;
    background-image:
        radial-gradient(circle at 14% 18%, rgba(20, 184, 166, 0.17) 0%, transparent 38%),
        radial-gradient(circle at 86% 14%, rgba(14, 165, 233, 0.16) 0%, transparent 40%),
        radial-gradient(circle at 52% 88%, rgba(56, 189, 248, 0.10) 0%, transparent 45%),
        url("data:image/svg+xml,%3Csvg width='120' height='120' viewBox='0 0 120 120' xmlns='http://www.w3.org/2000/svg'%3E%3Cg fill='none' stroke='%2314b8a6' stroke-opacity='0.075' stroke-width='1'%3E%3Cpath d='M60 8 L104 34 L104 86 L60 112 L16 86 L16 34 Z'/%3E%3Ccircle cx='60' cy='8' r='2.2' fill='%2338bdf8' fill-opacity='0.22'/%3E%3Ccircle cx='104' cy='34' r='2.2' fill='%2314b8a6' fill-opacity='0.22'/%3E%3Ccircle cx='104' cy='86' r='2.2' fill='%2338bdf8' fill-opacity='0.18'/%3E%3Ccircle cx='60' cy='112' r='2.2' fill='%2314b8a6' fill-opacity='0.22'/%3E%3C/g%3E%3C/svg%3E");
    background-attachment: fixed;
}

/* Frosted glass sidebar */
section[data-testid="stSidebar"] {
    background: rgba(8, 15, 28, 0.78) !important;
    backdrop-filter: blur(16px);
    border-right: 1px solid rgba(56, 189, 248, 0.18);
}

/* Header Banner */
.opus-header {
    background: rgba(12, 22, 39, 0.72);
    backdrop-filter: blur(16px);
    border: 1px solid rgba(45, 212, 191, 0.28);
    border-radius: 16px;
    padding: 18px 24px;
    margin-bottom: 18px;
    display: flex;
    justify-content: space-between;
    align-items: center;
    box-shadow: 0 8px 32px rgba(0, 0, 0, 0.35);
}
.opus-title {
    font-size: 1.75rem;
    font-weight: 700;
    letter-spacing: 0.4px;
    background: linear-gradient(90deg, #f8fafc, #2dd4bf, #38bdf8);
    -webkit-background-clip: text;
    -webkit-text-fill-color: transparent;
    margin: 0;
}
.opus-sub {
    color: #94a3b8;
    font-size: 0.88rem;
    margin-top: 2px;
}
.opus-pill {
    background: rgba(20, 184, 166, 0.14);
    border: 1px solid rgba(45, 212, 191, 0.38);
    color: #5eead4;
    padding: 6px 14px;
    border-radius: 999px;
    font-size: 0.78rem;
    font-weight: 600;
}

/* Glass KPI Cards */
.metric-card {
    background: rgba(15, 25, 42, 0.68);
    backdrop-filter: blur(14px);
    border: 1px solid rgba(56, 189, 248, 0.20);
    border-radius: 14px;
    padding: 14px 16px;
    min-height: 102px;
    box-shadow: 0 6px 24px rgba(0, 0, 0, 0.25);
    transition: border-color 0.2s ease;
}
.metric-card:hover {
    border-color: rgba(45, 212, 191, 0.55);
}
.metric-label {
    color: #94a3b8;
    font-size: 0.75rem;
    text-transform: uppercase;
    letter-spacing: 0.7px;
    font-weight: 600;
}
.metric-value {
    color: #f1f5f9;
    font-size: 1.32rem;
    font-weight: 700;
    margin-top: 6px;
}
.metric-sub {
    color: #38bdf8;
    font-size: 0.76rem;
    margin-top: 3px;
}

/* Glass Section Container */
.glass-box {
    background: rgba(15, 25, 42, 0.65);
    backdrop-filter: blur(14px);
    border: 1px solid rgba(148, 163, 184, 0.18);
    border-radius: 14px;
    padding: 18px 20px;
    margin-bottom: 16px;
}

/* Status Badges */
.badge-green {
    display: inline-block; padding: 4px 10px; border-radius: 8px;
    background: rgba(16, 185, 129, 0.16); border: 1px solid rgba(16, 185, 129, 0.45);
    color: #6ee7b7; font-size: 0.8rem; font-weight: 600; margin-right: 8px;
}
.badge-amber {
    display: inline-block; padding: 4px 10px; border-radius: 8px;
    background: rgba(245, 158, 11, 0.16); border: 1px solid rgba(245, 158, 11, 0.45);
    color: #fcd34d; font-size: 0.8rem; font-weight: 600; margin-right: 8px;
}
.badge-red {
    display: inline-block; padding: 4px 10px; border-radius: 8px;
    background: rgba(239, 68, 68, 0.16); border: 1px solid rgba(239, 68, 68, 0.45);
    color: #fca5a5; font-size: 0.8rem; font-weight: 600; margin-right: 8px;
}

/* Styled Primary Buttons */
div.stButton > button[kind="primary"] {
    background: linear-gradient(135deg, #0284c7, #14b8a6) !important;
    color: #ffffff !important;
    border: none !important;
    border-radius: 10px !important;
    font-weight: 600 !important;
    box-shadow: 0 4px 16px rgba(20, 184, 166, 0.30);
}
div.stButton > button[kind="primary"]:hover {
    filter: brightness(1.1);
}

/* Tabs */
.stTabs [data-baseweb="tab-list"] {
    gap: 8px;
    background: rgba(12, 22, 39, 0.6);
    padding: 6px;
    border-radius: 12px;
    border: 1px solid rgba(56, 189, 248, 0.16);
}
.stTabs [data-baseweb="tab"] {
    border-radius: 8px;
    color: #cbd5e1;
    font-weight: 600;
    padding: 8px 16px;
}
.stTabs [aria-selected="true"] {
    background: rgba(20, 184, 166, 0.22) !important;
    color: #5eead4 !important;
    border-bottom: 2px solid #2dd4bf !important;
}

code { font-family: 'JetBrains Mono', monospace !important; }
</style>
"""
st.markdown(AESTHETIC_CSS, unsafe_allow_html=True)

# ------------------------------------------------------------------------------
# SESSION STATE INITIALIZATION
# ------------------------------------------------------------------------------
defaults = {
    "target_organism": "Pseudomonas aeruginosa",
    "ncbi_email": "opus.research@example.com",
    "atlas_ncbi": None,
    "atlas_bacdive": None,
    "atlas_kegg_orgs": {},
    "atlas_kegg_pathways": pd.DataFrame(),
    "wake_total_strains": 0,
    "wake_df": pd.DataFrame(),
    "phage_search_df": pd.DataFrame(),
    "phage_scan": None,
    "align_matrix": pd.DataFrame(),
    "align_pairs": pd.DataFrame(),
    "align_fasta": "",
    "fusion_result": None,
    "primer_df": pd.DataFrame(),
}
for k, v in defaults.items():
    if k not in st.session_state:
        st.session_state[k] = v


def build_gemini_dossier():
    """Compile all active workspace results into one crisp Markdown dossier ready to paste into Gemini."""
    lines = [
        f"# OPUS 1.0 — Analytical Research Dossier ({datetime.date.today()})",
        f"**Active Organism:** {st.session_state['target_organism']}",
        "",
    ]

    ncbi = st.session_state["atlas_ncbi"]
    bd = st.session_state["atlas_bacdive"]
    if ncbi:
        lines += [
            "## 1. Organism Atlas (NCBI Datasets v2 + BacDive v2)",
            f"- **Scientific Name:** {ncbi['organism']} (TaxID: `{ncbi['tax_id']}`)",
            f"- **Reference Assembly:** `{ncbi['accession']}` ({ncbi['assembly_level']}) | **Size:** {ncbi['genome_mb']} Mbp | **GC:** {ncbi['gc_percent']}% | **Genes:** {ncbi['gene_count']}",
            f"- **Lineage:** {ncbi['lineage']}",
        ]
    if bd and bd["found"]:
        lines += [
            f"- **BacDive ID:** `{bd['bacdive_id']}` ({bd['strain_designation']})",
            f"- **Morphology & Safety:** {bd['gram_stain']} | {bd['cell_shape']} | {bd['motility']} | {bd['oxygen_tolerance']} | {bd['spore_formation']} | **{bd['biosafety_level']}**",
            f"- **Growth Optima:** Temp `{bd['optimal_temp_c']}` | pH `{bd['optimal_ph']}`",
            f"- **Culture Media:** {', '.join(bd['culture_media']) if bd['culture_media'] else 'N/A'}",
            f"- **Carbon/Metabolite Utilization (+):** {', '.join(bd['carbon_substrates']) if bd['carbon_substrates'] else 'N/A'}",
            f"- **Isolation Sources:** {', '.join(bd['isolation_sources']) if bd['isolation_sources'] else 'N/A'}",
            "",
        ]

    if not st.session_state["wake_df"].empty:
        lines += [
            f"## 2. Wake-and-Lyse KEGG Conservation ({st.session_state['wake_total_strains']} Complete Genomes)",
            be.df_to_md(st.session_state["wake_df"][["Substrate", "Gene", "PAO1_Locus", "Strains", "Conservation_%", "Status"]]),
            "",
        ]

    ps = st.session_state["phage_scan"]
    if ps:
        lines += [
            f"## 3. Phage Safety & Functional Scan (`{ps['accession']}`)",
            f"- **Title:** {ps['description']}",
            f"- **Genome:** {ps['length_bp']:,} bp | **GC:** {ps['gc_percent']}% | **CDS:** {ps['cds_count']}",
            f"- **Lifecycle Verdict:** **{ps['lifecycle']}**",
            f"- **Red Flags:** Lysogeny={len(ps['flags']['integrase_lysogeny'])}, Toxin={len(ps['flags']['toxin_virulence'])}, AMR={len(ps['flags']['amr_genes'])}",
            f"- **Key Assets:** Lysis={len(ps['useful']['lysis_endolysin'])}, Tail/RBP={len(ps['useful']['tail_fiber_rbp'])}, Depolymerase={len(ps['useful']['depolymerase'])}",
            "",
        ]

    if not st.session_state["align_matrix"].empty:
        lines += [
            "## 4. Pairwise Sequence Identity Matrix (%)",
            be.df_to_md(st.session_state["align_matrix"].reset_index().rename(columns={"index": "Sequence"})),
            "",
        ]

    fr = st.session_state["fusion_result"]
    if fr:
        lines += [
            "## 5. Cancer-Phage Engineered Fusion Construct",
            f"- **Scaffold:** {fr['scaffold_name']}",
            f"- **Inserted Peptide:** `{fr['peptide']}` | **Linker:** `{fr['linker']}`",
            f"- **Biophysics:** Length `{fr['aa_length']} aa` | MW `{fr['mw_kda']} kDa` | pI `{fr['pI']}` | Charge (Tumor pH 6.5): `{fr['charge_pH_6_5']:+.2f}` | Charge (Blood pH 7.4): `{fr['charge_pH_7_4']:+.2f}` | Instability: `{fr['instability_index']}` ({fr['stability_label']})",
            f"- **E. coli Codon-Opt DNA:** {fr['dna_length_bp']} bp (GC {fr['dna_gc_percent']}%) | Internal Restriction Sites: {', '.join(fr['internal_restriction_sites'])}",
            "",
        ]

    if not st.session_state["primer_df"].empty:
        lines += [
            "## 6. Primer3 GC-Optimized PCR Assays",
            be.df_to_md(st.session_state["primer_df"]),
            "",
        ]

    return "\n".join(lines)


# ------------------------------------------------------------------------------
# TOP HEADER BAR
# ------------------------------------------------------------------------------
st.markdown(
    f"""
    <div class="opus-header">
        <div>
            <div class="opus-title">🧬 OPUS 1.0</div>
            <div class="opus-sub">Organism Profiling &amp; Unified Sequence System &nbsp;•&nbsp; <i>From organism name to wet-lab blueprint.</i></div>
        </div>
        <div style="display:flex; gap:10px; align-items:center;">
            <span class="opus-pill">● APIs: NCBI • BacDive v2 • KEGG • Primer3</span>
            <span class="opus-pill">Session: {datetime.date.today()}</span>
        </div>
    </div>
    """,
    unsafe_allow_html=True,
)

# ------------------------------------------------------------------------------
# LEFT SIDEBAR — ANALYSIS CONTROL & GEMINI EXPORT
# ------------------------------------------------------------------------------
with st.sidebar:
    st.markdown("### 🎛️ ANALYSIS CONTROL")
    st.session_state["ncbi_email"] = st.text_input(
        "NCBI API Email (Required by NCBI)",
        value=st.session_state["ncbi_email"],
        help="Used politely for NCBI Entrez requests. Never stored externally.",
    )

    st.markdown("**Quick Presets**")
    col_p1, col_p2 = st.columns(2)
    if col_p1.button("P. aeruginosa", use_container_width=True):
        st.session_state["target_organism"] = "Pseudomonas aeruginosa"
    if col_p2.button("L. crispatus", use_container_width=True):
        st.session_state["target_organism"] = "Lactobacillus crispatus"
    col_p3, col_p4 = st.columns(2)
    if col_p3.button("E. coli", use_container_width=True):
        st.session_state["target_organism"] = "Escherichia coli"
    if col_p4.button("A. baumannii", use_container_width=True):
        st.session_state["target_organism"] = "Acinetobacter baumannii"

    st.divider()
    st.markdown("### 📦 ACTION BOX (EXPORT)")
    dossier_md = build_gemini_dossier()

    st.download_button(
        "⬇ Download Gemini Dossier (.MD)",
        data=dossier_md.encode("utf-8"),
        file_name=f"OPUS_Dossier_{datetime.date.today()}.md",
        mime="text/markdown",
        use_container_width=True,
    )

    # Export active CSV (Wake-and-Lyse or Primers)
    csv_export = (
        st.session_state["wake_df"].to_csv(index=False)
        if not st.session_state["wake_df"].empty
        else st.session_state["primer_df"].to_csv(index=False)
        if not st.session_state["primer_df"].empty
        else "Module,Status\nOPUS 1.0,Run any tab to populate CSV\n"
    )
    st.download_button(
        "⬇ Download Table (.CSV)",
        data=csv_export.encode("utf-8"),
        file_name=f"OPUS_Data_{datetime.date.today()}.csv",
        mime="text/csv",
        use_container_width=True,
    )

    # Export FASTA (Phage or Fusion)
    fasta_parts = []
    if st.session_state["phage_scan"]:
        fasta_parts.append(st.session_state["phage_scan"]["fasta"])
    if st.session_state["fusion_result"]:
        fasta_parts.append(st.session_state["fusion_result"]["colabfold_fasta"])
        fasta_parts.append(st.session_state["fusion_result"]["dna_fasta"])
    if st.session_state["align_fasta"]:
        fasta_parts.append(st.session_state["align_fasta"])

    st.download_button(
        "⬇ Export Sequences (.FASTA)",
        data=("\n".join(fasta_parts) if fasta_parts else ">OPUS_Empty\n").encode("utf-8"),
        file_name=f"OPUS_Sequences_{datetime.date.today()}.fasta",
        mime="text/plain",
        use_container_width=True,
    )

    with st.expander("📋 1-Click Copy Dossier for Gemini", expanded=False):
        st.caption("Hover top-right of the box below and click the Copy icon, then paste into Gemini:")
        st.code(dossier_md, language="markdown")


# ------------------------------------------------------------------------------
# MAIN 5-TAB SCIENTIFIC WORKBENCH
# ------------------------------------------------------------------------------
tab1, tab2, tab3, tab4, tab5 = st.tabs([
    "🧬 Organism Atlas & Metabolism",
    "🔁 Matrix Diff & Alignment",
    "🛡️ Phage Safety & Cocktail",
    "🎯 Cancer-Phage Sandbox",
    "🧪 Primer3 PCR Designer",
])


# ==============================================================================
# TAB 1: ORGANISM ATLAS & WAKE-AND-LYSE METABOLIC PROFILER
# ==============================================================================
with tab1:
    c_in, c_btn = st.columns([4, 1.3])
    org_input = c_in.text_input(
        "Enter Organism Name (Bacteria, Archaea, Virus, or Eukaryote)",
        value=st.session_state["target_organism"],
        label_visibility="collapsed",
        placeholder="e.g., Pseudomonas aeruginosa, Lactobacillus crispatus, Escherichia coli...",
    )
    run_atlas = c_btn.button("🔍 RUN ANALYTICAL ENGINE", type="primary", use_container_width=True)

    if run_atlas and org_input.strip():
        st.session_state["target_organism"] = org_input.strip()
        with st.spinner(f"Querying NCBI Datasets v2, BacDive v2, and KEGG for {org_input.strip()}..."):
            st.session_state["atlas_ncbi"] = be.fetch_ncbi_genome_summary(org_input.strip(), st.session_state["ncbi_email"])
            st.session_state["atlas_bacdive"] = be.fetch_bacdive_profile(org_input.strip())
            orgs, pways = be.fetch_kegg_organism_pathways(org_input.strip())
            st.session_state["atlas_kegg_orgs"] = orgs
            st.session_state["atlas_kegg_pathways"] = pways

    ncbi = st.session_state["atlas_ncbi"]
    bd = st.session_state["atlas_bacdive"]

    if ncbi:
        # 5 Glass KPI Metric Cards
        k1, k2, k3, k4, k5 = st.columns(5)
        k1.markdown(
            f'<div class="metric-card"><div class="metric-label">Genome Size</div>'
            f'<div class="metric-value">{ncbi["genome_mb"] if ncbi["genome_mb"] else "N/A"} Mbp</div>'
            f'<div class="metric-sub">{ncbi["assembly_level"]} ({ncbi["accession"]})</div></div>',
            unsafe_allow_html=True,
        )
        k2.markdown(
            f'<div class="metric-card"><div class="metric-label">GC Content</div>'
            f'<div class="metric-value">{ncbi["gc_percent"] if ncbi["gc_percent"] else "N/A"}%</div>'
            f'<div class="metric-sub">Genes: {ncbi["gene_count"] if ncbi["gene_count"] else "N/A"}</div></div>',
            unsafe_allow_html=True,
        )
        k3.markdown(
            f'<div class="metric-card"><div class="metric-label">Biosafety Level</div>'
            f'<div class="metric-value">{bd["biosafety_level"] if bd and bd["found"] else "N/A"}</div>'
            f'<div class="metric-sub">BacDive ID: {bd["bacdive_id"] if bd and bd["found"] else "—"}</div></div>',
            unsafe_allow_html=True,
        )
        k4.markdown(
            f'<div class="metric-card"><div class="metric-label">Optimum Temp / pH</div>'
            f'<div class="metric-value">{bd["optimal_temp_c"] if bd and bd["found"] else "N/A"}</div>'
            f'<div class="metric-sub">pH: {bd["optimal_ph"] if bd and bd["found"] else "N/A"}</div></div>',
            unsafe_allow_html=True,
        )
        pheno_str = (
            f'{bd["gram_stain"]} | {bd["cell_shape"]}'
            if bd and bd["found"] else f'TaxID: {ncbi["tax_id"]}'
        )
        pheno_sub = (
            f'{bd["motility"]} • {bd["oxygen_tolerance"]} • {bd["spore_formation"]}'
            if bd and bd["found"] else "Non-BacDive Taxon"
        )
        k5.markdown(
            f'<div class="metric-card"><div class="metric-label">Phenotype &amp; Reproduction</div>'
            f'<div class="metric-value" style="font-size:1.02rem;">{pheno_str}</div>'
            f'<div class="metric-sub">{pheno_sub}</div></div>',
            unsafe_allow_html=True,
        )

        st.markdown("")
        col_left, col_right = st.columns([1.15, 1])

        with col_left:
            st.markdown("#### 🧫 Nutrition, Culture Media & Habitat (BacDive v2)")
            if bd and bd["found"]:
                st.write(f"**Reference Strain:** `{bd['strain_designation']}`")
                st.write(f"**Recommended Culture Media:** {', '.join(bd['culture_media']) if bd['culture_media'] else 'Not listed'}")
                st.write(f"**Positive Carbon/Metabolite Utilization:** {', '.join(bd['carbon_substrates']) if bd['carbon_substrates'] else 'Not listed in primary strain'}")
                st.write(f"**Isolation Habitats:** {', '.join(bd['isolation_sources']) if bd['isolation_sources'] else 'Not listed'}")
            else:
                st.info("BacDive v2 covers prokaryotes (Bacteria & Archaea). For viruses or eukaryotes, use NCBI Assemblies, Phage Safety, or Alignment tabs.")
            st.caption(f"**NCBI Lineage:** {ncbi['lineage']}")

        with col_right:
            st.markdown("#### 🧭 Reference Assemblies (NCBI Datasets v2)")
            if not ncbi["recent_assemblies"].empty:
                st.dataframe(ncbi["recent_assemblies"], use_container_width=True, hide_index=True)
            if not st.session_state["atlas_kegg_pathways"].empty:
                with st.expander(f"🗺️ KEGG Metabolic Pathways ({len(st.session_state['atlas_kegg_orgs'])} complete genomes found)"):
                    st.dataframe(st.session_state["atlas_kegg_pathways"], use_container_width=True, hide_index=True)

    st.divider()
    st.markdown("#### ⚡ Wake-and-Lyse Cross-Strain Conservation Matrix (*P. aeruginosa* KEGG Core)")
    col_w1, col_w2 = st.columns([3, 1.3])
    col_w1.caption("Computes real-time presence/absence of wake-up metabolite transporters, catabolic enzymes, and ribosome hibernation (`hpf`/`rmf`/`hflX`) across all complete *P. aeruginosa* genomes in KEGG.")
    if col_w2.button("⚡ Run Live KEGG Conservation", type="primary", use_container_width=True):
        with st.spinner("Scanning complete P. aeruginosa genomes in KEGG..."):
            tot, wdf = be.run_wake_and_lyse_conservation()
            st.session_state["wake_total_strains"] = tot
            st.session_state["wake_df"] = wdf

    if not st.session_state["wake_df"].empty:
        wdf = st.session_state["wake_df"]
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
                title=f"Gene Conservation ({st.session_state['wake_total_strains']} Genomes)",
                color_discrete_sequence=["#14b8a6", "#38bdf8", "#818cf8", "#f59e0b", "#ec4899"],
            )
            fig_cons.update_layout(
                paper_bgcolor="rgba(0,0,0,0)",
                plot_bgcolor="rgba(15,25,42,0.45)",
                font_color="#e2e8f0",
                height=360,
                margin=dict(l=10, r=10, t=40, b=10),
                xaxis=dict(range=[0, 112], gridcolor="rgba(148,163,184,0.15)"),
            )
            st.plotly_chart(fig_cons, use_container_width=True)


# ==============================================================================
# TAB 2: SIDE-BY-SIDE MATRIX DIFFERENTIAL & SEQUENCE ALIGNMENT
# ==============================================================================
with tab2:
    st.markdown("#### 🔁 Multi-Sequence Pairwise Alignment & Identity Matrix")
    st.caption("Compare GenBank accessions (e.g., phages `QB263994, QB263992, PX753235` or bacterial 16S/genes) OR paste raw FASTA sequences to quantify evolutionary relatedness and spot cocktail diversity or conserved motifs.")

    mode_align = st.radio("Input Mode", ["Fetch from NCBI GenBank Accessions", "Paste Custom FASTA Sequences"], horizontal=True)
    records_to_align = []

    if mode_align == "Fetch from NCBI GenBank Accessions":
        acc_str = st.text_input(
            "Enter 2–5 comma-separated GenBank accessions",
            value="QB273229, QB273228, QB369010",
            help="Works with bacterial 16S accessions, gene accessions, protein accessions, or phage genomes (first 4,000 bp compared for rapid browser scoring).",
        )
        if st.button("🔁 Fetch & Align Accessions", type="primary"):
            accs = [a.strip() for a in acc_str.split(",") if a.strip()][:5]
            if len(accs) < 2:
                st.warning("Enter at least 2 accessions separated by commas.")
            else:
                with st.spinner("Fetching FASTA records from NCBI and computing pairwise alignments..."):
                    for a in accs:
                        rec = be.fetch_fasta_by_accession(a, st.session_state["ncbi_email"])
                        if rec:
                            records_to_align.append(rec)
                        else:
                            st.error(f"Could not fetch accession: {a}")
    else:
        fasta_raw = st.text_area(
            "Paste 2–5 FASTA sequences",
            height=180,
            value=">M13_pVIII_WT\nAEGDDPAKAAFNSLQASATEYIGYAWAMVVVIVGATIGIKLFKKFTSKAS\n>M13_pVIII_RGD4C\nACDCRGDCFCGGGGGAEGDDPAKAAFNSLQASATEYIGYAWAMVVVIVGATIGIKLFKKFTSKAS",
        )
        if st.button("🔁 Align Custom FASTA", type="primary"):
            cur_id, cur_seq = None, []
            for line in fasta_raw.splitlines():
                line = line.strip()
                if line.startswith(">"):
                    if cur_id:
                        records_to_align.append({"id": cur_id, "description": cur_id, "seq": "".join(cur_seq).upper(), "full_length": len("".join(cur_seq)), "truncated": False})
                    cur_id = line[1:].split()[0]
                    cur_seq = []
                elif line:
                    cur_seq.append(line)
            if cur_id:
                records_to_align.append({"id": cur_id, "description": cur_id, "seq": "".join(cur_seq).upper(), "full_length": len("".join(cur_seq)), "truncated": False})

    if len(records_to_align) >= 2:
        mat, pair_df = be.compute_pairwise_identity_matrix(records_to_align)
        st.session_state["align_matrix"] = mat
        st.session_state["align_pairs"] = pair_df
        st.session_state["align_fasta"] = "\n".join(f">{r['id']}\n{r['seq']}" for r in records_to_align)

    if not st.session_state["align_matrix"].empty:
        am1, am2 = st.columns([1, 1.1])
        with am1:
            st.markdown("**Pairwise Identity Matrix (%)**")
            st.dataframe(st.session_state["align_matrix"], use_container_width=True)
            fig_hm = px.imshow(
                st.session_state["align_matrix"],
                text_auto=True,
                color_continuous_scale="Teal",
                zmin=0,
                zmax=100,
                title="Sequence Identity Heatmap (%)",
            )
            fig_hm.update_layout(paper_bgcolor="rgba(0,0,0,0)", font_color="#e2e8f0", height=320, margin=dict(l=10, r=10, t=40, b=10))
            st.plotly_chart(fig_hm, use_container_width=True)
        with am2:
            st.markdown("**Pairwise Alignment Previews**")
            for _, row in st.session_state["align_pairs"].iterrows():
                with st.expander(f"{row['Seq_A']} vs {row['Seq_B']} — {row['Identity_%']}% Identity ({row['Compared_Len']} pos)"):
                    st.code(row["Preview"], language="text")


# ==============================================================================
# TAB 3: PHAGE SAFETY, LIFECYCLE & COCKTAIL COMPATIBILITY SCANNER
# ==============================================================================
with tab3:
    st.markdown("#### 🛡️ Bacteriophage Safety, Lifecycle & Genome Module Scanner")
    col_ph1, col_ph2 = st.columns([1, 1.4])

    with col_ph1:
        st.markdown("**1. Discover Complete Phages in GenBank**")
        host_kw = st.text_input("Target Host Genus", value="Pseudomonas")
        if st.button("🌐 Search GenBank Phages", use_container_width=True):
            with st.spinner(f"Mining complete {host_kw} phages from NCBI GenBank..."):
                st.session_state["phage_search_df"] = be.search_genbank_phages(host_kw, retmax=10, email=st.session_state["ncbi_email"])
        if not st.session_state["phage_search_df"].empty:
            st.dataframe(st.session_state["phage_search_df"], use_container_width=True, hide_index=True, height=280)

    with col_ph2:
        st.markdown("**2. Scan Any Phage Genome for Therapeutic Safety**")
        acc_in = st.text_input("GenBank Phage Accession", value="PX753235", help="Try PX753235, QB263994, QB391391, or any complete phage accession.")
        if st.button("🛡️ Run Safety & Module Scan", type="primary", use_container_width=True):
            with st.spinner(f"Downloading & parsing full GenBank features for {acc_in}..."):
                try:
                    st.session_state["phage_scan"] = be.scan_phage_genbank(acc_in, st.session_state["ncbi_email"])
                except Exception as e:
                    st.error(f"Could not scan `{acc_in}`: {e}")

        ps = st.session_state["phage_scan"]
        if ps:
            st.markdown(f"**Target:** `{ps['accession']}` — {ps['description']} ({ps['length_bp']:,} bp | GC {ps['gc_percent']}% | {ps['cds_count']} CDS)")
            lys_n = len(ps["flags"]["integrase_lysogeny"])
            amr_n = len(ps["flags"]["amr_genes"])
            tox_n = len(ps["flags"]["toxin_virulence"])

            b_lys = f'<span class="badge-green">Integrase/Lysogeny: NONE ✅</span>' if lys_n == 0 else f'<span class="badge-red">Lysogeny Markers: {lys_n} ⚠️</span>'
            b_amr = f'<span class="badge-green">AMR Genes: NONE ✅</span>' if amr_n == 0 else f'<span class="badge-red">AMR Markers: {amr_n} ⚠️</span>'
            b_tox = f'<span class="badge-green">Toxin Genes: NONE ✅</span>' if tox_n == 0 else f'<span class="badge-red">Toxin Markers: {tox_n} ⚠️</span>'
            st.markdown(f"{b_lys}{b_amr}{b_tox}", unsafe_allow_html=True)
            st.markdown(f"**Verdict:** `{ps['lifecycle']}`")

            # Interactive Linear Genome Architecture Map (matching approved UI!)
            mdf = ps["modules_df"]
            annotated = mdf[mdf["Category"] != "Hypothetical / Other"]
            if not annotated.empty:
                color_map = {
                    "Structural / Capsid": "#38bdf8",
                    "Tail Fiber / RBP": "#818cf8",
                    "Depolymerase": "#c084fc",
                    "Lysis Cassette": "#f59e0b",
                    "DNA Replication / Packaging": "#14b8a6",
                    "Safety Red Flag (Lysogeny)": "#ef4444",
                    "Safety Red Flag (Toxin)": "#dc2626",
                    "Safety Red Flag (AMR)": "#f97316",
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
                        hovertext=grp["Product"] + " (" + grp["Start_bp"].astype(str) + "–" + grp["End_bp"].astype(str) + " bp)",
                        hoverinfo="text+name",
                    ))
                fig_gen.update_layout(
                    barmode="overlay",
                    title="Functional Genome Architecture Map (Annotated Modules)",
                    paper_bgcolor="rgba(0,0,0,0)",
                    plot_bgcolor="rgba(15,25,42,0.45)",
                    font_color="#e2e8f0",
                    height=220,
                    margin=dict(l=10, r=10, t=40, b=20),
                    xaxis_title="Genome Coordinate (bp)",
                    yaxis=dict(showticklabels=False),
                    legend=dict(orientation="h", y=-0.35),
                )
                st.plotly_chart(fig_gen, use_container_width=True)

            with st.expander("📋 View Detected Therapeutic Assets & Annotated Features"):
                st.write(f"**Lysis / Endolysin ({len(ps['useful']['lysis_endolysin'])}):** {', '.join(ps['useful']['lysis_endolysin'][:6]) or 'None annotated'}")
                st.write(f"**Tail Fibers / RBPs ({len(ps['useful']['tail_fiber_rbp'])}):** {', '.join(ps['useful']['tail_fiber_rbp'][:6]) or 'None annotated'}")
                st.write(f"**Depolymerases ({len(ps['useful']['depolymerase'])}):** {', '.join(ps['useful']['depolymerase'][:6]) or 'None annotated'}")
                if lys_n or amr_n or tox_n:
                    st.warning(f"**Flagged Annotations:** {ps['flags']}")
                st.dataframe(annotated, use_container_width=True, hide_index=True)


# ==============================================================================
# TAB 4: CANCER-PHAGE PEPTIDE & VECTOR SANDBOX (PhD BRIDGE ENGINE)
# ==============================================================================
with tab4:
    st.markdown("#### 🎯 Cancer-Phage Peptide & M13 Chimeric Vector Sandbox")
    st.caption("Design tumor-homing filamentous phage coat fusions (`pIII` or `pVIII`), evaluate net charge in the acidic tumor microenvironment (pH 6.5) vs. blood (pH 7.4), generate *E. coli* codon-optimized DNA, and export AlphaFold/ColabFold-ready FASTA.")

    fc1, fc2, fc3 = st.columns([1.4, 1.2, 1])
    scaffold_choice = fc1.selectbox("Filamentous Phage Coat Scaffold", list(be.M13_COAT_SCAFFOLDS.keys()))
    pep_preset = fc2.selectbox("Tumor-Homing Peptide Preset", list(be.TUMOR_PEPTIDE_PRESETS.keys()))
    linker_choice = fc3.selectbox("Spacer Linker", list(be.LINKERS.keys()))

    default_pep = be.TUMOR_PEPTIDE_PRESETS[pep_preset]
    fc4, fc5 = st.columns([2, 1])
    custom_pep = fc4.text_input("Peptide Sequence (1-letter AA)", value=default_pep, placeholder="e.g., ACDCRGDCFCG")
    inc_sig = fc5.checkbox("Include Periplasmic Signal Leader (Cloning DNA)", value=True)

    if st.button("⚡ Synthesize In Silico Chimeric Vector", type="primary"):
        st.session_state["fusion_result"] = be.engineer_cancer_phage_fusion(
            scaffold_choice, custom_pep, be.LINKERS[linker_choice], include_signal=inc_sig
        )

    fr = st.session_state["fusion_result"]
    if fr:
        m1, m2, m3, m4 = st.columns(4)
        m1.markdown(
            f'<div class="metric-card"><div class="metric-label">Tumor pH 6.5 Charge</div>'
            f'<div class="metric-value">{fr["charge_pH_6_5"]:+.2f}</div>'
            f'<div class="metric-sub">Blood pH 7.4: {fr["charge_pH_7_4"]:+.2f}</div></div>',
            unsafe_allow_html=True,
        )
        m2.markdown(
            f'<div class="metric-card"><div class="metric-label">Isoelectric Point (pI)</div>'
            f'<div class="metric-value">{fr["pI"]}</div>'
            f'<div class="metric-sub">MW: {fr["mw_kda"]} kDa ({fr["aa_length"]} aa)</div></div>',
            unsafe_allow_html=True,
        )
        m3.markdown(
            f'<div class="metric-card"><div class="metric-label">Instability Index</div>'
            f'<div class="metric-value">{fr["instability_index"]}</div>'
            f'<div class="metric-sub">{fr["stability_label"]} • GRAVY: {fr["gravy"]}</div></div>',
            unsafe_allow_html=True,
        )
        m4.markdown(
            f'<div class="metric-card"><div class="metric-label">E. coli Opt DNA</div>'
            f'<div class="metric-value">{fr["dna_length_bp"]} bp</div>'
            f'<div class="metric-sub">GC Content: {fr["dna_gc_percent"]}%</div></div>',
            unsafe_allow_html=True,
        )

        st.markdown("")
        st.info(f"**Scaffold Design Note:** {fr['scaffold_notes']}  \n**Internal Cloning Restriction Sites:** {', '.join(fr['internal_restriction_sites'])}")
        sc1, sc2 = st.columns(2)
        with sc1:
            st.markdown("**Mature Chimeric Coat Protein (AlphaFold / ColabFold Ready)**")
            st.code(fr["colabfold_fasta"], language="text")
        with sc2:
            st.markdown("**E. coli Codon-Optimized DNA Sequence (Cloning Ready)**")
            st.code(fr["dna_fasta"], language="text")


# ==============================================================================
# TAB 5: PRIMER3 GC-OPTIMIZED PCR DESIGNER
# ==============================================================================
with tab5:
    st.markdown("#### 🧪 Primer3 GC-Optimized PCR Designer")
    st.caption("Automatically fetch any KEGG bacterial gene (e.g., `pae:PA4463` for *hpf*, `pae:PA4943` for *hflX*, `pae:PA1183` for *dctA*), pull a GenBank accession, or paste your own engineered DNA sequence.")

    pmode = st.radio("DNA Template Source", ["KEGG Gene Locus", "Paste Custom DNA (or Cancer-Phage Fusion DNA)"], horizontal=True)
    pcol1, pcol2, pcol3 = st.columns([2, 1, 1])

    if pmode == "KEGG Gene Locus":
        kegg_locus = pcol1.text_input("KEGG Locus ID", value="pae:PA4463", help="Try pae:PA4463 (hpf), pae:PA4943 (hflX), pae:PA2342 (mtlD), pae:PA1183 (dctA), pae:PA5304 (dadA)")
        seq_id = kegg_locus
        custom_dna = ""
    else:
        default_dna = st.session_state["fusion_result"]["codon_opt_dna"] if st.session_state["fusion_result"] else ""
        seq_id = pcol1.text_input("Target Name", value="OPUS_Custom_Target")
        custom_dna = st.text_area("Paste DNA Template (>=120 bp)", value=default_dna, height=120)

    opt_tm = pcol2.number_input("Optimal Tm (°C)", min_value=52.0, max_value=68.0, value=62.0, step=0.5)
    max_amp = pcol3.number_input("Max Amplicon (bp)", min_value=150, max_value=1200, value=380, step=20)

    if st.button("🧪 Design PCR Primers", type="primary"):
        with st.spinner("Designing GC-balanced primers via Primer3..."):
            try:
                dna_template = be.fetch_kegg_ntseq(kegg_locus) if pmode == "KEGG Gene Locus" else custom_dna
                pdf, err = be.design_pcr_primers(seq_id, dna_template, min_prod=120, max_prod=int(max_amp), opt_tm=opt_tm, num_return=3)
                if err:
                    st.error(err)
                else:
                    st.session_state["primer_df"] = pdf
            except Exception as e:
                st.error(f"Could not fetch or design primers: {e}")

    if not st.session_state["primer_df"].empty:
        st.dataframe(st.session_state["primer_df"], use_container_width=True, hide_index=True)
        st.caption("💡 Before ordering wet-lab oligos, verify whole-genome specificity on [NCBI Primer-BLAST](https://www.ncbi.nlm.nih.gov/tools/primer-blast/).")

st.markdown(
    '<div style="text-align:center; color:#64748b; font-size:0.78rem; margin-top:26px;">'
    'OPUS 1.0 • Connected to NCBI Datasets v2, Entrez GenBank, BacDive v2, KEGG REST &amp; Primer3 • Built for Molecular Microbiology &amp; Phage Oncology'
    '</div>',
    unsafe_allow_html=True,
)
