import datetime
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import bio_engine as be

# ------------------------------------------------------------------------------
# PAGE CONFIG & OBSIDIAN MOLECULAR GLASSMORPHISM CSS
# ------------------------------------------------------------------------------
st.set_page_config(
    page_title=f"OPUS {be.OPUS_VERSION} — Organism Profiling & Unified Sequence System",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

AESTHETIC_CSS = """
<style>
@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&family=JetBrains+Mono:wght@400;500&display=swap');

html, body, [class*="css"] { font-family: 'Inter', sans-serif; }

.stApp {
    background-color: #050b14;
    background-image:
        radial-gradient(circle at 14% 18%, rgba(20, 184, 166, 0.17) 0%, transparent 38%),
        radial-gradient(circle at 86% 14%, rgba(14, 165, 233, 0.16) 0%, transparent 40%),
        radial-gradient(circle at 52% 88%, rgba(56, 189, 248, 0.10) 0%, transparent 45%),
        url("data:image/svg+xml,%3Csvg width='120' height='120' viewBox='0 0 120 120' xmlns='http://www.w3.org/2000/svg'%3E%3Cg fill='none' stroke='%2314b8a6' stroke-opacity='0.075' stroke-width='1'%3E%3Cpath d='M60 8 L104 34 L104 86 L60 112 L16 86 L16 34 Z'/%3E%3Ccircle cx='60' cy='8' r='2.2' fill='%2338bdf8' fill-opacity='0.22'/%3E%3Ccircle cx='104' cy='34' r='2.2' fill='%2314b8a6' fill-opacity='0.22'/%3E%3Ccircle cx='104' cy='86' r='2.2' fill='%2338bdf8' fill-opacity='0.18'/%3E%3Ccircle cx='60' cy='112' r='2.2' fill='%2314b8a6' fill-opacity='0.22'/%3E%3C/g%3E%3C/svg%3E");
    background-attachment: fixed;
}

section[data-testid="stSidebar"] {
    background: rgba(8, 15, 28, 0.80) !important;
    backdrop-filter: blur(16px);
    border-right: 1px solid rgba(56, 189, 248, 0.18);
}

.opus-header {
    background: rgba(12, 22, 39, 0.75);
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
.opus-sub { color: #94a3b8; font-size: 0.88rem; margin-top: 2px; }
.opus-pill {
    background: rgba(20, 184, 166, 0.14);
    border: 1px solid rgba(45, 212, 191, 0.38);
    color: #5eead4;
    padding: 6px 14px;
    border-radius: 999px;
    font-size: 0.78rem;
    font-weight: 600;
}

.metric-card {
    background: rgba(15, 25, 42, 0.70);
    backdrop-filter: blur(14px);
    border: 1px solid rgba(56, 189, 248, 0.22);
    border-radius: 14px;
    padding: 14px 16px;
    min-height: 108px;
    box-shadow: 0 6px 24px rgba(0, 0, 0, 0.25);
}
.metric-label {
    color: #94a3b8;
    font-size: 0.73rem;
    text-transform: uppercase;
    letter-spacing: 0.7px;
    font-weight: 600;
}
.metric-value { color: #f1f5f9; font-size: 1.24rem; font-weight: 700; margin-top: 6px; }
.metric-sub { color: #38bdf8; font-size: 0.75rem; margin-top: 4px; }

.badge-neutral {
    display: inline-block; padding: 5px 11px; border-radius: 8px;
    background: rgba(56, 189, 248, 0.15); border: 1px solid rgba(56, 189, 248, 0.45);
    color: #7dd3fc; font-size: 0.8rem; font-weight: 600; margin: 3px 8px 3px 0;
}
.badge-amber {
    display: inline-block; padding: 5px 11px; border-radius: 8px;
    background: rgba(245, 158, 11, 0.16); border: 1px solid rgba(245, 158, 11, 0.45);
    color: #fcd34d; font-size: 0.8rem; font-weight: 600; margin: 3px 8px 3px 0;
}
.badge-red {
    display: inline-block; padding: 5px 11px; border-radius: 8px;
    background: rgba(239, 68, 68, 0.16); border: 1px solid rgba(239, 68, 68, 0.45);
    color: #fca5a5; font-size: 0.8rem; font-weight: 600; margin: 3px 8px 3px 0;
}

div.stButton > button[kind="primary"] {
    background: linear-gradient(135deg, #0284c7, #14b8a6) !important;
    color: #ffffff !important;
    border: none !important;
    border-radius: 10px !important;
    font-weight: 600 !important;
    box-shadow: 0 4px 16px rgba(20, 184, 166, 0.30);
}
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
# CACHED API WRAPPERS (1-HOUR TTL TO REDUCE REDUNDANT REQUESTS)
# ------------------------------------------------------------------------------
@st.cache_data(ttl=3600, show_spinner=False)
def cached_ncbi_summary(org: str, email: str):
    return be.fetch_ncbi_genome_summary(org, email)


@st.cache_data(ttl=3600, show_spinner=False)
def cached_bacdive(org: str):
    return be.fetch_bacdive_profile(org)


@st.cache_data(ttl=3600, show_spinner=False)
def cached_kegg_pathways(org: str):
    return be.fetch_kegg_organism_pathways(org)


@st.cache_data(ttl=3600, show_spinner=False)
def cached_wake_conservation():
    return be.run_wake_and_lyse_conservation()


@st.cache_data(ttl=3600, show_spinner=False)
def cached_phage_search(host: str, email: str):
    return be.search_genbank_phages(host, retmax=10, email=email)


@st.cache_data(ttl=3600, show_spinner=False)
def cached_phage_scan(acc: str, email: str):
    return be.scan_phage_genbank(acc, email)


# ------------------------------------------------------------------------------
# SESSION STATE
# ------------------------------------------------------------------------------
defaults = {
    "target_organism": "Pseudomonas aeruginosa",
    "ncbi_email": "researcher@example.com",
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


# ------------------------------------------------------------------------------
# PROVENANCE-AWARE MARKDOWN DOSSIER BUILDER
# ------------------------------------------------------------------------------
def build_gemini_dossier() -> str:
    lines = [
        f"# OPUS {be.OPUS_VERSION} — Verified Provenance Research Dossier",
        f"- **Generated:** {be.utc_now_str()}",
        f"- **Active Organism Query:** {st.session_state['target_organism']}",
        "- **Evidence Standard:** Every output below is tagged with its source record and evidence tier. Computational/database outputs require independent verification before thesis or publication use.",
        "",
    ]

    ncbi = st.session_state["atlas_ncbi"]
    bd = st.session_state["atlas_bacdive"]
    if ncbi or (bd and bd["found"]):
        lines.append("## 1. Organism Atlas (Separated Genomic vs. Phenotypic Provenance)")
        if ncbi:
            lines += [
                "### 1A. Reference Genome Record ``",
                f"- **Organism:** {ncbi['organism']} (TaxID: `{ncbi['tax_id']}`)",
                f"- **Reference Genome Strain:** `{ncbi['genome_strain']}`",
                f"- **Assembly Accession:** `{ncbi['accession']}` ({ncbi['assembly_level']}) | **BioSample:** `{ncbi['biosample']}`",
                f"- **Metrics:** Size `{ncbi['genome_mb']} Mbp` | GC `{ncbi['gc_percent']}%` | Genes `{ncbi['gene_count']}`",
                f"- **Record URL:** {ncbi['source_url'] or 'N/A'} (Retrieved: {ncbi['retrieved_utc']})",
                f"- **Lineage:** {ncbi['lineage']}",
            ]
        if bd and bd["found"]:
            lines += [
                "### 1B. Phenotypic Reference Record ``",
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
        lines += [
            f"## 2. Wake-and-Lyse KEGG Ortholog (KO) Presence (`{st.session_state['wake_total_strains']}` Complete Genomes in KEGG)",
            "> **Scope Note:** Measures KEGG KO presence across complete genomes in KEGG only—does NOT prove universal substrate utilization or physiological awakening in unsequenced clinical MDR isolates.",
            be.df_to_md(
                st.session_state["wake_df"][
                    ["Substrate_or_Axis", "Gene", "PAO1_Locus", "KO_ID", "Strains", "Conservation_%", "Biological_Role", "Status"]
                ]
            ),
            "",
        ]

    ps = st.session_state["phage_scan"]
    if ps:
        lines += [
            f"## 3. Phage Preliminary GenBank Screen (`{ps['accession']}`)",
            f"- **Source:** {ps['source_url']} (Retrieved: {ps['retrieved_utc']})",
            f"- **Title:** {ps['description']}",
            f"- **Genome:** {ps['length_bp']:,} bp | **GC:** {ps['gc_percent']}% | **Total CDS:** {ps['cds_count']} | **Hypothetical/Uncharacterized CDS:** {ps['hypothetical_count']} ({ps['hypothetical_pct']}%)",
            f"- **Classification `[Preliminary Text Screen]`:** {ps['classification']}",
            f"- **Keyword Flag Counts:** Lysogeny={len(ps['flags']['integrase_lysogeny'])}, Toxin/Virulence={len(ps['flags']['toxin_virulence'])}, AMR={len(ps['flags']['amr_genes'])}",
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

    return "\n".join(lines)


# ------------------------------------------------------------------------------
# TOP HEADER BAR
# ------------------------------------------------------------------------------
st.markdown(
    f"""
    <div class="opus-header">
        <div>
            <div class="opus-title">OPUS {be.OPUS_VERSION}</div>
            <div class="opus-sub">Organism Profiling &amp; Unified Sequence System &nbsp;•&nbsp; <i>Verified Provenance Workbench</i></div>
        </div>
        <div style="display:flex; gap:10px; align-items:center;">
            <span class="opus-pill">APIs: NCBI v2 • BacDive v2 • KEGG • Primer3</span>
            <span class="opus-pill">{datetime.date.today()}</span>
        </div>
    </div>
    """,
    unsafe_allow_html=True,
)


# ------------------------------------------------------------------------------
# LEFT SIDEBAR
# ------------------------------------------------------------------------------
with st.sidebar:
    st.markdown("### ANALYSIS CONTROL")
    st.session_state["ncbi_email"] = st.text_input(
        "NCBI API Email (Required by NCBI)",
        value=st.session_state["ncbi_email"],
        help="Required by NCBI Entrez usage policy. Never stored externally.",
    )

    st.markdown("**Quick Presets**")
    c1, c2 = st.columns(2)
    if c1.button("P. aeruginosa", use_container_width=True):
        st.session_state["target_organism"] = "Pseudomonas aeruginosa"
    if c2.button("E. coli", use_container_width=True):
        st.session_state["target_organism"] = "Escherichia coli"
    c3, c4 = st.columns(2)
    if c3.button("A. baumannii", use_container_width=True):
        st.session_state["target_organism"] = "Acinetobacter baumannii"
    if c4.button("K. pneumoniae", use_container_width=True):
        st.session_state["target_organism"] = "Klebsiella pneumoniae"

    st.divider()
    st.markdown("### EXPORT DOSSIER")
    dossier_md = build_gemini_dossier()

    st.download_button(
        "Download Provenance Dossier (.MD)",
        data=dossier_md.encode("utf-8"),
        file_name=f"OPUS_v{be.OPUS_VERSION}_Dossier_{datetime.date.today()}.md",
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
        else "Module,Status\nOPUS,Run any tab to populate CSV\n"
    )
    st.download_button(
        "Download Active Table (.CSV)",
        data=csv_export.encode("utf-8"),
        file_name=f"OPUS_Data_{datetime.date.today()}.csv",
        mime="text/csv",
        use_container_width=True,
    )

    fasta_parts = []
    if st.session_state["phage_scan"]:
        fasta_parts.append(st.session_state["phage_scan"]["fasta"])
    if st.session_state["fusion_result"]:
        fasta_parts.append(st.session_state["fusion_result"]["colabfold_fasta"])
        fasta_parts.append(st.session_state["fusion_result"]["dna_fasta"])
    if st.session_state["align_fasta"]:
        fasta_parts.append(st.session_state["align_fasta"])

    st.download_button(
        "Export Sequences (.FASTA)",
        data=("\n".join(fasta_parts) if fasta_parts else ">OPUS_Empty\n").encode("utf-8"),
        file_name=f"OPUS_Sequences_{datetime.date.today()}.fasta",
        mime="text/plain",
        use_container_width=True,
    )

    with st.expander("1-Click Copy Dossier (.MD)", expanded=False):
        st.code(dossier_md, language="markdown")


# ------------------------------------------------------------------------------
# MAIN 5-TAB WORKBENCH
# ------------------------------------------------------------------------------
tab1, tab2, tab3, tab4, tab5 = st.tabs([
    "1. Organism Atlas & KEGG",
    "2. Matrix Diff & Alignment",
    "3. Phage Safety Screen",
    "4. Cancer-Phage Sandbox",
    "5. Primer3 PCR Designer",
])


# ==============================================================================
# TAB 1: ORGANISM ATLAS (SEPARATED GENOMIC VS PHENOTYPIC PROVENANCE)
# ==============================================================================
with tab1:
    c_in, c_btn = st.columns([4, 1.4])
    org_input = c_in.text_input(
        "Organism Name",
        value=st.session_state["target_organism"],
        label_visibility="collapsed",
        placeholder="e.g., Pseudomonas aeruginosa, Escherichia coli...",
    )
    if c_btn.button("RUN ANALYTICAL ENGINE", type="primary", use_container_width=True) and org_input.strip():
        st.session_state["target_organism"] = org_input.strip()
        with st.spinner(f"Querying NCBI Datasets v2, BacDive v2, and KEGG for {org_input.strip()}..."):
            st.session_state["atlas_ncbi"] = cached_ncbi_summary(org_input.strip(), st.session_state["ncbi_email"])
            st.session_state["atlas_bacdive"] = cached_bacdive(org_input.strip())
            orgs, pways = cached_kegg_pathways(org_input.strip())
            st.session_state["atlas_kegg_orgs"] = orgs
            st.session_state["atlas_kegg_pathways"] = pways

    ncbi = st.session_state["atlas_ncbi"]
    bd = st.session_state["atlas_bacdive"]

    if ncbi:
        if ncbi.get("error"):
            st.warning(ncbi["error"])

        # Explicit Strain Provenance Check Banner
        if bd and bd["found"]:
            is_match, match_note = be.check_strain_match(ncbi["genome_strain"], bd["strain_designation"])
            if is_match:
                st.info(f"**Strain Provenance Check:** {match_note}")
            else:
                st.warning(f"**{match_note}**")

        # Row A: Genomic Reference Cards (NCBI Datasets v2 ONLY)
        st.markdown("##### Reference Genome Record (`NCBI Datasets v2`)")
        g1, g2, g3, g4 = st.columns(4)
        g1.markdown(
            f'<div class="metric-card"><div class="metric-label">Reference Genome Strain</div>'
            f'<div class="metric-value">{ncbi["genome_strain"]}</div>'
            f'<div class="metric-sub">TaxID: {ncbi["tax_id"]} • {ncbi["accession"]}</div></div>',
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
            f'<div class="metric-card"><div class="metric-label">BioSample &amp; Provenance</div>'
            f'<div class="metric-value" style="font-size:1.05rem;">{ncbi["biosample"]}</div>'
            f'<div class="metric-sub">Retrieved: {ncbi["retrieved_utc"]}</div></div>',
            unsafe_allow_html=True,
        )

        # Row B: Phenotypic Reference Cards (BacDive v2 ONLY)
        st.markdown("##### Phenotypic Reference Record (`BacDive API v2`)")
        if bd and bd["found"]:
            p1, p2, p3, p4 = st.columns(4)
            p1.markdown(
                f'<div class="metric-card"><div class="metric-label">Phenotypic Reference Strain</div>'
                f'<div class="metric-value" style="font-size:1.05rem;">{bd["strain_designation"]}</div>'
                f'<div class="metric-sub">BacDive ID: {bd["bacdive_id"]} • Type strain: {bd["is_type_strain"]}</div></div>',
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
                f'<div class="metric-sub">{bd["motility"]} • {bd["oxygen_tolerance"]} • {bd["spore_formation"]}</div></div>',
                unsafe_allow_html=True,
            )
        else:
            st.info("No BacDive v2 strain record returned (BacDive covers Bacteria & Archaea only).")

        st.markdown("")
        col_l, col_r = st.columns([1.15, 1])
        with col_l:
            st.markdown("#### Strain-Specific Culture & Carbon Profile (BacDive v2)")
            if bd and bd["found"]:
                st.caption(f"Source record: [{bd['record_url']}]({bd['record_url']}) — applies to `{bd['strain_designation']}`, not automatically to all clinical isolates.")
                st.write(f"**Culture Media:** {', '.join(bd['culture_media']) if bd['culture_media'] else 'Not listed'}")
                st.write(f"**Positive Carbon Utilization:** {', '.join(bd['carbon_substrates']) if bd['carbon_substrates'] else 'Not listed in primary strain'}")
                st.write(f"**Isolation Habitats:** {', '.join(bd['isolation_sources']) if bd['isolation_sources'] else 'Not listed'}")
            st.caption(f"**NCBI Lineage:** {ncbi['lineage']}")

        with col_r:
            st.markdown("#### Reference Assemblies (NCBI Datasets v2)")
            if not ncbi["recent_assemblies"].empty:
                st.dataframe(ncbi["recent_assemblies"], use_container_width=True, hide_index=True)
            if not st.session_state["atlas_kegg_pathways"].empty:
                with st.expander(f"KEGG Pathways ({len(st.session_state['atlas_kegg_orgs'])} complete genomes found)"):
                    st.dataframe(st.session_state["atlas_kegg_pathways"], use_container_width=True, hide_index=True)

    st.divider()
    st.markdown("#### Wake-and-Lyse Cross-Strain KEGG Ortholog (KO) Presence (*P. aeruginosa*)")
    cw1, cw2 = st.columns([3, 1.4])
    cw1.caption(
        "Scans KEGG complete *P. aeruginosa* genomes for KO gene presence across candidate wake-up pathways and ribosome factors (`hpf` = dormancy preservation; `hflX` = ribosome rescue/reactivation). "
        "**Note:** KO gene presence in KEGG reference genomes does not prove phenotypic substrate utilization in local clinical MDR isolates."
    )
    if cw2.button("Run Live KEGG KO Scan", type="primary", use_container_width=True):
        with st.spinner("Querying KEGG REST for complete P. aeruginosa genomes & KOs..."):
            tot, wdf = cached_wake_conservation()
            st.session_state["wake_total_strains"] = tot
            st.session_state["wake_df"] = wdf

    if not st.session_state["wake_df"].empty:
        wdf = st.session_state["wake_df"]
        wc1, wc2 = st.columns([1.5, 1])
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
                title=f"KEGG KO Presence ({st.session_state['wake_total_strains']} Complete Genomes)",
                color_discrete_sequence=["#14b8a6", "#38bdf8", "#818cf8", "#f59e0b", "#ec4899"],
            )
            fig_cons.update_layout(
                paper_bgcolor="rgba(0,0,0,0)",
                plot_bgcolor="rgba(15,25,42,0.45)",
                font_color="#e2e8f0",
                height=380,
                margin=dict(l=10, r=10, t=40, b=10),
                xaxis=dict(range=[0, 114], gridcolor="rgba(148,163,184,0.15)"),
            )
            st.plotly_chart(fig_cons, use_container_width=True)


# ==============================================================================
# TAB 2: MATRIX DIFF & ALIGNMENT (COVERAGE, GAPS & TRUNCATION GUARD)
# ==============================================================================
with tab2:
    st.markdown("#### Multi-Sequence Pairwise Alignment & Telemetry")
    st.caption(
        "Reports percentage identity alongside **alignment mode, full vs. compared length, truncation status, aligned columns, gaps, and full-length query/subject coverage**. "
        "For whole-genome bacterial or phage taxonomy, use dedicated ANI (FastANI) or VIRIDIC tools."
    )

    opt1, opt2, opt3 = st.columns([1.4, 1, 1])
    mode_align = opt1.radio("Input Mode", ["Fetch NCBI Accessions", "Paste Custom FASTA"], horizontal=True)
    aln_mode = opt2.selectbox("Alignment Mode", ["global", "local"])
    max_bp = opt3.number_input("Browser Length Cap (bp/aa)", min_value=500, max_value=12000, value=4000, step=1000)

    records_to_align = []
    if mode_align == "Fetch NCBI Accessions":
        acc_str = st.text_input(
            "Enter 2–5 comma-separated GenBank accessions",
            value="QB273229, QB273228, QB369010",
            help="Sequences longer than the Length Cap are explicitly flagged as TRUNCATED (prefix-only).",
        )
        if st.button("Fetch & Align Accessions", type="primary"):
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
    else:
        fasta_raw = st.text_area(
            "Paste 2–5 FASTA sequences",
            height=170,
            value=">M13_pVIII_WT\nAEGDDPAKAAFNSLQASATEYIGYAWAMVVVIVGATIGIKLFKKFTSKAS\n>M13_pVIII_RGD4C\nACDCRGDCFCGGGGGAEGDDPAKAAFNSLQASATEYIGYAWAMVVVIVGATIGIKLFKKFTSKAS",
        )
        if st.button("Align Custom FASTA", type="primary"):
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
                "**TRUNCATION WARNING:** One or more sequences exceeded the browser length cap and were aligned on their "
                f"leading prefix (`{int(max_bp)} bp/aa`) only. Do NOT report this as whole-genome identity."
            )
        if (pdf["Identity_%"] == 100.0).any():
            st.info("**Duplicate Check:** At least one pair showed 100.0% identity—verify whether the GenBank entries are duplicate submissions or identical isolates.")

        am1, am2 = st.columns([1, 1.25])
        with am1:
            st.markdown("**Pairwise Identity Matrix (%)**")
            st.dataframe(st.session_state["align_matrix"], use_container_width=True)
            fig_hm = px.imshow(
                st.session_state["align_matrix"],
                text_auto=True,
                color_continuous_scale="Teal",
                zmin=0,
                zmax=100,
                title="Pairwise Identity Heatmap (%)",
            )
            fig_hm.update_layout(paper_bgcolor="rgba(0,0,0,0)", font_color="#e2e8f0", height=320, margin=dict(l=10, r=10, t=40, b=10))
            st.plotly_chart(fig_hm, use_container_width=True)

        with am2:
            st.markdown("**Alignment Telemetry (Coverage, Gaps & Completeness)**")
            st.dataframe(
                pdf[[
                    "Seq_A", "Seq_B", "Mode", "Full_Len_A", "Full_Len_B",
                    "Truncated", "Aligned_Cols", "Gaps", "Identity_%",
                    "Query_Cov_Full_%", "Subject_Cov_Full_%", "Duplicate_Check",
                ]],
                use_container_width=True,
                hide_index=True,
            )
            for _, row in pdf.iterrows():
                with st.expander(f"{row['Seq_A']} vs {row['Seq_B']} — {row['Identity_%']}% ID | Full Cov: {row['Query_Cov_Full_%']}% / {row['Subject_Cov_Full_%']}%"):
                    st.code(row["Preview"], language="text")


# ==============================================================================
# TAB 3: EVIDENCE-AWARE PHAGE SAFETY & MODULE SCREEN
# ==============================================================================
with tab3:
    st.markdown("#### Bacteriophage Preliminary GenBank Screen (Evidence-Aware)")
    st.caption(
        "Screens GenBank CDS product text for candidate lysogeny, toxin/virulence, AMR, lysis, and tail-fiber annotations. "
        "**Important:** Absence of keyword hits does NOT prove an obligately lytic or safe phage—always confirm with Pharokka, CheckV, CARD, and VFDB."
    )
    col_ph1, col_ph2 = st.columns([1, 1.45])

    with col_ph1:
        st.markdown("**1. Discover Complete Phages in GenBank**")
        host_kw = st.text_input("Target Host Genus", value="Pseudomonas")
        if st.button("Search GenBank Phages", use_container_width=True):
            with st.spinner(f"Mining complete {host_kw} phages from NCBI GenBank..."):
                st.session_state["phage_search_df"] = cached_phage_search(host_kw, st.session_state["ncbi_email"])
        if not st.session_state["phage_search_df"].empty:
            st.dataframe(st.session_state["phage_search_df"], use_container_width=True, hide_index=True, height=300)

    with col_ph2:
        st.markdown("**2. Run Preliminary GenBank CDS Screen**")
        acc_in = st.text_input("GenBank Phage Accession", value="PX753235")
        if st.button("Run Preliminary Safety & Module Screen", type="primary", use_container_width=True):
            with st.spinner(f"Downloading & auditing GenBank CDS features for {acc_in}..."):
                try:
                    st.session_state["phage_scan"] = cached_phage_scan(acc_in, st.session_state["ncbi_email"])
                except Exception as e:
                    st.error(f"Could not scan `{acc_in}`: {e}")

        ps = st.session_state["phage_scan"]
        if ps:
            st.markdown(
                f"**Record:** [`{ps['accession']}`]({ps['source_url']}) — {ps['description']}  \n"
                f"**Genome:** {ps['length_bp']:,} bp | **GC:** {ps['gc_percent']}% | **Total CDS:** {ps['cds_count']} | "
                f"**Hypothetical / Uncharacterized:** `{ps['hypothetical_count']} ({ps['hypothetical_pct']}%)`"
            )

            lys_n = len(ps["flags"]["integrase_lysogeny"])
            tox_n = len(ps["flags"]["toxin_virulence"])
            amr_n = len(ps["flags"]["amr_genes"])

            b_lys = (
                '<span class="badge-neutral">Lysogeny Keywords: 0 (Unverified)</span>'
                if lys_n == 0 else f'<span class="badge-red">Lysogeny Keywords: {lys_n} (Manual Review)</span>'
            )
            b_tox = (
                '<span class="badge-neutral">Toxin Keywords: 0 (Unverified)</span>'
                if tox_n == 0 else f'<span class="badge-red">Toxin Keywords: {tox_n} (Manual Review)</span>'
            )
            b_amr = (
                '<span class="badge-neutral">AMR Keywords: 0 (Unverified)</span>'
                if amr_n == 0 else f'<span class="badge-red">AMR Keywords: {amr_n} (Manual Review)</span>'
            )
            b_hyp = f'<span class="badge-amber">Hypothetical Blind Spot: {ps["hypothetical_pct"]}% CDS</span>'
            st.markdown(f"{b_lys}{b_tox}{b_amr}{b_hyp}", unsafe_allow_html=True)

            if lys_n + tox_n + amr_n > 0:
                st.warning(ps["classification"])
            else:
                st.info(ps["classification"])

            if not ps["flagged_df"].empty:
                st.markdown("**Flagged GenBank Features (Traceable Coordinates & Protein IDs)**")
                st.dataframe(ps["flagged_df"], use_container_width=True, hide_index=True)

            # Linear Genome Map
            mdf = ps["modules_df"]
            annotated = mdf[mdf["Category"] != "Hypothetical / Other"]
            if not annotated.empty:
                color_map = {
                    "Structural / Capsid": "#38bdf8",
                    "Tail Fiber / RBP": "#818cf8",
                    "Depolymerase": "#c084fc",
                    "Lysis Cassette": "#f59e0b",
                    "DNA Replication / Packaging": "#14b8a6",
                    "Safety Flag — Lysogeny Keyword": "#ef4444",
                    "Safety Flag — Toxin/Virulence Keyword": "#dc2626",
                    "Safety Flag — AMR Keyword": "#f97316",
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
                        hovertext=grp["Product"] + " [" + grp["Protein_ID"] + "] (" + grp["Start_bp"].astype(str) + "–" + grp["End_bp"].astype(str) + " bp)",
                        hoverinfo="text+name",
                    ))
                fig_gen.update_layout(
                    barmode="overlay",
                    title="Annotated GenBank Features Map (Excluding Hypothetical CDS)",
                    paper_bgcolor="rgba(0,0,0,0)",
                    plot_bgcolor="rgba(15,25,42,0.45)",
                    font_color="#e2e8f0",
                    height=225,
                    margin=dict(l=10, r=10, t=40, b=20),
                    xaxis_title="Genome Coordinate (bp)",
                    yaxis=dict(showticklabels=False),
                    legend=dict(orientation="h", y=-0.38),
                )
                st.plotly_chart(fig_gen, use_container_width=True)

            with st.expander("View All Annotated Features & Candidate Functional Assets"):
                st.write(f"**Lysis-Associated ({len(ps['useful']['lysis_endolysin'])}):** {', '.join(ps['useful']['lysis_endolysin'][:8]) or 'None annotated'}")
                st.write(f"**Tail Fibers / RBPs ({len(ps['useful']['tail_fiber_rbp'])}):** {', '.join(ps['useful']['tail_fiber_rbp'][:8]) or 'None annotated'}")
                st.write(f"**Depolymerases ({len(ps['useful']['depolymerase'])}):** {', '.join(ps['useful']['depolymerase'][:8]) or 'None annotated'}")
                st.dataframe(annotated, use_container_width=True, hide_index=True)


# ==============================================================================
# TAB 4: CANCER-PHAGE SANDBOX (LENGTH RECONCILIATION & STERIC GUARD)
# ==============================================================================
with tab4:
    st.markdown("#### Cancer-Phage Peptide & M13 Chimeric Vector Sandbox (`In Silico` Exploratory)")
    st.caption(
        "Computes theoretical biophysical properties on the **mature cleaved coat protein** while exporting full cloning DNA (optional periplasmic signal leader + stop codon). "
        "Computational properties do NOT establish phage assembly, display compatibility, or tumor specificity."
    )

    fc1, fc2, fc3 = st.columns([1.4, 1.3, 1])
    scaffold_choice = fc1.selectbox("Filamentous Phage Coat Scaffold", list(be.M13_COAT_SCAFFOLDS.keys()))
    pep_preset = fc2.selectbox("Tumor-Homing Peptide Preset", list(be.TUMOR_PEPTIDE_PRESETS.keys()))
    linker_choice = fc3.selectbox("Spacer Linker", list(be.LINKERS.keys()))

    preset_info = be.TUMOR_PEPTIDE_PRESETS[pep_preset]
    fc4, fc5 = st.columns([2, 1])
    custom_pep = fc4.text_input("Peptide Sequence (1-letter AA)", value=preset_info["seq"])
    inc_sig = fc5.checkbox("Include Periplasmic Signal Leader in Cloning DNA", value=True)
    prov_text = preset_info["provenance"] if custom_pep.strip().upper() == preset_info["seq"] else "Custom user-entered peptide (verify literature provenance)."

    if st.button("Synthesize In Silico Chimeric Construct", type="primary"):
        st.session_state["fusion_result"] = be.engineer_cancer_phage_fusion(
            scaffold_choice, custom_pep, be.LINKERS[linker_choice], include_signal=inc_sig, peptide_provenance=prov_text
        )

    fr = st.session_state["fusion_result"]
    if fr:
        # Steric Display Warning
        if "HIGH RISK" in fr["display_risk_level"]:
            st.warning(f"**Display Feasibility — {fr['display_risk_level']}:** {fr['display_feasibility']}")
        else:
            st.info(f"**Display Feasibility — {fr['display_risk_level']}:** {fr['display_feasibility']}")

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
            f'<div class="metric-sub">{fr["stability_label"]} • GRAVY: {fr["gravy"]}</div></div>',
            unsafe_allow_html=True,
        )
        m4.markdown(
            f'<div class="metric-card"><div class="metric-label">Cloning DNA Total</div>'
            f'<div class="metric-value">{fr["dna_length_bp"]} bp</div>'
            f'<div class="metric-sub">GC: {fr["dna_gc_percent"]}% • Signal: {fr["signal_bp"]} bp</div></div>',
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
            st.markdown("**Mature Chimeric Coat Protein (AlphaFold / ColabFold Ready)**")
            st.code(fr["colabfold_fasta"], language="text")
        with sc2:
            st.markdown("**E. coli Codon-Optimized Cloning DNA (Includes Signal Leader if Checked + TAA Stop)**")
            st.code(fr["dna_fasta"], language="text")


# ==============================================================================
# TAB 5: PRIMER3 PCR DESIGNER
# ==============================================================================
with tab5:
    st.markdown("#### Primer3 GC-Optimized PCR Designer")
    st.caption(
        "Fetches any KEGG bacterial locus (e.g., `pae:PA4463` *hpf*, `pae:PA4943` *hflX*, `pae:PA1183` *dctA*, `pae:PA5302` *dadX*, `pae:PA5304` *dadA*) "
        "or uses custom/engineered DNA. **Mandatory check:** Verify genome-wide specificity on NCBI Primer-BLAST before ordering."
    )

    pmode = st.radio("DNA Template Source", ["KEGG Gene Locus", "Paste Custom DNA (or Fusion DNA)"], horizontal=True)
    pcol1, pcol2, pcol3 = st.columns([2, 1, 1])

    if pmode == "KEGG Gene Locus":
        kegg_locus = pcol1.text_input("KEGG Locus ID", value="pae:PA4463")
        seq_id = kegg_locus
        custom_dna = ""
    else:
        default_dna = st.session_state["fusion_result"]["codon_opt_dna"] if st.session_state["fusion_result"] else ""
        seq_id = pcol1.text_input("Target Name", value="OPUS_Custom_Target")
        custom_dna = st.text_area("Paste DNA Template (>=120 bp)", value=default_dna, height=120)

    opt_tm = pcol2.number_input("Optimal Tm (°C)", min_value=52.0, max_value=68.0, value=62.0, step=0.5)
    max_amp = pcol3.number_input("Max Amplicon (bp)", min_value=150, max_value=1200, value=380, step=20)

    if st.button("Design PCR Primers", type="primary"):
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
        st.caption("Verify off-target binding on [NCBI Primer-BLAST](https://www.ncbi.nlm.nih.gov/tools/primer-blast/) before wet-lab synthesis.")

st.markdown(
    f'<div style="text-align:center; color:#64748b; font-size:0.78rem; margin-top:26px;">'
    f'OPUS {be.OPUS_VERSION} • Verified Provenance Edition • NCBI Datasets v2 • Entrez GenBank • BacDive v2 • KEGG REST • Primer3'
    f'</div>',
    unsafe_allow_html=True,
)
