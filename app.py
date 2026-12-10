import datetime
import re
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import bio_engine as be

# ------------------------------------------------------------------------------
# PAGE CONFIG (ZERO EMOJIS)
# ------------------------------------------------------------------------------
st.set_page_config(
    page_title=f"OPUS {be.OPUS_VERSION} — Organism Profiling & Unified Sequence System",
    layout="wide",
    initial_sidebar_state="expanded",
)


# ------------------------------------------------------------------------------
# UNIFIED 60FPS BACKGROUND: METABOLIC NETWORK + RIBOSOME RESCUE + SEQUENCE SCAN
# ------------------------------------------------------------------------------
def _minify_html(raw: str) -> str:
    """Collapse newlines and extra whitespace so Streamlit Markdown never breaks inline SVG."""
    return re.sub(r"\s+", " ", raw).strip()


def _build_unified_scene_svg() -> str:
    seq_tracks = [
        "ATGCGCTACCCGATTCCCGAGCTGACCGTACGTTGGCAATCGATGCTAGCCGATTCGGAACCTGATCGTACGATGCGCTACCCGATTCCCGAGCTGACCGTACGTTGGCAATCGATGCTAGCCGATTCGGAACCTGATCGTACG",
        "ATGCGCTACCCGATTCCGGAGCTGACCGTACGTTGGCAATCAATGCTAGCCGATTCGGAACCTGATCGTACGATGCGCTACCCGATTCCGGAGCTGACCGTACGTTGGCAATCAATGCTAGCCGATTCGGAACCTGATCGTACG",
        "ATGCGCTACCCGAATCCCGAGCTGACCGTACGTTGGCGATCGATGCTAGCCGATTCGGAACCTGATCGTACGATGCGCTACCCGAATCCCGAGCTGACCGTACGTTGGCGATCGATGCTAGCCGATTCGGAACCTGATCGTACG",
        "ATGCGCTACCCGATTCCCGAGCTGACCGTACGATGGCAATCGATGCTAGCCGGTTCGGAACCTGATCGTACGATGCGCTACCCGATTCCCGAGCTGACCGTACGATGGCAATCGATGCTAGCCGGTTCGGAACCTGATCGTACG",
    ]
    seq_svg_parts = []
    for idx, seq in enumerate(seq_tracks):
        y = 638 + idx * 32
        op = "0.62" if idx == 0 else "0.42"
        cls = "seq-drift-a" if idx % 2 == 0 else "seq-drift-b"
        seq_svg_parts.append(
            f'<text x="275" y="{y}" font-family="JetBrains Mono, monospace" font-size="13.5" '
            f'font-weight="600" letter-spacing="3.5" fill="#1d4ed8" fill-opacity="{op}" class="{cls}">{seq}</text>'
        )
    seq_svg = "".join(seq_svg_parts)

    raw_svg = f"""
    <svg viewBox="0 0 1440 820" xmlns="http://www.w3.org/2000/svg" preserveAspectRatio="xMidYMid slice" width="100%" height="100%">
      <defs>
        <linearGradient id="ribo50Grad" x1="0%" y1="0%" x2="100%" y2="100%">
          <stop offset="0%" stop-color="#dbeafe" stop-opacity="0.88" />
          <stop offset="100%" stop-color="#93c5fd" stop-opacity="0.68" />
        </linearGradient>
        <linearGradient id="ribo30Grad" x1="0%" y1="0%" x2="100%" y2="100%">
          <stop offset="0%" stop-color="#e0f2fe" stop-opacity="0.88" />
          <stop offset="100%" stop-color="#7dd3fc" stop-opacity="0.65" />
        </linearGradient>
        <linearGradient id="scanFill" x1="0%" y1="0%" x2="0%" y2="100%">
          <stop offset="0%" stop-color="#3b82f6" stop-opacity="0.22" />
          <stop offset="100%" stop-color="#0ea5e9" stop-opacity="0.10" />
        </linearGradient>
      </defs>

      <!-- ================================================================== -->
      <!-- ZONE 1: WAKE-AND-LYSE METABOLIC NETWORK (LEFT / UPPER-CENTER)      -->
      <!-- ================================================================== -->
      <g stroke="#3b82f6" stroke-opacity="0.34" stroke-width="2" fill="none">
        <line x1="330" y1="168" x2="495" y2="148" />
        <line x1="495" y1="148" x2="675" y2="258" />
        <line x1="315" y1="300" x2="495" y2="282" />
        <line x1="495" y1="282" x2="675" y2="258" />
        <line x1="330" y1="432" x2="505" y2="404" />
        <line x1="505" y1="404" x2="495" y2="282" />
        <line x1="505" y1="404" x2="675" y2="258" />
        <line x1="410" y1="518" x2="580" y2="482" />
        <line x1="580" y1="482" x2="675" y2="258" />
        <!-- Bridge from TCA Flux into Ribosome Awakening Axis -->
        <path d="M 675,258 C 755,258 800,268 875,268" stroke-dasharray="5 5" stroke-opacity="0.48" />
        <path d="M 675,258 C 770,320 840,390 950,400" stroke-dasharray="5 5" stroke-opacity="0.42" />
      </g>

      <!-- Flowing Metabolite Flux Packets -->
      <g stroke="#0284c7" stroke-opacity="0.88" stroke-width="3.2" stroke-linecap="round" stroke-dasharray="18 190" fill="none" class="meta-flux-fast">
        <line x1="330" y1="168" x2="495" y2="148" />
        <line x1="495" y1="148" x2="675" y2="258" />
        <line x1="315" y1="300" x2="495" y2="282" />
        <line x1="495" y1="282" x2="675" y2="258" />
        <line x1="330" y1="432" x2="505" y2="404" />
        <line x1="505" y1="404" x2="675" y2="258" />
        <line x1="410" y1="518" x2="580" y2="482" />
        <line x1="580" y1="482" x2="675" y2="258" />
      </g>
      <g stroke="#1d4ed8" stroke-opacity="0.82" stroke-width="2.8" stroke-linecap="round" stroke-dasharray="16 210" fill="none" class="meta-flux-slow">
        <path d="M 675,258 C 755,258 800,268 875,268" />
        <path d="M 675,258 C 770,320 840,390 950,400" />
      </g>

      <!-- Metabolic Pathway Nodes -->
      <g font-family="JetBrains Mono, monospace" font-size="11" font-weight="600" fill="#1e3a8a" fill-opacity="0.78">
        <circle cx="330" cy="168" r="14" fill="none" stroke="#2563eb" stroke-width="1.4" class="wake-ring-a" />
        <circle cx="330" cy="168" r="7" fill="#ffffff" stroke="#1d4ed8" stroke-width="2.4" />
        <text x="344" y="172">FUMARATE</text>

        <circle cx="495" cy="148" r="6.5" fill="#ffffff" stroke="#0284c7" stroke-width="2.2" />
        <text x="508" y="152">dctA</text>

        <circle cx="315" cy="300" r="14" fill="none" stroke="#2563eb" stroke-width="1.4" class="wake-ring-b" />
        <circle cx="315" cy="300" r="7" fill="#ffffff" stroke="#1d4ed8" stroke-width="2.4" />
        <text x="329" y="304">PYRUVATE</text>

        <circle cx="495" cy="282" r="6.5" fill="#ffffff" stroke="#0284c7" stroke-width="2.2" />
        <text x="508" y="286">aceE</text>

        <circle cx="330" cy="432" r="14" fill="none" stroke="#2563eb" stroke-width="1.4" class="wake-ring-a" />
        <circle cx="330" cy="432" r="7" fill="#ffffff" stroke="#1d4ed8" stroke-width="2.4" />
        <text x="344" y="436">L-ALANINE</text>

        <circle cx="505" cy="404" r="6.5" fill="#ffffff" stroke="#0284c7" stroke-width="2.2" />
        <text x="518" y="408">dadX/A</text>

        <circle cx="410" cy="518" r="6.5" fill="#ffffff" stroke="#3b82f6" stroke-width="2.2" />
        <text x="423" y="522">D-MANNITOL</text>

        <circle cx="580" cy="482" r="6.5" fill="#ffffff" stroke="#0284c7" stroke-width="2.2" />
        <text x="593" y="486">mtlK/D</text>

        <!-- Central TCA Hub -->
        <circle cx="675" cy="258" r="20" fill="none" stroke="#1d4ed8" stroke-width="1.8" class="wake-ring-b" />
        <circle cx="675" cy="258" r="10.5" fill="#dbeafe" stroke="#1e3a8a" stroke-width="2.8" />
        <text x="692" y="252">TCA FLUX</text>
        <text x="692" y="266" font-size="9.5" fill="#0284c7">PMF + ATP</text>
      </g>

      <!-- ================================================================== -->
      <!-- ZONE 2: RIBOSOME HIBERNATION (100S/hpf) & hflX -> 70S TRANSLATION  -->
      <!-- ================================================================== -->
      <g>
        <!-- Top-Right: Hibernating 100S Ribosome Dimer (preserved by HPF, split by HflX) -->
        <g class="dimer-left">
          <ellipse cx="965" cy="205" rx="34" ry="26" fill="url(#ribo50Grad)" stroke="#1e40af" stroke-width="2.2" />
          <ellipse cx="965" cy="236" rx="26" ry="15" fill="url(#ribo30Grad)" stroke="#0284c7" stroke-width="2" />
        </g>
        <g class="dimer-right">
          <ellipse cx="1055" cy="205" rx="34" ry="26" fill="url(#ribo50Grad)" stroke="#1e40af" stroke-width="2.2" />
          <ellipse cx="1055" cy="236" rx="26" ry="15" fill="url(#ribo30Grad)" stroke="#0284c7" stroke-width="2" />
        </g>
        <!-- HPF preservation bridge + HflX GTPase rescue pulse -->
        <rect x="996" y="226" width="28" height="16" rx="5" fill="#eff6ff" stroke="#1d4ed8" stroke-width="1.6" />
        <circle cx="1010" cy="234" r="16" fill="none" stroke="#0284c7" stroke-width="2" class="hflx-pulse" />
        <text x="1010" y="237" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="9" font-weight="700" fill="#1e3a8a">hpf</text>
        <text x="1010" y="164" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="11" font-weight="600" fill="#1e3a8a" fill-opacity="0.78">100S DORMANT DIMER</text>

        <!-- HflX Splitting Node & Transition Arrow -->
        <circle cx="890" cy="268" r="15" fill="none" stroke="#0284c7" stroke-width="1.6" class="wake-ring-a" />
        <circle cx="890" cy="268" r="8.5" fill="#e0f2fe" stroke="#0284c7" stroke-width="2.4" />
        <text x="890" y="294" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="10.5" font-weight="700" fill="#0369a1">hflX GTPase</text>

        <path d="M 1010,262 C 1010,305 1065,320 1125,342" fill="none" stroke="#1d4ed8" stroke-opacity="0.55" stroke-width="2.2" stroke-dasharray="6 5" class="meta-flux-fast" />

        <!-- Center-Right: Active Translating 70S Ribosome (50S + 30S + mRNA + Nascent Peptide) -->
        <g transform="translate(1155, 410)">
          <!-- Sliding mRNA template strand -->
          <line x1="-175" y1="28" x2="185" y2="28" stroke="#1d4ed8" stroke-opacity="0.55" stroke-width="3" stroke-dasharray="10 6" class="mrna-slide" />
          <text x="-172" y="18" font-family="JetBrains Mono, monospace" font-size="10" font-weight="700" fill="#1d4ed8" fill-opacity="0.72">5&apos; mRNA</text>
          <text x="148" y="18" font-family="JetBrains Mono, monospace" font-size="10" font-weight="700" fill="#1d4ed8" fill-opacity="0.72">3&apos;</text>

          <!-- Emerging Nascent Polypeptide Chain from 50S exit tunnel -->
          <g class="peptide-wave">
            <path d="M 0,-56 C -16,-78 18,-96 4,-118 C -10,-138 14,-154 2,-172" fill="none" stroke="#0284c7" stroke-width="2.4" stroke-opacity="0.75" />
            <circle cx="-4" cy="-76" r="5" fill="#38bdf8" stroke="#1e3a8a" stroke-width="1.5" />
            <circle cx="9" cy="-98" r="5" fill="#60a5fa" stroke="#1e3a8a" stroke-width="1.5" />
            <circle cx="3" cy="-120" r="5" fill="#38bdf8" stroke="#1e3a8a" stroke-width="1.5" />
            <circle cx="-4" cy="-142" r="5" fill="#60a5fa" stroke="#1e3a8a" stroke-width="1.5" />
            <circle cx="4" cy="-164" r="5" fill="#2563eb" stroke="#1e3a8a" stroke-width="1.5" />
          </g>

          <!-- 50S Large Subunit -->
          <g class="ribo-50s">
            <path d="M -68,14 C -74,-42 -36,-66 0,-66 C 38,-66 74,-40 68,14 C 52,24 -52,24 -68,14 Z" fill="url(#ribo50Grad)" stroke="#1e3a8a" stroke-width="2.6" />
            <text x="0" y="-14" text-anchor="middle" font-family="Chakra Petch, sans-serif" font-size="15" font-weight="700" fill="#1e3a8a" fill-opacity="0.82">50S</text>
          </g>

          <!-- 30S Small Subunit -->
          <g class="ribo-30s">
            <path d="M -54,32 C -58,64 -26,74 0,74 C 28,74 58,64 54,32 C 34,26 -34,26 -54,32 Z" fill="url(#ribo30Grad)" stroke="#0284c7" stroke-width="2.4" />
            <text x="0" y="56" text-anchor="middle" font-family="Chakra Petch, sans-serif" font-size="13" font-weight="700" fill="#0369a1" fill-opacity="0.85">30S</text>
          </g>

          <text x="0" y="98" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="11" font-weight="700" fill="#1e3a8a" fill-opacity="0.8">ACTIVE 70S TRANSLATION</text>
        </g>
      </g>

      <!-- ================================================================== -->
      <!-- ZONE 3: LIVE SEQUENCE ALIGNMENT & CONSERVED MOTIF SCANNER (BOTTOM) -->
      <!-- ================================================================== -->
      <g>
        <line x1="270" y1="606" x2="1395" y2="606" stroke="#94a3b8" stroke-opacity="0.45" stroke-width="1.2" />
        <line x1="270" y1="752" x2="1395" y2="752" stroke="#94a3b8" stroke-opacity="0.45" stroke-width="1.2" />

        <!-- Sweeping Motif / Primer Scanner Window -->
        <g class="motif-scanner">
          <rect x="420" y="612" width="185" height="134" rx="8" fill="url(#scanFill)" stroke="#1d4ed8" stroke-opacity="0.68" stroke-width="2" />
          <line x1="420" y1="606" x2="605" y2="606" stroke="#0284c7" stroke-width="3.2" />
          <text x="428" y="600" font-family="JetBrains Mono, monospace" font-size="10" font-weight="700" fill="#1e3a8a">CONSERVED MOTIF SCAN</text>
        </g>

        {seq_svg}
      </g>
    </svg>
    """
    return _minify_html(raw_svg)


CLEANROOM_STYLE = """
<style>
@import url('https://fonts.googleapis.com/css2?family=Chakra+Petch:wght@500;600;700&family=IBM+Plex+Sans:wght@400;500;600&family=JetBrains+Mono:wght@400;500;600&display=swap');

html, body, [class*="css"] {
    font-family: 'IBM Plex Sans', sans-serif;
    color: #0f172a;
}

h1, h2, h3, h4, h5, .opus-title, .metric-label, .metric-value,
.stTabs [data-baseweb="tab"], div.stButton > button, div.stDownloadButton > button {
    font-family: 'Chakra Petch', sans-serif !important;
}

code, pre {
    font-family: 'JetBrains Mono', monospace !important;
}

/* Sterile platinum cleanroom base with subtle lab coordinate micro-grid */
.stApp {
    background-color: #edf2f7;
    background-image:
        radial-gradient(circle at 82% 16%, rgba(59, 130, 246, 0.13) 0%, transparent 42%),
        radial-gradient(circle at 18% 85%, rgba(14, 165, 233, 0.09) 0%, transparent 44%),
        linear-gradient(to right, rgba(148, 163, 184, 0.11) 1px, transparent 1px),
        linear-gradient(to bottom, rgba(148, 163, 184, 0.11) 1px, transparent 1px);
    background-size: 100% 100%, 100% 100%, 36px 36px, 36px 36px;
    background-attachment: fixed;
}

[data-testid="stHeader"],
[data-testid="stAppViewContainer"],
[data-testid="stMain"] {
    background: transparent !important;
}

[data-testid="stMainBlockContainer"] {
    position: relative;
    z-index: 2;
}

section[data-testid="stSidebar"] {
    background: rgba(248, 250, 252, 0.85) !important;
    backdrop-filter: blur(18px);
    -webkit-backdrop-filter: blur(18px);
    border-right: 1px solid rgba(148, 163, 184, 0.35);
    z-index: 3;
}

/* ============================================================================
   UNIFIED METABOLIC + RIBOSOME + SEQUENCE STAGE (PURE GPU CSS — ZERO LAG)
   ============================================================================ */
.opus-unified-stage {
    position: fixed;
    inset: 0;
    z-index: 0;
    pointer-events: none;
    overflow: hidden;
    opacity: 0.60;
}

/* Zone 1: Metabolic Flux & Awakening Rings */
.meta-flux-fast {
    animation: fluxRunFast 3.0s linear infinite;
}
.meta-flux-slow {
    animation: fluxRunSlow 4.2s linear infinite;
}
@keyframes fluxRunFast {
    0%   { stroke-dashoffset: 208; }
    100% { stroke-dashoffset: 0; }
}
@keyframes fluxRunSlow {
    0%   { stroke-dashoffset: 226; }
    100% { stroke-dashoffset: 0; }
}
.wake-ring-a {
    transform-box: fill-box;
    transform-origin: center;
    animation: wakeExpand 3.2s ease-out infinite;
}
.wake-ring-b {
    transform-box: fill-box;
    transform-origin: center;
    animation: wakeExpand 3.2s ease-out 1.6s infinite;
}
@keyframes wakeExpand {
    0%   { transform: scale(0.55); opacity: 0.88; }
    100% { transform: scale(2.35); opacity: 0; }
}

/* Zone 2: 100S Dimer Splitting + Active 70S Ribosome Translation */
.dimer-left {
    animation: dimerSplitLeft 6s ease-in-out infinite;
}
.dimer-right {
    animation: dimerSplitRight 6s ease-in-out infinite;
}
@keyframes dimerSplitLeft {
    0%, 25%, 100% { transform: translateX(0px); }
    55%, 75%      { transform: translateX(-14px); }
}
@keyframes dimerSplitRight {
    0%, 25%, 100% { transform: translateX(0px); }
    55%, 75%      { transform: translateX(14px); }
}
.hflx-pulse {
    transform-box: fill-box;
    transform-origin: center;
    animation: hflxRing 3s ease-out infinite;
}
@keyframes hflxRing {
    0%   { transform: scale(0.5); opacity: 0.9; }
    100% { transform: scale(2.4); opacity: 0; }
}
.ribo-50s {
    animation: riboBreatheTop 3.6s ease-in-out infinite;
}
.ribo-30s {
    animation: riboBreatheBot 3.6s ease-in-out infinite;
}
@keyframes riboBreatheTop {
    0%, 100% { transform: translateY(0px); }
    50%      { transform: translateY(-4px); }
}
@keyframes riboBreatheBot {
    0%, 100% { transform: translateY(0px); }
    50%      { transform: translateY(4px); }
}
.mrna-slide {
    animation: mrnaFeed 2.4s linear infinite;
}
@keyframes mrnaFeed {
    0%   { stroke-dashoffset: 32; }
    100% { stroke-dashoffset: 0; }
}
.peptide-wave {
    animation: pepGrow 3.6s ease-in-out infinite;
}
@keyframes pepGrow {
    0%, 100% { transform: translateY(0px); opacity: 0.72; }
    50%      { transform: translateY(-10px); opacity: 1.0; }
}

/* Zone 3: Sequence Alignment Tracks & Conserved Motif Scanner */
.seq-drift-a {
    animation: seqDriftLeft 18s linear infinite;
}
.seq-drift-b {
    animation: seqDriftRight 18s linear infinite;
}
@keyframes seqDriftLeft {
    0%   { transform: translateX(0px); }
    100% { transform: translateX(-160px); }
}
@keyframes seqDriftRight {
    0%   { transform: translateX(-160px); }
    100% { transform: translateX(0px); }
}
.motif-scanner {
    animation: motifSweep 7.5s ease-in-out infinite alternate;
}
@keyframes motifSweep {
    0%   { transform: translateX(-70px); }
    100% { transform: translateX(520px); }
}

@media (prefers-reduced-motion: reduce) {
    .opus-unified-stage * { animation: none !important; }
}

/* Frosted Cleanroom Header */
.opus-header {
    background: rgba(255, 255, 255, 0.76);
    backdrop-filter: blur(16px);
    -webkit-backdrop-filter: blur(16px);
    border: 1px solid rgba(148, 163, 184, 0.38);
    border-radius: 14px;
    padding: 18px 24px;
    margin-bottom: 18px;
    display: flex;
    justify-content: space-between;
    align-items: center;
    box-shadow: 0 8px 28px rgba(15, 23, 42, 0.06);
}
.opus-title {
    font-size: 1.95rem;
    font-weight: 700;
    letter-spacing: 0.8px;
    color: #1e3a8a;
    margin: 0;
    line-height: 1.1;
}
.opus-sub {
    color: #475569;
    font-size: 0.88rem;
    margin-top: 4px;
    letter-spacing: 0.2px;
}
.opus-pill {
    background: rgba(241, 245, 249, 0.9);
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
    background: rgba(255, 255, 255, 0.72);
    backdrop-filter: blur(14px);
    -webkit-backdrop-filter: blur(14px);
    border: 1px solid rgba(148, 163, 184, 0.36);
    border-radius: 12px;
    padding: 14px 16px;
    min-height: 108px;
    box-shadow: 0 4px 18px rgba(15, 23, 42, 0.05);
    transition: border-color 0.2s ease, box-shadow 0.2s ease;
}
.metric-card:hover {
    border-color: rgba(29, 78, 216, 0.5);
    box-shadow: 0 6px 22px rgba(29, 78, 216, 0.10);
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
    font-size: 1.28rem;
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

/* Evidence-Aware Status Badges */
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

/* Electric Sapphire Primary Buttons */
div.stButton > button[kind="primary"] {
    background: linear-gradient(135deg, #1e3a8a, #2563eb) !important;
    color: #ffffff !important;
    border: 1px solid #1d4ed8 !important;
    border-radius: 8px !important;
    font-weight: 600 !important;
    letter-spacing: 0.7px !important;
    text-transform: uppercase !important;
    box-shadow: 0 4px 14px rgba(37, 99, 235, 0.25);
}
div.stButton > button[kind="primary"]:hover {
    filter: brightness(1.08);
}

/* Secondary & Export Buttons */
div.stButton > button:not([kind="primary"]), div.stDownloadButton > button {
    background: rgba(255, 255, 255, 0.85) !important;
    color: #0f172a !important;
    border: 1px solid rgba(148, 163, 184, 0.5) !important;
    border-radius: 8px !important;
    font-weight: 600 !important;
    letter-spacing: 0.4px !important;
}
div.stButton > button:not([kind="primary"]):hover, div.stDownloadButton > button:hover {
    border-color: #2563eb !important;
    color: #1d4ed8 !important;
}

/* Numbered Cleanroom Navigation Tabs */
.stTabs [data-baseweb="tab-list"] {
    gap: 8px;
    background: rgba(255, 255, 255, 0.72);
    backdrop-filter: blur(14px);
    padding: 6px 8px;
    border-radius: 10px;
    border: 1px solid rgba(148, 163, 184, 0.35);
}
.stTabs [data-baseweb="tab"] {
    border-radius: 6px;
    color: #475569;
    font-weight: 600;
    letter-spacing: 0.5px;
    text-transform: uppercase;
    font-size: 0.84rem;
    padding: 8px 14px;
}
.stTabs [aria-selected="true"] {
    background: rgba(219, 234, 254, 0.75) !important;
    color: #1d4ed8 !important;
    border-bottom: 2px solid #1d4ed8 !important;
}

div[data-testid="stDataFrame"], div[data-testid="stExpander"] {
    background: rgba(255, 255, 255, 0.76);
    backdrop-filter: blur(12px);
    border-radius: 10px;
}
</style>
"""

st.markdown(
    CLEANROOM_STYLE + f'<div class="opus-unified-stage" aria-hidden="true">{_build_unified_scene_svg()}</div>',
    unsafe_allow_html=True,
)


# ------------------------------------------------------------------------------
# CACHED API WRAPPERS (1-HOUR TTL)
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
    "ncbi_email": "osamakhan.lab@gmail.com",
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
            <div class="opus-sub">Organism Profiling &amp; Unified Sequence System &nbsp;|&nbsp; Verified Provenance Workbench</div>
        </div>
        <div style="display:flex; gap:8px; align-items:center; flex-wrap:wrap;">
            <span class="opus-pill">NCBI v2 &bull; BacDive v2 &bull; KEGG &bull; Primer3</span>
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
    st.markdown("### ANALYSIS CONFIGURATION")
    st.session_state["ncbi_email"] = st.text_input(
        "NCBI API Email (Required by NCBI)",
        value=st.session_state["ncbi_email"],
        help="Required by NCBI Entrez usage policy. Never stored externally.",
    )

    st.markdown("**QUICK PRESETS**")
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
    st.markdown("### EXPORT WORKFLOW")
    dossier_md = build_gemini_dossier()

    st.download_button(
        "DOWNLOAD DOSSIER (.MD)",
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
        "DOWNLOAD TABLE (.CSV)",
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
        "EXPORT SEQUENCES (.FASTA)",
        data=("\n".join(fasta_parts) if fasta_parts else ">OPUS_Empty\n").encode("utf-8"),
        file_name=f"OPUS_Sequences_{datetime.date.today()}.fasta",
        mime="text/plain",
        use_container_width=True,
    )

    with st.expander("1-CLICK COPY DOSSIER (.MD)", expanded=False):
        st.code(dossier_md, language="markdown")


# ------------------------------------------------------------------------------
# MAIN 5-TAB WORKBENCH
# ------------------------------------------------------------------------------
tab1, tab2, tab3, tab4, tab5 = st.tabs([
    "01  ORGANISM ATLAS",
    "02  MATRIX DIFF",
    "03  PHAGE SCREEN",
    "04  VECTOR SANDBOX",
    "05  PRIMER3",
])


# ==============================================================================
# TAB 1: ORGANISM ATLAS (SEPARATED GENOMIC VS PHENOTYPIC PROVENANCE)
# ==============================================================================
with tab1:
    c_in, c_btn = st.columns([4, 1.5])
    org_input = c_in.text_input(
        "Target Organism",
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

        if bd and bd["found"]:
            is_match, match_note = be.check_strain_match(ncbi["genome_strain"], bd["strain_designation"])
            if is_match:
                st.info(f"PROVENANCE CHECK: {match_note}")
            else:
                st.warning(f"PROVENANCE WARNING: {match_note}")

        st.markdown("##### NCBI REFERENCE GENOME RECORD")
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

    st.divider()
    st.markdown("#### WAKE-AND-LYSE KEGG ORTHOLOG (KO) CONSERVATION SCAN (P. AERUGINOSA)")
    cw1, cw2 = st.columns([3, 1.5])
    cw1.caption(
        "Scans KEGG complete *P. aeruginosa* genomes for KO gene presence across candidate wake-up pathways and ribosome factors (`hpf` = dormancy preservation; `hflX` = ribosome rescue/reactivation). "
        "Note: KO gene presence in KEGG reference genomes does not prove phenotypic substrate utilization in local clinical MDR isolates."
    )
    if cw2.button("RUN LIVE KEGG KO SCAN", type="primary", use_container_width=True):
        with st.spinner("Querying KEGG REST for complete P. aeruginosa genomes & KOs..."):
            tot, wdf = cached_wake_conservation()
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
                title=f"KEGG KO Presence ({st.session_state['wake_total_strains']} Complete Genomes)",
                color_discrete_sequence=["#1e3a8a", "#1d4ed8", "#2563eb", "#0284c7", "#0369a1"],
            )
            fig_cons.update_layout(
                paper_bgcolor="rgba(255,255,255,0.78)",
                plot_bgcolor="rgba(248,250,252,0.85)",
                font=dict(family="IBM Plex Sans, sans-serif", color="#0f172a"),
                height=380,
                margin=dict(l=12, r=12, t=42, b=12),
                xaxis=dict(range=[0, 114], gridcolor="rgba(148,163,184,0.3)"),
            )
            st.plotly_chart(fig_cons, use_container_width=True)


# ==============================================================================
# TAB 2: MATRIX DIFF & ALIGNMENT (COVERAGE, GAPS & TRUNCATION GUARD)
# ==============================================================================
with tab2:
    st.markdown("#### MULTI-SEQUENCE PAIRWISE ALIGNMENT & TELEMETRY")
    st.caption(
        "Reports percentage identity alongside alignment mode, full vs. compared length, truncation status, aligned columns, gaps, and full-length query/subject coverage. "
        "For whole-genome bacterial or phage taxonomy, use dedicated ANI (FastANI) or VIRIDIC tools."
    )

    opt1, opt2, opt3 = st.columns([1.4, 1, 1])
    mode_align = opt1.radio("Input Mode", ["Fetch NCBI Accessions", "Paste Custom FASTA"], horizontal=True)
    aln_mode = opt2.selectbox("Alignment Mode", ["global", "local"])
    max_bp = opt3.number_input("Browser Length Cap (bp/aa)", min_value=500, max_value=12000, value=4000, step=1000)

    records_to_align = []
    if mode_align == "Fetch NCBI Accessions":
        acc_str = st.text_input(
            "Enter 2-5 comma-separated GenBank accessions",
            value="QB273229, QB273228, QB369010",
            help="Sequences longer than the Length Cap are explicitly flagged as TRUNCATED (prefix-only).",
        )
        if st.button("FETCH & ALIGN ACCESSIONS", type="primary"):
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
            st.info("DUPLICATE CHECK: At least one pair showed 100.0% identity — verify whether the GenBank entries are duplicate submissions or identical isolates.")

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
            st.plotly_chart(fig_hm, use_container_width=True)

        with am2:
            st.markdown("**ALIGNMENT TELEMETRY (COVERAGE, GAPS & COMPLETENESS)**")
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
                with st.expander(f"{row['Seq_A']} vs {row['Seq_B']} | {row['Identity_%']}% ID | Full Cov: {row['Query_Cov_Full_%']}% / {row['Subject_Cov_Full_%']}%"):
                    st.code(row["Preview"], language="text")


# ==============================================================================
# TAB 3: EVIDENCE-AWARE PHAGE SAFETY & MODULE SCREEN
# ==============================================================================
with tab3:
    st.markdown("#### BACTERIOPHAGE PRELIMINARY GENBANK SCREEN (EVIDENCE-AWARE)")
    st.caption(
        "Screens GenBank CDS product text for candidate lysogeny, toxin/virulence, AMR, lysis, and tail-fiber annotations. "
        "Important: Absence of keyword hits does NOT prove an obligately lytic or safe phage — always confirm with Pharokka, CheckV, CARD, and VFDB."
    )
    col_ph1, col_ph2 = st.columns([1, 1.45])

    with col_ph1:
        st.markdown("**1. DISCOVER COMPLETE PHAGES IN GENBANK**")
        host_kw = st.text_input("Target Host Genus", value="Pseudomonas")
        if st.button("SEARCH GENBANK PHAGES", use_container_width=True):
            with st.spinner(f"Mining complete {host_kw} phages from NCBI GenBank..."):
                st.session_state["phage_search_df"] = cached_phage_search(host_kw, st.session_state["ncbi_email"])
        if not st.session_state["phage_search_df"].empty:
            st.dataframe(st.session_state["phage_search_df"], use_container_width=True, hide_index=True, height=300)

    with col_ph2:
        st.markdown("**2. RUN PRELIMINARY GENBANK CDS SCREEN**")
        acc_in = st.text_input("GenBank Phage Accession", value="PX753235")
        if st.button("RUN SAFETY & MODULE SCREEN", type="primary", use_container_width=True):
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
                st.plotly_chart(fig_gen, use_container_width=True)

            with st.expander("VIEW ALL ANNOTATED FEATURES & CANDIDATE FUNCTIONAL ASSETS"):
                st.write(f"**Lysis-Associated ({len(ps['useful']['lysis_endolysin'])}):** {', '.join(ps['useful']['lysis_endolysin'][:8]) or 'None annotated'}")
                st.write(f"**Tail Fibers / RBPs ({len(ps['useful']['tail_fiber_rbp'])}):** {', '.join(ps['useful']['tail_fiber_rbp'][:8]) or 'None annotated'}")
                st.write(f"**Depolymerases ({len(ps['useful']['depolymerase'])}):** {', '.join(ps['useful']['depolymerase'][:8]) or 'None annotated'}")
                st.dataframe(annotated, use_container_width=True, hide_index=True)


# ==============================================================================
# TAB 4: CANCER-PHAGE SANDBOX (LENGTH RECONCILIATION & STERIC GUARD)
# ==============================================================================
with tab4:
    st.markdown("#### CANCER-PHAGE PEPTIDE & M13 CHIMERIC VECTOR SANDBOX (IN SILICO EXPLORATORY)")
    st.caption(
        "Computes theoretical biophysical properties on the mature cleaved coat protein while exporting full cloning DNA (optional periplasmic signal leader + stop codon). "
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

    if st.button("SYNTHESIZE IN SILICO CHIMERIC CONSTRUCT", type="primary"):
        st.session_state["fusion_result"] = be.engineer_cancer_phage_fusion(
            scaffold_choice, custom_pep, be.LINKERS[linker_choice], include_signal=inc_sig, peptide_provenance=prov_text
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
# TAB 5: PRIMER3 PCR DESIGNER
# ==============================================================================
with tab5:
    st.markdown("#### PRIMER3 GC-OPTIMIZED PCR DESIGNER")
    st.caption(
        "Fetches any KEGG bacterial locus (e.g., `pae:PA4463` hpf, `pae:PA4943` hflX, `pae:PA1183` dctA, `pae:PA5302` dadX, `pae:PA5304` dadA) "
        "or uses custom/engineered DNA. Mandatory check: verify genome-wide specificity on NCBI Primer-BLAST before ordering."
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

    opt_tm = pcol2.number_input("Optimal Tm (C)", min_value=52.0, max_value=68.0, value=62.0, step=0.5)
    max_amp = pcol3.number_input("Max Amplicon (bp)", min_value=150, max_value=1200, value=380, step=20)

    if st.button("DESIGN PCR PRIMERS", type="primary"):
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
    f'<div style="text-align:center; color:#475569; font-family:\'Chakra Petch\',sans-serif; font-size:0.76rem; letter-spacing:0.6px; margin-top:26px; text-transform:uppercase;">'
    f'OPUS {be.OPUS_VERSION} &bull; Verified Provenance Edition &bull; NCBI Datasets v2 &bull; Entrez GenBank &bull; BacDive v2 &bull; KEGG REST &bull; Primer3'
    f'</div>',
    unsafe_allow_html=True,
)
