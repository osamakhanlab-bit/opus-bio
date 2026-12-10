import datetime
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
# INLINE SVG BUILDERS FOR CONSECUTIVE 4-SCENE MOLECULAR BACKGROUND
# ------------------------------------------------------------------------------
def _svg_dna_helix() -> str:
    rungs = [
        (0, 52.0, 188.0, True),
        (24, 61.5, 178.5, False),
        (48, 86.0, 154.0, True),
        (72, 120.0, 120.0, False),
        (96, 154.0, 86.0, True),
        (120, 178.5, 61.5, True),
        (144, 188.0, 52.0, False),
        (168, 178.5, 61.5, True),
        (192, 154.0, 86.0, False),
        (216, 120.0, 120.0, True),
        (240, 86.0, 154.0, True),
        (264, 61.5, 178.5, False),
    ]
    unit = []
    for idx, (y, x1, x2, is_gc) in enumerate(rungs):
        xm = (x1 + x2) / 2.0
        cls = "hb-pulse-a" if idx % 2 == 0 else "hb-pulse-b"
        if abs(x2 - x1) > 14:
            unit.append(
                f'<line x1="{x1}" y1="{y}" x2="{xm - 6}" y2="{y}" stroke="#2563eb" stroke-opacity="0.55" stroke-width="2.6" stroke-linecap="round" />'
                f'<line x1="{xm + 6}" y1="{y}" x2="{x2}" y2="{y}" stroke="#0284c7" stroke-opacity="0.55" stroke-width="2.6" stroke-linecap="round" />'
                f'<line x1="{xm - 7}" y1="{y - 2.2}" x2="{xm + 7}" y2="{y - 2.2}" stroke="#0ea5e9" stroke-width="1.6" stroke-dasharray="3 2" class="{cls}" />'
                f'<line x1="{xm - 7}" y1="{y + 2.2}" x2="{xm + 7}" y2="{y + 2.2}" stroke="#0ea5e9" stroke-width="1.6" stroke-dasharray="3 2" class="{cls}" />'
            )
            if is_gc:
                unit.append(
                    f'<line x1="{xm - 7}" y1="{y}" x2="{xm + 7}" y2="{y}" stroke="#1d4ed8" stroke-width="1.6" stroke-dasharray="3 2" class="{cls}" />'
                )
        unit.append(
            f'<circle cx="{x1}" cy="{y}" r="4.5" fill="#1e3a8a" fill-opacity="0.82" />'
            f'<circle cx="{x2}" cy="{y}" r="4.5" fill="#0284c7" fill-opacity="0.82" />'
        )

    unit.append(
        '<path d="M 188,0 C 188,54 52,90 52,144 C 52,198 188,234 188,288" fill="none" stroke="#93c5fd" stroke-opacity="0.52" stroke-width="10" stroke-linecap="round" />'
        '<path d="M 52,0 C 52,54 188,90 188,144 C 188,198 52,234 52,288" fill="none" stroke="url(#dnaGrad)" stroke-width="12.5" stroke-linecap="round" />'
        '<path d="M 52,0 C 52,54 188,90 188,144 C 188,198 52,234 52,288" fill="none" stroke="#ffffff" stroke-opacity="0.6" stroke-width="2.4" stroke-linecap="round" />'
    )
    unit_str = "".join(unit)
    repeats = "".join(f'<g transform="translate(0, {k * 288})">{unit_str}</g>' for k in range(7))
    return f"""
    <svg viewBox="0 0 240 2016" xmlns="http://www.w3.org/2000/svg" preserveAspectRatio="xMidYMin slice">
      <defs>
        <linearGradient id="dnaGrad" x1="0%" y1="0%" x2="100%" y2="0%">
          <stop offset="0%" stop-color="#1e3a8a" stop-opacity="0.82" />
          <stop offset="50%" stop-color="#38bdf8" stop-opacity="0.72" />
          <stop offset="100%" stop-color="#1d4ed8" stop-opacity="0.85" />
        </linearGradient>
      </defs>
      {repeats}
    </svg>
    """


def _svg_phage_docking() -> str:
    return """
    <svg viewBox="0 0 1440 820" xmlns="http://www.w3.org/2000/svg" preserveAspectRatio="xMidYMid slice">
      <!-- Bacterial Outer Membrane -->
      <path d="M 140,740 Q 760,575 1380,740" fill="none" stroke="#1d4ed8" stroke-opacity="0.45" stroke-width="5" />
      <path d="M 140,756 Q 760,591 1380,756" fill="none" stroke="#0284c7" stroke-opacity="0.35" stroke-width="2.5" stroke-dasharray="8 7" />

      <!-- Host Surface Receptors -->
      <g stroke="#1e40af" stroke-opacity="0.55" stroke-width="2.4" fill="none">
        <path d="M 460,682 L 460,664 M 460,664 L 451,655 M 460,664 L 469,655" />
        <path d="M 760,656 L 760,636 M 760,636 L 750,626 M 760,636 L 770,626" />
        <path d="M 1060,682 L 1060,664 M 1060,664 L 1051,655 M 1060,664 L 1069,655" />
      </g>

      <!-- Phage 1 (Left) -->
      <g class="phage-virion-a">
        <polygon points="460,460 492,478 492,516 460,534 428,516 428,478" fill="#dbeafe" fill-opacity="0.7" stroke="#1d4ed8" stroke-width="2.5" />
        <line x1="460" y1="460" x2="460" y2="534" stroke="#3b82f6" stroke-opacity="0.4" stroke-width="1.2" />
        <line x1="428" y1="478" x2="492" y2="516" stroke="#3b82f6" stroke-opacity="0.4" stroke-width="1.2" />
        <line x1="492" y1="478" x2="428" y2="516" stroke="#3b82f6" stroke-opacity="0.4" stroke-width="1.2" />
        <line x1="460" y1="534" x2="460" y2="612" stroke="#1e3a8a" stroke-width="7" />
        <g stroke="#2563eb" stroke-width="2" fill="none">
          <polyline points="460,612 432,630 416,660" />
          <polyline points="460,612 442,632 434,660" />
          <polyline points="460,612 478,632 486,660" />
          <polyline points="460,612 488,630 504,660" />
        </g>
      </g>
      <path d="M 460,682 Q 470,715 452,745 Q 468,775 458,805" fill="none" stroke="#0284c7" stroke-width="3" stroke-dasharray="140" class="phage-dna-stream" />
      <circle cx="460" cy="690" r="16" fill="none" stroke="#2563eb" stroke-width="2" class="lytic-ripple-a" />

      <!-- Phage 2 (Center Hero) -->
      <g class="phage-virion-b">
        <polygon points="760,410 798,432 798,476 760,498 722,476 722,432" fill="#dbeafe" fill-opacity="0.75" stroke="#1e3a8a" stroke-width="2.8" />
        <line x1="760" y1="410" x2="760" y2="498" stroke="#3b82f6" stroke-opacity="0.45" stroke-width="1.3" />
        <line x1="722" y1="432" x2="798" y2="476" stroke="#3b82f6" stroke-opacity="0.45" stroke-width="1.3" />
        <line x1="798" y1="432" x2="722" y2="476" stroke="#3b82f6" stroke-opacity="0.45" stroke-width="1.3" />
        <line x1="760" y1="498" x2="760" y2="586" stroke="#1e3a8a" stroke-width="8.5" />
        <g stroke="#1d4ed8" stroke-width="2.2" fill="none">
          <polyline points="760,586 726,606 708,636" />
          <polyline points="760,586 740,608 730,636" />
          <polyline points="760,586 780,608 790,636" />
          <polyline points="760,586 794,606 812,636" />
        </g>
      </g>
      <path d="M 760,656 Q 774,692 750,726 Q 770,760 756,798" fill="none" stroke="#0284c7" stroke-width="3.4" stroke-dasharray="160" class="phage-dna-stream" />
      <circle cx="760" cy="665" r="18" fill="none" stroke="#1d4ed8" stroke-width="2.4" class="lytic-ripple-b" />

      <!-- Phage 3 (Right) -->
      <g class="phage-virion-a">
        <polygon points="1060,460 1092,478 1092,516 1060,534 1028,516 1028,478" fill="#dbeafe" fill-opacity="0.7" stroke="#1d4ed8" stroke-width="2.5" />
        <line x1="1060" y1="534" x2="1060" y2="612" stroke="#1e3a8a" stroke-width="7" />
        <g stroke="#2563eb" stroke-width="2" fill="none">
          <polyline points="1060,612 1032,630 1016,660" />
          <polyline points="1060,612 1042,632 1034,660" />
          <polyline points="1060,612 1078,632 1086,660" />
          <polyline points="1060,612 1088,630 1104,660" />
        </g>
      </g>
      <path d="M 1060,682 Q 1070,715 1052,745 Q 1068,775 1058,805" fill="none" stroke="#0284c7" stroke-width="3" stroke-dasharray="140" class="phage-dna-stream" />
      <circle cx="1060" cy="690" r="16" fill="none" stroke="#2563eb" stroke-width="2" class="lytic-ripple-a" />
    </svg>
    """


def _svg_metabolic_network() -> str:
    return """
    <svg viewBox="0 0 1440 820" xmlns="http://www.w3.org/2000/svg" preserveAspectRatio="xMidYMid slice">
      <!-- Pathway Edges -->
      <g stroke="#3b82f6" stroke-opacity="0.36" stroke-width="2" fill="none">
        <line x1="340" y1="210" x2="540" y2="175" />
        <line x1="540" y1="175" x2="820" y2="290" />
        <line x1="320" y1="390" x2="550" y2="355" />
        <line x1="550" y1="355" x2="820" y2="290" />
        <line x1="360" y1="575" x2="585" y2="530" />
        <line x1="585" y1="530" x2="550" y2="355" />
        <line x1="585" y1="530" x2="820" y2="290" />
        <line x1="820" y1="290" x2="1030" y2="430" />
        <line x1="860" y1="600" x2="1030" y2="430" />
        <line x1="1030" y1="430" x2="1220" y2="270" />
        <line x1="820" y1="290" x2="1220" y2="270" />
      </g>

      <!-- Animated Metabolic Flux Pulses -->
      <g stroke="#0284c7" stroke-opacity="0.82" stroke-width="3.2" stroke-linecap="round" stroke-dasharray="18 190" fill="none" class="metabolic-flux">
        <line x1="340" y1="210" x2="540" y2="175" />
        <line x1="540" y1="175" x2="820" y2="290" />
        <line x1="320" y1="390" x2="550" y2="355" />
        <line x1="550" y1="355" x2="820" y2="290" />
        <line x1="360" y1="575" x2="585" y2="530" />
        <line x1="585" y1="530" x2="820" y2="290" />
        <line x1="820" y1="290" x2="1030" y2="430" />
        <line x1="1030" y1="430" x2="1220" y2="270" />
      </g>

      <!-- Pathway Nodes & Awakening Rings -->
      <g font-family="JetBrains Mono, monospace" font-size="12" font-weight="600" fill="#1e3a8a" fill-opacity="0.72">
        <circle cx="340" cy="210" r="18" fill="none" stroke="#2563eb" stroke-width="1.5" class="node-ring-a" />
        <circle cx="340" cy="210" r="8" fill="#ffffff" stroke="#1d4ed8" stroke-width="2.5" />
        <text x="354" y="214">FUMARATE</text>

        <circle cx="540" cy="175" r="7.5" fill="#ffffff" stroke="#0284c7" stroke-width="2.5" />
        <text x="554" y="179">dctA</text>

        <circle cx="320" cy="390" r="18" fill="none" stroke="#2563eb" stroke-width="1.5" class="node-ring-b" />
        <circle cx="320" cy="390" r="8" fill="#ffffff" stroke="#1d4ed8" stroke-width="2.5" />
        <text x="334" y="394">PYRUVATE</text>

        <circle cx="550" cy="355" r="7.5" fill="#ffffff" stroke="#0284c7" stroke-width="2.5" />
        <text x="564" y="359">aceE</text>

        <circle cx="360" cy="575" r="18" fill="none" stroke="#2563eb" stroke-width="1.5" class="node-ring-a" />
        <circle cx="360" cy="575" r="8" fill="#ffffff" stroke="#1d4ed8" stroke-width="2.5" />
        <text x="374" y="579">L-ALANINE</text>

        <circle cx="585" cy="530" r="7.5" fill="#ffffff" stroke="#0284c7" stroke-width="2.5" />
        <text x="599" y="534">dadX / dadA</text>

        <circle cx="820" cy="290" r="22" fill="none" stroke="#1d4ed8" stroke-width="1.8" class="node-ring-b" />
        <circle cx="820" cy="290" r="10" fill="#dbeafe" stroke="#1e3a8a" stroke-width="2.8" />
        <text x="836" y="294">TCA FLUX</text>

        <circle cx="860" cy="600" r="8" fill="#ffffff" stroke="#64748b" stroke-width="2.5" />
        <text x="874" y="604">hpf (100S)</text>

        <circle cx="1030" cy="430" r="22" fill="none" stroke="#0284c7" stroke-width="1.8" class="node-ring-a" />
        <circle cx="1030" cy="430" r="9.5" fill="#dbeafe" stroke="#1d4ed8" stroke-width="2.8" />
        <text x="1046" y="434">hflX RESCUE</text>

        <circle cx="1220" cy="270" r="24" fill="none" stroke="#1d4ed8" stroke-width="2" class="node-ring-b" />
        <circle cx="1220" cy="270" r="10.5" fill="#bfdbfe" stroke="#1e3a8a" stroke-width="3" />
        <text x="1236" y="274">70S ACTIVE</text>
      </g>
    </svg>
    """


def _svg_sequence_alignment() -> str:
    tracks = [
        "ATGCGCTACCCGATTCCCGAGCTGACCGTACGTTGGCAATCGATGCTAGCCGATTCGGAACCTGATCGTACGATGCGCTACCCGATTCCCGAGCTGACCGTACGTTGGCAATCGATGCTAGCCGATTCGGAACCTGATCGTACG",
        "ATGCGCTACCCGATTCCGGAGCTGACCGTACGTTGGCAATCAATGCTAGCCGATTCGGAACCTGATCGTACGATGCGCTACCCGATTCCGGAGCTGACCGTACGTTGGCAATCAATGCTAGCCGATTCGGAACCTGATCGTACG",
        "ATGCGCTACCCGAATCCCGAGCTGACCGTACGTTGGCGATCGATGCTAGCCGATTCGGAACCTGATCGTACGATGCGCTACCCGAATCCCGAGCTGACCGTACGTTGGCGATCGATGCTAGCCGATTCGGAACCTGATCGTACG",
        "ATGCGCTACCCGATTCCCGAGCTGACCGTACGATGGCAATCGATGCTAGCCGGTTCGGAACCTGATCGTACGATGCGCTACCCGATTCCCGAGCTGACCGTACGATGGCAATCGATGCTAGCCGGTTCGGAACCTGATCGTACG",
        "ATGCGCTACCCGATTCCCGAGCTGACCGTACGTTGGCAATCGATGCTAGCCGATTCGGAACCTGATCATACGATGCGCTACCCGATTCCCGAGCTGACCGTACGTTGGCAATCGATGCTAGCCGATTCGGAACCTGATCATACG",
    ]
    rows_svg = []
    for idx, seq in enumerate(tracks):
        y = 265 + idx * 42
        rows_svg.append(
            f'<text x="220" y="{y}" font-family="JetBrains Mono, monospace" font-size="15" font-weight="600" '
            f'letter-spacing="4" fill="#1d4ed8" fill-opacity="{0.52 if idx == 0 else 0.36}" class="seq-scroll-{idx % 2}">{seq}</text>'
        )

    return f"""
    <svg viewBox="0 0 1440 820" xmlns="http://www.w3.org/2000/svg" preserveAspectRatio="xMidYMid slice">
      <!-- Conserved Window Scanner Frame -->
      <g class="primer-scanner">
        <rect x="440" y="232" width="190" height="225" rx="8" fill="#dbeafe" fill-opacity="0.45" stroke="#1d4ed8" stroke-opacity="0.65" stroke-width="2" />
        <line x1="440" y1="224" x2="630" y2="224" stroke="#0284c7" stroke-width="3" />
        <text x="450" y="216" font-family="JetBrains Mono, monospace" font-size="11" font-weight="700" fill="#1e3a8a">CONSERVED MOTIF WINDOW</text>
      </g>

      {''.join(rows_svg)}

      <!-- Phylogenetic / Similarity Cladogram Lines -->
      <g stroke="#2563eb" stroke-opacity="0.38" stroke-width="2" fill="none">
        <polyline points="340,515 480,515 480,565 720,565" />
        <polyline points="480,515 480,485 660,485" />
        <polyline points="720,565 720,610 960,610" />
        <circle cx="480" cy="515" r="4.5" fill="#1d4ed8" />
        <circle cx="720" cy="565" r="4.5" fill="#0284c7" />
        <circle cx="960" cy="610" r="4.5" fill="#1e3a8a" />
      </g>
    </svg>
    """


CLEANROOM_CSS = f"""
<style>
@import url('https://fonts.googleapis.com/css2?family=Chakra+Petch:wght@500;600;700&family=IBM+Plex+Sans:wght@400;500;600&family=JetBrains+Mono:wght@400;500;600&display=swap');

html, body, [class*="css"] {{
    font-family: 'IBM Plex Sans', sans-serif;
    color: #0f172a;
}}

h1, h2, h3, h4, h5, .opus-title, .metric-label, .metric-value,
.stTabs [data-baseweb="tab"], div.stButton > button, div.stDownloadButton > button {{
    font-family: 'Chakra Petch', sans-serif !important;
}}

code, pre {{
    font-family: 'JetBrains Mono', monospace !important;
}}

/* Sterile platinum cleanroom base with subtle lab coordinate micro-grid */
.stApp {{
    background-color: #edf2f7;
    background-image:
        radial-gradient(circle at 82% 16%, rgba(59, 130, 246, 0.13) 0%, transparent 42%),
        radial-gradient(circle at 18% 85%, rgba(14, 165, 233, 0.09) 0%, transparent 44%),
        linear-gradient(to right, rgba(148, 163, 184, 0.11) 1px, transparent 1px),
        linear-gradient(to bottom, rgba(148, 163, 184, 0.11) 1px, transparent 1px);
    background-size: 100% 100%, 100% 100%, 36px 36px, 36px 36px;
    background-attachment: fixed;
}}

[data-testid="stHeader"],
[data-testid="stAppViewContainer"],
[data-testid="stMain"] {{
    background: transparent !important;
}}

[data-testid="stMainBlockContainer"] {{
    position: relative;
    z-index: 2;
}}

section[data-testid="stSidebar"] {{
    background: rgba(248, 250, 252, 0.85) !important;
    backdrop-filter: blur(18px);
    -webkit-backdrop-filter: blur(18px);
    border-right: 1px solid rgba(148, 163, 184, 0.35);
    z-index: 3;
}}

/* ============================================================================
   CONTINUOUS 40-SECOND CONSECUTIVE MOLECULAR STAGE (GPU COMPOSITED)
   ============================================================================ */
.opus-consecutive-stage {{
    position: fixed;
    inset: 0;
    z-index: 0;
    pointer-events: none;
    overflow: hidden;
}}

.seq-layer {{
    position: absolute;
    inset: 0;
    opacity: 0;
    will-change: opacity, transform;
}}

/* 4 consecutive 10s slots inside a 40s loop (25% each with smooth 3% crossfades) */
.scene-1-dna       {{ animation: slotOne   40s ease-in-out infinite; }}
.scene-2-phage     {{ animation: slotTwo   40s ease-in-out infinite; }}
.scene-3-metabolic {{ animation: slotThree 40s ease-in-out infinite; }}
.scene-4-alignment {{ animation: slotFour  40s ease-in-out infinite; }}

@keyframes slotOne {{
    0%   {{ opacity: 0.58; }}
    22%  {{ opacity: 0.58; }}
    25%  {{ opacity: 0; }}
    97%  {{ opacity: 0; }}
    100% {{ opacity: 0.58; }}
}}
@keyframes slotTwo {{
    0%, 22%  {{ opacity: 0; }}
    25%, 47% {{ opacity: 0.56; }}
    50%, 100% {{ opacity: 0; }}
}}
@keyframes slotThree {{
    0%, 47%  {{ opacity: 0; }}
    50%, 72% {{ opacity: 0.58; }}
    75%, 100% {{ opacity: 0; }}
}}
@keyframes slotFour {{
    0%, 72%  {{ opacity: 0; }}
    75%, 97% {{ opacity: 0.56; }}
    100%     {{ opacity: 0; }}
}}

/* Scene 1 Internal Motion: Helical Rotation Glide + H-Bond Pulse */
.dna-helix-wrap {{
    position: absolute;
    top: -32vh;
    right: 7vw;
    width: 400px;
    height: 2016px;
    transform: rotate(27deg);
    transform-origin: center center;
}}
.dna-helix-mover {{
    width: 100%;
    height: 100%;
    animation: dnaHelixGlide 14s linear infinite;
}}
@keyframes dnaHelixGlide {{
    0%   {{ transform: translateY(0px); }}
    100% {{ transform: translateY(-288px); }}
}}
.hb-pulse-a {{ animation: hbPulse 2.4s ease-in-out infinite; }}
.hb-pulse-b {{ animation: hbPulse 2.4s ease-in-out 1.2s infinite; }}
@keyframes hbPulse {{
    0%, 100% {{ opacity: 0.25; }}
    50%      {{ opacity: 1.0; }}
}}

/* Scene 2 Internal Motion: Phage Docking, DNA Injection & Lytic Ripples */
.phage-virion-a {{ animation: phageDockA 5s ease-in-out infinite; }}
.phage-virion-b {{ animation: phageDockB 5s ease-in-out 1.2s infinite; }}
@keyframes phageDockA {{
    0%, 100% {{ transform: translateY(-34px); }}
    35%, 75% {{ transform: translateY(0px); }}
}}
@keyframes phageDockB {{
    0%, 100% {{ transform: translateY(-42px); }}
    35%, 75% {{ transform: translateY(0px); }}
}}
.phage-dna-stream {{
    animation: dnaInject 2.5s linear infinite;
}}
@keyframes dnaInject {{
    0%   {{ stroke-dashoffset: 160; opacity: 0.2; }}
    50%  {{ opacity: 0.95; }}
    100% {{ stroke-dashoffset: 0; opacity: 0.3; }}
}}
.lytic-ripple-a {{
    transform-box: fill-box;
    transform-origin: center;
    animation: rippleExpand 5s ease-out infinite;
}}
.lytic-ripple-b {{
    transform-box: fill-box;
    transform-origin: center;
    animation: rippleExpand 5s ease-out 1.2s infinite;
}}
@keyframes rippleExpand {{
    0%, 55%  {{ transform: scale(0.4); opacity: 0; }}
    70%      {{ opacity: 0.75; }}
    100%     {{ transform: scale(4.2); opacity: 0; }}
}}

/* Scene 3 Internal Motion: Metabolic Flux & Awakening Pulses */
.metabolic-flux {{
    animation: fluxFlow 3.2s linear infinite;
}}
@keyframes fluxFlow {{
    0%   {{ stroke-dashoffset: 208; }}
    100% {{ stroke-dashoffset: 0; }}
}}
.node-ring-a {{
    transform-box: fill-box;
    transform-origin: center;
    animation: ringWake 3s ease-out infinite;
}}
.node-ring-b {{
    transform-box: fill-box;
    transform-origin: center;
    animation: ringWake 3s ease-out 1.5s infinite;
}}
@keyframes ringWake {{
    0%   {{ transform: scale(0.6); opacity: 0.85; }}
    100% {{ transform: scale(2.2); opacity: 0; }}
}}

/* Scene 4 Internal Motion: Sequence Scroll & Motif Scanner */
.seq-scroll-0 {{ animation: seqDriftA 12s linear infinite; }}
.seq-scroll-1 {{ animation: seqDriftB 12s linear infinite; }}
@keyframes seqDriftA {{
    0%   {{ transform: translateX(0px); }}
    100% {{ transform: translateX(-180px); }}
}}
@keyframes seqDriftB {{
    0%   {{ transform: translateX(-180px); }}
    100% {{ transform: translateX(0px); }}
}}
.primer-scanner {{
    animation: scanSweep 6s ease-in-out infinite alternate;
}}
@keyframes scanSweep {{
    0%   {{ transform: translateX(-60px); }}
    100% {{ transform: translateX(420px); }}
}}

/* Subtle Consecutive Scene Telemetry Badge (Bottom Right) */
.stage-telemetry {{
    position: fixed;
    right: 22px;
    bottom: 16px;
    z-index: 2;
    pointer-events: none;
    background: rgba(255, 255, 255, 0.78);
    backdrop-filter: blur(10px);
    border: 1px solid rgba(148, 163, 184, 0.4);
    border-radius: 6px;
    padding: 4px 10px;
    font-family: 'JetBrains Mono', monospace;
    font-size: 0.68rem;
    font-weight: 600;
    color: #1e3a8a;
    letter-spacing: 0.5px;
}}
.stage-telemetry::after {{
    content: "SEQ 01/04 // 3D DNA HELIX & H-BONDS";
    animation: telemetryLabel 40s steps(1) infinite;
}}
@keyframes telemetryLabel {{
    0%   {{ content: "SEQ 01/04 // 3D DNA HELIX & H-BONDS"; }}
    25%  {{ content: "SEQ 02/04 // PHAGE DOCKING & LYSIS"; }}
    50%  {{ content: "SEQ 03/04 // METABOLIC WAKE NETWORK"; }}
    75%  {{ content: "SEQ 04/04 // SEQUENCE ALIGNMENT SCAN"; }}
}}

/* Frosted Cleanroom Header */
.opus-header {{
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
}}
.opus-title {{
    font-size: 1.95rem;
    font-weight: 700;
    letter-spacing: 0.8px;
    color: #1e3a8a;
    margin: 0;
    line-height: 1.1;
}}
.opus-sub {{
    color: #475569;
    font-size: 0.88rem;
    margin-top: 4px;
    letter-spacing: 0.2px;
}}
.opus-pill {{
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
}}

/* Frosted Glass KPI Cards */
.metric-card {{
    background: rgba(255, 255, 255, 0.72);
    backdrop-filter: blur(14px);
    -webkit-backdrop-filter: blur(14px);
    border: 1px solid rgba(148, 163, 184, 0.36);
    border-radius: 12px;
    padding: 14px 16px;
    min-height: 108px;
    box-shadow: 0 4px 18px rgba(15, 23, 42, 0.05);
    transition: border-color 0.2s ease, box-shadow 0.2s ease;
}}
.metric-card:hover {{
    border-color: rgba(29, 78, 216, 0.5);
    box-shadow: 0 6px 22px rgba(29, 78, 216, 0.10);
}}
.metric-label {{
    color: #64748b;
    font-size: 0.72rem;
    text-transform: uppercase;
    letter-spacing: 0.9px;
    font-weight: 600;
}}
.metric-value {{
    color: #0f172a;
    font-size: 1.28rem;
    font-weight: 700;
    margin-top: 6px;
    letter-spacing: 0.3px;
}}
.metric-sub {{
    color: #1d4ed8;
    font-family: 'JetBrains Mono', monospace;
    font-size: 0.72rem;
    margin-top: 5px;
}}

/* Evidence-Aware Status Badges */
.badge-neutral {{
    display: inline-block; padding: 5px 11px; border-radius: 6px;
    background: rgba(219, 234, 254, 0.85); border: 1px solid rgba(59, 130, 246, 0.45);
    color: #1e40af; font-family: 'Chakra Petch', sans-serif; font-size: 0.78rem;
    font-weight: 600; letter-spacing: 0.4px; margin: 3px 8px 3px 0; text-transform: uppercase;
}}
.badge-amber {{
    display: inline-block; padding: 5px 11px; border-radius: 6px;
    background: rgba(254, 243, 199, 0.9); border: 1px solid rgba(217, 119, 6, 0.45);
    color: #92400e; font-family: 'Chakra Petch', sans-serif; font-size: 0.78rem;
    font-weight: 600; letter-spacing: 0.4px; margin: 3px 8px 3px 0; text-transform: uppercase;
}}
.badge-red {{
    display: inline-block; padding: 5px 11px; border-radius: 6px;
    background: rgba(254, 226, 226, 0.9); border: 1px solid rgba(220, 38, 38, 0.45);
    color: #991b1b; font-family: 'Chakra Petch', sans-serif; font-size: 0.78rem;
    font-weight: 600; letter-spacing: 0.4px; margin: 3px 8px 3px 0; text-transform: uppercase;
}}

/* Electric Sapphire Primary Buttons */
div.stButton > button[kind="primary"] {{
    background: linear-gradient(135deg, #1e3a8a, #2563eb) !important;
    color: #ffffff !important;
    border: 1px solid #1d4ed8 !important;
    border-radius: 8px !important;
    font-weight: 600 !important;
    letter-spacing: 0.7px !important;
    text-transform: uppercase !important;
    box-shadow: 0 4px 14px rgba(37, 99, 235, 0.25);
}}
div.stButton > button[kind="primary"]:hover {{
    filter: brightness(1.08);
}}

/* Secondary & Export Buttons */
div.stButton > button:not([kind="primary"]), div.stDownloadButton > button {{
    background: rgba(255, 255, 255, 0.85) !important;
    color: #0f172a !important;
    border: 1px solid rgba(148, 163, 184, 0.5) !important;
    border-radius: 8px !important;
    font-weight: 600 !important;
    letter-spacing: 0.4px !important;
}}
div.stButton > button:not([kind="primary"]):hover, div.stDownloadButton > button:hover {{
    border-color: #2563eb !important;
    color: #1d4ed8 !important;
}}

/* Numbered Cleanroom Navigation Tabs */
.stTabs [data-baseweb="tab-list"] {{
    gap: 8px;
    background: rgba(255, 255, 255, 0.72);
    backdrop-filter: blur(14px);
    padding: 6px 8px;
    border-radius: 10px;
    border: 1px solid rgba(148, 163, 184, 0.35);
}}
.stTabs [data-baseweb="tab"] {{
    border-radius: 6px;
    color: #475569;
    font-weight: 600;
    letter-spacing: 0.5px;
    text-transform: uppercase;
    font-size: 0.84rem;
    padding: 8px 14px;
}}
.stTabs [aria-selected="true"] {{
    background: rgba(219, 234, 254, 0.75) !important;
    color: #1d4ed8 !important;
    border-bottom: 2px solid #1d4ed8 !important;
}}

div[data-testid="stDataFrame"], div[data-testid="stExpander"] {{
    background: rgba(255, 255, 255, 0.76);
    backdrop-filter: blur(12px);
    border-radius: 10px;
}}
</style>

<div class="opus-consecutive-stage" aria-hidden="true">
    <div class="seq-layer scene-1-dna">
        <div class="dna-helix-wrap"><div class="dna-helix-mover">{_svg_dna_helix()}</div></div>
    </div>
    <div class="seq-layer scene-2-phage">{_svg_phage_docking()}</div>
    <div class="seq-layer scene-3-metabolic">{_svg_metabolic_network()}</div>
    <div class="seq-layer scene-4-alignment">{_svg_sequence_alignment()}</div>
</div>
<div class="stage-telemetry" aria-hidden="true"></div>
"""
st.markdown(CLEANROOM_CSS, unsafe_allow_html=True)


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
