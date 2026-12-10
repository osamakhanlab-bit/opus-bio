import datetime
import json
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import streamlit.components.v1 as components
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
# CLEANROOM GLASS + CHAKRA PETCH (FONT 1) CSS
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

h1, h2, h3, h4, h5, .opus-title, .metric-label, .metric-value,
.stTabs [data-baseweb="tab"], div.stButton > button, div.stDownloadButton > button {
    font-family: 'Chakra Petch', sans-serif !important;
}

code, pre {
    font-family: 'JetBrains Mono', monospace !important;
}

/* Transparent shell so the persistent 60fps molecular canvas shows cleanly underneath */
.stApp {
    background-color: transparent !important;
    background-image:
        radial-gradient(circle at 82% 16%, rgba(59, 130, 246, 0.12) 0%, transparent 42%),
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
    background: rgba(248, 250, 252, 0.84) !important;
    backdrop-filter: blur(18px);
    -webkit-backdrop-filter: blur(18px);
    border-right: 1px solid rgba(148, 163, 184, 0.35);
    z-index: 3;
}

/* Hide the 0-height animation bridge iframe */
iframe[title="streamlit_components_v1.html"],
div[data-testid="stElementContainer"]:has(iframe[height="0"]) {
    height: 0 !important;
    margin: 0 !important;
    padding: 0 !important;
    overflow: hidden !important;
}

/* Frosted Cleanroom Header */
.opus-header {
    background: rgba(255, 255, 255, 0.78);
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
    background: rgba(255, 255, 255, 0.74);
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
    background: rgba(255, 255, 255, 0.74);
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
    background: rgba(255, 255, 255, 0.78);
    backdrop-filter: blur(12px);
    border-radius: 10px;
}
</style>
"""
st.markdown(CLEANROOM_CSS, unsafe_allow_html=True)


# ------------------------------------------------------------------------------
# MULTI-ANIMATION 60FPS MOLECULAR CANVAS ENGINE (PERSISTENT ACROSS RERUNS)
# ------------------------------------------------------------------------------
BG_ENGINE_TEMPLATE = """
<script>
(function() {
  try {
    const P = window.parent;
    const D = P.document;
    const CONFIG = __CONFIG_JSON__;

    // Update live config without restarting animation if already mounted
    if (P.__opusBgEngine && D.getElementById("opus-molecular-canvas")) {
      P.__opusBgEngine.setConfig(CONFIG);
      return;
    }

    let canvas = D.getElementById("opus-molecular-canvas");
    if (!canvas) {
      canvas = D.createElement("canvas");
      canvas.id = "opus-molecular-canvas";
      canvas.style.position = "fixed";
      canvas.style.top = "0";
      canvas.style.left = "0";
      canvas.style.width = "100vw";
      canvas.style.height = "100vh";
      canvas.style.zIndex = "0";
      canvas.style.pointerEvents = "none";
      D.body.insertBefore(canvas, D.body.firstChild);
    }

    const ctx = canvas.getContext("2d");
    let W = 1280, H = 720, dpr = 1;

    function resize() {
      dpr = Math.min(P.devicePixelRatio || 1, 2);
      W = P.innerWidth || 1280;
      H = P.innerHeight || 720;
      canvas.width = Math.floor(W * dpr);
      canvas.height = Math.floor(H * dpr);
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    }
    resize();
    P.addEventListener("resize", resize);

    let cfg = CONFIG;
    let weights = { dna: 0, phage: 0, metabolic: 1, alignment: 0 };

    function detectActiveTabIndex() {
      const tabs = D.querySelectorAll('[data-baseweb="tab"]');
      for (let i = 0; i < tabs.length; i++) {
        if (tabs[i].getAttribute("aria-selected") === "true") return i;
      }
      return 0;
    }

    function getTargets(t) {
      const m = cfg.mode;
      if (m === "static") return { dna: 0, phage: 0, metabolic: 0, alignment: 0 };
      if (m === "unified") return { dna: 0.92, phage: 0.82, metabolic: 0.72, alignment: 0.68 };
      if (m === "dna") return { dna: 1, phage: 0, metabolic: 0, alignment: 0 };
      if (m === "phage") return { dna: 0, phage: 1, metabolic: 0, alignment: 0 };
      if (m === "metabolic") return { dna: 0, phage: 0, metabolic: 1, alignment: 0 };
      if (m === "alignment") return { dna: 0, phage: 0, metabolic: 0, alignment: 1 };
      if (m === "cycle") {
        const order = ["dna", "phage", "metabolic", "alignment"];
        const active = order[Math.floor((t / 16) % 4)];
        return {
          dna: active === "dna" ? 1 : 0,
          phage: active === "phage" ? 1 : 0,
          metabolic: active === "metabolic" ? 1 : 0,
          alignment: active === "alignment" ? 1 : 0
        };
      }
      // auto_tab mode
      const idx = detectActiveTabIndex();
      if (idx === 0) return { dna: 0.35, phage: 0, metabolic: 0.95, alignment: 0 };
      if (idx === 1) return { dna: 0, phage: 0, metabolic: 0, alignment: 1 };
      if (idx === 2) return { dna: 0, phage: 1, metabolic: 0, alignment: 0 };
      if (idx === 3) return { dna: 1, phage: 0, metabolic: 0, alignment: 0 };
      return { dna: 0.72, phage: 0, metabolic: 0, alignment: 0.72 };
    }

    // ------------------------------------------------------------------
    // SCENE 1: 3D ROTATING DNA + REAL-TIME H-BOND FORMATION
    // ------------------------------------------------------------------
    function drawDNA(t, alpha, unifiedMode) {
      if (alpha < 0.01) return;
      ctx.save();
      ctx.globalAlpha = alpha * cfg.opacity;

      const cx = unifiedMode ? W * 0.80 : W * 0.64;
      const cy = H * 0.50;
      ctx.translate(cx, cy);
      ctx.rotate(0.42);

      const n = 34;
      const spacing = 26;
      const radius = unifiedMode ? 88 : 112;
      const totalH = n * spacing;
      const ptsA = [], ptsB = [], rungs = [];

      for (let i = 0; i < n; i++) {
        const y = -totalH / 2 + i * spacing;
        const angle = i * 0.42 + t * 0.95;
        const x1 = Math.sin(angle) * radius;
        const z1 = Math.cos(angle);
        const x2 = Math.sin(angle + Math.PI) * radius;
        const z2 = Math.cos(angle + Math.PI);

        ptsA.push({ x: x1, y, z: z1 });
        ptsB.push({ x: x2, y, z: z2 });

        // Wave of H-bond assembly traveling smoothly along the strand
        const wave = Math.sin(i * 0.32 - t * 1.9);
        const bondProg = Math.max(0, Math.min(1, (wave + 0.65) / 1.15));
        const isGC = (i % 3 !== 0);
        rungs.push({ x1, x2, y, z: (z1 + z2) * 0.5, prog: bondProg, isGC });
      }

      // Draw back backbone first
      function strokeStrand(pts, frontPass) {
        for (let i = 0; i < pts.length - 1; i++) {
          const p1 = pts[i], p2 = pts[i + 1];
          const avgZ = (p1.z + p2.z) * 0.5;
          if ((frontPass && avgZ < 0) || (!frontPass && avgZ >= 0)) continue;
          const depth = (avgZ + 1) * 0.5;
          ctx.beginPath();
          ctx.moveTo(p1.x, p1.y);
          ctx.lineTo(p2.x, p2.y);
          ctx.lineWidth = 3.5 + depth * 6.5;
          ctx.lineCap = "round";
          ctx.strokeStyle = frontPass
            ? `rgba(29, 78, 216, ${0.42 + depth * 0.45})`
            : `rgba(147, 197, 253, ${0.28 + depth * 0.32})`;
          ctx.stroke();
        }
      }

      strokeStrand(ptsA, false);
      strokeStrand(ptsB, false);

      // Draw forming H-bond base-pair rungs
      for (const r of rungs) {
        const xm = (r.x1 + r.x2) * 0.5;
        const span = r.prog;
        const ex1 = r.x1 + (xm - r.x1) * span;
        const ex2 = r.x2 + (xm - r.x2) * span;

        // Nucleotide arms
        ctx.lineWidth = 2.4;
        ctx.strokeStyle = "rgba(37, 99, 235, 0.50)";
        ctx.beginPath(); ctx.moveTo(r.x1, r.y); ctx.lineTo(ex1, r.y); ctx.stroke();

        ctx.strokeStyle = "rgba(2, 132, 199, 0.50)";
        ctx.beginPath(); ctx.moveTo(r.x2, r.y); ctx.lineTo(ex2, r.y); ctx.stroke();

        // Hydrogen bonds (2 for A-T, 3 for G-C) snapping together at center
        if (span > 0.72) {
          const hAlpha = (span - 0.72) / 0.28;
          const offsets = r.isGC ? [-3.5, 0, 3.5] : [-2.2, 2.2];
          ctx.setLineDash([3, 3]);
          ctx.lineWidth = 1.4;
          ctx.strokeStyle = `rgba(14, 165, 233, ${0.75 * hAlpha})`;
          for (const dy of offsets) {
            ctx.beginPath();
            ctx.moveTo(xm - 10, r.y + dy);
            ctx.lineTo(xm + 10, r.y + dy);
            ctx.stroke();
          }
          ctx.setLineDash([]);
          // Formation spark at midpoint
          if (span > 0.88 && span < 0.99) {
            ctx.beginPath();
            ctx.arc(xm, r.y, 4.5, 0, Math.PI * 2);
            ctx.fillStyle = `rgba(56, 189, 248, ${0.55 * hAlpha})`;
            ctx.fill();
          }
        }
      }

      strokeStrand(ptsA, true);
      strokeStrand(ptsB, true);

      // Phosphate backbone beads
      for (const arr of [ptsA, ptsB]) {
        for (const p of arr) {
          const depth = (p.z + 1) * 0.5;
          ctx.beginPath();
          ctx.arc(p.x, p.y, 2.6 + depth * 3.4, 0, Math.PI * 2);
          ctx.fillStyle = depth > 0.5
            ? `rgba(30, 58, 138, ${0.5 + depth * 0.4})`
            : `rgba(96, 165, 250, ${0.35 + depth * 0.3})`;
          ctx.fill();
        }
      }
      ctx.restore();
    }

    // ------------------------------------------------------------------
    // SCENE 2: BACTERIOPHAGE DOCKING, DNA INJECTION & LYTIC PULSE
    // ------------------------------------------------------------------
    const phages = [
      { bx: 0.24, phase: 0.0, scale: 0.92 },
      { bx: 0.42, phase: 2.2, scale: 1.08 },
      { bx: 0.62, phase: 4.1, scale: 0.88 },
      { bx: 0.78, phase: 1.3, scale: 0.95 }
    ];

    function drawPhageDocking(t, alpha, unifiedMode) {
      if (alpha < 0.01) return;
      ctx.save();
      ctx.globalAlpha = alpha * cfg.opacity;

      // Curved bacterial outer membrane along lower canvas
      const memBaseY = H * 0.86;
      const curvePeak = unifiedMode ? H * 0.79 : H * 0.74;
      const startX = unifiedMode ? W * 0.08 : W * 0.12;
      const endX = unifiedMode ? W * 0.62 : W * 0.95;

      function membraneY(px) {
        const u = Math.max(0, Math.min(1, (px - startX) / (endX - startX)));
        return memBaseY - Math.sin(u * Math.PI) * (memBaseY - curvePeak);
      }

      // Outer membrane lipid bilayer arcs
      ctx.beginPath();
      for (let x = startX; x <= endX; x += 12) {
        const y = membraneY(x);
        if (x === startX) ctx.moveTo(x, y); else ctx.lineTo(x, y);
      }
      ctx.lineWidth = 4;
      ctx.strokeStyle = "rgba(37, 99, 235, 0.42)";
      ctx.stroke();

      ctx.beginPath();
      for (let x = startX; x <= endX; x += 12) {
        const y = membraneY(x) + 12;
        if (x === startX) ctx.moveTo(x, y); else ctx.lineTo(x, y);
      }
      ctx.lineWidth = 2;
      ctx.setLineDash([6, 6]);
      ctx.strokeStyle = "rgba(56, 189, 248, 0.36)";
      ctx.stroke();
      ctx.setLineDash([]);

      const activeList = unifiedMode ? phages.slice(0, 2) : phages;
      for (const ph of activeList) {
        const px = unifiedMode ? W * (0.20 + (ph.bx - 0.24) * 1.1) : W * ph.bx;
        const surfY = membraneY(px);
        const cycle = (t * 0.45 + ph.phase) % 6.0; // 0..2 descend, 2..4.2 dock & inject, 4.2..6 lysis ripple + lift
        const s = ph.scale;

        let hoverDist = 0;
        let injectProg = 0;
        let ripple = 0;
        if (cycle < 1.8) {
          const u = cycle / 1.8;
          hoverDist = (1 - u * u) * 120;
        } else if (cycle < 4.2) {
          hoverDist = 0;
          injectProg = Math.min(1, (cycle - 1.8) / 1.8);
        } else {
          const u = (cycle - 4.2) / 1.8;
          ripple = u;
          hoverDist = u * 120;
        }

        // Surface receptor Y-post
        ctx.strokeStyle = "rgba(30, 64, 175, 0.45)";
        ctx.lineWidth = 2;
        ctx.beginPath();
        ctx.moveTo(px, surfY);
        ctx.lineTo(px, surfY - 12);
        ctx.moveTo(px, surfY - 12);
        ctx.lineTo(px - 6, surfY - 18);
        ctx.moveTo(px, surfY - 12);
        ctx.lineTo(px + 6, surfY - 18);
        ctx.stroke();

        const baseplateY = surfY - 22 - hoverDist;
        const sheathH = (hoverDist < 5 ? 36 : 48) * s; // contractile sheath shortens on docking
        const headY = baseplateY - sheathH - 28 * s;

        // Icosahedral capsid hexagon
        const r = 24 * s;
        ctx.beginPath();
        for (let k = 0; k < 6; k++) {
          const a = -Math.PI / 2 + (k * Math.PI) / 3;
          const vx = px + Math.cos(a) * r;
          const vy = headY + Math.sin(a) * r;
          if (k === 0) ctx.moveTo(vx, vy); else ctx.lineTo(vx, vy);
        }
        ctx.closePath();
        ctx.fillStyle = "rgba(219, 234, 254, 0.55)";
        ctx.fill();
        ctx.lineWidth = 2.2;
        ctx.strokeStyle = "rgba(29, 78, 216, 0.72)";
        ctx.stroke();

        // Inner capsid facets
        ctx.beginPath();
        ctx.moveTo(px, headY - r); ctx.lineTo(px, headY + r);
        ctx.moveTo(px - r * 0.86, headY - r * 0.5); ctx.lineTo(px + r * 0.86, headY + r * 0.5);
        ctx.moveTo(px + r * 0.86, headY - r * 0.5); ctx.lineTo(px - r * 0.86, headY + r * 0.5);
        ctx.lineWidth = 1;
        ctx.strokeStyle = "rgba(59, 130, 246, 0.35)";
        ctx.stroke();

        // Tail sheath & rings
        ctx.strokeStyle = "rgba(30, 58, 138, 0.65)";
        ctx.lineWidth = 6 * s;
        ctx.beginPath();
        ctx.moveTo(px, headY + r);
        ctx.lineTo(px, baseplateY);
        ctx.stroke();

        // Tail fibers reaching to membrane
        const spread = hoverDist < 5 ? 34 * s : 24 * s;
        ctx.lineWidth = 1.6;
        ctx.strokeStyle = "rgba(37, 99, 235, 0.58)";
        for (const dir of [-1, 1]) {
          for (const f of [0.65, 1.0]) {
            ctx.beginPath();
            ctx.moveTo(px, baseplateY);
            ctx.lineTo(px + dir * spread * f * 0.65, baseplateY + 10 * s);
            ctx.lineTo(px + dir * spread * f, Math.min(surfY, baseplateY + 24 * s));
            ctx.stroke();
          }
        }

        // Genome injection stream inside host cell
        if (injectProg > 0) {
          ctx.beginPath();
          const maxDepth = 95 * injectProg;
          for (let d = 0; d <= maxDepth; d += 5) {
            const jx = px + Math.sin(d * 0.16 - t * 6) * 8;
            const jy = surfY + d;
            if (d === 0) ctx.moveTo(jx, jy); else ctx.lineTo(jx, jy);
          }
          ctx.lineWidth = 2.6;
          ctx.strokeStyle = "rgba(2, 132, 199, 0.85)";
          ctx.stroke();
        }

        // Expanding lytic shockwave ripple
        if (ripple > 0) {
          ctx.beginPath();
          ctx.arc(px, surfY + 12, 12 + ripple * 72, 0, Math.PI * 2);
          ctx.lineWidth = 2.2 * (1 - ripple);
          ctx.strokeStyle = `rgba(37, 99, 235, ${0.55 * (1 - ripple)})`;
          ctx.stroke();
        }
      }
      ctx.restore();
    }

    // ------------------------------------------------------------------
    // SCENE 3: METABOLIC "WAKE-AND-LYSE" PATHWAY NETWORK
    // ------------------------------------------------------------------
    const mNodes = [
      { x: 0.22, y: 0.28, label: "Fumarate" },
      { x: 0.34, y: 0.20, label: "dctA" },
      { x: 0.26, y: 0.52, label: "Pyruvate" },
      { x: 0.40, y: 0.44, label: "aceE" },
      { x: 0.32, y: 0.72, label: "L-Alanine" },
      { x: 0.48, y: 0.64, label: "dadX/A" },
      { x: 0.54, y: 0.32, label: "TCA Flux" },
      { x: 0.66, y: 0.50, label: "hflX Rescue" },
      { x: 0.76, y: 0.30, label: "70S Active" },
      { x: 0.62, y: 0.74, label: "hpf 100S" }
    ];
    const mEdges = [
      [0,1],[1,6],[2,3],[3,6],[4,5],[5,3],[5,6],[6,7],[9,7],[7,8],[6,8]
    ];

    function drawMetabolicNetwork(t, alpha, unifiedMode) {
      if (alpha < 0.01) return;
      ctx.save();
      ctx.globalAlpha = alpha * cfg.opacity;

      const scaleX = unifiedMode ? 0.66 : 0.88;
      const offX = unifiedMode ? W * 0.16 : W * 0.08;
      const pos = mNodes.map((n, idx) => ({
        x: offX + n.x * W * scaleX + Math.sin(t * 0.5 + idx) * 7,
        y: n.y * H + Math.cos(t * 0.45 + idx * 1.3) * 7,
        label: n.label
      }));

      // Pathway edges + flowing metabolite packets
      for (let eIdx = 0; eIdx < mEdges.length; eIdx++) {
        const [a, b] = mEdges[eIdx];
        const p1 = pos[a], p2 = pos[b];
        ctx.beginPath();
        ctx.moveTo(p1.x, p1.y);
        ctx.lineTo(p2.x, p2.y);
        ctx.lineWidth = 1.6;
        ctx.strokeStyle = "rgba(59, 130, 246, 0.34)";
        ctx.stroke();

        // Moving energy/substrate packet
        const u = (t * 0.32 + eIdx * 0.19) % 1;
        const px = p1.x + (p2.x - p1.x) * u;
        const py = p1.y + (p2.y - p1.y) * u;
        ctx.beginPath();
        ctx.arc(px, py, 3.6, 0, Math.PI * 2);
        ctx.fillStyle = "rgba(2, 132, 199, 0.82)";
        ctx.fill();
      }

      // Pathway nodes + awakening rings
      ctx.font = '600 10px "JetBrains Mono", monospace';
      for (let i = 0; i < pos.length; i++) {
        const p = pos[i];
        const pulse = (t * 0.6 + i * 0.4) % 1;
        ctx.beginPath();
        ctx.arc(p.x, p.y, 7 + pulse * 18, 0, Math.PI * 2);
        ctx.lineWidth = 1.2;
        ctx.strokeStyle = `rgba(37, 99, 235, ${0.35 * (1 - pulse)})`;
        ctx.stroke();

        ctx.beginPath();
        ctx.arc(p.x, p.y, 6.5, 0, Math.PI * 2);
        ctx.fillStyle = "rgba(255, 255, 255, 0.9)";
        ctx.fill();
        ctx.lineWidth = 2;
        ctx.strokeStyle = "rgba(29, 78, 216, 0.72)";
        ctx.stroke();

        ctx.fillStyle = "rgba(30, 58, 138, 0.65)";
        ctx.fillText(p.label, p.x + 11, p.y + 3);
      }
      ctx.restore();
    }

    // ------------------------------------------------------------------
    // SCENE 4: SEQUENCE ALIGNMENT MATRIX & PRIMER SCANNER
    // ------------------------------------------------------------------
    const seqStrings = [
      "ATGCGCTACCCGATTCCCGAGCTGACCGTACGTTGGCAATCGATGCTAGCCGATTCGGAACCTGATCGTACG",
      "ATGCGCTACCCGATTCCGGAGCTGACCGTACGTTGGCAATCAATGCTAGCCGATTCGGAACCTGATCGTACG",
      "ATGCGCTACCCGAATCCCGAGCTGACCGTACGTTGGCGATCGATGCTAGCCGATTCGGAACCTGATCGTACG",
      "ATGCGCTACCCGATTCCCGAGCTGACCGTACGATGGCAATCGATGCTAGCCGGTTCGGAACCTGATCGTACG"
    ];

    function drawSequenceAlignment(t, alpha, unifiedMode) {
      if (alpha < 0.01) return;
      ctx.save();
      ctx.globalAlpha = alpha * cfg.opacity;

      const baseY = unifiedMode ? H * 0.62 : H * 0.30;
      const rowH = 34;
      const charW = 18;
      const startX = W * 0.16;
      const scroll = (t * 26) % (seqStrings[0].length * charW);

      // Conserved window scanner bracket
      const scanX = startX + ((t * 58) % Math.max(W * 0.65, 300));
      const scanW = 148;
      const totalBandH = seqStrings.length * rowH + 16;

      ctx.fillStyle = "rgba(219, 234, 254, 0.38)";
      ctx.fillRect(scanX, baseY - 18, scanW, totalBandH);
      ctx.strokeStyle = "rgba(29, 78, 216, 0.55)";
      ctx.lineWidth = 1.6;
      ctx.strokeRect(scanX, baseY - 18, scanW, totalBandH);

      ctx.font = '600 12px "JetBrains Mono", monospace';
      for (let r = 0; r < seqStrings.length; r++) {
        const y = baseY + r * rowH;
        const s = seqStrings[r];
        const totalW = s.length * charW;
        for (let k = -1; k < Math.ceil(W / charW) + 2; k++) {
          const idx = ((k % s.length) + s.length) % s.length;
          const x = startX + k * charW - scroll;
          if (x < W * 0.12 || x > W * 0.96) continue;
          const ch = s[idx];
          const inWindow = x >= scanX && x <= scanX + scanW;
          const isDiff = ch !== seqStrings[0][idx];

          if (inWindow) {
            ctx.fillStyle = isDiff ? "rgba(217, 119, 6, 0.85)" : "rgba(29, 78, 216, 0.85)";
          } else {
            ctx.fillStyle = isDiff ? "rgba(217, 119, 6, 0.45)" : "rgba(59, 130, 246, 0.36)";
          }
          ctx.fillText(ch, x, y);
        }
      }

      // Subtle cladogram / tree branches beneath alignment
      const ty = baseY + totalBandH + 22;
      ctx.strokeStyle = "rgba(37, 99, 235, 0.34)";
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      ctx.moveTo(W * 0.24, ty); ctx.lineTo(W * 0.34, ty);
      ctx.lineTo(W * 0.34, ty + 24); ctx.lineTo(W * 0.52, ty + 24);
      ctx.moveTo(W * 0.34, ty); ctx.lineTo(W * 0.34, ty - 14); ctx.lineTo(W * 0.48, ty - 14);
      ctx.moveTo(W * 0.52, ty + 24); ctx.lineTo(W * 0.52, ty + 42); ctx.lineTo(W * 0.68, ty + 42);
      ctx.stroke();

      ctx.restore();
    }

    // ------------------------------------------------------------------
    // MAIN 60FPS LOOP WITH SMOOTH CROSSFADE
    // ------------------------------------------------------------------
    let startTime = performance.now();
    let rafId = null;

    function frame(now) {
      const t = ((now - startTime) / 1000) * cfg.speed;
      ctx.clearRect(0, 0, W, H);

      const targets = getTargets(t);
      const lerp = 0.045;
      weights.dna += (targets.dna - weights.dna) * lerp;
      weights.phage += (targets.phage - weights.phage) * lerp;
      weights.metabolic += (targets.metabolic - weights.metabolic) * lerp;
      weights.alignment += (targets.alignment - weights.alignment) * lerp;

      const isUnified = cfg.mode === "unified";
      drawMetabolicNetwork(t, weights.metabolic, isUnified);
      drawSequenceAlignment(t, weights.alignment, isUnified);
      drawPhageDocking(t, weights.phage, isUnified);
      drawDNA(t, weights.dna, isUnified);

      rafId = P.requestAnimationFrame(frame);
    }

    rafId = P.requestAnimationFrame(frame);

    P.__opusBgEngine = {
      setConfig: function(nextCfg) { cfg = nextCfg; },
      stop: function() { if (rafId) P.cancelAnimationFrame(rafId); }
    };
  } catch (e) {
    // Graceful silent fallback to CSS cleanroom grid if iframe isolation is enforced
  }
})();
</script>
"""


def mount_molecular_background(mode_key: str, opacity: float, speed: float):
    payload = json.dumps({"mode": mode_key, "opacity": opacity, "speed": speed})
    html_code = BG_ENGINE_TEMPLATE.replace("__CONFIG_JSON__", payload)
    components.html(html_code, height=0, width=0)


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
BG_MODES = {
    "Auto-Sync to Active Tab": "auto_tab",
    "Unified Lab (All 4 Combined)": "unified",
    "Auto-Cycle All 4": "cycle",
    "3D DNA + H-Bonds": "dna",
    "Phage Docking & Lysis": "phage",
    "Metabolic Wake Network": "metabolic",
    "Sequence Alignment Scan": "alignment",
    "Static Cleanroom (Screenshots)": "static",
}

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
    st.markdown("### BACKGROUND ENGINE")
    bg_choice = st.selectbox("Molecular Backdrop", list(BG_MODES.keys()), index=0)
    bg_col1, bg_col2 = st.columns(2)
    bg_opacity = bg_col1.slider("Intensity", min_value=0.15, max_value=1.0, value=0.65, step=0.05)
    bg_speed = bg_col2.slider("Speed", min_value=0.3, max_value=1.8, value=1.0, step=0.1)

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

# Mount / update the 60fps multi-animation canvas
mount_molecular_background(BG_MODES[bg_choice], bg_opacity, bg_speed)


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
