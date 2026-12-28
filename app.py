import os
import json
import pandas as pd
import numpy as np
import streamlit as st
import plotly.express as px
import plotly.graph_objects as go
import streamlit.components.v1 as components

# ── Page Config ────────────────────────────────────────────────────────────────
st.set_page_config(
    page_title="NDM-1 & TPP Riboswitch Dashboard",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ── Palette ────────────────────────────────────────────────────────────────────
TEAL   = "#006D77"
ORANGE = "#E76F51"
PURPLE = "#7B2CBF"   # ONLY for Zinc
BG     = "#1B1D21"
CARD   = "#252830"
TEXT   = "#F3F4F6"
MUTED  = "#9CA3AF"

# ── Custom CSS (Dark Theme + White Rounded Plot Containers) ───────────────────
st.markdown(f"""
<style>
    .stApp {{
        background-color: {BG};
        color: {TEXT};
    }}
    section[data-testid="stSidebar"] {{
        background-color: #14161A;
        border-right: 1px solid #2E323B;
    }}
    h1, h2, h3 {{
        color: #FFFFFF !important;
        letter-spacing: -0.02em;
    }}
    .hero-title {{
        font-size: 2.05rem;
        font-weight: 800;
        color: #FFFFFF;
        margin-bottom: 0.2rem;
    }}
    .hero-sub {{
        color: {MUTED};
        font-size: 0.98rem;
        margin-bottom: 1.1rem;
    }}
    .kpi-card {{
        background: {CARD};
        border: 1px solid #343842;
        border-top: 4px solid {TEAL};
        border-radius: 14px;
        padding: 16px 18px;
        text-align: left;
    }}
    .kpi-card.orange {{ border-top-color: {ORANGE}; }}
    .kpi-card.purple {{ border-top-color: {PURPLE}; }}
    .kpi-label {{
        font-size: 0.78rem;
        text-transform: uppercase;
        letter-spacing: 0.06em;
        color: {MUTED};
        margin-bottom: 6px;
    }}
    .kpi-value {{
        font-size: 1.65rem;
        font-weight: 800;
        color: #FFFFFF;
        line-height: 1.1;
    }}
    .kpi-note {{
        font-size: 0.78rem;
        color: #CBD5E1;
        margin-top: 4px;
    }}
    .plot-card {{
        background: #FFFFFF;
        border-radius: 14px;
        padding: 14px;
        box-shadow: 0 4px 16px rgba(0, 0, 0, 0.28);
        margin-bottom: 14px;
        color: #111827;
    }}
    .badge-demo {{
        display: inline-block;
        background: rgba(231, 111, 81, 0.18);
        color: #FFAD94;
        border: 1px solid {ORANGE};
        padding: 3px 10px;
        border-radius: 999px;
        font-size: 0.74rem;
        font-weight: 700;
        margin-bottom: 8px;
    }}
    .badge-real {{
        display: inline-block;
        background: rgba(0, 109, 119, 0.28);
        color: #7EE0E8;
        border: 1px solid {TEAL};
        padding: 3px 10px;
        border-radius: 999px;
        font-size: 0.74rem;
        font-weight: 700;
        margin-bottom: 8px;
    }}
    .badge-zn {{
        display: inline-block;
        background: rgba(123, 44, 191, 0.25);
        color: #E0AAFF;
        border: 1px solid {PURPLE};
        padding: 3px 10px;
        border-radius: 999px;
        font-size: 0.74rem;
        font-weight: 700;
        margin-bottom: 8px;
    }}
    .disclaimer {{
        background: rgba(231, 111, 81, 0.14);
        border-left: 4px solid {ORANGE};
        border-radius: 8px;
        padding: 10px 14px;
        color: #FFE4DB;
        font-size: 0.90rem;
        margin-bottom: 14px;
    }}
    div[data-testid="stTabs"] button {{
        font-size: 0.86rem;
        font-weight: 600;
        color: #CBD5E1;
    }}
    div[data-testid="stTabs"] button[aria-selected="true"] {{
        color: #FFFFFF;
        border-bottom-color: {ORANGE};
    }}
</style>
""", unsafe_allow_html=True)

# ── Helpers ────────────────────────────────────────────────────────────────────
def load_csv(path):
    if os.path.exists(path):
        return pd.read_csv(path)
    return None

def show_img_card(path, caption=None):
    if os.path.exists(path):
        st.markdown('<div class="plot-card">', unsafe_allow_html=True)
        st.image(path, use_container_width=True, caption=caption)
        st.markdown('</div>', unsafe_allow_html=True)
    else:
        st.info(f"File `{path}` not uploaded yet.")

# ── Load Core Data ─────────────────────────────────────────────────────────────
kpis_df  = load_csv("kpis.csv")
dock_df  = load_csv("docking_results.csv")
admet_df = load_csv("admet_properties.csv")
pca_df   = load_csv("pca_coords.csv")

# ── Sidebar Controls ───────────────────────────────────────────────────────────
with st.sidebar:
    st.markdown("## 🧬 Controls & Downloads")
    st.caption("NDM-1 (`4EYL`) · TPP Riboswitch (`2GDI`)")
    st.divider()

    selected_compound = None
    score_range = (-10.0, -2.0)

    if dock_df is not None and len(dock_df) > 0:
        compounds = dock_df["Compound"].tolist()
        selected_compound = st.selectbox("Inspect Compound", compounds, index=0)
        smin = float(np.floor(dock_df["NDM1_Score"].min()))
        smax = float(np.ceil(dock_df["NDM1_Score"].max()))
        score_range = st.slider(
            "Filter NDM-1 Score (kcal/mol)",
            min_value=smin, max_value=smax, value=(smin, smax), step=0.1,
            help="More negative = stronger predicted binding."
        )
        sel_row = dock_df[dock_df["Compound"] == selected_compound].iloc[0]
        st.markdown(f"""
        **Selected:** `{selected_compound}`  
        - NDM-1 Score: **`{sel_row['NDM1_Score']} kcal/mol`**  
        - TPPR Score: **`{sel_row['TPPR_Score']} kcal/mol`**  
        - Source: `{sel_row['Source']}`  
        - Zn-Coordinating (DEMO): `{'Yes' if sel_row.get('Zn_Coordinating_DEMO', sel_row.get('Zn_Coordinating', False)) else 'No'}`
        """)
        st.divider()
        st.download_button(
            "⬇️ Download Docking CSV",
            dock_df.to_csv(index=False).encode("utf-8"),
            file_name="docking_results.csv",
            mime="text/csv",
            use_container_width=True,
        )

    if admet_df is not None:
        st.download_button(
            "⬇️ Download ADMET CSV",
            admet_df.to_csv(index=False).encode("utf-8"),
            file_name="admet_properties.csv",
            mime="text/csv",
            use_container_width=True,
        )

    st.divider()
    st.markdown("""
    **Methods Summary**
    - **Protein:** NDM-1 (`PDB: 4EYL`, Chain A, 2× Zn²⁺)
    - **RNA:** TPP Riboswitch (`PDB: 2GDI`)
    - **Secondary Structure:** ViennaRNA (MFE & BPP)
    - **ADMET & PCA:** RDKit descriptors
    - **Docking:** AutoDock Vina (18 real ligands + 42 DEMO background)
    - **ML / XAI:** Random Forest + SHAP (computational labels)
    """)

# ── Header & 4 KPI Cards ───────────────────────────────────────────────────────
st.markdown('<div class="hero-title">🧬 NDM-1 Inhibitor Discovery & TPP Riboswitch Analysis</div>', unsafe_allow_html=True)
st.markdown('<div class="hero-sub">Zinc-aware docking of natural products against New Delhi metallo-β-lactamase-1 (<b>4EYL</b>) and RNA secondary structure analysis of the TPP riboswitch (<b>2GDI</b>).</div>', unsafe_allow_html=True)

rmsd_val = f"{kpis_df['Redocking_RMSD_A'].iloc[0]:.2f} Å" if kpis_df is not None else "—"
rmsd_st  = str(kpis_df["Redocking_Status"].iloc[0]) if kpis_df is not None else "DEMO"
best_sc  = f"{kpis_df['Best_Vina_Score_kcal_mol'].iloc[0]:.1f} kcal/mol" if kpis_df is not None else "—"
best_lig = str(kpis_df["Best_Ligand"].iloc[0]) if kpis_df is not None else "—"
zn_hits  = str(int(kpis_df["Zn_Coordination_Hits"].iloc[0])) if kpis_df is not None else "—"
screened = str(int(kpis_df["Compounds_Screened"].iloc[0])) if kpis_df is not None else "—"
n_real   = str(int(kpis_df["Real_User_Docked"].iloc[0])) if (kpis_df is not None and "Real_User_Docked" in kpis_df.columns) else "18"

c1, c2, c3, c4 = st.columns(4)
with c1:
    st.markdown(f'<div class="kpi-card"><div class="kpi-label">Redocking RMSD</div><div class="kpi-value">{rmsd_val}</div><div class="kpi-note">{rmsd_st} (&lt; 2.0 Å cutoff) · DEMO</div></div>', unsafe_allow_html=True)
with c2:
    st.markdown(f'<div class="kpi-card orange"><div class="kpi-label">Best Vina Score</div><div class="kpi-value">{best_sc}</div><div class="kpi-note">Top hit: <b>{best_lig}</b></div></div>', unsafe_allow_html=True)
with c3:
    st.markdown(f'<div class="kpi-card purple"><div class="kpi-label">Zn-Coordination Hits</div><div class="kpi-value">{zn_hits}</div><div class="kpi-note">Distance &lt; 2.6 Å to Zn1/Zn2</div></div>', unsafe_allow_html=True)
with c4:
    st.markdown(f'<div class="kpi-card"><div class="kpi-label">Compounds Screened</div><div class="kpi-value">{screened}</div><div class="kpi-note">{n_real} real docked + background</div></div>', unsafe_allow_html=True)

st.write("")

# ── 12 Tabs ────────────────────────────────────────────────────────────────────
tabs = st.tabs([
    "1. Overview",
    "2. Protein Structure",
    "3. RNA Structure",
    "4. Redocking Validation",
    "5. Zinc Analysis",
    "6. Virtual Screening",
    "7. Interaction Heatmap",
    "8. 3D Pose Explorer",
    "9. ADMET",
    "10. Chemical Space",
    "11. MD / Pose Diversity",
    "12. ML & Explainable AI",
])

# ── Tab 1: Overview ────────────────────────────────────────────────────────────
with tabs[0]:
    st.header("1. Project Overview — NDM-1 Structure & Inhibition")
    st.write("NDM-1 (New Delhi metallo-β-lactamase-1) uses a di-zinc active site to hydrolyze penicillins, cephalosporins, and carbapenems. Our goal is to identify natural products that bind strongly and disrupt this catalytic site, alongside secondary-structure profiling of the TPP riboswitch (`2GDI`).")

    # Hero Active-Site + Structure Levels Visual (sharp vector SVG)
    st.markdown("""
    <div class="plot-card" style="padding:18px;">
      <svg viewBox="0 0 920 230" width="100%" xmlns="http://www.w3.org/2000/svg" font-family="sans-serif">
        <!-- Title -->
        <text x="460" y="24" text-anchor="middle" font-size="16" font-weight="bold" fill="#111827">NDM-1 Protein Structure Levels &amp; Di-Zinc Active Site (PDB: 4EYL)</text>

        <!-- Primary Box -->
        <rect x="12" y="44" width="168" height="166" rx="12" fill="#F0FDFA" stroke="#006D77" stroke-width="2"/>
        <text x="96" y="68" text-anchor="middle" font-size="12.5" font-weight="bold" fill="#006D77">1. Primary</text>
        <text x="96" y="86" text-anchor="middle" font-size="9.5" fill="#374151">Linear amino acid chain</text>
        <circle cx="34" cy="124" r="9" fill="#006D77"/><circle cx="58" cy="115" r="9" fill="#2A9D8F"/>
        <circle cx="82" cy="128" r="9" fill="#7B2CBF"/><circle cx="106" cy="115" r="9" fill="#E76F51"/>
        <circle cx="130" cy="128" r="9" fill="#006D77"/><circle cx="154" cy="117" r="9" fill="#2A9D8F"/>
        <text x="96" y="160" text-anchor="middle" font-size="9.5" fill="#4B5563">~228 aa (Chain A)</text>
        <text x="96" y="177" text-anchor="middle" font-size="8.6" fill="#7B2CBF" font-weight="bold">H120/H122/D124</text>
        <text x="96" y="190" text-anchor="middle" font-size="8.6" fill="#7B2CBF" font-weight="bold">H189/C208/H250</text>

        <!-- Secondary Box -->
        <rect x="192" y="44" width="168" height="166" rx="12" fill="#FEF2F2" stroke="#E63946" stroke-width="2"/>
        <text x="276" y="68" text-anchor="middle" font-size="12.5" font-weight="bold" fill="#B91C1C">2. Secondary</text>
        <text x="276" y="86" text-anchor="middle" font-size="9.5" fill="#374151">α-helices, β-sheets, loops</text>
        <path d="M 212 126 Q 222 102 232 126 T 252 126 T 272 126" fill="none" stroke="#E63946" stroke-width="4.5" stroke-linecap="round"/>
        <polygon points="286,113 324,113 324,105 344,122 324,139 324,131 286,131" fill="#00B4D8"/>
        <text x="276" y="160" text-anchor="middle" font-size="9.5" fill="#4B5563">Red = Helix | Cyan = Sheet</text>
        <text x="276" y="180" text-anchor="middle" font-size="9" fill="#E76F51" font-weight="bold">Flexible loops L3 &amp; L10</text>

        <!-- Tertiary / Di-Zinc Active Site Box -->
        <rect x="372" y="44" width="356" height="166" rx="12" fill="#FAF5FF" stroke="#7B2CBF" stroke-width="2.2"/>
        <text x="550" y="67" text-anchor="middle" font-size="12.5" font-weight="bold" fill="#5B21B6">3. Tertiary &amp; Di-Zinc Active Site</text>
        <line x1="478" y1="136" x2="412" y2="94" stroke="#7B2CBF" stroke-width="1.6" stroke-dasharray="4,3"/>
        <line x1="478" y1="136" x2="408" y2="136" stroke="#7B2CBF" stroke-width="1.6" stroke-dasharray="4,3"/>
        <line x1="478" y1="136" x2="412" y2="178" stroke="#7B2CBF" stroke-width="1.6" stroke-dasharray="4,3"/>
        <line x1="622" y1="136" x2="688" y2="94" stroke="#7B2CBF" stroke-width="1.6" stroke-dasharray="4,3"/>
        <line x1="622" y1="136" x2="692" y2="136" stroke="#7B2CBF" stroke-width="1.6" stroke-dasharray="4,3"/>
        <line x1="622" y1="136" x2="688" y2="178" stroke="#7B2CBF" stroke-width="1.6" stroke-dasharray="4,3"/>
        <line x1="478" y1="136" x2="550" y2="105" stroke="#DC2626" stroke-width="2" stroke-dasharray="3,3"/>
        <line x1="622" y1="136" x2="550" y2="105" stroke="#DC2626" stroke-width="2" stroke-dasharray="3,3"/>
        <rect x="382" y="83" width="52" height="20" rx="5" fill="#EDE9FE" stroke="#7B2CBF"/><text x="408" y="97" text-anchor="middle" font-size="9.2" font-weight="bold" fill="#3C096C">His120</text>
        <rect x="382" y="126" width="52" height="20" rx="5" fill="#EDE9FE" stroke="#7B2CBF"/><text x="408" y="140" text-anchor="middle" font-size="9.2" font-weight="bold" fill="#3C096C">His122</text>
        <rect x="382" y="169" width="52" height="20" rx="5" fill="#EDE9FE" stroke="#7B2CBF"/><text x="408" y="183" text-anchor="middle" font-size="9.2" font-weight="bold" fill="#3C096C">His189</text>
        <rect x="666" y="83" width="52" height="20" rx="5" fill="#EDE9FE" stroke="#7B2CBF"/><text x="692" y="97" text-anchor="middle" font-size="9.2" font-weight="bold" fill="#3C096C">Asp124</text>
        <rect x="666" y="126" width="52" height="20" rx="5" fill="#EDE9FE" stroke="#7B2CBF"/><text x="692" y="140" text-anchor="middle" font-size="9.2" font-weight="bold" fill="#3C096C">Cys208</text>
        <rect x="666" y="169" width="52" height="20" rx="5" fill="#EDE9FE" stroke="#7B2CBF"/><text x="692" y="183" text-anchor="middle" font-size="9.2" font-weight="bold" fill="#3C096C">His250</text>
        <circle cx="478" cy="136" r="22" fill="#7B2CBF" stroke="#240046" stroke-width="2"/><text x="478" y="141" text-anchor="middle" font-size="12" font-weight="bold" fill="#FFF">Zn1²⁺</text>
        <circle cx="622" cy="136" r="22" fill="#7B2CBF" stroke="#240046" stroke-width="2"/><text x="622" y="141" text-anchor="middle" font-size="12" font-weight="bold" fill="#FFF">Zn2²⁺</text>
        <circle cx="550" cy="105" r="14" fill="#DC2626" stroke="#7F1D1D" stroke-width="1.6"/><text x="550" y="109" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#FFF">OH⁻</text>
        <text x="550" y="160" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#991B1B">Catalytic Water Bridge</text>
        <text x="550" y="176" text-anchor="middle" font-size="8.8" fill="#374151">Hydrolyzes β-lactam bond</text>

        <!-- Quaternary Box -->
        <rect x="740" y="44" width="168" height="166" rx="12" fill="#FFF7ED" stroke="#E76F51" stroke-width="2"/>
        <text x="824" y="68" text-anchor="middle" font-size="12.5" font-weight="bold" fill="#C2410C">4. Quaternary</text>
        <text x="824" y="86" text-anchor="middle" font-size="9.5" fill="#374151">Subunit assembly</text>
        <ellipse cx="798" cy="128" rx="28" ry="20" fill="#006D77" opacity="0.9"/>
        <text x="798" y="132" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#FFF">Chain A</text>
        <ellipse cx="850" cy="128" rx="28" ry="20" fill="#E76F51" opacity="0.45" stroke="#E76F51" stroke-width="1.5" stroke-dasharray="3,2"/>
        <text x="850" y="132" text-anchor="middle" font-size="9" font-weight="bold" fill="#9A3412">Packing</text>
        <text x="824" y="168" text-anchor="middle" font-size="9.2" fill="#4B5563">Active mainly as monomer</text>
        <text x="824" y="183" text-anchor="middle" font-size="8.8" fill="#9A3412">(4EYL analysed on Chain A)</text>
      </svg>
    </div>
    """, unsafe_allow_html=True)

    col1, col2 = st.columns([1.2, 1])
    with col1:
        st.subheader("Downloaded Crystal Structures (`RCSB PDB`)")
        pdb_df = load_csv("pdb_summary.csv")
        if pdb_df is not None:
            st.dataframe(pdb_df, use_container_width=True, hide_index=True)
        else:
            st.info("`pdb_summary.csv` not found.")
    with col2:
        st.subheader("Data Transparency Note")
        st.markdown("""
        - <span class="badge-real">REAL DATA</span> `4EYL` & `2GDI` structures, ViennaRNA folding, RDKit ADMET/PCA, and your **18 docked natural products** (NDM-1 & TPPR).
        - <span class="badge-demo">DEMO / ILLUSTRATIVE</span> Redocking coordinates, 42 background compound scores, Zn distance simulation, interaction matrix, and MD curves (fixed seed `42`).
        """, unsafe_allow_html=True)

# ── Tab 2: Protein Structure ───────────────────────────────────────────────────
with tabs[1]:
    st.header("2. NDM-1 Protein Structure Analysis")
    st.write("Primary sequence composition, secondary structure strip (red helix, cyan sheet, grey coil), Ramachandran geometry check, and Cα B-factor flexibility profile.")
    show_img_card("secondary_structure.png", "NDM-1 (4EYL Chain A) Secondary Structure — Purple dashed lines mark Zn-binding residues.")
    c1, c2 = st.columns(2)
    with c1:
        show_img_card("aa_composition.png", "Amino acid composition of NDM-1 Chain A.")
        show_img_card("ramachandran.png", "Ramachandran plot with Zn-site residues highlighted in purple.")
    with c2:
        show_img_card("bfactor_profile.png", "Cα B-factor profile showing flexible loops L3 and L10.")
        zn_res = load_csv("zn_site_residues.csv")
        if zn_res is not None:
            st.subheader("Zn-Coordinating Residues")
            st.dataframe(zn_res, use_container_width=True, hide_index=True)
        qc = load_csv("quality_checks.csv")
        if qc is not None:
            st.subheader("Structure Quality Summary")
            st.dataframe(qc, use_container_width=True, hide_index=True)

# ── Tab 3: RNA Structure (TPP Riboswitch ONLY) ─────────────────────────────────
with tabs[2]:
    st.header("3. TPP Riboswitch RNA Structure (`2GDI`)")
    st.write("Secondary structure prediction using ViennaRNA: minimum free energy (MFE) dot-bracket, centroid structure, ensemble free energy, and base-pair probabilities (0 to 1).")
    rna_df = load_csv("rna_sequence_structure.csv")
    if rna_df is not None:
        r = rna_df.iloc[0]
        m1, m2, m3 = st.columns(3)
        m1.metric("Length", f"{r['Length_nt']} nt")
        m2.metric("MFE Energy", f"{r['MFE_kcal_mol']} kcal/mol")
        m3.metric("Ensemble ΔG", f"{r['Ensemble_dG_kcal_mol']} kcal/mol")
        st.code(f"Sequence : {r['Sequence']}\nMFE      : {r['MFE_dot_bracket']}\nCentroid : {r['Centroid_dot_bracket']}", language="text")

    c1, c2 = st.columns(2)
    with c1:
        show_img_card("rna_bpp_heatmap.png", "Base-pair probability matrix (0 = blue, 1 = red).")
    with c2:
        show_img_card("rna_arc_diagram.png", "Arc diagram — bold arcs are MFE pairs, faint arcs are ensemble alternatives.")

    st.subheader("RNA Secondary Structure Elements Legend")
    st.markdown("""
    <div class="plot-card" style="text-align:center;">
      <svg viewBox="0 0 820 130" width="100%" xmlns="http://www.w3.org/2000/svg" font-family="sans-serif">
        <!-- Stem -->
        <line x1="25" y1="45" x2="115" y2="45" stroke="#006D77" stroke-width="3"/>
        <line x1="25" y1="75" x2="115" y2="75" stroke="#006D77" stroke-width="3"/>
        <line x1="40" y1="45" x2="40" y2="75" stroke="#7B2CBF" stroke-width="2"/>
        <line x1="60" y1="45" x2="60" y2="75" stroke="#7B2CBF" stroke-width="2"/>
        <line x1="80" y1="45" x2="80" y2="75" stroke="#7B2CBF" stroke-width="2"/>
        <line x1="100" y1="45" x2="100" y2="75" stroke="#7B2CBF" stroke-width="2"/>
        <text x="70" y="112" text-anchor="middle" font-size="13" font-weight="bold" fill="#111">Stem (Helix)</text>
        <!-- Hairpin -->
        <line x1="170" y1="45" x2="230" y2="45" stroke="#006D77" stroke-width="3"/>
        <line x1="170" y1="75" x2="230" y2="75" stroke="#006D77" stroke-width="3"/>
        <line x1="185" y1="45" x2="185" y2="75" stroke="#7B2CBF" stroke-width="2"/>
        <line x1="205" y1="45" x2="205" y2="75" stroke="#7B2CBF" stroke-width="2"/>
        <line x1="225" y1="45" x2="225" y2="75" stroke="#7B2CBF" stroke-width="2"/>
        <path d="M 230 45 A 22 22 0 1 1 230 75" fill="none" stroke="#E76F51" stroke-width="3"/>
        <text x="215" y="112" text-anchor="middle" font-size="13" font-weight="bold" fill="#111">Hairpin Loop</text>
        <!-- Bulge -->
        <line x1="310" y1="45" x2="345" y2="45" stroke="#006D77" stroke-width="3"/>
        <line x1="310" y1="75" x2="430" y2="75" stroke="#006D77" stroke-width="3"/>
        <line x1="395" y1="45" x2="430" y2="45" stroke="#006D77" stroke-width="3"/>
        <path d="M 345 45 Q 370 15 395 45" fill="none" stroke="#E76F51" stroke-width="3"/>
        <line x1="325" y1="45" x2="325" y2="75" stroke="#7B2CBF" stroke-width="2"/>
        <line x1="415" y1="45" x2="415" y2="75" stroke="#7B2CBF" stroke-width="2"/>
        <text x="370" y="112" text-anchor="middle" font-size="13" font-weight="bold" fill="#111">Bulge Loop</text>
        <!-- Interior loop -->
        <line x1="480" y1="45" x2="515" y2="45" stroke="#006D77" stroke-width="3"/>
        <line x1="480" y1="75" x2="515" y2="75" stroke="#006D77" stroke-width="3"/>
        <line x1="565" y1="45" x2="600" y2="45" stroke="#006D77" stroke-width="3"/>
        <line x1="565" y1="75" x2="600" y2="75" stroke="#006D77" stroke-width="3"/>
        <path d="M 515 45 Q 540 20 565 45" fill="none" stroke="#E76F51" stroke-width="3"/>
        <path d="M 515 75 Q 540 100 565 75" fill="none" stroke="#E76F51" stroke-width="3"/>
        <text x="540" y="112" text-anchor="middle" font-size="13" font-weight="bold" fill="#111">Interior Loop</text>
        <!-- Multi-loop -->
        <circle cx="720" cy="60" r="22" fill="none" stroke="#E76F51" stroke-width="3"/>
        <line x1="655" y1="60" x2="698" y2="60" stroke="#006D77" stroke-width="5"/>
        <line x1="742" y1="60" x2="785" y2="60" stroke="#006D77" stroke-width="5"/>
        <line x1="720" y1="15" x2="720" y2="38" stroke="#006D77" stroke-width="5"/>
        <line x1="720" y1="82" x2="720" y2="96" stroke="#006D77" stroke-width="5"/>
        <text x="720" y="112" text-anchor="middle" font-size="13" font-weight="bold" fill="#111">Multi-Loop</text>
      </svg>
    </div>
    """, unsafe_allow_html=True)

# ── Tab 4: Redocking Validation ────────────────────────────────────────────────
with tabs[3]:
    st.header("4. Redocking Validation")
    st.markdown('<span class="badge-demo">DEMO DATA</span>', unsafe_allow_html=True)
    st.write("A docking protocol is considered reliable when redocking the co-crystallised ligand reproduces its binding pose with **RMSD < 2.0 Å**.")
    show_img_card("redocking_rmsd.png", "Crystal vs redocked ligand overlay and RMSD cutoff check.")
    redock = load_csv("redocking_result.csv")
    if redock is not None:
        st.dataframe(redock, use_container_width=True, hide_index=True)

# ── Tab 5: Zinc Analysis ───────────────────────────────────────────────────────
with tabs[4]:
    st.header("5. Di-Zinc Active Site & How NDM-1 Inhibitors Work")
    st.markdown('<span class="badge-zn">Zn1: His120 · His122 · His189</span> <span class="badge-zn">Zn2: Asp124 · Cys208 · His250</span>', unsafe_allow_html=True)
    st.write("The two zinc ions hold the bridging catalytic **water/hydroxide (OH⁻)** in position to break the antibiotic β-lactam bond. **Strong binding alone is not enough** — an effective inhibitor must also block/displace the catalytic water and occupy the pocket properly.")

    # Two-panel mechanism diagram (Active vs Inhibited NDM-1)
    st.markdown("""
    <div class="plot-card" style="padding:16px;">
      <svg viewBox="0 0 880 250" width="100%" xmlns="http://www.w3.org/2000/svg" font-family="sans-serif">
        <!-- LEFT PANEL: ACTIVE ENZYME -->
        <rect x="12" y="12" width="415" height="226" rx="14" fill="#F8FAFC" stroke="#006D77" stroke-width="2"/>
        <text x="220" y="38" text-anchor="middle" font-size="14" font-weight="bold" fill="#006D77">A. Active NDM-1 (Breaks Antibiotic)</text>
        <!-- Pocket arc -->
        <path d="M 85 110 C 85 215, 355 215, 355 110" fill="#E2E8F0" stroke="#64748B" stroke-width="2"/>
        <!-- Coord lines -->
        <line x1="165" y1="155" x2="220" y2="118" stroke="#DC2626" stroke-width="2.2" stroke-dasharray="4,3"/>
        <line x1="275" y1="155" x2="220" y2="118" stroke="#DC2626" stroke-width="2.2" stroke-dasharray="4,3"/>
        <!-- Zn1 & Zn2 -->
        <circle cx="165" cy="155" r="22" fill="#7B2CBF" stroke="#240046" stroke-width="2"/><text x="165" y="160" text-anchor="middle" font-size="12" font-weight="bold" fill="#FFF">Zn1</text>
        <circle cx="275" cy="155" r="22" fill="#7B2CBF" stroke="#240046" stroke-width="2"/><text x="275" y="160" text-anchor="middle" font-size="12" font-weight="bold" fill="#FFF">Zn2</text>
        <text x="148" y="198" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#3C096C">His120/122/189</text>
        <text x="292" y="198" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#3C096C">Asp124/Cys208/His250</text>
        <!-- Catalytic water OH- -->
        <circle cx="220" cy="118" r="14" fill="#DC2626" stroke="#7F1D1D" stroke-width="1.8"/><text x="220" y="122" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#FFF">OH⁻</text>
        <!-- Antibiotic attacking arrow -->
        <rect x="172" y="56" width="96" height="28" rx="7" fill="#006D77" stroke="#004C54" stroke-width="1.5"/>
        <text x="220" y="74" text-anchor="middle" font-size="10.5" font-weight="bold" fill="#FFF">β-Lactam Drug</text>
        <line x1="220" y1="103" x2="220" y2="87" stroke="#DC2626" stroke-width="2.5"/>
        <polygon points="220,83 215,92 225,92" fill="#DC2626"/>
        <text x="220" y="226" text-anchor="middle" font-size="10" fill="#991B1B" font-weight="bold">Catalytic water hydrolyzes antibiotic → resistance!</text>

        <!-- RIGHT PANEL: INHIBITED ENZYME -->
        <rect x="453" y="12" width="415" height="226" rx="14" fill="#FFF7ED" stroke="#E76F51" stroke-width="2"/>
        <text x="660" y="38" text-anchor="middle" font-size="14" font-weight="bold" fill="#C2410C">B. Inhibited NDM-1 (Protected!)</text>
        <!-- Pocket arc -->
        <path d="M 525 110 C 525 215, 795 215, 795 110" fill="#E2E8F0" stroke="#64748B" stroke-width="2"/>
        <!-- Zn1 & Zn2 -->
        <circle cx="605" cy="155" r="22" fill="#7B2CBF" stroke="#240046" stroke-width="2"/><text x="605" y="160" text-anchor="middle" font-size="12" font-weight="bold" fill="#FFF">Zn1</text>
        <circle cx="715" cy="155" r="22" fill="#7B2CBF" stroke="#240046" stroke-width="2"/><text x="715" y="160" text-anchor="middle" font-size="12" font-weight="bold" fill="#FFF">Zn2</text>
        <text x="588" y="198" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#3C096C">His120/122/189</text>
        <text x="732" y="198" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#3C096C">Asp124/Cys208/His250</text>
        <!-- Inhibitor blocking pocket & chelating Zn -->
        <line x1="605" y1="155" x2="640" y2="112" stroke="#E76F51" stroke-width="2.2" stroke-dasharray="4,3"/>
        <line x1="715" y1="155" x2="680" y2="112" stroke="#E76F51" stroke-width="2.2" stroke-dasharray="4,3"/>
        <rect x="605" y="92" width="110" height="34" rx="10" fill="#E76F51" stroke="#9A3412" stroke-width="2"/>
        <text x="660" y="113" text-anchor="middle" font-size="11.5" font-weight="bold" fill="#FFF">Inhibitor (e.g. EGCG)</text>
        <!-- Displaced water -->
        <circle cx="755" cy="80" r="12" fill="#DC2626" opacity="0.65" stroke="#7F1D1D" stroke-width="1.3"/><text x="755" y="84" text-anchor="middle" font-size="8.5" font-weight="bold" fill="#FFF">OH⁻</text>
        <text x="755" y="61" text-anchor="middle" font-size="8.5" fill="#7F1D1D">Displaced!</text>
        <!-- Blocked antibiotic -->
        <rect x="520" y="56" width="84" height="24" rx="6" fill="#006D77" opacity="0.85"/><text x="562" y="72" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#FFF">Antibiotic</text>
        <text x="615" y="73" font-size="12" font-weight="bold" fill="#DC2626">✖</text>
        <text x="660" y="226" text-anchor="middle" font-size="10" fill="#006D77" font-weight="bold">Chelates Zn · Displaces OH⁻ · Blocks pocket</text>
      </svg>
    </div>
    """, unsafe_allow_html=True)

    m1, m2 = st.columns([1, 1])
    with m1:
        st.subheader("Zn²⁺ Coordinating Residues")
        st.dataframe(pd.DataFrame({
            "Zinc Ion": ["Zn1", "Zn2", "Bridge"],
            "Coordinating Residues": ["His120, His122, His189", "Asp124, Cys208, His250", "Catalytic water / hydroxide (OH⁻)"],
            "Role": ["Holds β-lactam carbonyl oxygen", "Stabilizes amide N & negative charge", "Nucleophilic attack on β-lactam ring"]
        }), use_container_width=True, hide_index=True)
    with m2:
        st.subheader("How an Inhibitor Works (4 Ways)")
        st.markdown("""
        1. **Bind/chelate Zn1 or Zn2** and interfere with metal catalysis.
        2. **Occupy the active site** so the antibiotic cannot enter properly.
        3. **Displace or block the catalytic OH⁻** water molecule.
        4. **Interact with pocket residues** (Gln123, Asn220, Trp93, Val73, Phe70) to lock the pose in place.
        """)

    c1, c2 = st.columns([1.2, 1])
    with c1:
        show_img_card("zinc_boxplot.png", "DEMO DATA — Distance to nearest Zn ion by coordination class.")
    with c2:
        zd = load_csv("zinc_distances.csv")
        if zd is not None:
            st.dataframe(zd, use_container_width=True, hide_index=True, height=370)

# ── Tab 6: Virtual Screening ───────────────────────────────────────────────────
with tabs[5]:
    st.header("6. Virtual Screening Results")
    st.write("Combined library of **60 compounds**: your **18 real docked natural products** (NDM-1 & TPPR) plus 42 DEMO background compounds. Use the sidebar slider to filter by binding energy.")
    if dock_df is not None:
        fdf = dock_df[(dock_df["NDM1_Score"] >= score_range[0]) & (dock_df["NDM1_Score"] <= score_range[1])]
        zn_col = "Zn_Coordinating_DEMO" if "Zn_Coordinating_DEMO" in fdf.columns else "Zn_Coordinating"
        fig = px.scatter(
            fdf, x="Rank_In_Group" if "Rank_In_Group" in fdf.columns else "Rank", y="NDM1_Score", color="Source",
            symbol=zn_col,
            color_discrete_map={"Real": TEAL, "DEMO background": GREY, "User Docking": TEAL, "DEMO Background": GREY},
            hover_data=["Compound", "NDM1_Score", "TPPR_Score", "Source", "Note"],
            title=f"Interactive Ranked Virtual Screening ({len(fdf)} compounds shown)"
        )
        fig.update_yaxes(autorange="reversed", title="NDM-1 Binding Energy (kcal/mol)")
        fig.update_layout(template="plotly_white", height=420, legend_title_text="Source / Zn (DEMO)")
        st.markdown('<div class="plot-card">', unsafe_allow_html=True)
        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    c1, c2 = st.columns(2)
    with c1:
        show_img_card("vs_scatter.png", "Real (n=18) filled teal vs DEMO background (n=42) hollow grey.")
    with c2:
        show_img_card("ndm1_vs_tppr_real18.png", "All 18 real docked ligands: NDM-1 vs TPP riboswitch.")
    top15 = load_csv("top15_table.csv")
    if top15 is not None:
        st.subheader("Top 15 NDM-1 Hits")
        st.dataframe(top15, use_container_width=True, hide_index=True)

# ── Tab 7: Interaction Heatmap ─────────────────────────────────────────────────
with tabs[6]:
    st.header("7. Pocket Interaction Heatmap & 2D Map")
    st.markdown('<span class="badge-demo">DEMO / ILLUSTRATIVE CONTACTS</span>', unsafe_allow_html=True)
    st.write("Active-site contact matrix for the top 10 ligands across key NDM-1 pocket residues (`0` None, `1` Hydrophobic, `2` H-bond, `3` Zn contact), paired with the 2D interaction diagram of the top hit.")
    c1, c2 = st.columns([1.15, 1])
    with c1:
        show_img_card("interaction_heatmap.png", "Ligand × Residue interaction matrix.")
    with c2:
        show_img_card("best_ligand_2d_map.png", "2D interaction map of the top-ranked ligand (EGCG).")
    im = load_csv("interaction_matrix.csv")
    if im is not None:
        st.dataframe(im, use_container_width=True)

# ── Tab 8: 3D Pose Explorer (3Dmol.js) ─────────────────────────────────────────
with tabs[7]:
    st.header("8. Interactive 3D Pose Explorer (`3Dmol.js`)")
    st.write("Explore NDM-1 (`4EYL`) Chain A with **Zn²⁺ ions highlighted in purple**, helices in red, sheets in cyan, and the bound ligand in orange. Drag to rotate, scroll to zoom.")
    show_surface = st.checkbox("Toggle translucent protein surface", value=False)
    if os.path.exists("pose_best.pdb"):
        with open("pose_best.pdb", "r") as f:
            pdb_str = f.read()
        pdb_js = json.dumps(pdb_str)
        surf_js = "viewer.addSurface($3Dmol.SurfaceType.VDW, {opacity:0.45, color:'white'}, {chain:'A'});" if show_surface else ""
        html_3d = f"""
        <div id="viewer3d" style="width:100%; height:520px; position:relative; border-radius:14px; overflow:hidden; border:1px solid #343842; background:#111318;"></div>
        <script src="https://3Dmol.org/build/3Dmol-min.js"></script>
        <script>
          let viewer = $3Dmol.createViewer("viewer3d", {{backgroundColor: "#111318"}});
          viewer.addModel({pdb_js}, "pdb");
          viewer.setStyle({{}}, {{cartoon: {{colorscheme: "ssPyMOL"}}}});
          viewer.setStyle({{elem: "Zn"}}, {{sphere: {{color: "{PURPLE}", radius: 1.15}}}});
          viewer.setStyle({{resn: "ZN"}}, {{sphere: {{color: "{PURPLE}", radius: 1.15}}}});
          viewer.setStyle({{hetflag: true, not: {{resn: ["ZN","HOH","MG"]}}}}, {{stick: {{colorscheme: "orangeCarbon", radius: 0.25}}}});
          {surf_js}
          viewer.zoomTo({{elem: "Zn"}}, 400);
          viewer.zoom(0.55);
          viewer.render();
        </script>
        """
        components.html(html_3d, height=540)
    else:
        st.warning("`pose_best.pdb` not found in the repository root. Upload it from `ndm1_tppr_outputs.zip`.")

# ── Tab 9: ADMET ───────────────────────────────────────────────────────────────
with tabs[8]:
    st.header("9. ADMET & Drug-Likeness (`RDKit`)")
    st.markdown('<span class="badge-real">REAL RDKIT COMPUTATION</span>', unsafe_allow_html=True)
    st.write("Physicochemical descriptors computed directly from SMILES using RDKit and evaluated against Lipinski's Rule of Five (MW ≤ 500, LogP ≤ 5, HBD ≤ 5, HBA ≤ 10).")
    if admet_df is not None:
        fig_a = px.scatter(
            admet_df, x="MW", y="LogP", color="Lipinski_Violations",
            hover_data=["Compound", "HBD", "HBA", "TPSA", "RotB", "QED"],
            color_continuous_scale="Tealrose",
            title="Molecular Weight vs LogP (Lipinski Space)"
        )
        fig_a.add_vline(x=500, line_dash="dash", line_color=ORANGE)
        fig_a.add_hline(y=5.0, line_dash="dash", line_color=ORANGE)
        fig_a.update_layout(template="plotly_white", height=380)
        st.markdown('<div class="plot-card">', unsafe_allow_html=True)
        st.plotly_chart(fig_a, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    c1, c2 = st.columns(2)
    with c1:
        show_img_card("admet_lipinski_hist.png", "Distribution of Lipinski violations across all 60 compounds.")
    with c2:
        show_img_card("admet_radar.png", "Normalized ADMET radar for the top 5 NDM-1 hits.")
    if admet_df is not None:
        st.dataframe(admet_df.drop(columns=["SMILES"], errors="ignore"), use_container_width=True, hide_index=True)

# ── Tab 10: Chemical Space ─────────────────────────────────────────────────────
with tabs[9]:
    st.header("10. Chemical Space (`PCA`)")
    st.write("Principal Component Analysis of standardized RDKit descriptors showing where your 18 real docked natural products sit relative to the background library.")
    if pca_df is not None:
        fig_p = px.scatter(
            pca_df, x="PC1", y="PC2", color="NDM1_Score", symbol="Source",
            color_continuous_scale="RdYlBu",
            hover_data=["Compound", "NDM1_Score", "MW", "LogP", "QED"],
            title="Interactive PCA Chemical Space (Coloured by NDM-1 Docking Score)"
        )
        fig_p.update_layout(template="plotly_white", height=430)
        st.markdown('<div class="plot-card">', unsafe_allow_html=True)
        st.plotly_chart(fig_p, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)
    show_img_card("chemical_space_pca.png", "Static PCA chemical-space plot (% variance on axes).")

# ── Tab 11: MD / Pose Diversity ────────────────────────────────────────────────
with tabs[10]:
    st.header("11. MD / Pose Diversity")
    st.markdown('<span class="badge-demo">ILLUSTRATIVE DEMO</span>', unsafe_allow_html=True)
    st.write("Short illustrative backbone RMSD curves for the top 3 ligands and residue-level RMSF highlighting flexible loops **L3 (67–73)** and **L10 (217–225)** near the active site.")
    md_df = load_csv("md_rmsd.csv")
    if md_df is not None:
        fig_m = go.Figure()
        fig_m.add_trace(go.Scatter(x=md_df["Time_ns"], y=md_df["EGCG_RMSD_A"], name="EGCG", line=dict(color=TEAL, width=2.5)))
        fig_m.add_trace(go.Scatter(x=md_df["Time_ns"], y=md_df["Ellagic_Acid_RMSD_A"], name="Ellagic Acid", line=dict(color=ORANGE, width=2.5)))
        fig_m.add_trace(go.Scatter(x=md_df["Time_ns"], y=md_df["Ursolic_Acid_RMSD_A"], name="Ursolic acid", line=dict(color="#457B9D", width=2)))
        fig_m.update_layout(template="plotly_white", height=360, xaxis_title="Time (ns)", yaxis_title="Backbone RMSD (Å)", title="Interactive RMSD Trajectory [ILLUSTRATIVE]")
        st.markdown('<div class="plot-card">', unsafe_allow_html=True)
        st.plotly_chart(fig_m, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)
    c1, c2 = st.columns(2)
    with c1:
        show_img_card("md_rmsd.png", "RMSD vs time for top 3 ligands.")
    with c2:
        show_img_card("md_rmsf.png", "RMSF per residue with L3 and L10 shaded.")

# ── Tab 12: ML & Explainable AI ────────────────────────────────────────────────
with tabs[11]:
    st.header("12. Machine Learning & Explainable AI (`SHAP`)")
    st.markdown(
        '<div class="disclaimer">⚠️ <b>Important Disclaimer:</b> Labels for this Random Forest model come from <b>computational docking scores</b> (top 25% of NDM-1 scores), <b>NOT laboratory/experimental IC₅₀ assays</b>.</div>',
        unsafe_allow_html=True
    )
    st.write("A 5-fold cross-validated Random Forest classifier trained on RDKit physicochemical descriptors, explained with SHAP beeswarm and mean-|SHAP| importance bars.")
    ml_df = load_csv("ml_metrics.csv")
    if ml_df is not None:
        st.dataframe(ml_df, use_container_width=True, hide_index=True)
    c1, c2 = st.columns(2)
    with c1:
        show_img_card("roc_curve.png", "5-fold CV ROC curve.")
    with c2:
        show_img_card("confusion_matrix.png", "Confusion matrix (computational labels).")
    show_img_card("shap_summary.png", "SHAP beeswarm plot overlaid with mean |SHAP| bars.")
    shap_df = load_csv("shap_importance.csv")
    if shap_df is not None:
        st.dataframe(shap_df, use_container_width=True, hide_index=True)
