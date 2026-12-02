"""xTalk — polished Streamlit GUI with multi-FASTA support.

Run locally:
    streamlit run app.py
or double-click Launch_App.bat / packaged xTalk.exe on Windows.

The GUI takes a DIA-NN report folder/file and one or more FASTA files,
then writes output files into:
    <data_folder>/xTalk output/
"""
from __future__ import annotations

import json
import math
import sys
import time
import traceback
from pathlib import Path

import pandas as pd
import streamlit as st

# Local import — pipeline.py lives next to this file
sys.path.insert(0, str(Path(__file__).parent))
import pipeline  # noqa: E402

try:
    import tkinter as tk
    from tkinter import filedialog
    _TKINTER_OK = True
except ImportError:
    _TKINTER_OK = False


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

def asset_path(name: str) -> Path:
    return Path(__file__).parent / name


def pick_folder() -> str:
    if not _TKINTER_OK:
        return ""
    root = tk.Tk()
    root.withdraw()
    root.wm_attributes("-topmost", True)
    try:
        return filedialog.askdirectory(parent=root, title="Select DIA-NN data folder") or ""
    finally:
        root.destroy()



def pick_file(title: str, filetypes: list[tuple[str, str]]) -> str:
    if not _TKINTER_OK:
        return ""
    root = tk.Tk()
    root.withdraw()
    root.wm_attributes("-topmost", True)
    try:
        return filedialog.askopenfilename(parent=root, title=title, filetypes=filetypes) or ""
    finally:
        root.destroy()



def pick_files(title: str, filetypes: list[tuple[str, str]]) -> list[str]:
    if not _TKINTER_OK:
        return []
    root = tk.Tk()
    root.withdraw()
    root.wm_attributes("-topmost", True)
    try:
        files = filedialog.askopenfilenames(parent=root, title=title, filetypes=filetypes)
        return list(files) if files else []
    finally:
        root.destroy()



def parse_path_list(text: str) -> list[Path]:
    if not text.strip():
        return []
    normalized = text.replace(";", "\n")
    paths = []
    for raw in normalized.splitlines():
        p = raw.strip().strip('"').strip("'")
        if p:
            paths.append(Path(p))
    return paths



def merge_fasta_files(fasta_paths: list[Path], output_dir: Path) -> Path:
    if len(fasta_paths) == 1:
        return fasta_paths[0]

    merged = output_dir / "_merged_selected_fastas.fasta"
    with open(merged, "w", encoding="utf-8", errors="ignore") as fout:
        for i, fp in enumerate(fasta_paths, start=1):
            fout.write("\n")
            fout.write(f"; ---- FASTA source {i}: {fp.name} ----\n")
            with open(fp, "r", encoding="utf-8", errors="ignore") as fin:
                for line in fin:
                    fout.write(line)
                    if line and not line.endswith("\n"):
                        fout.write("\n")
    return merged



def human_size(path: Path) -> str:
    size_b = path.stat().st_size
    if size_b < 1024:
        return f"{size_b} B"
    if size_b < 1024 ** 2:
        return f"{size_b / 1024:.1f} KB"
    return f"{size_b / 1024 / 1024:.1f} MB"



def nice_status(ok: bool) -> str:
    return "Ready" if ok else "Waiting"


def cv_tier(cv):
    """Return (css_class, label) for a %CV value — used to color-code badges."""
    if cv is None:
        return "pill-mid", "n/a"
    if cv < 10:
        return "pill-good", "low variability"
    if cv < 20:
        return "pill-mid", "moderate"
    return "pill-poor", "high variability"


def impact_badge_class(label) -> str:
    """Map a Filter_impact label to a badge color class."""
    if not isinstance(label, str):
        return "pill-mid"
    l = label.lower()
    if "no change" in l or "minor" in l:
        return "pill-good"
    if "moderate" in l:
        return "pill-mid"
    if "major" in l:
        return "pill-poor"
    return "pill-mid"


def esc(value) -> str:
    """Light HTML-escaping for values inserted into custom markup."""
    return (
        str(value)
        .replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
    )


def read_output_table(path) -> pd.DataFrame:
    """Read an output table whether it's a .csv or a single-output .xlsx
    workbook (data lives on the 'Data' sheet)."""
    p = Path(path)
    if p.suffix.lower() in (".xlsx", ".xls"):
        xls = pd.ExcelFile(p)
        sheet = "Data" if "Data" in xls.sheet_names else xls.sheet_names[-1]
        return pd.read_excel(xls, sheet)
    return pd.read_csv(p)


# -----------------------------------------------------------------------------
# Session state
# -----------------------------------------------------------------------------

for key, default in {
    "data_path": "",
    "fasta_paths_text": "",
}.items():
    if key not in st.session_state:
        st.session_state[key] = default


# -----------------------------------------------------------------------------
# Page config + CSS
# -----------------------------------------------------------------------------

st.set_page_config(
    page_title="xTalk",
    page_icon="🔬",
    layout="wide",
    initial_sidebar_state="collapsed",
)

st.markdown(
    """
    <style>
    .main .block-container {
        max-width: 1240px;
        padding-top: 1.1rem;
        padding-bottom: 2.5rem;
    }
    .hero-shell {
        border-radius: 24px;
        padding: 1.15rem 1.2rem 1.15rem 1.2rem;
        background: linear-gradient(135deg, #ffffff 0%, #f6fbff 38%, #fbf7ff 72%, #fffaf4 100%);
        border: 1px solid rgba(110, 130, 170, 0.16);
        box-shadow: 0 12px 36px rgba(26, 38, 74, 0.08);
        margin-bottom: 1rem;
    }
    .hero-brand {
        margin: 0 0 0.18rem 0;
        line-height: 1.0;
        display: flex;
        align-items: baseline;
        gap: 0;
        flex-wrap: wrap;
    }
    .hero-brand-main {
        font-size: 2.45rem;
        font-weight: 900;
        letter-spacing: -0.04em;
        background: linear-gradient(110deg, #1a2650 0%, #2d4fa8 55%, #1a2650 100%);
        -webkit-background-clip: text;
        -webkit-text-fill-color: transparent;
        background-clip: text;
    }
    .hero-brand-accent {
        font-size: 2.45rem;
        font-weight: 900;
        letter-spacing: -0.04em;
        background: linear-gradient(110deg, #0ea9c0 0%, #15c7a8 100%);
        -webkit-background-clip: text;
        -webkit-text-fill-color: transparent;
        background-clip: text;
    }
    .hero-tagline {
        font-size: 0.85rem;
        font-weight: 600;
        letter-spacing: 0.10em;
        text-transform: uppercase;
        color: #6579a8;
        margin: 0.1rem 0 0.3rem 0;
    }
    .hero-subtitle {
        color: #55617d;
        font-size: 0.98rem;
        margin-top: 0.3rem;
        max-width: 760px;
        line-height: 1.5;
    }
    .mini-note {
        color: #6a7693;
        font-size: 0.82rem;
        margin-top: 0.3rem;
        letter-spacing: 0.01em;
    }
    .feature-pill {
        display: inline-block;
        padding: .32rem .72rem;
        margin: .18rem .34rem .18rem 0;
        border-radius: 999px;
        font-size: .82rem;
        font-weight: 700;
        color: #284274;
        background: #f0f6ff;
        border: 1px solid #d8e6ff;
    }
    .panel-card {
        background: #ffffff;
        border: 1px solid rgba(112, 126, 164, 0.14);
        border-radius: 18px;
        box-shadow: 0 6px 18px rgba(25, 37, 74, 0.05);
        padding: 1.05rem 1.15rem 1.1rem 1.15rem;
        margin-bottom: 1rem;
    }
    .step-heading {
        color: #1f2e5c;
        font-size: 1.12rem;
        font-weight: 800;
        margin-bottom: .35rem;
    }
    .subtle-text {
        color: #67738d;
        font-size: 0.92rem;
        margin-bottom: .7rem;
    }
    .rule-pill {
        display: inline-block;
        padding: .28rem .58rem;
        margin: .18rem .28rem .18rem 0;
        border-radius: 999px;
        font-size: .80rem;
        font-weight: 700;
        color: #ffffff;
        background: linear-gradient(135deg, #7d38bf 0%, #b3368a 100%);
    }
    .output-tag {
        display: inline-block;
        padding: .24rem .5rem;
        margin: .12rem .28rem .12rem 0;
        border-radius: 10px;
        font-size: .78rem;
        color: #334264;
        background: #f6f9ff;
        border: 1px solid #e0e8fa;
    }
    .stButton > button {
        border-radius: 12px !important;
        font-weight: 700 !important;
    }
    div[data-testid="stTextInput"] input, div[data-testid="stTextArea"] textarea, div[data-baseweb="select"] > div {
        border-radius: 12px !important;
    }
    div[data-testid="stMetric"] {
        background: #fbfdff;
        border: 1px solid rgba(112, 126, 164, 0.12);
        border-radius: 15px;
        padding: 0.85rem 1rem;
        box-shadow: 0 4px 14px rgba(25, 37, 74, 0.035);
    }
    .result-section-title {
        font-size: 1.0rem;
        font-weight: 800;
        color: #1f2e5c;
        margin: 0.2rem 0 0.6rem 0;
    }
    .cv-card {
        background: linear-gradient(160deg, #ffffff 0%, #f7fbff 100%);
        border: 1px solid rgba(112, 126, 164, 0.16);
        border-radius: 16px;
        padding: 0.9rem 0.8rem;
        text-align: center;
        box-shadow: 0 4px 14px rgba(25, 37, 74, 0.05);
    }
    .cv-card .gene-name {
        font-weight: 800;
        font-size: 1.05rem;
        color: #1f2e5c;
        letter-spacing: -0.01em;
    }
    .cv-card .cv-value {
        font-size: 1.65rem;
        font-weight: 800;
        margin: 0.18rem 0 0.3rem 0;
        color: #2b3a66;
    }
    .cv-card .cv-meta {
        font-size: 0.76rem;
        color: #7a86a3;
        margin-top: 0.35rem;
    }
    .pill-badge {
        display: inline-block;
        padding: 0.16rem 0.6rem;
        border-radius: 999px;
        font-size: 0.72rem;
        font-weight: 800;
        letter-spacing: 0.01em;
    }
    .pill-good { color: #1c7c4d; background: #e3f7ec; }
    .pill-mid  { color: #9a6b00; background: #fff3da; }
    .pill-poor { color: #b3243c; background: #fde8eb; }
    .stat-tile {
        background: linear-gradient(160deg, #fbfdff 0%, #f3f7ff 100%);
        border: 1px solid rgba(112, 126, 164, 0.14);
        border-radius: 14px;
        padding: 0.85rem 0.5rem;
        text-align: center;
        flex: 1;
    }
    .stat-tile .stat-value {
        font-size: 1.6rem;
        font-weight: 800;
        color: #1f2e5c;
        line-height: 1.1;
    }
    .stat-tile .stat-label {
        font-size: 0.74rem;
        color: #7a86a3;
        text-transform: uppercase;
        letter-spacing: 0.05em;
        margin-top: 0.2rem;
    }
    .filter-bar-track {
        width: 100%;
        height: 14px;
        border-radius: 999px;
        background: #eef2fb;
        overflow: hidden;
        display: flex;
        margin: 0.7rem 0 0.35rem 0;
    }
    .filter-bar-kept { background: linear-gradient(90deg, #5a93f7, #7fc1ff); }
    .filter-bar-excl { background: linear-gradient(90deg, #f4889f, #f7b3c4); }
    .result-table {
        width: 100%;
        border-collapse: collapse;
        font-size: 0.86rem;
    }
    .result-table th {
        text-align: left;
        padding: 0.5rem 0.6rem;
        color: #7a86a3;
        font-size: 0.74rem;
        text-transform: uppercase;
        letter-spacing: 0.04em;
        border-bottom: 2px solid #e7ecf7;
    }
    .result-table td {
        padding: 0.45rem 0.6rem;
        border-bottom: 1px solid #f0f3fa;
        color: #3a4566;
    }
    .result-table tr:last-child td { border-bottom: none; }
    .hero-figure-mark {
        display: flex;
        align-items: center;
        justify-content: center;
        padding: 0.2rem 0.4rem;
        filter: drop-shadow(0 6px 16px rgba(64, 70, 140, 0.16));
    }

    /* ---------------------------------------------------------------- */
    /*  Aesthetic refresh layer (overrides the base rules above)         */
    /* ---------------------------------------------------------------- */
    html, body, [class*="css"] {
        font-family: "Inter", "Segoe UI", system-ui, -apple-system, sans-serif;
        -webkit-font-smoothing: antialiased;
        text-rendering: optimizeLegibility;
    }
    /* Soft tinted page backdrop instead of flat white */
    .stApp {
        background:
            radial-gradient(1100px 520px at 12% -8%, #eef4ff 0%, rgba(238,244,255,0) 60%),
            radial-gradient(1000px 520px at 100% 0%, #fdf0ff 0%, rgba(253,240,255,0) 55%),
            linear-gradient(180deg, #fbfcff 0%, #f7f9fd 100%);
    }
    /* Hero: deeper glass look + animated sheen on the accent */
    .hero-shell {
        border-radius: 26px;
        box-shadow: 0 18px 50px rgba(26, 38, 74, 0.12), inset 0 1px 0 rgba(255,255,255,0.6);
        backdrop-filter: blur(6px);
    }
    .hero-brand-accent {
        background: linear-gradient(110deg, #0ea9c0 0%, #15c7a8 50%, #0ea9c0 100%);
        background-size: 200% 100%;
        -webkit-background-clip: text; background-clip: text;
        animation: sheen 6s ease-in-out infinite;
    }
    @keyframes sheen { 0%,100% { background-position: 0% 0; } 50% { background-position: 100% 0; } }
    /* Panels: smoother corners, lighter border, gentle hover lift */
    .panel-card {
        border-radius: 20px;
        border: 1px solid rgba(112, 126, 164, 0.12);
        box-shadow: 0 8px 24px rgba(25, 37, 74, 0.06);
        transition: box-shadow .25s ease, transform .25s ease;
    }
    .panel-card:hover {
        box-shadow: 0 14px 36px rgba(25, 37, 74, 0.10);
        transform: translateY(-2px);
    }
    /* Feature + output pills: a touch more refined */
    .feature-pill {
        background: linear-gradient(135deg, #f3f8ff 0%, #eef3ff 100%);
        border: 1px solid #dbe7ff;
        box-shadow: 0 2px 6px rgba(40, 66, 116, 0.06);
    }
    .output-tag { transition: background .2s ease, border-color .2s ease; }
    .output-tag:hover { background: #eef4ff; border-color: #cdddfb; }
    /* Primary button: gradient, rounded, lifts on hover */
    .stButton > button[kind="primary"], .stButton > button[data-testid="baseButton-primary"] {
        background: linear-gradient(135deg, #2d4fa8 0%, #0ea9c0 100%) !important;
        color: #fff !important;
        border: none !important;
        box-shadow: 0 8px 20px rgba(45, 79, 168, 0.28) !important;
        transition: transform .15s ease, box-shadow .15s ease, filter .15s ease;
    }
    .stButton > button[kind="primary"]:hover, .stButton > button[data-testid="baseButton-primary"]:hover {
        transform: translateY(-2px);
        filter: brightness(1.05);
        box-shadow: 0 12px 26px rgba(45, 79, 168, 0.36) !important;
    }
    /* Secondary buttons: subtle, consistent */
    .stButton > button {
        border: 1px solid #dbe3f5 !important;
        transition: border-color .15s ease, background .15s ease, transform .15s ease;
    }
    .stButton > button:hover { border-color: #b9c8ee !important; transform: translateY(-1px); }
    /* Metric + stat tiles: crisper, with a thin accent top edge */
    div[data-testid="stMetric"] {
        border-radius: 16px;
        box-shadow: 0 6px 18px rgba(25, 37, 74, 0.05);
        border-top: 3px solid #2d4fa8;
    }
    .stat-tile, .cv-card {
        border-radius: 16px;
        box-shadow: 0 6px 18px rgba(25, 37, 74, 0.06);
        transition: transform .2s ease, box-shadow .2s ease;
    }
    .stat-tile:hover, .cv-card:hover {
        transform: translateY(-2px);
        box-shadow: 0 12px 26px rgba(25, 37, 74, 0.10);
    }
    /* Result tables: zebra rows + soft row hover */
    .result-table tbody tr:nth-child(even) td { background: #fafcff; }
    .result-table tbody tr:hover td { background: #f0f6ff; }
    /* Section divider headings */
    .result-section-title { letter-spacing: -0.01em; }
    </style>
    """,
    unsafe_allow_html=True,
)


# -----------------------------------------------------------------------------
# Header / hero
# -----------------------------------------------------------------------------

logo_candidates = ["prasad_logo.png", "logo.png", "logo.jpg", "logo.jpeg", "lab_logo.png"]
logo_path = next((asset_path(n) for n in logo_candidates if asset_path(n).exists()), None)

# Prefer a trimmed, transparent-background "logo style" version (no boxy frame —
# blends straight into the hero panel); fall back to the full illustration.
protein_fig_candidates = ["protein_figure_logo.png", "protein_figure_side.png", "protein_figure.png"]
protein_fig_path = next((asset_path(n) for n in protein_fig_candidates if asset_path(n).exists()), None)

st.markdown('<div class="hero-shell">', unsafe_allow_html=True)
head_cols = st.columns([1.3, 2.8, 1.9], vertical_alignment="center")

with head_cols[0]:
    if logo_path is not None:
        st.image(str(logo_path), use_container_width=True)

with head_cols[1]:
    st.markdown(
        '<div class="hero-brand">'
        '<span class="hero-brand-accent">x</span>'
        '<span class="hero-brand-main">Talk</span>'
        '</div>'
        '<div class="hero-tagline">Cross&#8209;Talk&#8209;Resolved Quantitative MS Proteomics</div>',
        unsafe_allow_html=True,
    )
    st.markdown(
        '<div class="hero-subtitle">Resolve isobaric cross-talk in DIA-NN proteomics data and '
        'generate sequence-coverage-corrected protein abundances (SC-TPA). Load a report, '
        'select FASTA files, and produce publication-ready quantitative outputs in one run.</div>',
        unsafe_allow_html=True,
    )
    st.markdown(
        '<span class="feature-pill">Cross-talk filtering</span>'
        '<span class="feature-pill">SC-TPA normalization</span>'
        '<span class="feature-pill">Multi-FASTA support</span>'
        '<span class="feature-pill">QC + comparison outputs</span>',
        unsafe_allow_html=True,
    )
    st.markdown('<div class="mini-note">Mass Spectrometry &nbsp;·&nbsp; Quantitative Proteomics &nbsp;·&nbsp; DMET Quantification</div>', unsafe_allow_html=True)

with head_cols[2]:
    if protein_fig_path is not None:
        st.markdown('<div class="hero-figure-mark">', unsafe_allow_html=True)
        st.image(str(protein_fig_path), use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)
    else:
        st.info("Add `protein_figure.png` next to app.py to show the protein illustration.")

st.markdown('</div>', unsafe_allow_html=True)

if not _TKINTER_OK:
    st.warning("Native Browse dialogs are unavailable in this environment. You can still paste paths manually.")

with st.expander("What this app produces", expanded=False):
    st.markdown(
        '<span class="output-tag">protein_TPA_comparison.csv</span>'
        '<span class="output-tag">run_settings.json</span>',
        unsafe_allow_html=True,
    )
    st.markdown(
        '<div style="margin-top:0.5rem;color:#67738d;font-size:0.84rem;">'
        'Each main output is a <b>single self-contained Excel workbook</b> with '
        '<i>Read me</i>, <i>Summary</i>, <i>Formulas &amp; method</i> and '
        '<i>Data</i> tabs:</div>',
        unsafe_allow_html=True,
    )
    st.markdown(
        '<span class="output-tag">proteotypic_peptides.xlsx</span>'
        '<span class="output-tag">protein_TPA_all_peptides.xlsx</span>'
        '<span class="output-tag">protein_TPA_filtered.xlsx</span>'
        '<span class="output-tag">protein_SCTPA_filtered.xlsx</span>'
        '<span class="output-tag">sample_QC.xlsx</span>',
        unsafe_allow_html=True,
    )


# -----------------------------------------------------------------------------
# Inputs
# -----------------------------------------------------------------------------

st.markdown('<div class="panel-card">', unsafe_allow_html=True)
st.markdown('<div class="step-heading">1. Select input files</div>', unsafe_allow_html=True)
st.markdown('<div class="subtle-text">Choose a DIA-NN data folder or report file, then add your FASTA file(s). You can add FASTA files from <b>different folders</b> — click “Add FASTA(s)” once per folder and the selections accumulate. Multiple FASTA files are merged automatically for the run.</div>', unsafe_allow_html=True)

col_data_input, col_data_folder, col_data_file = st.columns([6.7, 1.4, 1.4])
with col_data_folder:
    st.write("")
    st.write("")
    if st.button("📁 Browse folder", key="pick_data_folder", disabled=not _TKINTER_OK, use_container_width=True):
        p = pick_folder()
        if p:
            st.session_state.data_path = p
            st.rerun()

with col_data_file:
    st.write("")
    st.write("")
    if st.button("📄 Browse report", key="pick_data_file", disabled=not _TKINTER_OK, use_container_width=True):
        p = pick_file(
            "Select DIA-NN report file",
            [("DIA-NN report", "*.parquet *.tsv *.txt *.csv"), ("All files", "*.*")],
        )
        if p:
            st.session_state.data_path = p
            st.rerun()

with col_data_input:
    st.text_input(
        "DIA-NN data folder or report file",
        key="data_path",
        placeholder=r"C:\path\to\folder   or   C:\path\to\report.parquet",
        help="Either a folder containing the DIA-NN .parquet/report*.tsv file, or the full path to the report file itself.",
    )

col_fasta_input, col_fasta_pick, col_fasta_clear = st.columns([6.7, 1.4, 1.4])
with col_fasta_pick:
    st.write("")
    st.write("")
    if st.button("➕ Add FASTA(s)", key="pick_fasta_files", disabled=not _TKINTER_OK, use_container_width=True, help="Pick files from one folder; click again to add files from another folder. Selections accumulate."):
        paths = pick_files(
            "Select FASTA file(s) — repeat to add from other folders",
            [("FASTA", "*.fasta *.fa *.faa"), ("All files", "*.*")],
        )
        if paths:
            # Accumulate across folders: keep what's already selected, append new,
            # and de-duplicate while preserving order.
            existing = [str(p) for p in parse_path_list(st.session_state.fasta_paths_text)]
            combined = list(dict.fromkeys(existing + [str(p) for p in paths]))
            st.session_state.fasta_paths_text = "\n".join(combined)
            st.rerun()

with col_fasta_clear:
    st.write("")
    st.write("")
    if st.button("Clear FASTA", key="clear_fasta", use_container_width=True):
        st.session_state.fasta_paths_text = ""
        st.rerun()

with col_fasta_input:
    st.text_area(
        "FASTA file(s)",
        key="fasta_paths_text",
        placeholder=r"C:\path\to\uniprot_human.fasta" + "\n" + r"C:\path\to\custom_database.fasta",
        height=96,
        help="Use Browse FASTA(s) to select multiple files, or paste one FASTA path per line.",
    )

st.markdown('</div>', unsafe_allow_html=True)


# -----------------------------------------------------------------------------
# Validate inputs
# -----------------------------------------------------------------------------

data_folder = st.session_state.data_path
fasta_paths = parse_path_list(st.session_state.fasta_paths_text)

report_path: Path | None = None
data_folder_p: Path | None = None
valid_fasta_paths: list[Path] = []

st.markdown('<div class="panel-card">', unsafe_allow_html=True)
st.markdown('<div class="step-heading">2. Review detected files</div>', unsafe_allow_html=True)
st.markdown('<div class="subtle-text">Check that the report and FASTA selections are correct before running the pipeline.</div>', unsafe_allow_html=True)

if data_folder.strip():
    user_path = Path(data_folder.strip().strip('"').strip("'"))
    if not user_path.exists():
        st.error(f"Input path does not exist: `{user_path}`")
    elif user_path.is_file() and user_path.suffix.lower() in {".parquet", ".tsv", ".txt", ".csv"}:
        report_path = user_path
        data_folder_p = user_path.parent
    elif user_path.is_dir():
        data_folder_p = user_path
        parquets = sorted(data_folder_p.glob("*.parquet"))
        tsvs = sorted(data_folder_p.glob("report*.tsv"))
        if len(parquets) == 1:
            report_path = parquets[0]
        elif len(parquets) > 1:
            report_path = st.selectbox("Multiple .parquet files found — choose one:", parquets, format_func=lambda p: p.name)
        elif tsvs:
            report_path = tsvs[0]
        else:
            st.error("No `.parquet` or `report*.tsv` found in this folder.")
            data_folder_p = None
    else:
        st.error(f"Not a folder or supported report file: `{user_path}`")

if fasta_paths:
    missing = []
    not_files = []
    for fp in fasta_paths:
        if not fp.exists():
            missing.append(fp)
        elif not fp.is_file():
            not_files.append(fp)
        else:
            valid_fasta_paths.append(fp)

    if missing:
        for fp in missing[:5]:
            st.error(f"FASTA not found: `{fp}`")
        if len(missing) > 5:
            st.error(f"...and {len(missing) - 5} more missing FASTA paths.")
    if not_files:
        for fp in not_files[:5]:
            st.error(f"Not a valid FASTA file path: `{fp}`")

status_cols = st.columns(3)
with status_cols[0]:
    st.metric("DIA-NN report", report_path.name if report_path is not None else "Not selected")
with status_cols[1]:
    st.metric("FASTA files", f"{len(valid_fasta_paths)} selected")
with status_cols[2]:
    ready_preview = report_path is not None and len(valid_fasta_paths) > 0 and len(valid_fasta_paths) == len(fasta_paths)
    st.metric("Pipeline status", nice_status(ready_preview))

if report_path is not None:
    st.success(f"Report selected: **{report_path.name}** ({human_size(report_path)})")
    if data_folder_p is not None:
        st.caption(f"Data folder: `{data_folder_p}`")
else:
    st.info("Select or paste the DIA-NN report path above.")

if valid_fasta_paths:
    st.success(f"{len(valid_fasta_paths)} FASTA file(s) validated")
    with st.expander("Show selected FASTA files", expanded=len(valid_fasta_paths) <= 4):
        for fp in valid_fasta_paths:
            st.write(f"• `{fp.name}` — {human_size(fp)}")
else:
    st.info("Select one or more FASTA files above.")

if data_folder_p is not None:
    out_preview = data_folder_p / "xTalk output"
    st.caption(f"Output folder: `{out_preview}`")

st.markdown('</div>', unsafe_allow_html=True)


# -----------------------------------------------------------------------------
# Options
# -----------------------------------------------------------------------------

st.markdown('<div class="panel-card">', unsafe_allow_html=True)
st.markdown('<div class="step-heading">3. Set processing options</div>', unsafe_allow_html=True)

opt_col1, opt_col2 = st.columns([1.1, 1])
with opt_col1:
    quant_col = st.selectbox(
        "Quant column",
        ["Precursor.Normalised", "Precursor.Quantity"],
        index=0,
        help="DIA-NN intensity column to sum. Normalised is the standard default.",
    )
    q_value = st.number_input(
        "Precursor Q.Value cutoff",
        value=0.01,
        min_value=0.0,
        max_value=1.0,
        step=0.005,
        format="%.3f",
        help="Per-precursor FDR threshold. Default 1%.",
    )
    pg_q_value = st.number_input(
        "Protein PG.Q.Value cutoff",
        value=0.01,
        min_value=0.0,
        max_value=1.0,
        step=0.005,
        format="%.3f",
        help="Per-protein-group FDR threshold. Default 1%.",
    )

with opt_col2:
    st.markdown("**Proteotypic peptide filter rules**")
    st.markdown(
        '<span class="rule-pill">R2 Leu↔Ile isobar</span>'
        '<span class="rule-pill">R6 Deamidation context</span>',
        unsafe_allow_html=True,
    )
    st.caption(
        "**Two rules are applied.** R2 removes peptides whose Leu/Ile "
        "constitutional isomer exists in another identified protein "
        "(Δm = 0, inseparable by mass and by HCD alone). R6 removes peptides "
        "whose Asn→Asp / Gln→Glu deamidation product in NG/NS/QG context "
        "recreates another protein's native peptide."
    )
    st.caption(
        "**Not applied:** R1 exact sequence match (reflects redundant FASTA "
        "entries for the same gene rather than true cross-talk) and R3 K↔Q "
        "near-isobar (Δm = 0.0364 Da ≈ 13–53 ppm, fully resolved on an "
        "Orbitrap Astral)."
    )

st.markdown('</div>', unsafe_allow_html=True)


# -----------------------------------------------------------------------------
# Select analyses to run
# -----------------------------------------------------------------------------

st.markdown('<div class="panel-card">', unsafe_allow_html=True)
st.markdown('<div class="step-heading">4. Select analyses to run</div>', unsafe_allow_html=True)
st.markdown(
    '<div class="subtle-text">Cross-talk filtering and the peptide table always run. '
    'Untick anything you don\'t need to save time — sequence-coverage TPA is the '
    'slowest step.</div>',
    unsafe_allow_html=True,
)

sel_col1, sel_col2 = st.columns(2)
with sel_col1:
    opt_tpa_all = st.checkbox(
        "Protein quantification — TPA (all peptides)", value=True,
        help="Absolute abundances from every proteotypic peptide.")
    opt_tpa_filt = st.checkbox(
        "Protein quantification — TPA (cross-talk filtered)", value=True,
        help="Absolute abundances after removing isobaric cross-talk peptides.")
with sel_col2:
    opt_sctpa = st.checkbox(
        "Sequence-coverage-corrected TPA (SC-TPA)", value=True,
        help="Singh et al. 2024 coverage correction. The slowest local step; "
             "uncheck to save time. Requires filtered TPA internally.")
if opt_sctpa and not opt_tpa_filt:
    st.caption("ℹ️ SC-TPA needs filtered TPA — it will be computed internally even "
               "though the filtered TPA file is unticked.")
st.markdown('</div>', unsafe_allow_html=True)


# -----------------------------------------------------------------------------
# Run
# -----------------------------------------------------------------------------

st.markdown('<div class="panel-card">', unsafe_allow_html=True)
st.markdown('<div class="step-heading">5. Run pipeline</div>', unsafe_allow_html=True)
st.markdown('<div class="subtle-text">When you click Process, the app will create the output folder next to your data and save all TPA result files there.</div>', unsafe_allow_html=True)

ready = report_path is not None and data_folder_p is not None and len(valid_fasta_paths) > 0 and len(valid_fasta_paths) == len(fasta_paths)
if not ready:
    st.info("Provide a valid DIA-NN report and valid FASTA file(s) to enable processing.")

run_btn = st.button("▶ Process DIA-NN report", type="primary", disabled=not ready, use_container_width=True)
st.markdown('</div>', unsafe_allow_html=True)

if run_btn and ready:
    output_dir = data_folder_p / "xTalk output"
    output_dir.mkdir(exist_ok=True)

    progress_bar = st.progress(0.0)
    status = st.empty()

    def cb(msg: str, frac: float) -> None:
        status.markdown(f"⏳ **{msg}**...")
        progress_bar.progress(min(max(frac, 0.0), 1.0))

    t0 = time.time()
    try:
        fasta_for_pipeline = merge_fasta_files(valid_fasta_paths, output_dir)
        if len(valid_fasta_paths) > 1:
            st.info(f"Merged {len(valid_fasta_paths)} FASTA files into `{fasta_for_pipeline.name}` for this run.")

        # Pass the analysis toggles only if the installed pipeline.py supports
        # them. This keeps the app working even if pipeline.py is an older
        # version still syncing in (OneDrive can lag), instead of crashing.
        import inspect
        import importlib
        try:
            importlib.reload(pipeline)  # pick up the latest pipeline.py on disk
        except Exception:  # noqa: BLE001
            pass
        _base_kwargs = dict(
            report_path=report_path,
            fasta_path=fasta_for_pipeline,
            output_dir=output_dir,
            quant_col=quant_col,
            q_value=q_value,
            pg_q_value=pg_q_value,
            progress_callback=cb,
        )
        _toggle_kwargs = dict(
            compute_tpa_all=opt_tpa_all,
            compute_tpa_filtered=opt_tpa_filt,
            run_sctpa=opt_sctpa,
        )
        _params = inspect.signature(pipeline.run_pipeline).parameters
        _supported = {k: v for k, v in _toggle_kwargs.items() if k in _params}
        if len(_supported) < len(_toggle_kwargs):
            st.warning(
                "The installed pipeline.py is an older version that doesn't support "
                "the analysis toggles yet — running all analyses. This usually means "
                "OneDrive is still syncing the update. Make sure the xTalk_V3 folder "
                "shows “Up to date”, delete its __pycache__ folder, and relaunch to "
                "enable the toggles.")
        results = pipeline.run_pipeline(**_base_kwargs, **_supported)
        elapsed = time.time() - t0
        status.empty()
        progress_bar.empty()

        st.success(f"✅ Done in {elapsed:.0f}s.")
        st.markdown(f"**Output folder:** `{output_dir}`")

        rows = [{"File": label, "Name": path.name, "Size": human_size(path)} for label, path in results.items()]
        st.markdown("### Output files")
        st.dataframe(rows, use_container_width=True, hide_index=True)

        # ---------------------------------------------------------------
        # Results highlights dashboard
        # ---------------------------------------------------------------
        st.markdown('<div class="panel-card">', unsafe_allow_html=True)
        st.markdown('<div class="step-heading">Results highlights</div>', unsafe_allow_html=True)
        st.markdown(
            '<div class="subtle-text">Quick-look QC and filter-impact summary, '
            'generated automatically from this run\'s output files.</div>',
            unsafe_allow_html=True,
        )

        try:
            tpa_filt_df = (read_output_table(results["protein_TPA_filtered"])
                           if "protein_TPA_filtered" in results else None)
            cmp_df = (read_output_table(results["protein_TPA_comparison"])
                      if "protein_TPA_comparison" in results else None)
            settings = json.loads(Path(results["run_settings"]).read_text())
            counts = settings.get("counts", {})

            # ---- 1. Housekeeping protein %CV ----
            st.markdown(
                '<div class="result-section-title">🧫 Housekeeping protein check '
                '<span style="font-weight:500;color:#7a86a3;">— %CV across samples (filtered TPA)</span></div>',
                unsafe_allow_html=True,
            )
            hk_default = "ALB, BSA, GAPDH, CANX, ACTB, TUBB, B2M, HPRT1"
            hk_text = st.text_input(
                "Gene names to check (comma-separated)",
                value=hk_default,
                key="hk_genes",
                help="Matched against the Gene column, case-insensitive substring match. "
                     "Add/remove names to match what you spike in (e.g. BSA) and your usual normalizers.",
            )
            hk_names = [g.strip() for g in hk_text.split(",") if g.strip()]
            hk_rows = []
            if hk_names and tpa_filt_df is not None and "Gene" in tpa_filt_df.columns:
                gene_col = tpa_filt_df["Gene"].astype(str)
                for name in hk_names:
                    mask = gene_col.str.upper().str.contains(name.upper(), na=False, regex=False)
                    for _, r in tpa_filt_df[mask].iterrows():
                        hk_rows.append({
                            "Query": name,
                            "Gene": r.get("Gene", ""),
                            "Protein.Group": r.get("Protein.Group", ""),
                            "CV_pct": round(r["CV_pct"], 1) if pd.notna(r.get("CV_pct")) else None,
                            "mean_TPA": r.get("mean_TPA"),
                            "detected_in_n_samples": r.get("detected_in_n_samples"),
                        })

            if hk_rows:
                hk_df = pd.DataFrame(hk_rows).drop_duplicates(subset=["Gene", "Protein.Group"])
                hk_df = hk_df.sort_values("CV_pct", na_position="last")

                card_html = ['<div style="display:flex;flex-wrap:wrap;gap:0.7rem;margin-bottom:0.45rem;">']
                for _, row in hk_df.head(8).iterrows():
                    cv_val = row["CV_pct"]
                    badge_cls, tier_label = cv_tier(cv_val)
                    cv_display = f"{cv_val:.1f}%" if cv_val is not None else "n/a"
                    n_samples = row["detected_in_n_samples"]
                    n_samples_str = str(int(n_samples)) if pd.notna(n_samples) else "?"
                    card_html.append(
                        '<div class="cv-card" style="flex:1 1 150px;min-width:140px;max-width:220px;">'
                        f'<div class="gene-name">{esc(row["Gene"])}</div>'
                        f'<div class="cv-value">{cv_display}</div>'
                        f'<span class="pill-badge {badge_cls}">{tier_label}</span>'
                        f'<div class="cv-meta">{esc(row["Protein.Group"])} · {n_samples_str} samples</div>'
                        '</div>'
                    )
                card_html.append('</div>')
                st.markdown("".join(card_html), unsafe_allow_html=True)

                st.markdown(
                    '<div style="font-size:0.78rem;color:#7a86a3;margin-bottom:0.4rem;">'
                    '<span class="pill-badge pill-good">low variability</span>&nbsp;&lt;10% CV &nbsp;&nbsp;'
                    '<span class="pill-badge pill-mid">moderate</span>&nbsp;10–20% CV &nbsp;&nbsp;'
                    '<span class="pill-badge pill-poor">high variability</span>&nbsp;&gt;20% CV'
                    '</div>',
                    unsafe_allow_html=True,
                )

                with st.expander("Show full housekeeping protein table", expanded=False):
                    st.dataframe(
                        hk_df.drop(columns=["Query"]),
                        use_container_width=True,
                        hide_index=True,
                        column_config={"CV_pct": st.column_config.NumberColumn("CV (%)", format="%.1f")},
                    )
                st.caption(
                    "Lower %CV indicates more consistent quantification across samples — useful for "
                    "judging normalization quality (e.g. spiked-in BSA) and the stability of common "
                    "reference proteins."
                )
            else:
                st.info(
                    "None of the requested housekeeping protein names were found by gene symbol in "
                    "the filtered results. Try editing the gene name list above."
                )

            st.markdown('<hr style="border:none;border-top:1px solid #eef1f8;margin:1.1rem 0;">', unsafe_allow_html=True)

            # ---- 2. Peptide filtering summary ----
            st.markdown('<div class="result-section-title">🧹 Peptide filtering summary</div>', unsafe_allow_html=True)
            n_tot = int(counts.get("n_peptides_total", 0) or 0)
            n_kept = int(counts.get("n_peptides_kept", 0) or 0)
            n_exc = int(counts.get("n_peptides_excluded", 0) or 0)
            pct_exc = (n_exc / n_tot * 100) if n_tot else 0.0
            pct_kept = 100.0 - pct_exc if n_tot else 0.0

            st.markdown(
                '<div style="display:flex;gap:0.7rem;margin-bottom:0.2rem;">'
                f'<div class="stat-tile"><div class="stat-value">{n_tot:,}</div>'
                '<div class="stat-label">Total peptides</div></div>'
                f'<div class="stat-tile"><div class="stat-value">{n_kept:,}</div>'
                '<div class="stat-label">Kept</div></div>'
                f'<div class="stat-tile"><div class="stat-value">{n_exc:,}</div>'
                '<div class="stat-label">Excluded</div></div>'
                f'<div class="stat-tile"><div class="stat-value">{pct_exc:.1f}%</div>'
                '<div class="stat-label">% Excluded</div></div>'
                '</div>',
                unsafe_allow_html=True,
            )
            st.markdown(
                '<div class="filter-bar-track">'
                f'<div class="filter-bar-kept" style="width:{pct_kept:.2f}%;"></div>'
                f'<div class="filter-bar-excl" style="width:{pct_exc:.2f}%;"></div>'
                '</div>'
                '<div style="display:flex;justify-content:space-between;font-size:0.78rem;color:#7a86a3;">'
                f'<span>● kept — {pct_kept:.1f}%</span>'
                f'<span>● excluded — {pct_exc:.1f}%</span>'
                '</div>',
                unsafe_allow_html=True,
            )
            st.caption(
                f"Of {n_tot:,} proteotypic peptides identified, the cross-talk filter "
                f"(Rules 1, 2, 3, 6) excluded {n_exc:,} ({pct_exc:.1f}%), leaving {n_kept:,} "
                f"peptides supporting TPA values for {int(counts.get('n_proteins_filtered', 0) or 0):,} "
                f"proteins after filtering (vs. {int(counts.get('n_proteins_all', 0) or 0):,} before)."
            )

            st.markdown('<hr style="border:none;border-top:1px solid #eef1f8;margin:1.1rem 0;">', unsafe_allow_html=True)

            # ---- 3. Top 10 proteins most changed by filtering ----
            st.markdown(
                '<div class="result-section-title">🏆 Top 10 proteins most affected by filtering '
                '<span style="font-weight:500;color:#7a86a3;">— TPA before vs. after</span></div>',
                unsafe_allow_html=True,
            )
            if cmp_df is not None:
                cmp_valid = cmp_df.dropna(subset=["fold_change"]).copy()
                cmp_valid = cmp_valid[cmp_valid["fold_change"] > 0]
            else:
                cmp_valid = pd.DataFrame()
            if not cmp_valid.empty:
                cmp_valid["abs_log2_fold_change"] = cmp_valid["fold_change"].apply(lambda x: abs(math.log2(x)))
                top10 = cmp_valid.sort_values("abs_log2_fold_change", ascending=False).head(10)

                row_html = []
                for _, r in top10.iterrows():
                    badge_cls = impact_badge_class(r["Filter_impact"])
                    row_html.append(
                        "<tr>"
                        f'<td style="font-weight:800;color:#1f2e5c;">{esc(r["Gene"])}</td>'
                        f'<td style="color:#7a86a3;font-size:0.8rem;">{esc(r["Protein.Group"])}</td>'
                        f'<td style="text-align:center;">{int(r["n_peptides_total"])}</td>'
                        f'<td style="text-align:center;">{int(r["n_excluded"])}</td>'
                        f'<td style="text-align:right;">{r["mean_TPA_all"]:.3g}</td>'
                        f'<td style="text-align:right;">{r["mean_TPA_filt"]:.3g}</td>'
                        f'<td style="text-align:right;font-weight:800;">{r["fold_change"]:.2f}×</td>'
                        f'<td style="text-align:center;"><span class="pill-badge {badge_cls}">{esc(r["Filter_impact"])}</span></td>'
                        "</tr>"
                    )

                table_html = (
                    '<div style="overflow-x:auto;">'
                    '<table class="result-table">'
                    "<thead><tr>"
                    "<th>Gene</th><th>Protein group</th>"
                    '<th style="text-align:center;">Peptides (total)</th>'
                    '<th style="text-align:center;">Excluded</th>'
                    '<th style="text-align:right;">Mean TPA — before</th>'
                    '<th style="text-align:right;">Mean TPA — after</th>'
                    '<th style="text-align:right;">Fold change</th>'
                    '<th style="text-align:center;">Impact</th>'
                    "</tr></thead><tbody>"
                    + "".join(row_html)
                    + "</tbody></table></div>"
                )
                st.markdown(table_html, unsafe_allow_html=True)
                st.caption(
                    "Ranked by absolute log2 fold-change in mean TPA between the unfiltered and "
                    "filtered runs — these are the proteins whose abundance estimate moved the most "
                    "once cross-talk peptides were removed."
                )
            else:
                st.info("No proteins with a computable fold-change were found for this run.")

        except Exception as dash_err:  # noqa: BLE001
            st.warning(f"Results highlights could not be generated: {dash_err}")

        st.markdown('</div>', unsafe_allow_html=True)

    except Exception as e:  # noqa: BLE001
        status.empty()
        progress_bar.empty()
        st.error(f"Pipeline failed: {e}")
        st.code(traceback.format_exc(), language="python")

