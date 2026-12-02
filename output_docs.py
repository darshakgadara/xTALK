"""Documented Excel workbooks for xTalk outputs.

Each main output is written as a self-explaining .xlsx with four tabs:

    1. Read me            — what the file is and how to use it (plain language)
    2. Summary            — headline numbers for this run
    3. Formulas & method  — the exact equations and algorithm behind the numbers
    4. Data               — the actual results table (styled, frozen, filterable)

This module is ADDITIVE: it writes new .xlsx files next to the existing CSVs
and never alters them. The protein_TPA_comparison output is intentionally NOT
documented here (per project decision).

Public entry point
------------------
    write_documented_outputs(output_dir, tables, run_cols, context) -> dict
        tables  : dict of {kind: DataFrame} where kind in
                  {"peptides", "tpa_all", "tpa_filt", "sctpa", "qc"}
        context : dict of run-level counts (from the pipeline)
        returns : {kind: Path} for every workbook written
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

# Excel hard limit on worksheet rows (leave headroom for the header row).
_XLSX_ROW_LIMIT = 1_048_000

# ---- shared palette / styles -------------------------------------------------
_HEADER_HEX = "1F2E5C"
_ACCENT_HEX = "0EA9C0"
_LIGHT_HEX = "F6F9FF"


def _styles():
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    thin = Side(style="thin", color="E0E6F0")
    return dict(
        header_fill=PatternFill("solid", fgColor=_HEADER_HEX),
        header_font=Font(color="FFFFFF", bold=True, size=11),
        title_font=Font(color=_HEADER_HEX, bold=True, size=15),
        sub_font=Font(color="55617D", size=10, italic=True),
        h2_font=Font(color=_HEADER_HEX, bold=True, size=12),
        label_font=Font(bold=True, color=_HEADER_HEX),
        mono_font=Font(name="Consolas", color="1C3B5A"),
        border=Border(left=thin, right=thin, top=thin, bottom=thin),
        wrap=Alignment(wrap_text=True, vertical="top"),
        center=Alignment(horizontal="center", vertical="center", wrap_text=True),
    )


def _write_readme(ws, S, title, subtitle, paragraphs):
    ws.sheet_view.showGridLines = False
    ws.cell(row=1, column=1, value=title).font = S["title_font"]
    ws.cell(row=2, column=1, value=subtitle).font = S["sub_font"]
    r = 4
    for item in paragraphs:
        if isinstance(item, tuple):
            text, kind = item
        else:
            text, kind = item, "body"
        c = ws.cell(row=r, column=1, value=text)
        if kind == "h2":
            c.font = S["h2_font"]
        elif kind == "bold":
            c.font = S["label_font"]
        elif kind == "note":
            from openpyxl.styles import Font
            c.font = Font(italic=True, color="B3243C")
        c.alignment = S["wrap"]
        r += 1
    ws.column_dimensions["A"].width = 112


def _write_summary(ws, S, rows):
    ws.sheet_view.showGridLines = False
    ws.cell(row=1, column=1, value="Run summary").font = S["title_font"]
    r = 3
    for label, val in rows:
        ws.cell(row=r, column=1, value=label).font = S["label_font"]
        ws.cell(row=r, column=2, value=val)
        r += 1
    ws.column_dimensions["A"].width = 48
    ws.column_dimensions["B"].width = 46


def _write_formulas(ws, S, blocks):
    ws.sheet_view.showGridLines = False
    ws.cell(row=1, column=1, value="Formulas & algorithm").font = S["title_font"]
    ws.cell(row=2, column=1,
            value="The exact equations and steps used to produce the Data tab."
            ).font = S["sub_font"]
    r = 4
    for heading, lines in blocks:
        ws.cell(row=r, column=1, value=heading).font = S["h2_font"]
        r += 1
        for line, is_formula in lines:
            c = ws.cell(row=r, column=1, value=line)
            if is_formula:
                c.font = S["mono_font"]
            c.alignment = S["wrap"]
            r += 1
        r += 1  # blank spacer between blocks
    ws.column_dimensions["A"].width = 112


def _write_data(ws, S, df):
    from openpyxl.utils import get_column_letter
    ws.sheet_view.showGridLines = False
    if df is None or df.empty:
        ws.cell(row=1, column=1, value="(no rows)").font = S["sub_font"]
        return
    too_big = len(df) > _XLSX_ROW_LIMIT
    if too_big:
        ws.cell(row=1, column=1,
                value=("This table is too large for one Excel sheet "
                       f"({len(df):,} rows). See the matching .csv for the full "
                       "data; the Read me, Summary and Formulas tabs still apply.")
                ).font = S["sub_font"]
        return
    cols = list(df.columns)
    border = S["border"]
    for j, col in enumerate(cols, start=1):
        cell = ws.cell(row=1, column=j, value=str(col))
        cell.fill = S["header_fill"]
        cell.font = S["header_font"]
        cell.alignment = S["center"]
        cell.border = border

    # ---- write the data block ------------------------------------------
    # Same semantics as the old per-cell loop (replace a float NaN/Inf with
    # "", leave every other value untouched), but done column-wise with
    # vectorized numpy/pandas ops instead of a Python-level isinstance/isnan
    # check on every single cell, and written with ws.append() (one call per
    # row) instead of ws.cell(row, col, value=v) (one call per cell). This is
    # purely a performance change: it writes the exact same values to the
    # exact same cells with the exact same borders, just much faster on wide,
    # many-row tables (e.g. the peptide-level sheet).
    clean_cols = {}
    for col in cols:
        s = df[col]
        if s.dtype.kind == "f":
            bad = ~np.isfinite(s.to_numpy())
            if bad.any():
                s = s.astype(object)
                s[bad] = ""
        elif s.dtype == object:
            s = s.map(lambda v: "" if isinstance(v, float)
                      and (np.isnan(v) or np.isinf(v)) else v)
        clean_cols[col] = s
    clean = pd.DataFrame(clean_cols, index=df.index)[cols]
    values = clean.to_numpy(dtype=object).tolist()

    start_row = ws.max_row  # header row already written above
    for row_vals in values:
        ws.append(row_vals)
    # Apply the same border to the whole data block in one bulk pass.
    for row_cells in ws.iter_rows(min_row=start_row + 1,
                                   max_row=start_row + len(values),
                                   min_col=1, max_col=len(cols)):
        for cell in row_cells:
            cell.border = border
    # widths
    for j, col in enumerate(cols, start=1):
        sample = [len(str(col))] + [len(str(v)) for v in df[col].head(150).tolist()]
        ws.column_dimensions[get_column_letter(j)].width = min(max(max(sample) + 2, 10), 42)
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(cols))}{len(df) + 1}"


def _workbook(out_path, title, subtitle, readme, summary, formulas, data_df):
    from openpyxl import Workbook
    S = _styles()
    wb = Workbook()
    wb.remove(wb.active)
    _write_readme(wb.create_sheet("Read me"), S, title, subtitle, readme)
    _write_summary(wb.create_sheet("Summary"), S, summary)
    _write_formulas(wb.create_sheet("Formulas & method"), S, formulas)
    _write_data(wb.create_sheet("Data"), S, data_df)
    wb.save(out_path)
    return Path(out_path)


# =============================================================================
#  Per-output content (text + formulas)
# =============================================================================

def _f(line):       # formula line
    return (line, True)


def _t(line):       # plain text line
    return (line, False)


def _peptides_doc(df, run_cols, ctx):
    title = "Proteotypic peptides + cross-talk verdict"
    subtitle = "One row per peptide, with the cross-talk decision and per-sample intensities."
    readme = [
        ("What this file is", "h2"),
        ("Every proteotypic peptide that passed FDR, with a Verdict saying whether "
         "it was KEPT or EXCLUDED by the cross-talk filter, the reason, and its "
         "intensity in each sample.", "body"),
        ("", "body"),
        ("How to use it", "h2"),
        ("Filter the Data tab on Verdict = EXCLUDE to see exactly which peptides "
         "were removed and why (the Verdict_Reason cites the rule and the conflicting "
         "protein). KEEP peptides are the ones used for the filtered TPA values.", "body"),
        ("", "body"),
        ("Key columns", "h2"),
        ("  • Protein.Group, Gene, Protein.MW — protein identity and molecular weight.", "body"),
        ("  • Stripped.Sequence — the peptide (charge states / mod forms summed).", "body"),
        ("  • Verdict — KEEP or EXCLUDE.   • Verdict_Reason — rule + conflicting protein.", "body"),
        ("  • One column per sample — summed precursor intensity.", "body"),
    ]
    n_tot = int(ctx.get("n_peptides_total", len(df)))
    n_kept = int(ctx.get("n_peptides_kept", 0))
    n_exc = int(ctx.get("n_peptides_excluded", 0))
    summary = [
        ("Samples", len(run_cols)),
        ("Peptides (total)", n_tot),
        ("Peptides kept", n_kept),
        ("Peptides excluded (cross-talk)", n_exc),
        ("% excluded", f"{(n_exc / n_tot * 100):.1f}%" if n_tot else "n/a"),
        ("Proteins (all peptides)", ctx.get("n_proteins_all", "")),
        ("Proteins (after filtering)", ctx.get("n_proteins_filtered", "")),
    ]
    formulas = [
        ("Cross-talk filter — 2 hard-exclude rules", [
            _t("A peptide is EXCLUDED if its sequence collides with another identified "
               "protein under either of these rules:"),
            _f("R2  I<->L isobar: sequence with every I/L unified matches another protein."),
            _f("R6  Deamidation: N->D or Q->E in NG/NS/QG context matches another protein."),
        ]),
        ("Rules deliberately not applied", [
            _t("R1 (exact sequence match) is retired: DIA-NN reports only proteotypic "
               "peptides, so an exact match in another accession almost always reflects "
               "redundant FASTA entries for the same gene rather than true cross-talk."),
            _t("R3 (K<->Q near-isobar) is retired: the 0.0364 Da K/Q mass difference is "
               "13-53 ppm across the observed peptide mass range and is fully resolved by "
               "an Orbitrap Astral, so these pairs are separable and are not discarded."),
        ]),
        ("Cross-talk scope", [
            _t("Index is built from the theoretical tryptic digest (up to 2 missed "
               "cleavages, 6-30 aa) of every protein identified in this run, so a "
               "peptide is flagged even if the isobaric partner was not itself "
               "quantified."),
        ]),
        ("Aggregation", [
            _t("All charge states and modification forms of one Stripped.Sequence are "
               "summed into a single peptide row per Protein.Group."),
        ]),
    ]
    return title, subtitle, readme, summary, formulas


def _tpa_common_formulas(filtered):
    which = ("KEPT peptides only (cross-talk peptides removed)"
             if filtered else "ALL proteotypic peptides")
    return [
        ("Protein abundance", [
            _t(f"Protein abundance is the sum of its peptide intensities ({which})."),
            _f("Abundance[p, s] = sum over peptides of Intensity[peptide, s]"),
        ]),
        ("Total Protein Approach (TPA), fmol/ug", [
            _t("Within each sample, a protein's share of total signal is converted to "
               "an absolute amount using its molecular weight:"),
            _f("TPA[p, s] = ( Abundance[p, s] / SUM_p Abundance[p, s] ) * 1e9 / MW[p]"),
            _t("SUM_p is over all proteins in that sample; MW[p] is in Daltons; the 1e9 "
               "factor yields fmol per ug of total protein."),
        ]),
        ("Per-protein summary statistics", [
            _t("Computed across samples where TPA > 0 (a 0 is treated as not-detected):"),
            _f("mean_TPA   = mean of positive TPA across samples"),
            _f("median_TPA = median of positive TPA across samples"),
            _f("CV_pct     = 100 * std(positive TPA) / mean(positive TPA)"),
            _f("detected_in_n_samples = count of samples with TPA > 0"),
            _f("detection_rate        = detected_in_n_samples / number_of_samples"),
        ]),
    ]


def _tpa_all_doc(df, run_cols, ctx):
    title = "Protein TPA — all peptides"
    subtitle = "Absolute protein abundances (fmol/ug) using every proteotypic peptide."
    readme = [
        ("What this file is", "h2"),
        ("Total Protein Approach (TPA) abundance for each protein in each sample, "
         "using ALL proteotypic peptides (no cross-talk filtering). Compare against "
         "the filtered version to see the impact of removing cross-talk peptides.", "body"),
        ("", "body"),
        ("Reading the numbers", "h2"),
        ("TPA is an absolute estimate in fmol per ug of total protein; within a sample "
         "all protein TPAs sum to ~1e9 (a closed scale). Use mean_TPA / median_TPA for "
         "a per-protein value and CV_pct to judge consistency across samples.", "body"),
    ]
    summary = _tpa_summary_rows(df, run_cols, ctx)
    return title, subtitle, readme, summary, _tpa_common_formulas(filtered=False)


def _tpa_filt_doc(df, run_cols, ctx):
    title = "Protein TPA — filtered (cross-talk removed)"
    subtitle = "Absolute protein abundances (fmol/ug) using only KEPT peptides."
    readme = [
        ("What this file is", "h2"),
        ("The same TPA calculation as the all-peptides file, but EXCLUDE peptides "
         "(isobaric cross-talk) are dropped before summing. These are the recommended "
         "abundances for homologous / paralogous protein families.", "body"),
        ("", "body"),
        ("Why it matters", "h2"),
        ("For proteins that share peptides with a paralog, the unfiltered value can be "
         "inflated by signal that really belongs to the other protein. n_peptides_excluded "
         "shows how many peptides were removed for each protein.", "body"),
    ]
    summary = _tpa_summary_rows(df, run_cols, ctx)
    summary.append(("Total peptides excluded (cross-talk)",
                    int(ctx.get("n_peptides_excluded", 0))))
    return title, subtitle, readme, summary, _tpa_common_formulas(filtered=True)


def _tpa_summary_rows(df, run_cols, ctx):
    n_prot = len(df)
    cv = pd.to_numeric(df.get("CV_pct"), errors="coerce") if "CV_pct" in df else pd.Series(dtype=float)
    det = pd.to_numeric(df.get("detection_rate"), errors="coerce") if "detection_rate" in df else pd.Series(dtype=float)
    rows = [
        ("Samples", len(run_cols)),
        ("Proteins quantified", n_prot),
    ]
    if not cv.empty:
        rows.append(("Median %CV across proteins",
                     f"{np.nanmedian(cv):.1f}%" if cv.notna().any() else "n/a"))
        rows.append(("Proteins with %CV < 20",
                     int((cv < 20).sum())))
    if not det.empty:
        rows.append(("Proteins detected in every sample",
                     int((det >= 0.999).sum())))
    return rows


def _sctpa_doc(df, run_cols, ctx):
    title = "Protein SC-TPA — sequence-coverage-corrected"
    subtitle = "TPA corrected for sequence coverage (Singh et al., Drug Metab Dispos 2024)."
    readme = [
        ("What this file is", "h2"),
        ("A refinement of filtered TPA that corrects for how much of each protein was "
         "actually observed. Proteins seen by only a few peptides relative to their "
         "length are otherwise systematically under-estimated; SC-TPA rescales them.", "body"),
        ("", "body"),
        ("Confidence flag", "h2"),
        ("SC_confidence = OK when sequence coverage >= 10%, otherwise LOW. LOW proteins "
         "are still reported but are excluded from the normalization denominator, so "
         "treat their values with caution.", "body"),
        ("", "body"),
        ("This is the only headline output that was already an Excel file; it now also "
         "carries Read me / Summary / Formulas tabs.", "note"),
    ]
    sc = pd.to_numeric(df.get("sequence_coverage_pct"), errors="coerce") if "sequence_coverage_pct" in df else pd.Series(dtype=float)
    conf = df.get("SC_confidence")
    summary = [
        ("Samples", len(run_cols)),
        ("Proteins reported", len(df)),
    ]
    if conf is not None:
        summary.append(("Proteins with SC >= 10% (OK)",
                        int((conf.astype(str) == "OK").sum())))
        summary.append(("Proteins with SC < 10% (LOW)",
                        int((conf.astype(str).str.startswith("LOW")).sum())))
    if not sc.empty and sc.notna().any():
        summary.append(("Median sequence coverage", f"{np.nanmedian(sc):.1f}%"))
    formulas = [
        ("Sequence coverage", [
            _t("Using KEPT peptides mapped onto each protein's FASTA sequence:"),
            _f("%SC[p] = covered_residues[p] / protein_length[p] * 100"),
            _t("Coverage is the union across all samples, so each protein has one "
               "stable %SC value."),
        ]),
        ("SC-TPA (Singh et al. 2024, Eq. 1)", [
            _f("SC-TPA[p,s] = ( Intensity[p,s] / ( TotalIntensity_SC>cutoff[s] * MW[p] ) )"),
            _f("              * ( Mean_%SC_(>cutoff) / %SC[p] )"),
            _t("Only proteins with %SC above the cutoff (default 10%) contribute to "
               "TotalIntensity_SC>cutoff. Mean_%SC_(>cutoff) is the average coverage of "
               "those passing proteins. The second factor up-weights poorly-covered "
               "proteins relative to the average."),
        ]),
        ("Summary statistics", [
            _t("mean_SCTPA, median_SCTPA, CV_pct_SCTPA, detection counts are computed "
               "across samples with SC-TPA > 0, exactly as for TPA."),
        ]),
    ]
    return title, subtitle, readme, summary, formulas


def _qc_doc(df, run_cols, ctx):
    title = "Sample QC"
    subtitle = "One row per sample — quick sanity checks on the run."
    readme = [
        ("What this file is", "h2"),
        ("Per-sample totals you can scan to spot an outlier injection: total intensity, "
         "how many proteins and peptides were detected, the median protein TPA, and the "
         "TPA sum (a closure check).", "body"),
        ("", "body"),
        ("What good looks like", "h2"),
        ("n_proteins_detected and n_peptides_detected should be similar across samples; "
         "a sample far below the others is suspect. sum_TPA should sit near 1e9 for "
         "every sample by construction.", "body"),
    ]
    summary = [
        ("Samples", len(df)),
    ]
    for col, label in [("n_proteins_detected", "Mean proteins detected / sample"),
                       ("n_peptides_detected", "Mean peptides detected / sample")]:
        if col in df.columns:
            v = pd.to_numeric(df[col], errors="coerce")
            summary.append((label, f"{np.nanmean(v):,.0f}" if v.notna().any() else "n/a"))
    formulas = [
        ("Per-sample fields", [
            _f("total_intensity     = sum of protein abundances in the sample"),
            _f("n_proteins_detected = count of proteins with abundance > 0"),
            _f("n_peptides_detected = count of peptides with intensity > 0"),
            _f("median_TPA          = median of positive protein TPA values"),
            _f("sum_TPA             = sum of TPA across proteins  (~1e9 by construction)"),
        ]),
    ]
    return title, subtitle, readme, summary, formulas


_BUILDERS = {
    "peptides": (_peptides_doc, "proteotypic_peptides.xlsx"),
    "tpa_all": (_tpa_all_doc, "protein_TPA_all_peptides.xlsx"),
    "tpa_filt": (_tpa_filt_doc, "protein_TPA_filtered.xlsx"),
    "sctpa": (_sctpa_doc, "protein_SCTPA_filtered.xlsx"),
    "qc": (_qc_doc, "sample_QC.xlsx"),
}


def write_one(kind, df, run_cols, context, out_path):
    """Write ONE output as a self-contained workbook (Read me / Summary /
    Formulas & method / Data). If the data table is too large for an Excel
    sheet, a CSV is written alongside and the Data tab points to it.

    Returns the Path written (the .xlsx).
    """
    out_path = Path(out_path)
    builder = _BUILDERS.get(kind)
    if builder is None:
        raise ValueError(f"Unknown output kind: {kind!r}")
    fn, _default_name = builder
    title, subtitle, readme, summary, formulas = fn(df, run_cols, dict(context or {}))
    # CSV fallback for tables that exceed the Excel row limit
    if df is not None and len(df) > _XLSX_ROW_LIMIT:
        csv_path = out_path.with_suffix(".csv")
        df.to_csv(csv_path, index=False)
        readme = list(readme) + [
            ("", None),
            (f"NOTE: the data table ({len(df):,} rows) exceeds Excel's limit, so the "
             f"full data was written to {csv_path.name}. The Data tab below is a note.",
             "note"),
        ]
    _workbook(out_path, title, subtitle, readme, summary, formulas, df)
    return out_path


def write_documented_outputs(output_dir, tables, run_cols, context):
    """Write documented .xlsx workbooks for each provided output table.

    Returns {kind: Path}. Failures on a single workbook are skipped, never raised.
    """
    output_dir = Path(output_dir)
    written = {}
    ctx = dict(context or {})
    for kind, df in tables.items():
        builder = _BUILDERS.get(kind)
        if builder is None or df is None:
            continue
        fn, fname = builder
        try:
            title, subtitle, readme, summary, formulas = fn(df, run_cols, ctx)
            out_path = output_dir / fname
            _workbook(out_path, title, subtitle, readme, summary, formulas, df)
            written[kind] = out_path
        except Exception:  # noqa: BLE001
            continue
    return written
