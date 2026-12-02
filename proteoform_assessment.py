"""Peptide-consistency / proteoform divergence assessment for xTalk.

What this does
--------------
For each protein, all of its peptides should rise and fall together across
samples, because they come from the same molecule. A peptide that does NOT
track the rest of its protein is a flag for something biologically or
technically interesting:

    * a regulated proteoform / splice isoform (one region of the protein
      behaves differently),
    * a sequence variant or modified form (the peptide carries a change the
      others do not),
    * residual isobaric interference, or
    * a quantification artifact.

This module finds those peptides and writes a SEPARATE, easy-to-read Excel
report. It does not change, overwrite, or depend on any of the existing
xTalk output files. It can be run two ways:

    1. Automatically at the end of pipeline.run_pipeline (an extra output).
    2. Standalone, on an existing `proteotypic_peptides.csv` from a previous
       run:  python proteoform_assessment.py --peptides proteotypic_peptides.csv

Method (one metric, scales from few to many samples)
----------------------------------------------------
Per protein with at least `min_peptides` (default 4) kept peptides:

    1. log2-transform peptide intensities; treat <=0 / missing as not-detected.
    2. Center each peptide on its own median across samples  -> every peptide
       is expressed "relative to its own average", removing the huge
       differences in absolute intensity between peptides (ionization).
    3. Consensus per sample = median of the centered peptides = how the
       protein "typically" behaves in that sample (median is robust to the
       outlier peptides we are hunting).
    4. Residual = centered peptide - consensus. A peptide that tracks the
       protein has residuals near zero in every sample.
    5. Disagreement score = robust spread (1.4826 x MAD) of a peptide's
       residuals, in log2 units. This is defined for any number of samples,
       so the SAME metric works for 4 samples or 400 -- only the confidence
       label changes with sample count.
    6. A peptide is flagged DIVERGENT when its spread is both large in
       absolute terms AND an outlier relative to the protein's other
       peptides (self-calibrating threshold), and -- where enough samples
       exist -- it also fails to correlate with the consensus.

Only proteins with >=4 peptides are assessed (with 4 peptides the median
consensus is still trustworthy even if one peptide is the outlier, so we can
say WHICH peptide is odd, not merely that disagreement exists).
"""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd

# --------------------------------------------------------------------------
# Configuration (sensible defaults; all tunable from run_assessment)
# --------------------------------------------------------------------------

# Columns in proteotypic_peptides.csv that are NOT per-sample intensities.
META_COLS = {
    "Protein.Group", "Gene", "Protein.MW", "Protein.Ids", "Protein.Names",
    "Genes", "Stripped.Sequence", "Verdict", "Verdict_Reason",
}

DEFAULTS = dict(
    min_peptides=4,        # only assess proteins with >= this many peptides
    min_paired=3,          # a peptide needs >= this many samples vs consensus
    min_consensus_pep=3,   # samples need >= this many peptides for a consensus
    abs_floor_log2=0.5,    # robust-SD must exceed this (~1.4-fold) to flag
    ratio_cut=2.0,         # ...and exceed ratio_cut x the protein baseline
    z_cut=3.5,             # ...or be a modified-z outlier among peptides
    corr_cut=0.6,          # when computable, corr-to-consensus below this
    corr_min_n=6,          # need >= this many pairs to trust a correlation
    high_conf_n=15,        # >= this many samples -> high confidence
    med_conf_n=6,          # >= this many samples -> medium confidence
)

_MAD_TO_SD = 1.4826  # MAD -> robust standard deviation (normal consistency)


# --------------------------------------------------------------------------
# Robust statistics helpers
# --------------------------------------------------------------------------

def _robust_sd(x):
    """1.4826 * MAD of finite values; np.nan if < 2 finite values."""
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size < 2:
        return np.nan
    med = np.median(x)
    mad = np.median(np.abs(x - med))
    return _MAD_TO_SD * mad


def _spearman(a, b):
    """Spearman correlation over jointly-finite entries; np.nan if too few."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 3:
        return np.nan
    ar = pd.Series(a[m]).rank().to_numpy()
    br = pd.Series(b[m]).rank().to_numpy()
    if np.std(ar) == 0 or np.std(br) == 0:
        return np.nan
    return float(np.corrcoef(ar, br)[0, 1])


# --------------------------------------------------------------------------
# Core per-protein assessment
# --------------------------------------------------------------------------

def _assess_protein(sub, run_cols, cfg):
    """Assess one protein's peptides. Returns a list of per-peptide dict rows."""
    seqs = sub["Stripped.Sequence"].to_numpy()
    mat = sub[run_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)

    # <=0 -> missing, then log2
    mat = np.where(mat > 0, mat, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        log2 = np.log2(mat)

    # Center each peptide on its own median across samples
    pep_median = np.nanmedian(log2, axis=1, keepdims=True)
    centered = log2 - pep_median

    # Consensus per sample = median of centered peptides, but only where enough
    # peptides were observed (so the consensus itself is stable).
    n_obs_per_sample = np.isfinite(centered).sum(axis=0)
    consensus = np.full(centered.shape[1], np.nan)
    ok = n_obs_per_sample >= cfg["min_consensus_pep"]
    if ok.any():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            consensus[ok] = np.nanmedian(centered[:, ok], axis=0)

    residual = centered - consensus  # broadcast over peptides

    # Per-peptide robust spread of residuals + correlation to consensus
    spreads, corrs, n_paired_arr, offsets = [], [], [], []
    for i in range(centered.shape[0]):
        r = residual[i]
        paired = np.isfinite(centered[i]) & np.isfinite(consensus)
        n_paired = int(paired.sum())
        n_paired_arr.append(n_paired)
        spreads.append(_robust_sd(r[paired]) if n_paired >= 2 else np.nan)
        offsets.append(np.nanmedian(r[paired]) if n_paired >= 1 else np.nan)
        if n_paired >= cfg["corr_min_n"]:
            corrs.append(_spearman(centered[i][paired], consensus[paired]))
        else:
            corrs.append(np.nan)

    spreads = np.asarray(spreads, dtype=float)
    corrs = np.asarray(corrs, dtype=float)
    offsets = np.asarray(offsets, dtype=float)

    # Protein baseline = typical peptide spread; scale = variability of spreads
    valid_spread = spreads[np.isfinite(spreads)]
    baseline = np.median(valid_spread) if valid_spread.size else np.nan
    if valid_spread.size >= 3:
        scale = _MAD_TO_SD * np.median(np.abs(valid_spread - baseline))
    else:
        scale = np.nan

    rows = []
    for i in range(centered.shape[0]):
        sd = spreads[i]
        corr = corrs[i]
        n_paired = n_paired_arr[i]
        # modified-z of this peptide's spread among the protein's peptides
        if np.isfinite(sd) and np.isfinite(scale) and scale > 0:
            zscore = (sd - baseline) / scale
        else:
            zscore = np.nan
        ratio = (sd / baseline) if (np.isfinite(sd) and np.isfinite(baseline)
                                    and baseline > 0) else np.nan

        # Eligibility
        if n_paired < cfg["min_paired"] or not np.isfinite(sd):
            assessment = "Not enough data"
            confidence = "—"
            interpretation = ("Too few paired observations to judge this "
                              "peptide reliably.")
        else:
            big_abs = sd >= cfg["abs_floor_log2"]
            outlier = (np.isfinite(zscore) and zscore >= cfg["z_cut"]) or \
                      (np.isfinite(ratio) and ratio >= cfg["ratio_cut"])
            corr_fail = (not np.isfinite(corr)) or (corr < cfg["corr_cut"])
            divergent = bool(big_abs and outlier and corr_fail)

            if n_paired >= cfg["high_conf_n"]:
                confidence = "High"
            elif n_paired >= cfg["med_conf_n"]:
                confidence = "Medium"
            else:
                confidence = "Low"

            if divergent:
                assessment = "DIVERGENT"
                interpretation = _interpret(corr, sd, n_paired, cfg)
            else:
                assessment = "Consistent"
                interpretation = "Tracks the rest of the protein."

        rows.append({
            "Protein.Group": sub["Protein.Group"].iloc[0],
            "Gene": sub["Gene"].iloc[0] if "Gene" in sub.columns else "",
            "Peptide": seqs[i],
            "Assessment": assessment,
            "Confidence": confidence,
            "Disagreement_score_log2": _round(sd, 3),
            "Protein_baseline_log2": _round(baseline, 3),
            "Score_vs_baseline_x": _round(ratio, 2),
            "Outlier_z": _round(zscore, 2),
            "Corr_to_consensus": _round(corr, 3),
            "Median_offset_log2": _round(offsets[i], 3),
            "n_samples_used": n_paired,
            "n_peptides_in_protein": centered.shape[0],
            "Interpretation": interpretation,
        })
    return rows


def _interpret(corr, sd, n_paired, cfg):
    if np.isfinite(corr) and corr < 0:
        return ("Moves OPPOSITE to the rest of the protein — strong proteoform / "
                "variant candidate.")
    if np.isfinite(corr) and corr < 0.3:
        return ("Does not follow the protein's pattern — possible distinct "
                "proteoform, modified form, or interference.")
    if np.isfinite(corr):
        return ("Same general direction but much larger deviation than its "
                "sibling peptides — check for partial modification.")
    return ("Fold-changes are inconsistent with the rest of the protein "
            f"(only {n_paired} samples — treat as a lead, not a conclusion).")


def _round(x, n):
    return round(float(x), n) if x is not None and np.isfinite(x) else np.nan


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------

def assess_peptides(peptide_df, run_cols, use_filtered=True, config=None):
    """Run the assessment over all proteins.

    Parameters
    ----------
    peptide_df : DataFrame  (peptide-level wide; one row per peptide)
        Must have 'Protein.Group', 'Stripped.Sequence', the run_cols, and
        optionally 'Gene' and 'Verdict'.
    run_cols : list[str]   sample intensity column names
    use_filtered : bool    if True and a 'Verdict' column exists, only KEEP
                           peptides feed the assessment (cross-talk peptides
                           are excluded from forming the consensus).
    config : dict | None   overrides for DEFAULTS.

    Returns
    -------
    dict with keys 'peptides' (DataFrame), 'proteins' (DataFrame),
    'not_assessed' (DataFrame), 'summary' (dict), 'config' (dict).
    """
    cfg = dict(DEFAULTS)
    if config:
        cfg.update(config)

    df = peptide_df.copy()
    if "Gene" not in df.columns:
        df["Gene"] = df.get("Genes", "")
    # Normalize gene labels (strip stray whitespace / newlines from FASTA parse)
    df["Gene"] = (df["Gene"].fillna("").astype(str)
                  .str.replace(r"\s+", " ", regex=True).str.strip())

    excluded_note = "all proteotypic peptides"
    if use_filtered and "Verdict" in df.columns:
        df = df[df["Verdict"].astype(str).str.upper() == "KEEP"].copy()
        excluded_note = "kept peptides only (cross-talk peptides removed)"

    counts = df.groupby("Protein.Group").size()
    assessable = counts[counts >= cfg["min_peptides"]].index
    skipped = counts[counts < cfg["min_peptides"]]

    pep_rows = []
    for pg in assessable:
        sub = df[df["Protein.Group"] == pg]
        pep_rows.extend(_assess_protein(sub, run_cols, cfg))

    pep_df = pd.DataFrame(pep_rows)

    # Protein-level rollup
    prot_rows = []
    if not pep_df.empty:
        for pg, g in pep_df.groupby("Protein.Group"):
            n_div = int((g["Assessment"] == "DIVERGENT").sum())
            n_tested = int((g["Assessment"].isin(["DIVERGENT", "Consistent"])).sum())
            max_score = g["Disagreement_score_log2"].max()
            # crude proteoform-split hint: >=2 divergent peptides
            if n_div >= 2:
                verdict = "Possible proteoform split (>=2 divergent peptides)"
            elif n_div == 1:
                verdict = "One divergent peptide — review"
            else:
                verdict = "Uniform (all peptides agree)"
            prot_rows.append({
                "Protein.Group": pg,
                "Gene": g["Gene"].iloc[0],
                "n_peptides": int(g["n_peptides_in_protein"].iloc[0]),
                "n_peptides_tested": n_tested,
                "n_divergent": n_div,
                "max_disagreement_log2": _round(max_score, 3),
                "Verdict": verdict,
            })
    prot_df = pd.DataFrame(prot_rows)
    if not prot_df.empty:
        prot_df = prot_df.sort_values(
            ["n_divergent", "max_disagreement_log2"], ascending=False
        ).reset_index(drop=True)

    not_assessed = (
        skipped.rename("n_peptides").reset_index()
        if len(skipped) else pd.DataFrame(columns=["Protein.Group", "n_peptides"])
    )
    if not not_assessed.empty and "Gene" in df.columns:
        gene_map = df.drop_duplicates("Protein.Group").set_index("Protein.Group")["Gene"]
        not_assessed.insert(1, "Gene", not_assessed["Protein.Group"].map(gene_map))
        not_assessed["reason"] = f"< {cfg['min_peptides']} peptides"

    n_div_pep = int((pep_df["Assessment"] == "DIVERGENT").sum()) if not pep_df.empty else 0
    n_div_prot = int((prot_df["n_divergent"] > 0).sum()) if not prot_df.empty else 0
    summary = {
        "peptide_set": excluded_note,
        "n_samples": len(run_cols),
        "min_peptides_required": cfg["min_peptides"],
        "n_proteins_assessed": int(len(assessable)),
        "n_proteins_not_assessed": int(len(skipped)),
        "n_peptides_evaluated": int(len(pep_df)),
        "n_divergent_peptides": n_div_pep,
        "n_proteins_with_divergence": n_div_prot,
    }

    return {
        "peptides": pep_df,
        "proteins": prot_df,
        "not_assessed": not_assessed,
        "summary": summary,
        "config": cfg,
    }


# --------------------------------------------------------------------------
# Excel report (readability first)
# --------------------------------------------------------------------------

def write_excel(result, output_path):
    """Write a clean, color-coded multi-sheet Excel report."""
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    from openpyxl.utils import get_column_letter

    output_path = Path(output_path)
    pep_df = result["peptides"]
    prot_df = result["proteins"]
    not_df = result["not_assessed"]
    summary = result["summary"]
    cfg = result["config"]

    div_df = (pep_df[pep_df["Assessment"] == "DIVERGENT"].copy()
              if not pep_df.empty else pep_df)

    HEADER_FILL = PatternFill("solid", fgColor="1F2E5C")
    HEADER_FONT = Font(color="FFFFFF", bold=True, size=11)
    TITLE_FONT = Font(color="1F2E5C", bold=True, size=14)
    SUB_FONT = Font(color="55617D", size=10, italic=True)
    DIV_FILL = PatternFill("solid", fgColor="FDE8EB")     # red-ish
    DIV_FONT = Font(color="B3243C", bold=True)
    OK_FONT = Font(color="1C7C4D")
    THIN = Side(style="thin", color="E0E6F0")
    BORDER = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)

    def style_header(ws, row, ncols):
        for c in range(1, ncols + 1):
            cell = ws.cell(row=row, column=c)
            cell.fill = HEADER_FILL
            cell.font = HEADER_FONT
            cell.alignment = Alignment(horizontal="center", vertical="center",
                                       wrap_text=True)
            cell.border = BORDER

    def autosize(ws, df, start_row, widths=None):
        for j, col in enumerate(df.columns, start=1):
            if widths and col in widths:
                w = widths[col]
            else:
                maxlen = max([len(str(col))] +
                             [len(str(v)) for v in df[col].head(200).tolist()])
                w = min(max(maxlen + 2, 10), 60)
            ws.column_dimensions[get_column_letter(j)].width = w

    with pd.ExcelWriter(output_path, engine="openpyxl") as xw:
        wb = xw.book

        # ---- Sheet 1: Read me ----------------------------------------
        ws = wb.create_sheet("Read me")
        lines = [
            ("Peptide consistency / proteoform assessment", TITLE_FONT),
            ("How to read this report", SUB_FONT),
            ("", None),
            ("What was tested:", Font(bold=True)),
            ("Every protein with at least %d peptides. For each protein, all its "
             "peptides should rise and fall together across samples. This report "
             "flags peptides that DO NOT track the rest of their protein."
             % cfg["min_peptides"], None),
            ("", None),
            ("Why a peptide diverges (most to least interesting):", Font(bold=True)),
            ("  • A regulated proteoform or splice isoform — one region of the "
             "protein behaves differently.", None),
            ("  • A sequence variant or modified form carried by that peptide.", None),
            ("  • Residual isobaric interference not removed upstream.", None),
            ("  • A quantification artifact (often only 1–2 bad samples).", None),
            ("", None),
            ("How the score works:", Font(bold=True)),
            ("Intensities are log2-transformed, each peptide is centered on its own "
             "average, and a per-sample 'consensus' (median peptide) is built. The "
             "Disagreement score is the robust spread (log2) of a peptide around "
             "that consensus. Higher = drifts further from its protein. The same "
             "metric works for few or many samples; only the Confidence label "
             "depends on sample count.", None),
            ("", None),
            ("Columns you will care about:", Font(bold=True)),
            ("  • Assessment — DIVERGENT (flagged) or Consistent.", None),
            ("  • Disagreement_score_log2 — how far the peptide drifts (log2).", None),
            ("  • Score_vs_baseline_x — multiples of the protein's typical peptide "
             "spread (2x+ is notable).", None),
            ("  • Corr_to_consensus — correlation with the protein pattern; near 1 "
             "good, near 0 or negative is suspicious (shown only with >= %d samples)."
             % cfg["corr_min_n"], None),
            ("  • Confidence — High (>=%d samples), Medium (>=%d), Low (<%d)."
             % (cfg["high_conf_n"], cfg["med_conf_n"], cfg["med_conf_n"]), None),
            ("", None),
            ("Important: a DIVERGENT flag is a LEAD to investigate, not a final "
             "call. Confirm with targeted MS, the peptide's sequence position, or "
             "known modification/variant databases.", Font(italic=True, color="B3243C")),
            ("", None),
            ("This report is generated separately and does not alter any other "
             "xTalk output file.", SUB_FONT),
        ]
        for i, (text, font) in enumerate(lines, start=1):
            cell = ws.cell(row=i, column=1, value=text)
            if font:
                cell.font = font
            cell.alignment = Alignment(wrap_text=True, vertical="top")
        ws.column_dimensions["A"].width = 110
        ws.sheet_view.showGridLines = False

        # ---- Sheet 2: Summary ----------------------------------------
        ws = wb.create_sheet("Summary")
        ws.cell(row=1, column=1, value="Assessment summary").font = TITLE_FONT
        ws.sheet_view.showGridLines = False
        srows = [
            ("Peptide set used", summary["peptide_set"]),
            ("Number of samples", summary["n_samples"]),
            ("Minimum peptides per protein", summary["min_peptides_required"]),
            ("Proteins assessed", summary["n_proteins_assessed"]),
            ("Proteins not assessed (too few peptides)", summary["n_proteins_not_assessed"]),
            ("Peptides evaluated", summary["n_peptides_evaluated"]),
            ("DIVERGENT peptides flagged", summary["n_divergent_peptides"]),
            ("Proteins with >=1 divergent peptide", summary["n_proteins_with_divergence"]),
        ]
        r0 = 3
        for k, (label, val) in enumerate(srows):
            lc = ws.cell(row=r0 + k, column=1, value=label)
            lc.font = Font(bold=True, color="1F2E5C")
            vc = ws.cell(row=r0 + k, column=2, value=val)
            if label == "DIVERGENT peptides flagged" and isinstance(val, int) and val > 0:
                vc.font = DIV_FONT
        ws.column_dimensions["A"].width = 44
        ws.column_dimensions["B"].width = 50

        # ---- Sheet 3: Divergent peptides -----------------------------
        _table_sheet(
            wb, "Divergent peptides", div_df, style_header, autosize, BORDER,
            empty_msg="No divergent peptides were found — all assessed peptides "
                      "tracked their protein.",
            highlight=True, DIV_FILL=DIV_FILL, DIV_FONT=DIV_FONT, OK_FONT=OK_FONT,
        )

        # ---- Sheet 4: Protein verdicts -------------------------------
        _table_sheet(
            wb, "Protein verdicts", prot_df, style_header, autosize, BORDER,
            empty_msg="No proteins met the minimum-peptide requirement.",
        )

        # ---- Sheet 5: All peptides (detail) --------------------------
        _table_sheet(
            wb, "All peptides (detail)", pep_df, style_header, autosize, BORDER,
            empty_msg="No peptides were evaluated.",
            highlight=True, DIV_FILL=DIV_FILL, DIV_FONT=DIV_FONT, OK_FONT=OK_FONT,
        )

        # ---- Sheet 6: Not assessed -----------------------------------
        _table_sheet(
            wb, "Not assessed", not_df, style_header, autosize, BORDER,
            empty_msg="All proteins had enough peptides to be assessed.",
        )

        # Remove the default empty sheet openpyxl creates
        if "Sheet" in wb.sheetnames:
            del wb["Sheet"]

        # Order sheets logically
        order = ["Read me", "Summary", "Divergent peptides", "Protein verdicts",
                 "All peptides (detail)", "Not assessed"]
        wb._sheets.sort(key=lambda s: order.index(s.title)
                        if s.title in order else 99)

    return output_path


def _table_sheet(wb, name, df, style_header, autosize, BORDER,
                 empty_msg="No rows.", highlight=False,
                 DIV_FILL=None, DIV_FONT=None, OK_FONT=None):
    """Write a DataFrame to a styled sheet with header + autofilter + freeze."""
    from openpyxl.styles import Font, Alignment
    ws = wb.create_sheet(name)
    ws.sheet_view.showGridLines = False
    if df is None or df.empty:
        c = ws.cell(row=1, column=1, value=empty_msg)
        c.font = Font(italic=True, color="55617D")
        ws.column_dimensions["A"].width = 90
        return

    # Write header
    for j, col in enumerate(df.columns, start=1):
        ws.cell(row=1, column=j, value=col)
    style_header(ws, 1, len(df.columns))

    # Write body
    assess_idx = (list(df.columns).index("Assessment") + 1
                  if "Assessment" in df.columns else None)
    for i, (_, row) in enumerate(df.iterrows(), start=2):
        for j, col in enumerate(df.columns, start=1):
            val = row[col]
            if isinstance(val, float) and np.isnan(val):
                val = ""
            cell = ws.cell(row=i, column=j, value=val)
            cell.border = BORDER
            if col == "Interpretation":
                cell.alignment = Alignment(wrap_text=True, vertical="top")
        if highlight and assess_idx is not None:
            a = row.get("Assessment", "")
            if a == "DIVERGENT":
                for j in range(1, len(df.columns) + 1):
                    ws.cell(row=i, column=j).fill = DIV_FILL
                ws.cell(row=i, column=assess_idx).font = DIV_FONT
            elif a == "Consistent" and OK_FONT is not None:
                ws.cell(row=i, column=assess_idx).font = OK_FONT

    autosize(ws, df, 1, widths={"Interpretation": 52, "Peptide": 26,
                                "Protein.Group": 16, "Verdict": 42})
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:{_col_letter(len(df.columns))}{len(df) + 1}"


def _col_letter(n):
    from openpyxl.utils import get_column_letter
    return get_column_letter(n)


# --------------------------------------------------------------------------
# Convenience: detect sample columns when reading a CSV standalone
# --------------------------------------------------------------------------

def detect_run_cols(df):
    """Return columns that look like per-sample intensities (not metadata)."""
    run_cols = []
    for c in df.columns:
        if c in META_COLS:
            continue
        # numeric-ish column -> treat as a sample
        if pd.api.types.is_numeric_dtype(df[c]):
            run_cols.append(c)
        else:
            coerced = pd.to_numeric(df[c], errors="coerce")
            if coerced.notna().mean() > 0.5:
                run_cols.append(c)
    return run_cols


def run_from_peptide_csv(peptides_csv, output_path=None, use_filtered=True,
                         config=None):
    """Standalone entry: read a proteotypic_peptides.csv and write the report."""
    peptides_csv = Path(peptides_csv)
    df = pd.read_csv(peptides_csv)
    run_cols = detect_run_cols(df)
    if not run_cols:
        raise RuntimeError(
            "No sample/intensity columns detected in the peptide file. "
            f"Columns seen: {list(df.columns)}"
        )
    result = assess_peptides(df, run_cols, use_filtered=use_filtered, config=config)
    if output_path is None:
        output_path = peptides_csv.parent / "peptide_consistency_assessment.xlsx"
    write_excel(result, output_path)
    return output_path, result


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

if __name__ == "__main__":
    import argparse
    import sys

    p = argparse.ArgumentParser(
        description="Peptide-consistency / proteoform divergence assessment. "
                    "Runs on a proteotypic_peptides.csv from a previous "
                    "xTalk run and writes a separate Excel report."
    )
    p.add_argument("--peptides", type=Path, required=True,
                   help="Path to proteotypic_peptides.csv")
    p.add_argument("--out", type=Path, default=None,
                   help="Output .xlsx path (default: next to the input CSV)")
    p.add_argument("--all-peptides", action="store_true",
                   help="Use ALL proteotypic peptides, not just KEEP peptides.")
    p.add_argument("--min-peptides", type=int, default=DEFAULTS["min_peptides"])
    args = p.parse_args()

    out, res = run_from_peptide_csv(
        args.peptides, output_path=args.out,
        use_filtered=not args.all_peptides,
        config={"min_peptides": args.min_peptides},
    )
    s = res["summary"]
    print(f"Assessed {s['n_proteins_assessed']} proteins / "
          f"{s['n_peptides_evaluated']} peptides.", file=sys.stderr)
    print(f"Flagged {s['n_divergent_peptides']} divergent peptides across "
          f"{s['n_proteins_with_divergence']} proteins.", file=sys.stderr)
    print(f"Report written to: {out}", file=sys.stderr)
