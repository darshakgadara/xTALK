"""xTalk — DIA-NN -> TPA pipeline (no Streamlit deps).

Self-contained processing module. Designed to be called from app.py
(the Streamlit GUI) or directly as a Python function.

Inputs
------
    - DIA-NN report.parquet (or .tsv)
    - UniProt human FASTA

Outputs (written to output_dir)
-------------------------------
    1. proteotypic_peptides.csv      — peptide-level + Verdict column
    2. protein_TPA_all_peptides.csv  — TPA from ALL proteotypic peptides
    3. protein_TPA_filtered.csv      — TPA after dropping EXCLUDE peptides
    4. protein_TPA_comparison.csv    — side-by-side filter impact + SC-TPA cols
    5. sample_QC.csv                 — per-sample sanity check
    6. run_settings.json             — parameters used (reproducibility)
    7. protein_SCTPA_filtered.xlsx   — SC-corrected TPA (Singh et al. 2024,
                                       Eq. 1) from filtered peptides; includes
                                       sequence_coverage_pct and SC_confidence

Peptide filter (2 EXCLUDE rules, both hard-exclude)
---------------------------------------------------
    Rule 2: I<->L isobar match in another protein
    Rule 6: N->D or Q->E deamidation in NG/NS/QG context matches another protein

Retired rules (deliberately not applied)
----------------------------------------
    Rule 1 (exact sequence match): removed. DIA-NN already reports only
        proteotypic peptides, so an "exact match in another protein" almost
        always reflects redundant FASTA entries for the same gene (e.g. a
        TrEMBL and a SwissProt record for CAST) rather than true cross-talk.
    Rule 3 (K<->Q near-isobar): removed. The K/Q mass difference is
        0.0364 Da, i.e. 13-53 ppm across the observed peptide mass range —
        fully resolved by an Orbitrap Astral, so these pairs are separable
        and must not be discarded.
"""
from __future__ import annotations

import json
import re
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

# Reuse existing functions from scripts/process_diann.py so user edits flow through
_SCRIPTS_DIR = Path(__file__).parent / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))
from process_diann import (  # noqa: E402
    load_report,
    find_run_column,
    apply_filters,
    build_peptide_table,
    parse_fasta_annotations,
    add_annotation_columns,
)


# ====================================================================
#  Peptide filter (Rules 2 and 6 — both EXCLUDE)
# ====================================================================

FASTA_HEADER_RE = re.compile(r"^>([a-z]{2})\|([^|]+)\|(\S+)")


def tryptic_digest(seq, max_missed=2):
    """Tryptic digest, 6-30 aa, up to `max_missed` missed cleavages.

    Trypsin cleaves after K or R but not before P. DIA-NN by default reports
    peptides with up to 1-2 missed cleavages, so the paralog index must
    include missed-cleavage forms — otherwise peptides like SAISLAEDEEWKR
    (CYP3A5, 1 missed cleavage) slip past the I<->L filter because the
    matching CYP3A4 peptide SALSLAEDEEWKR isn't in the index.
    """
    # All possible cleavage positions: 0 (protein start), each post-K/R site,
    # and the protein end.
    cuts = [0]
    for i, ch in enumerate(seq):
        if ch in "KR" and (i + 1 == len(seq) or seq[i + 1] != "P"):
            cuts.append(i + 1)
    if cuts[-1] != len(seq):
        cuts.append(len(seq))

    out = []
    n = len(cuts)
    for start_idx in range(n - 1):
        for missed in range(max_missed + 1):
            end_idx = start_idx + 1 + missed
            if end_idx >= n:
                break
            pep = seq[cuts[start_idx]:cuts[end_idx]]
            if 6 <= len(pep) <= 30:
                out.append(pep)
    return out


def build_fasta_peptide_index(fasta_path, allowed_accessions=None):
    """Index tryptic peptides in the FASTA by exact and I->L sequences.

    Returns (exact, il_map).

    `exact` maps sequence -> {accessions}. It is still required because Rule 6
    resolves deamidated sequence variants against it, but an exact match on its
    own no longer triggers an exclusion (retired Rule 1).

    `il_map` maps the I->L normalized sequence -> {(accession, sequence)}. The
    sequence is carried alongside the accession so Rule 2 can require a
    genuinely DIFFERENT partner sequence. Without it, a peptide containing no I
    or L normalizes to itself and would collide with its own exact matches —
    silently reinstating retired Rule 1 under the R2 label.

    If `allowed_accessions` is provided (set of UniProt accessions), only those
    proteins are indexed. This is used to restrict the cross-talk check to
    proteins identified in the current batch — so a peptide is flagged only
    if its isobar comes from a protein DIA-NN actually quantified in this run.
    If `allowed_accessions` is None, the entire FASTA is indexed (the
    conservative literature-style filter that catches cross-talk from any
    human protein).
    """
    exact, il_map = {}, {}
    cur_acc, cur_seq = None, []

    def flush():
        if cur_acc is None:
            return
        if allowed_accessions is not None and cur_acc not in allowed_accessions:
            return
        seq = "".join(cur_seq)
        for pep in tryptic_digest(seq):
            exact.setdefault(pep, set()).add(cur_acc)
            il_map.setdefault(pep.replace("I", "L"), set()).add((cur_acc, pep))

    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                flush()
                m = FASTA_HEADER_RE.match(line)
                cur_acc = m.group(2) if m else None
                cur_seq = []
            else:
                if cur_acc is not None:
                    cur_seq.append(line.strip())
        flush()
    return exact, il_map


def _first_accession(pg):
    if not isinstance(pg, str) or not pg:
        return ""
    for sep in (";", ","):
        if sep in pg:
            return pg.split(sep)[0].strip()
    return pg.strip()


def classify_peptide(pep, self_acc, exact_map, il_map):
    """Return (verdict, reason). verdict in {'KEEP', 'EXCLUDE'}.

    Two rules are applied, both hard-exclude:
        R2 — Leu/Ile isobar match in another identified protein.
        R6 — Asn/Gln deamidation isobar (N<->D, Q<->E) in NG/NS/QG context.

    Symmetry note: the I<->L check queries the I->L normalized index
    unconditionally (i.e. whether or not the source peptide contains I or L).
    Otherwise an L-only peptide like PON1 STVELFK would not be compared
    against the I-variant STVEIFK in PON3, even though the two are perfect
    isobars. Rule 6 likewise checks both directions (N<->D and Q<->E), so a
    peptide carrying D at a DG/DS position is matched against the N-variant
    in other proteins.

    Retired: R1 (exact match) and R3 (K<->Q near-isobar). See module docstring
    for the rationale. `exact_map` is still needed here because R6 resolves
    deamidated variants against it.
    """
    # Rule 2: I<->L isobar (symmetric — checks both directions via L-normalized form).
    # The partner must be a DIFFERENT sequence in a DIFFERENT protein: a peptide
    # with no I or L normalizes to itself, so matching on the normalized form
    # alone would re-exclude exact matches under the R2 label (retired Rule 1).
    il_norm = pep.replace("I", "L")
    for acc, partner in il_map.get(il_norm, ()):
        if acc != self_acc and partner != pep:
            return "EXCLUDE", f"R2: I<->L isobar of {partner} in {acc}"

    # Rule 6: N<->D / Q<->E deamidation isobar in NG/NS/QG context (both directions)
    for i, ch in enumerate(pep):
        nxt = pep[i + 1] if i + 1 < len(pep) else ""
        # Forward: our N at NG/NS -> their D
        if ch == "N" and nxt in ("G", "S"):
            v = pep[:i] + "D" + pep[i + 1:]
            h = exact_map.get(v, set()) - {self_acc}
            if h:
                return "EXCLUDE", f"R6: N->D deamidation isobar of {v} in {next(iter(h))}"
        # Reverse: our D at DG/DS -> their N (their N could deamidate to match ours)
        elif ch == "D" and nxt in ("G", "S"):
            v = pep[:i] + "N" + pep[i + 1:]
            h = exact_map.get(v, set()) - {self_acc}
            if h:
                return "EXCLUDE", f"R6: D<->N deamidation isobar of {v} in {next(iter(h))}"
        # Forward: our Q at QG -> their E
        elif ch == "Q" and nxt == "G":
            v = pep[:i] + "E" + pep[i + 1:]
            h = exact_map.get(v, set()) - {self_acc}
            if h:
                return "EXCLUDE", f"R6: Q->E deamidation isobar of {v} in {next(iter(h))}"
        # Reverse: our E at EG -> their Q
        elif ch == "E" and nxt == "G":
            v = pep[:i] + "Q" + pep[i + 1:]
            h = exact_map.get(v, set()) - {self_acc}
            if h:
                return "EXCLUDE", f"R6: E<->Q deamidation isobar of {v} in {next(iter(h))}"

    return "KEEP", ""


def build_identified_peptide_index(peptide_df):
    """Build cross-talk index from the IDENTIFIED PEPTIDE TABLE only.

    Strictest batch-only mode: the index contains exactly the peptides DIA-NN
    actually quantified in this batch — no FASTA tryptic digest. Both the
    source peptide AND the isobaric partner must have been detected for a
    cross-talk flag to fire.

    This is what guarantees that every EXCLUDE reason cites a peptide you
    can also find in the same proteotypic_peptides.csv output. No more "I<->L
    isobar of peptide in O15143" when O15143's FQNLDK was never identified.
    """
    exact, il_map = {}, {}
    pgs = peptide_df["Protein.Group"].values
    peps = peptide_df["Stripped.Sequence"].values
    for pg, pep in zip(pgs, peps):
        if not isinstance(pep, str) or not pep:
            continue
        acc = _first_accession(pg)
        if not acc:
            continue
        exact.setdefault(pep, set()).add(acc)
        il_map.setdefault(pep.replace("I", "L"), set()).add((acc, pep))
    return exact, il_map


def classify_peptides_dataframe(peptide_df, fasta_path, progress=None,
                                  scope="identified_peptides"):
    """Add Verdict and Verdict_Reason columns to peptide_df.

    scope controls which peptide universe is used for cross-talk checking:

    "identified_peptides" (DEFAULT): STRICTEST batch-only mode. Only
        peptides DIA-NN actually identified in this batch are in the index.
        Both the source AND the isobaric partner must be in the output —
        so every EXCLUDE reason cites a peptide you can also find as a row
        in proteotypic_peptides.csv. This is the recommended mode for per-
        batch processing.

    "identified_proteins": Cross-talk index uses the FASTA tryptic digest
        of proteins identified in this batch. A peptide is flagged if its
        isobar exists anywhere in an identified protein's sequence, even if
        DIA-NN never detected the partner peptide.

    "full_fasta": Index the entire FASTA. Most conservative — catches
        potential cross-talk from low-abundance or undetected proteins.
        Results depend on which proteins are in the FASTA, not the data.
    """
    if progress:
        progress("Building filter index", 0.0)
    if scope == "identified_peptides":
        exact_map, il_map = build_identified_peptide_index(peptide_df)
    elif scope == "identified_proteins":
        identified = set(peptide_df["Protein.Group"].map(_first_accession))
        identified.discard("")
        exact_map, il_map = build_fasta_peptide_index(
            fasta_path, allowed_accessions=identified
        )
    elif scope == "full_fasta":
        exact_map, il_map = build_fasta_peptide_index(fasta_path)
    else:
        raise ValueError(
            f"Unknown scope={scope!r}. Expected 'identified_peptides', "
            "'identified_proteins', or 'full_fasta'."
        )
    n = len(peptide_df)
    if progress:
        progress(f"Classifying {n:,} peptides", 0.2)
    accs = peptide_df["Protein.Group"].map(_first_accession).values
    peps = peptide_df["Stripped.Sequence"].values
    verdicts = np.empty(n, dtype=object)
    reasons = np.empty(n, dtype=object)
    for i in range(n):
        v, r = classify_peptide(peps[i], accs[i], exact_map, il_map)
        verdicts[i] = v
        reasons[i] = r
        if progress and i and i % 20000 == 0:
            progress(f"Classifying peptides ({i:,}/{n:,})", 0.2 + 0.8 * (i / n))
    out = peptide_df.copy()
    out["Verdict"] = verdicts
    out["Verdict_Reason"] = reasons
    return out


# ====================================================================
#  Protein-level aggregation + TPA
# ====================================================================

def aggregate_proteins(peptide_wide, run_cols):
    """Sum peptide intensities per Protein.Group, carry meta cols via first()."""
    meta_cols = [
        c for c in peptide_wide.columns
        if c not in run_cols
        and c not in {"Stripped.Sequence", "Verdict", "Verdict_Reason", "Protein.Group"}
    ]
    grouped = peptide_wide.groupby("Protein.Group", dropna=False, observed=True)
    summed = grouped[run_cols].sum(min_count=1)
    if meta_cols:
        first_meta = grouped[meta_cols].first()
        out = first_meta.join(summed).reset_index()
    else:
        out = summed.reset_index()
    return out


def compute_tpa(protein_df, run_cols):
    """Compute Total Protein Approach values per sample, in fmol/μg.
    TPA[i,s] = (abundance[i,s] / sum_i(abundance[i,s])) * 1e9 / MW[i]
    """
    mw = pd.to_numeric(protein_df["Protein.MW"], errors="coerce")
    abundance = protein_df[run_cols].apply(pd.to_numeric, errors="coerce")
    totals = abundance.sum(axis=0, skipna=True)
    tpa = abundance.div(totals.replace(0, np.nan), axis=1) * 1e9
    tpa = tpa.div(mw, axis=0)
    out = protein_df.copy()
    out[run_cols] = tpa
    return out


def add_summary_stats(tpa_df, run_cols):
    """Add mean_TPA, median_TPA, CV_pct, detected_in_n_samples, detection_rate.
    Statistics are computed across samples where TPA > 0 (treats 0 as not-detected).
    """
    vals = tpa_df[run_cols].apply(pd.to_numeric, errors="coerce")
    pos = vals.where(vals > 0)
    mean = pos.mean(axis=1, skipna=True)
    median = pos.median(axis=1, skipna=True)
    std = pos.std(axis=1, skipna=True)
    cv = (std / mean * 100).where(mean > 0)
    n_det = vals.gt(0).sum(axis=1).astype(int)
    rate = n_det / len(run_cols) if run_cols else 0
    stats_df = pd.DataFrame({
        "mean_TPA": mean,
        "median_TPA": median,
        "CV_pct": cv,
        "detected_in_n_samples": n_det,
        "detection_rate": rate,
    }, index=tpa_df.index)
    tpa_df = pd.concat([tpa_df, stats_df], axis=1)
    return tpa_df


# ====================================================================
#  Comparison file (filter impact) — vectorized
# ====================================================================

def build_comparison(tpa_all, tpa_filt, run_cols,
                     n_peptides_per_protein, n_excluded_per_protein,
                     sctpa_filt=None):
    """Side-by-side per-protein comparison of unfiltered vs filtered TPA.
    Includes log2 R² across samples and a Filter_impact label.
    """
    tpa_filt_indexed = tpa_filt.set_index("Protein.Group")
    aligned_filt = tpa_filt_indexed.reindex(tpa_all["Protein.Group"])

    all_vals = tpa_all[run_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    filt_vals = aligned_filt[run_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)

    # Treat <=0 as missing for stats
    all_pos = np.where(all_vals > 0, all_vals, np.nan)
    filt_pos = np.where(filt_vals > 0, filt_vals, np.nan)

    with np.errstate(invalid="ignore"):
        mean_all = np.nanmean(all_pos, axis=1)
        median_all = np.nanmedian(all_pos, axis=1)
        mean_filt = np.nanmean(filt_pos, axis=1)
        median_filt = np.nanmedian(filt_pos, axis=1)

    # Log2 R² across paired-positive samples
    with np.errstate(divide="ignore", invalid="ignore"):
        la = np.log2(all_pos)
        lf = np.log2(filt_pos)
    both = np.isfinite(la) & np.isfinite(lf)
    n_pairs = both.sum(axis=1)

    la_z = np.where(both, la, 0.0)
    lf_z = np.where(both, lf, 0.0)
    denom_n = np.maximum(n_pairs, 1).astype(float)
    am = la_z.sum(axis=1) / denom_n
    fm = lf_z.sum(axis=1) / denom_n
    a_c = np.where(both, la - am[:, None], 0.0)
    f_c = np.where(both, lf - fm[:, None], 0.0)
    num = (a_c * f_c).sum(axis=1)
    sa = (a_c ** 2).sum(axis=1)
    sf = (f_c ** 2).sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.where(np.sqrt(sa * sf) > 0, num / np.sqrt(sa * sf), np.nan)
        slope = np.where(sa > 0, num / sa, np.nan)
    r2 = np.where(n_pairs < 5, np.nan, r ** 2)
    slope = np.where(n_pairs < 5, np.nan, slope)

    pgs = tpa_all["Protein.Group"].values
    n_tot = np.array([n_peptides_per_protein.get(pg, 0) for pg in pgs])
    n_exc = np.array([n_excluded_per_protein.get(pg, 0) for pg in pgs])
    n_kept = n_tot - n_exc

    with np.errstate(invalid="ignore", divide="ignore"):
        fc = np.where(mean_all > 0, mean_filt / mean_all, np.nan)

    # Filter_impact label
    impact = np.empty(len(pgs), dtype=object)
    for i in range(len(pgs)):
        if n_exc[i] == 0:
            impact[i] = "no change"
        elif n_kept[i] == 0:
            impact[i] = "MAJOR (all peptides excluded)"
        elif np.isfinite(r2[i]):
            # R² could be computed (>=5 paired-positive samples) — use it
            if np.isfinite(fc[i]) and 0.9 <= fc[i] <= 1.1 and r2[i] >= 0.99:
                impact[i] = "minor"
            elif r2[i] >= 0.95 and (not np.isfinite(fc[i]) or 0.5 <= fc[i] <= 2.0):
                impact[i] = "moderate"
            elif r2[i] < 0.95:
                impact[i] = "MAJOR"
            elif np.isfinite(fc[i]) and (fc[i] < 0.5 or fc[i] > 2.0):
                impact[i] = "MAJOR"
            else:
                impact[i] = "unknown"
        elif np.isfinite(fc[i]):
            # R² unavailable (too few detections) — fall back to fold_change alone.
            # Annotate label with "(sparse)" so the user knows it's a fold-change-only call.
            if 0.9 <= fc[i] <= 1.1:
                impact[i] = "minor (sparse)"
            elif 0.5 <= fc[i] <= 2.0:
                impact[i] = "moderate (sparse)"
            else:
                impact[i] = "MAJOR (sparse)"
        else:
            # No usable metrics — protein has no positive detections after filter
            impact[i] = "unknown (no detections)"

    out = tpa_all[["Protein.Group", "Gene", "Protein.MW"]].copy()

    new_cols = {
        "n_peptides_total": n_tot,
        "n_excluded": n_exc,
        "n_kept": n_kept,
        "mean_TPA_all": mean_all,
        "mean_TPA_filt": mean_filt,
        "fold_change": fc,
        "median_TPA_all": median_all,
        "median_TPA_filt": median_filt,
    }

    # SC-TPA summary columns (optional — only when sctpa_filt is provided)
    if sctpa_filt is not None:
        sctpa_indexed = sctpa_filt.set_index("Protein.Group")
        aligned_sc = sctpa_indexed.reindex(tpa_all["Protein.Group"])
        sc_vals_mat = aligned_sc[run_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        sc_pos = np.where(sc_vals_mat > 0, sc_vals_mat, np.nan)
        with np.errstate(invalid="ignore"):
            new_cols["mean_SCTPA_filt"] = np.nanmean(sc_pos, axis=1)
            new_cols["median_SCTPA_filt"] = np.nanmedian(sc_pos, axis=1)
        # Carry over SC metadata if available
        for col in ("sequence_coverage_pct", "SC_confidence"):
            if col in aligned_sc.columns:
                new_cols[col] = aligned_sc[col].values

    new_cols["R2_log2"] = r2
    new_cols["slope_filt_vs_all"] = slope
    new_cols["Filter_impact"] = impact

    # Batch all new columns into a single concat instead of ~10-14 sequential
    # inserts (avoids pandas "DataFrame is highly fragmented" overhead).
    new_cols_df = pd.DataFrame(new_cols, index=out.index)
    out = pd.concat([out, new_cols_df], axis=1)
    return out


# ====================================================================
#  Sample QC
# ====================================================================

def build_sample_qc(protein_wide, tpa_all, run_cols, peptide_wide):
    """One row per sample: total intensity, detections, median TPA, sum TPA."""
    rows = []
    for s in run_cols:
        prot_col = pd.to_numeric(protein_wide[s], errors="coerce")
        tpa_col = pd.to_numeric(tpa_all[s], errors="coerce")
        pep_col = pd.to_numeric(peptide_wide[s], errors="coerce")
        rows.append({
            "Sample": s,
            "total_intensity": prot_col.sum(skipna=True),
            "n_proteins_detected": int((prot_col > 0).sum()),
            "n_peptides_detected": int((pep_col > 0).sum()),
            "median_TPA": tpa_col[tpa_col > 0].median(),
            "sum_TPA": tpa_col.sum(skipna=True),  # should be ~1e9
        })
    return pd.DataFrame(rows)


# ====================================================================
#  Sequence-coverage-corrected TPA  (SC-TPA, Singh et al. 2024)
# ====================================================================

def compute_sequence_coverage(kept_peptide_df, fasta_path):
    """Return {accession: SC_fraction} using KEPT peptides mapped onto FASTA.

    For each protein, unique stripped sequences are located in the full protein
    sequence; covered amino-acid positions are counted and divided by protein
    length.  Coverage is computed globally (union across all samples) so every
    protein gets a single stable SC value regardless of per-sample detection.

    Parameters
    ----------
    kept_peptide_df : DataFrame
        Rows are KEPT peptides; must have 'Protein.Group' and
        'Stripped.Sequence' columns.
    fasta_path : str or Path
        Human FASTA file used for the run.

    Returns
    -------
    dict  {accession_str: SC_fraction_float (0-1)}
    """
    # Build protein-sequence index from FASTA
    fasta_seqs: dict[str, str] = {}
    cur_acc, cur_seq = None, []
    with open(fasta_path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if cur_acc is not None:
                    fasta_seqs[cur_acc] = "".join(cur_seq)
                m = FASTA_HEADER_RE.match(line)
                cur_acc = m.group(2) if m else None
                cur_seq = []
            else:
                if cur_acc is not None:
                    cur_seq.append(line)
        if cur_acc is not None:
            fasta_seqs[cur_acc] = "".join(cur_seq)

    # Group unique peptide sequences per protein accession
    pep_by_acc: dict[str, set[str]] = {}
    for pg, pep in zip(kept_peptide_df["Protein.Group"].values,
                       kept_peptide_df["Stripped.Sequence"].values):
        if not isinstance(pep, str) or not pep:
            continue
        acc = _first_accession(pg)
        if acc:
            pep_by_acc.setdefault(acc, set()).add(pep)

    # For each protein, mark covered positions and compute SC
    sc: dict[str, float] = {}
    for acc, peptides in pep_by_acc.items():
        seq = fasta_seqs.get(acc)
        if not seq:
            continue
        covered = bytearray(len(seq))  # 0/1 per position
        for pep in peptides:
            start = 0
            while True:
                idx = seq.find(pep, start)
                if idx == -1:
                    break
                for k in range(idx, idx + len(pep)):
                    covered[k] = 1
                start = idx + 1
        sc[acc] = sum(covered) / len(seq)
    return sc


def compute_sctpa(protein_df, run_cols, seq_coverage, sc_cutoff=0.10):
    """Compute SC-TPA per Eq. 1 of Singh et al., Drug Metab Dispos 2024.

    SC-TPA_i = [Intensity_i / (Total_intensity_(SC>cutoff) × MW_i)]
               × [Mean_%SC_(>cutoff) / %SC_i]

    Only proteins passing the SC cutoff contribute to the denominator.
    Proteins below the cutoff are still returned (flagged LOW confidence)
    but are NOT included in the denominator sum.

    Parameters
    ----------
    protein_df  : DataFrame with 'Protein.Group', 'Protein.MW', run_cols
    run_cols    : list of sample column names
    seq_coverage: dict {accession: SC_fraction} from compute_sequence_coverage
    sc_cutoff   : minimum SC fraction to be included in denominator (default 0.10)

    Returns
    -------
    DataFrame — same shape as protein_df, run_cols replaced with SC-TPA values,
    plus 'sequence_coverage_pct' and 'SC_confidence' columns.
    """
    # Attach SC values to protein table
    accs = protein_df["Protein.Group"].map(_first_accession)
    sc_vals = accs.map(seq_coverage).fillna(0.0)

    passes = sc_vals >= sc_cutoff   # boolean mask of proteins above cutoff

    mw = pd.to_numeric(protein_df["Protein.MW"], errors="coerce")
    abundance = protein_df[run_cols].apply(pd.to_numeric, errors="coerce")

    # Mean SC across proteins that pass the cutoff (global, sample-independent)
    mean_sc = sc_vals[passes].mean() if passes.any() else 1.0

    # Per-sample denominator = sum of intensities for SC-passing proteins only.
    # Vectorized equivalent of the original per-column loop (verified to give
    # identical output): a column whose total is 0/NaN ends up entirely NaN
    # here too, because dividing by a NaN total propagates NaN through that
    # whole column — same end result as the original's explicit "set to NaN".
    denom_vals = abundance.where(passes, other=0.0)
    totals = denom_vals.sum(axis=0, skipna=True)
    totals_safe = totals.mask((totals == 0) | totals.isna())

    # Conventional TPA fraction (SC-passing denominator)
    tpa_frac = abundance.div(totals_safe, axis=1).div(mw, axis=0) * 1e9
    # SC correction: multiply by mean_SC / SC_i (0-SC proteins get NaN)
    sc_correction = mean_sc / sc_vals.replace(0, np.nan)
    sctpa_vals = tpa_frac.mul(sc_correction, axis=0)

    out = protein_df.copy()
    out[run_cols] = sctpa_vals[run_cols]

    # Add metadata columns (batched into one concat instead of two inserts)
    meta = pd.DataFrame({
        "sequence_coverage_pct": (sc_vals * 100).round(2),
        "SC_confidence": np.where(passes, "OK", "LOW (<10%)"),
    }, index=out.index)
    out = pd.concat([out, meta], axis=1)
    return out


# ====================================================================
#  Main pipeline
# ====================================================================

def run_pipeline(report_path, fasta_path, output_dir,
                 quant_col="Precursor.Normalised",
                 q_value=0.01, pg_q_value=0.01,
                 compute_tpa_all=True, compute_tpa_filtered=True,
                 run_sctpa=True,
                 progress_callback=None):
    """Run the DIA-NN -> TPA pipeline.

    Returns dict mapping label -> output Path.
    progress_callback(message: str, fraction: float in [0,1]) is optional.

    Analysis selection (all default True):
        compute_tpa_all      : write protein_TPA_all_peptides.csv
        compute_tpa_filtered : write protein_TPA_filtered.csv
        run_sctpa            : compute + write SC-TPA (the slow sequence-coverage
                               step). Skipping it saves the most time.
    The proteotypic_peptides + sample_QC outputs are always produced. The
    comparison file is written only when both TPA tables are selected.
    """
    report_path = Path(report_path)
    fasta_path = Path(fasta_path)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    def pg(msg, frac):
        if progress_callback:
            progress_callback(msg, frac)

    # 1. Load
    pg("Loading DIA-NN report", 0.02)
    df = load_report(report_path)
    n_rows_raw = len(df)
    if quant_col not in df.columns:
        raise KeyError(
            f"Quant column {quant_col!r} not in report. "
            f"Available columns: {list(df.columns)[:30]}..."
        )

    # 2. FDR filtering
    pg("Applying Q-value filters", 0.10)
    run_col = find_run_column(df)
    filtered = apply_filters(
        df, q_value=q_value, pg_q_value=pg_q_value, proteotypic_only=True,
    )
    if filtered.empty:
        raise RuntimeError("No rows survived FDR filtering.")

    # 3. Peptide table (wide)
    pg("Building peptide table (wide)", 0.20)
    peptide_wide, run_cols = build_peptide_table(filtered, quant_col, run_col)
    del df, filtered

    # 4. Annotate FASTA
    pg("Loading FASTA annotations", 0.30)
    ann = parse_fasta_annotations(fasta_path)
    peptide_wide = add_annotation_columns(peptide_wide, ann)

    # 5. Peptide filter (2-rule: R2 I<->L isobar, R6 deamidation)
    peptide_wide = classify_peptides_dataframe(
        peptide_wide, fasta_path,
        progress=lambda m, f: pg(m, 0.40 + 0.20 * f),
        scope="identified_proteins",
    )

    n_peptides_per_protein = peptide_wide.groupby("Protein.Group").size().to_dict()
    n_excluded_per_protein = (
        peptide_wide[peptide_wide["Verdict"] == "EXCLUDE"]
        .groupby("Protein.Group").size().to_dict()
    )
    n_excluded_total = int((peptide_wide["Verdict"] == "EXCLUDE").sum())
    n_kept_total = int((peptide_wide["Verdict"] == "KEEP").sum())

    # 6. Build the peptide-level table (written later as a single workbook).
    pg("Building proteotypic peptide table", 0.65)
    meta_cols_pep = [
        c for c in peptide_wide.columns
        if c not in run_cols and c not in {"Verdict", "Verdict_Reason"}
    ]
    peptide_out = peptide_wide[meta_cols_pep + ["Verdict", "Verdict_Reason"] + run_cols]
    f1 = None  # set when the workbook is written, below

    # 7. Protein-level aggregations
    pg("Aggregating proteins (all peptides)", 0.70)
    protein_all = aggregate_proteins(peptide_wide, run_cols)

    pg("Aggregating proteins (filtered)", 0.74)
    kept_mask = peptide_wide["Verdict"] == "KEEP"
    protein_filt = aggregate_proteins(peptide_wide[kept_mask], run_cols)

    # 8. TPA — all peptides
    pg("Computing TPA (all peptides)", 0.78)
    tpa_all = compute_tpa(protein_all, run_cols)
    n_pep_used_all = (
        tpa_all["Protein.Group"].map(n_peptides_per_protein).fillna(0).astype(int)
    ).rename("n_peptides_used")
    tpa_all = pd.concat([tpa_all, n_pep_used_all], axis=1)
    tpa_all = add_summary_stats(tpa_all, run_cols)
    summary_cols = ["n_peptides_used", "mean_TPA", "median_TPA", "CV_pct",
                    "detected_in_n_samples", "detection_rate"]
    front = [c for c in tpa_all.columns if c not in run_cols and c not in summary_cols]
    tpa_all = tpa_all[front + run_cols + summary_cols]
    f2 = None  # protein_TPA_all_peptides workbook written later (if selected)

    # 9. TPA — filtered
    pg("Computing TPA (filtered peptides)", 0.85)
    tpa_filt = compute_tpa(protein_filt, run_cols)
    n_pep_used_f = tpa_filt["Protein.Group"].map(
        lambda x: n_peptides_per_protein.get(x, 0) - n_excluded_per_protein.get(x, 0)
    ).astype(int)
    n_pep_exc_f = (
        tpa_filt["Protein.Group"].map(n_excluded_per_protein).fillna(0).astype(int)
    )
    tpa_filt = pd.concat([
        tpa_filt,
        n_pep_used_f.rename("n_peptides_used"),
        n_pep_exc_f.rename("n_peptides_excluded"),
    ], axis=1)
    tpa_filt = add_summary_stats(tpa_filt, run_cols)
    summary_cols_f = ["n_peptides_used", "n_peptides_excluded",
                      "mean_TPA", "median_TPA", "CV_pct",
                      "detected_in_n_samples", "detection_rate"]
    front_f = [c for c in tpa_filt.columns if c not in run_cols and c not in summary_cols_f]
    tpa_filt = tpa_filt[front_f + run_cols + summary_cols_f]
    f3 = None  # protein_TPA_filtered workbook written later (if selected)

    # 10. SC-TPA — filtered peptides (Singh et al. 2024, Eq. 1). This is the
    #     slowest step (per-protein sequence-coverage mapping), so it is gated.
    f_sc = None
    sctpa_filt = None
    if run_sctpa:
        pg("Computing sequence coverage", 0.88)
        kept_peps = peptide_wide[peptide_wide["Verdict"] == "KEEP"]
        seq_cov = compute_sequence_coverage(kept_peps, fasta_path)

        pg("Computing SC-TPA (filtered peptides)", 0.90)
        sctpa_filt = compute_sctpa(protein_filt, run_cols, seq_cov)
        extra_sc_cols = pd.DataFrame({
            "n_peptides_used": tpa_filt["n_peptides_used"].values,
            "n_peptides_excluded": tpa_filt["n_peptides_excluded"].values,
        }, index=sctpa_filt.index)
        sctpa_filt = pd.concat([sctpa_filt, extra_sc_cols], axis=1)
        sctpa_filt = add_summary_stats(sctpa_filt, run_cols)
        # Rename summary stats to mean_SCTPA etc. to distinguish from conventional TPA
        sctpa_filt = sctpa_filt.rename(columns={
            "mean_TPA": "mean_SCTPA",
            "median_TPA": "median_SCTPA",
            "CV_pct": "CV_pct_SCTPA",
            "detected_in_n_samples": "detected_in_n_samples",
            "detection_rate": "detection_rate",
        })
        sc_summary_cols = ["n_peptides_used", "n_peptides_excluded",
                           "mean_SCTPA", "median_SCTPA", "CV_pct_SCTPA",
                           "detected_in_n_samples", "detection_rate",
                           "sequence_coverage_pct", "SC_confidence"]
        sc_front = [c for c in sctpa_filt.columns
                    if c not in run_cols and c not in sc_summary_cols]
        sctpa_filt = sctpa_filt[sc_front + run_cols + sc_summary_cols]
        # f_sc workbook written later (if selected)

    # 11. Comparison file — only meaningful when both TPA tables are produced.
    f4 = None
    if compute_tpa_all and compute_tpa_filtered:
        pg("Building comparison table", 0.92)
        cmp_df = build_comparison(
            tpa_all, tpa_filt, run_cols,
            n_peptides_per_protein, n_excluded_per_protein,
            sctpa_filt=sctpa_filt,
        )
        f4 = output_dir / "protein_TPA_comparison.csv"
        cmp_df.to_csv(f4, index=False)

    # 12. Sample QC
    pg("Building sample QC", 0.95)
    sample_qc = build_sample_qc(protein_all, tpa_all, run_cols, peptide_wide)
    f5 = None  # sample_QC workbook written later

    # 12.5 (removed) Peptide-consistency / proteoform divergence assessment.
    #      The peptide-correlation / proteoform identification step is not part
    #      of xTalk for now. proteoform_assessment.py and confirm_isoforms.py
    #      remain in the folder and can still be run standalone if needed.

    # 12.6 Write each selected output as ONE self-contained workbook
    #      (Read me / Summary / Formulas & method / Data). Replaces the old
    #      separate CSV + *_documented.xlsx pair. The comparison file stays a
    #      CSV (intentionally not documented). If openpyxl is unavailable, we
    #      fall back to plain CSVs so data is never lost.
    pg("Writing output workbooks", 0.97)
    _doc_ctx = {
        "n_peptides_total": int(len(peptide_wide)),
        "n_peptides_kept": n_kept_total,
        "n_peptides_excluded": n_excluded_total,
        "n_proteins_all": int(len(protein_all)),
        "n_proteins_filtered": int(len(protein_filt)),
    }
    # (kind, dataframe, selected?, base filename without extension)
    _to_write = [
        ("peptides", peptide_out, True, "proteotypic_peptides"),
        ("qc", sample_qc, True, "sample_QC"),
        ("tpa_all", tpa_all, compute_tpa_all, "protein_TPA_all_peptides"),
        ("tpa_filt", tpa_filt, compute_tpa_filtered, "protein_TPA_filtered"),
        ("sctpa", sctpa_filt, run_sctpa and sctpa_filt is not None,
         "protein_SCTPA_filtered"),
    ]
    _written = {}
    try:
        import output_docs as _od
        for _kind, _df, _sel, _name in _to_write:
            if not _sel:
                continue
            _written[_kind] = _od.write_one(
                _kind, _df, run_cols, _doc_ctx, output_dir / f"{_name}.xlsx")
    except Exception as _doc_err:  # noqa: BLE001
        # Fallback: write CSVs so the data is always available.
        pg(f"Workbook writing failed ({_doc_err}); writing CSVs instead", 0.98)
        for _kind, _df, _sel, _name in _to_write:
            if not _sel:
                continue
            _csv = output_dir / f"{_name}.csv"
            _df.to_csv(_csv, index=False)
            _written[_kind] = _csv
    f1 = _written.get("peptides")
    f5 = _written.get("qc")
    f2 = _written.get("tpa_all")
    f3 = _written.get("tpa_filt")
    f_sc = _written.get("sctpa")

    # 13. Settings JSON
    pg("Writing run_settings.json", 0.98)
    settings = {
        "timestamp": datetime.now().isoformat(timespec="seconds"),
        "input_report": str(report_path),
        "input_report_size_MB": round(report_path.stat().st_size / 1e6, 2),
        "input_fasta": str(fasta_path),
        "input_fasta_size_MB": round(fasta_path.stat().st_size / 1e6, 2),
        "output_dir": str(output_dir),
        "parameters": {
            "quant_col": quant_col,
            "q_value": q_value,
            "pg_q_value": pg_q_value,
            "proteotypic_only": True,
        },
        "analyses_selected": {
            "TPA_all_peptides": bool(compute_tpa_all),
            "TPA_filtered": bool(compute_tpa_filtered),
            "SC_TPA": bool(run_sctpa),
        },
        "peptide_filter_rules": {
            "Rule 2": "I<->L isobar match -> EXCLUDE",
            "Rule 6": "N->D / Q->E deamidation in NG/NS/QG context -> EXCLUDE",
            "Retired Rule 1": (
                "Exact sequence match — NOT APPLIED. DIA-NN reports only "
                "proteotypic peptides, so an exact match in another accession "
                "almost always reflects redundant FASTA entries for the same "
                "gene rather than true cross-talk."
            ),
            "Retired Rule 3": (
                "K<->Q near-isobar — NOT APPLIED. The 0.0364 Da K/Q difference "
                "is 13-53 ppm over the observed peptide mass range and is fully "
                "resolved by an Orbitrap Astral, so these pairs are separable."
            ),
            "Cross-talk scope": (
                "IDENTIFIED-PROTEINS / FASTA DIGEST — for every protein "
                "identified in this batch, the cross-talk index is built from "
                "its theoretical tryptic digest (FASTA sequence, up to 2 "
                "missed cleavages, 6-30 aa), not just the peptides DIA-NN "
                "happened to detect. A peptide is EXCLUDED if its I<->L or "
                "deamidation isobar exists ANYWHERE in another "
                "identified protein's theoretical digest — even if that exact "
                "isobaric partner peptide was never itself quantified by "
                "DIA-NN. This catches paralog cross-talk (e.g. CYP3A5 peptides "
                "with missed cleavages that are isobaric to undetected CYP3A4 "
                "tryptic peptides) that the stricter identified-peptides-only "
                "mode would miss."
            ),
        },
        "counts": {
            "n_samples": len(run_cols),
            "n_rows_raw": int(n_rows_raw),
            "n_peptides_total": int(len(peptide_wide)),
            "n_peptides_kept": n_kept_total,
            "n_peptides_excluded": n_excluded_total,
            "n_proteins_all": int(len(protein_all)),
            "n_proteins_filtered": int(len(protein_filt)),
        },
        "software": {
            "python": sys.version.split()[0],
            "pandas": pd.__version__,
            "numpy": np.__version__,
        },
        "runtime_seconds": round(time.time() - t_start, 1),
    }
    f6 = output_dir / "run_settings.json"
    f6.write_text(json.dumps(settings, indent=2))

    pg("Done", 1.0)
    out_paths = {
        "proteotypic_peptides": f1,
        "sample_QC": f5,
        "run_settings": f6,
    }
    for _label, _path in (
        ("protein_TPA_all_peptides", f2),
        ("protein_TPA_filtered", f3),
        ("protein_TPA_comparison", f4),
        ("protein_SCTPA_filtered", f_sc),
    ):
        if _path is not None:
            out_paths[_label] = _path
    return out_paths


# ====================================================================
#  CLI entry point (optional — for testing without Streamlit)
# ====================================================================

if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="xTalk pipeline (CLI mode).")
    p.add_argument("--report", type=Path, required=True, help="DIA-NN report.parquet")
    p.add_argument("--fasta", type=Path, required=True, help="UniProt human FASTA")
    p.add_argument("--output-dir", type=Path, required=True,
                   help="Output folder (will be created)")
    p.add_argument("--quant-col", default="Precursor.Normalised")
    p.add_argument("--q-value", type=float, default=0.01)
    p.add_argument("--pg-q-value", type=float, default=0.01)
    args = p.parse_args()

    def cb(msg, frac):
        print(f"  [{frac*100:5.1f}%] {msg}", file=sys.stderr)

    paths = run_pipeline(
        report_path=args.report,
        fasta_path=args.fasta,
        output_dir=args.output_dir,
        quant_col=args.quant_col,
        q_value=args.q_value,
        pg_q_value=args.pg_q_value,
        progress_callback=cb,
    )
    print("\nOutputs:", file=sys.stderr)
    for k, v in paths.items():
        print(f"  {k}: {v}", file=sys.stderr)
