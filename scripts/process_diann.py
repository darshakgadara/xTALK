"""DIA-NN report loading, filtering, and peptide-level aggregation.

This module is DIA-NN-specific. Other tools (Spectronaut, MaxQuant, FragPipe)
are not supported.

Outputs from build_peptide_table:
    - One row per (Protein.Group, Stripped.Sequence) — peptide-level
    - Sample columns wide (one per Run)
    - Charge states and modification forms are summed into the same peptide row
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

DEFAULT_Q_VALUE = 0.01
DEFAULT_PG_Q_VALUE = 0.01
DEFAULT_QUANT_COL = "Precursor.Normalised"

# Auxiliary identifier columns from DIA-NN. Carried through using the first
# observed value per peptide — these sometimes vary between precursor rows of
# the same Protein.Group, so they are NOT part of the aggregation key.
AUX_ID_COLS = ("Protein.Ids", "Protein.Names", "Genes")

FASTA_HEADER_RE = re.compile(r"^>([a-zA-Z]+)\|([^|]+)\|(\S+)")
GENE_RE = re.compile(r"\bGN=([^ ]+)")

# Average amino-acid residue masses (Da). Matches UniProt "Mass" field to ~0.01 Da.
_AA_AVG = {
    "A": 71.0788,  "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
    "E": 129.1155, "Q": 128.1307, "G": 57.0519,  "H": 137.1411, "I": 113.1594,
    "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
    "S": 87.0782,  "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326,
    "U": 150.0388, "O": 237.3018,
}
_WATER_AVG = 18.0153


# ---------------------------------------------------------------- I/O

def load_report(report_path):
    """Load a DIA-NN report (.parquet, .tsv, .txt, or .csv)."""
    p = Path(report_path)
    suf = p.suffix.lower()
    if suf == ".parquet":
        return pd.read_parquet(p)
    if suf in {".tsv", ".txt"}:
        return pd.read_csv(p, sep="\t", low_memory=False)
    if suf == ".csv":
        return pd.read_csv(p, low_memory=False)
    raise ValueError(f"Unsupported report file type: {p.suffix}")


def find_run_column(df):
    """Find the sample/run column. DIA-NN uses 'Run' (newer) or 'File.Name' (older)."""
    for c in ("Run", "File.Name"):
        if c in df.columns:
            return c
    raise KeyError(
        "Could not find a 'Run' or 'File.Name' column in the DIA-NN report. "
        f"Available columns: {list(df.columns)[:20]}..."
    )


# ---------------------------------------------------------------- filtering

def apply_filters(df, q_value=DEFAULT_Q_VALUE, pg_q_value=DEFAULT_PG_Q_VALUE,
                  proteotypic_only=True):
    """Apply Q.Value / PG.Q.Value FDR cutoffs and proteotypic-only filter."""
    out = df
    if "Q.Value" in out.columns:
        out = out[pd.to_numeric(out["Q.Value"], errors="coerce") <= q_value]
    if "PG.Q.Value" in out.columns:
        out = out[pd.to_numeric(out["PG.Q.Value"], errors="coerce") <= pg_q_value]
    if proteotypic_only and "Proteotypic" in out.columns:
        prot = pd.to_numeric(out["Proteotypic"], errors="coerce").fillna(0).astype(int)
        out = out[prot == 1]
    return out


# ---------------------------------------------------------------- aggregation

def build_peptide_table(filtered, quant_col, run_col):
    """Aggregate DIA-NN precursor rows to peptide-level wide table.

    One row per (Protein.Group, Stripped.Sequence). All charge states and
    modification forms of the same Stripped.Sequence are SUMMED into the same
    row. Sample intensities form the wide columns.

    Auxiliary IDs (Protein.Ids, Protein.Names, Genes) are carried through
    using the first observed value per peptide.
    """
    required = ("Protein.Group", "Stripped.Sequence")
    missing = [c for c in required if c not in filtered.columns]
    if missing:
        raise KeyError(f"Missing required DIA-NN columns: {missing}")
    if quant_col not in filtered.columns:
        raise KeyError(f"Quant column {quant_col!r} not in report.")
    if run_col not in filtered.columns:
        raise KeyError(f"Run column {run_col!r} not in report.")

    df = filtered.copy()
    df[quant_col] = pd.to_numeric(df[quant_col], errors="coerce")
    df = df.dropna(subset=[quant_col])

    primary_keys = ["Protein.Group", "Stripped.Sequence"]
    aux_ids = [c for c in AUX_ID_COLS if c in df.columns]

    # Sum precursor intensities into (peptide, run) cells, then pivot wide.
    long = (
        df.groupby(primary_keys + [run_col], dropna=False, observed=True)[quant_col]
          .sum().reset_index()
    )
    wide = long.pivot_table(
        index=primary_keys, columns=run_col, values=quant_col, aggfunc="sum"
    )
    wide = wide[sorted(wide.columns)]
    run_cols = list(wide.columns)

    if aux_ids:
        first_ids = (
            df.groupby(primary_keys, dropna=False, observed=True)[aux_ids].first()
        )
        wide = first_ids.join(wide)

    wide = wide.reset_index()
    wide.columns.name = None
    final_cols = ["Protein.Group"] + aux_ids + ["Stripped.Sequence"] + run_cols
    final_cols = [c for c in final_cols if c in wide.columns]
    wide = wide[final_cols]
    return wide, run_cols


# ---------------------------------------------------------------- FASTA

def _compute_average_mw(seq):
    """Average MW (Da) from amino-acid sequence using standard residue masses."""
    return sum(_AA_AVG.get(a, 0.0) for a in seq.upper()) + _WATER_AVG


def parse_fasta_annotations(fasta_path):
    """Parse a UniProt-format FASTA into {accession: (gene_symbol, mw_da)}.

    Supports both SwissProt (>sp|...) and TrEMBL (>tr|...) headers. The gene
    symbol comes from the GN= field; MW is computed from the sequence using
    standard average residue masses.
    """
    mapping = {}
    cur_acc = None
    cur_gene = ""
    cur_seq = []

    def flush():
        if cur_acc is None:
            return
        mapping[cur_acc] = (cur_gene, _compute_average_mw("".join(cur_seq)))

    with open(fasta_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith(">"):
                flush()
                m = FASTA_HEADER_RE.match(line)
                if m:
                    cur_acc = m.group(2)
                    gn = GENE_RE.search(line)
                    cur_gene = gn.group(1) if gn else ""
                else:
                    cur_acc = None
                    cur_gene = ""
                cur_seq = []
            else:
                if cur_acc is not None:
                    cur_seq.append(line.strip())
        flush()
    return mapping


def _first_accession(pg):
    """First accession from a semicolon/comma-separated Protein.Group string."""
    if not isinstance(pg, str) or not pg:
        return ""
    for sep in (";", ","):
        if sep in pg:
            return pg.split(sep)[0].strip()
    return pg.strip()


def add_annotation_columns(df, lookup):
    """Insert Gene and Protein.MW columns after Protein.Group.

    Both values come from looking up the FIRST accession in each Protein.Group
    cell against the FASTA-derived lookup dict.
    """
    if "Protein.Group" not in df.columns:
        return df
    accs = df["Protein.Group"].map(_first_accession)
    genes = accs.map(lambda a: lookup.get(a, ("", float("nan")))[0])
    mws = accs.map(lambda a: lookup.get(a, ("", float("nan")))[1])
    out = df.copy()
    for col in ("Gene", "Protein.MW"):
        if col in out.columns:
            out = out.drop(columns=[col])
    insert_at = out.columns.get_loc("Protein.Group") + 1
    out.insert(insert_at, "Gene", genes.values)
    out.insert(insert_at + 1, "Protein.MW", mws.values)
    return out
