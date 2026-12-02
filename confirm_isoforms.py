"""Isoform / variant / PTM confirmation for xTalk divergent peptides.

Takes the divergent peptides flagged by proteoform_assessment.py and asks, for
each one, *why* it might diverge — by matching it against UniProt isoform
sequences and feature annotations fetched live from the UniProt REST API.

Evidence tiers (strongest to weakest)
-------------------------------------
    Tier 1 - direct sequence proof
        * isoform-specific : peptide is an exact substring of a non-canonical
          isoform and is absent from the canonical sequence (or vice-versa).
        * variant sequence : peptide aligns to the canonical with a single
          residue change that matches a curated Natural variant (with rsID).
    Tier 2 - regional overlap
        * splice region : peptide overlaps a VAR_SEQ ("Alternative sequence").
        * variant region: peptide overlaps a Natural variant position.
        * PTM site      : peptide overlaps a Modified residue.
    Tier 3 - quantitative concordance
        * two or more divergent peptides of the same protein that map to the
          same isoform/region AND co-vary across samples -> proteoform group.
    (No evidence -> likely interference / artifact / novel sequence.)

Data source: live UniProt REST (queries only the flagged accessions).
    isoforms : https://rest.uniprot.org/uniprotkb/search?query=accession:<ACC>
                   &includeIsoform=true&format=fasta
    features : https://rest.uniprot.org/uniprotkb/<ACC>.gff

Standalone use
--------------
    python confirm_isoforms.py --assessment peptide_consistency_assessment.xlsx \
        [--peptides proteotypic_peptides.csv] [--out isoform_variant_confirmation.xlsx]

The --peptides file (the run's proteotypic_peptides.csv) is optional; if given,
Tier-3 concordance uses real peptide co-variation, otherwise it falls back to
co-mapping only. No existing output files are modified.
"""
from __future__ import annotations

import argparse
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

UNIPROT = "https://rest.uniprot.org/uniprotkb"
_RS_RE = re.compile(r"(rs\d+)")
_SUB_RE = re.compile(r"\b([A-Z])->([A-Z])\b")
_ISO_RE = re.compile(r"[Ii]soform\s+(\w+)")
META_COLS = {
    "Protein.Group", "Gene", "Protein.MW", "Protein.Ids", "Protein.Names",
    "Genes", "Stripped.Sequence", "Verdict", "Verdict_Reason",
}


# --------------------------------------------------------------------------
# UniProt REST (live), with a tiny in-memory cache + retry
# --------------------------------------------------------------------------

class UniProtClient:
    def __init__(self, timeout=30, retries=3, pause=0.34):
        self.timeout = timeout
        self.retries = retries
        self.pause = pause
        self._fasta: dict[str, dict] = {}
        self._gff: dict[str, list] = {}
        self.errors: list[str] = []

    def _get(self, url):
        last = None
        for attempt in range(self.retries):
            try:
                req = urllib.request.Request(
                    url, headers={"User-Agent": "xTalk/1.0 (isoform-confirm)"})
                with urllib.request.urlopen(req, timeout=self.timeout) as r:
                    return r.read().decode("utf-8", errors="ignore")
            except Exception as e:  # noqa: BLE001
                last = e
                time.sleep(self.pause * (attempt + 1))
        raise last

    def isoforms(self, acc):
        """Return {isoform_id: sequence}. isoform_id is the UniProt id (acc, acc-2...)."""
        if acc in self._fasta:
            return self._fasta[acc]
        url = (f"{UNIPROT}/search?query=accession:{urllib.parse.quote(acc)}"
               f"&includeIsoform=true&format=fasta")
        out: dict[str, str] = {}
        try:
            text = self._get(url)
            cur, seq = None, []
            for line in text.splitlines():
                if line.startswith(">"):
                    if cur:
                        out[cur] = "".join(seq)
                    m = re.match(r">\w+\|([^|]+)\|", line)
                    cur = m.group(1) if m else line[1:].split()[0]
                    seq = []
                else:
                    seq.append(line.strip())
            if cur:
                out[cur] = "".join(seq)
        except Exception as e:  # noqa: BLE001
            self.errors.append(f"isoforms {acc}: {e}")
        self._fasta[acc] = out
        time.sleep(self.pause)
        return out

    def features(self, acc):
        """Return list of {type, start, end, note, rsids, orig, alt, isoform, fid}."""
        if acc in self._gff:
            return self._gff[acc]
        feats = []
        try:
            text = self._get(f"{UNIPROT}/{urllib.parse.quote(acc)}.gff")
            for line in text.splitlines():
                if not line or line.startswith("#"):
                    continue
                cols = line.split("\t")
                if len(cols) < 9:
                    continue
                ftype = cols[2]
                try:
                    start, end = int(cols[3]), int(cols[4])
                except ValueError:
                    continue
                attrs = cols[8]
                note = ""
                fid = ""
                for kv in attrs.split(";"):
                    kv = kv.strip()
                    if kv.startswith("Note="):
                        note = kv[5:]
                    elif kv.startswith("ID="):
                        fid = kv[3:]
                rsids = _RS_RE.findall(attrs)
                sub = _SUB_RE.search(note)
                orig, alt = (sub.group(1), sub.group(2)) if sub else ("", "")
                iso = _ISO_RE.search(note)
                feats.append(dict(type=ftype, start=start, end=end, note=note,
                                  rsids=rsids, orig=orig, alt=alt,
                                  isoform=(iso.group(1) if iso else ""), fid=fid))
        except Exception as e:  # noqa: BLE001
            self.errors.append(f"features {acc}: {e}")
        self._gff[acc] = feats
        time.sleep(self.pause)
        return feats


# --------------------------------------------------------------------------
# Offline client — same interface, fed by local files you download once
# --------------------------------------------------------------------------

_AA3TO1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V",
}
_HUMSAVAR_CHANGE = re.compile(r"p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})")


class OfflineClient:
    """Drop-in replacement for UniProtClient that reads local downloads instead
    of querying the web. Provide:

        * one or more isoform FASTA files (use the UniProt human proteome
          download "canonical & isoform", or uniprot_sprot_varsplic.fasta plus
          your run FASTA so canonical sequences are present), and
        * optionally humsavar.txt for curated variants (with rsID).

    Offline evidence covers Tier 1 isoform-specific matches and variant
    matches. Splice-region (VAR_SEQ) and PTM-site overlaps are NOT available
    offline (those need the per-protein feature table), so those tiers are
    simply not reported in offline mode.
    """

    def __init__(self, isoform_fastas=None, humsavar=None):
        self.errors = []
        self._iso = {}    # base_acc -> {isoform_id: sequence}
        self._feat = {}   # acc -> [feature dicts]
        for fp in (isoform_fastas or []):
            if fp:
                self._load_fasta(fp)
        if humsavar:
            self._load_humsavar(humsavar)

    def _load_fasta(self, path):
        try:
            cur, seq = None, []

            def flush():
                if cur:
                    base = cur.split("-")[0]
                    self._iso.setdefault(base, {})[cur] = "".join(seq)

            with open(path, "r", encoding="utf-8", errors="ignore") as f:
                for line in f:
                    if line.startswith(">"):
                        flush()
                        m = re.match(r">\w+\|([^|]+)\|", line) or re.match(r">(\S+)", line)
                        cur = m.group(1) if m else None
                        seq = []
                    else:
                        seq.append(line.strip())
                flush()
        except Exception as e:  # noqa: BLE001
            self.errors.append(f"fasta {path}: {e}")

    def _load_humsavar(self, path):
        try:
            with open(path, "r", encoding="utf-8", errors="ignore") as f:
                for line in f:
                    toks = line.split()
                    if len(toks) < 4 or not toks[2].startswith("VAR_"):
                        continue
                    acc = toks[1]
                    m = _HUMSAVAR_CHANGE.search(line)
                    if not m:
                        continue
                    orig = _AA3TO1.get(m.group(1).capitalize(), "")
                    alt = _AA3TO1.get(m.group(3).capitalize(), "")
                    if not orig or not alt:
                        continue
                    pos = int(m.group(2))
                    rs = _RS_RE.findall(line)
                    self._feat.setdefault(acc, []).append(dict(
                        type="Natural variant", start=pos, end=pos,
                        note=f"{toks[3]}", rsids=rs, orig=orig, alt=alt,
                        isoform="", fid=toks[2]))
        except Exception as e:  # noqa: BLE001
            self.errors.append(f"humsavar {path}: {e}")

    def isoforms(self, acc):
        return self._iso.get(acc, {})

    def features(self, acc):
        return self._feat.get(acc, [])


# --------------------------------------------------------------------------
# Sequence alignment helpers
# --------------------------------------------------------------------------

def best_alignment(pep, seq, max_mm=2):
    """Best ungapped placement of pep in seq.

    Returns (n_mismatches, start0, mismatches) where start0 is 0-based and
    mismatches is a list of (canonical_pos_1based, seq_residue, pep_residue).
    Returns (None, None, None) if seq shorter than pep.
    """
    L, S = len(pep), len(seq)
    if L == 0 or S < L:
        return None, None, None
    best = (L + 1, None, None)
    for i in range(S - L + 1):
        mm = []
        ok = True
        for j in range(L):
            if seq[i + j] != pep[j]:
                mm.append((i + j + 1, seq[i + j], pep[j]))
                if len(mm) > max_mm:
                    ok = False
                    break
        if ok and len(mm) < best[0]:
            best = (len(mm), i, mm)
            if len(mm) == 0:
                break
    if best[1] is None:
        return None, None, None
    return best


def _overlaps(p_start, p_end, f_start, f_end):
    return not (p_end < f_start or p_start > f_end)


# --------------------------------------------------------------------------
# Per-peptide confirmation
# --------------------------------------------------------------------------

def confirm_peptide(pep, acc, client):
    """Return a dict of evidence for one divergent peptide."""
    isos = client.isoforms(acc)
    feats = client.features(acc)
    canonical = isos.get(acc) or (next(iter(isos.values()), "") if isos else "")

    res = dict(
        accession=acc, peptide=pep,
        canonical_pos="", in_canonical="", isoform_match="",
        splice_region="", variant_match="", ptm_site="",
        evidence_tier="No sequence evidence", details="", _group_key="",
    )
    if not canonical:
        res["details"] = "Could not retrieve sequence from UniProt."
        return res

    # --- alignment to canonical
    n_mm, start0, mm = best_alignment(pep, canonical, max_mm=2)
    in_canon = (n_mm == 0)
    res["in_canonical"] = "yes" if in_canon else ("near (%d mismatch)" % n_mm
                                                  if n_mm else "no")
    p_start = (start0 + 1) if start0 is not None else None
    p_end = (start0 + len(pep)) if start0 is not None else None
    if p_start:
        res["canonical_pos"] = f"{p_start}-{p_end}"

    tiers = []  # collect (priority, label) ; lower priority value = stronger
    details = []

    # --- Tier 1a: isoform-specific (exact substring logic)
    contain = [iid for iid, s in isos.items() if pep in s]
    noncanon_hits = [i for i in contain if i != acc]
    if noncanon_hits and not in_canon:
        res["isoform_match"] = "specific to " + ", ".join(noncanon_hits)
        tiers.append((1, "Tier 1 - isoform-specific sequence"))
        details.append(f"Exact match in {', '.join(noncanon_hits)} but not the canonical.")
        res["_group_key"] = "iso:" + ",".join(sorted(noncanon_hits))

    # --- Tier 1b: single-residue variant match
    if n_mm == 1 and p_start:
        (vpos, can_res, pep_res) = mm[0]
        for f in feats:
            if f["type"] == "Natural variant" and f["start"] == vpos == f["end"]:
                if f["orig"] == can_res and f["alt"] == pep_res:
                    tag = (", ".join(f["rsids"]) or f["fid"] or "variant")
                    allele = f["note"].split(".")[0] if "allele" in f["note"] else ""
                    res["variant_match"] = f"{can_res}{vpos}{pep_res} ({tag})" + \
                        (f" [{allele}]" if allele else "")
                    tiers.append((1, "Tier 1 - variant sequence"))
                    details.append(
                        f"Single change {can_res}{vpos}{pep_res} matches curated "
                        f"variant {tag}" + (f" ({allele})" if allele else "") + ".")
                    res["_group_key"] = res["_group_key"] or f"var:{vpos}"
                    break

    # --- Region overlaps (Tier 2) — only meaningful if we placed the peptide
    if p_start:
        for f in feats:
            if not _overlaps(p_start, p_end, f["start"], f["end"]):
                continue
            if f["type"] == "Alternative sequence":
                # A large "Missing" feature is a truncation, not a discriminating
                # exon: every downstream peptide would trivially overlap it, so it
                # is not informative per-peptide splice evidence. Substitutions
                # (note contains "->") and exon-sized deletions are kept.
                is_missing = ("->" not in f["note"]) and ("Missing" in f["note"])
                if is_missing and (f["end"] - f["start"] + 1) > 80:
                    continue
                iso = f["isoform"] or "?"
                if not res["splice_region"]:
                    res["splice_region"] = f"VAR_SEQ {f['start']}-{f['end']} (isoform {iso})"
                    tiers.append((2, "Tier 2 - splice region"))
                    details.append(f"Overlaps alternatively-spliced region "
                                   f"{f['start']}-{f['end']} ({f['note'][:60]}).")
                    res["_group_key"] = res["_group_key"] or f"splice:{f['fid'] or f['start']}"
            elif f["type"] == "Natural variant" and not res["variant_match"]:
                tag = ", ".join(f["rsids"]) or f["fid"]
                res["variant_match"] = f"region {f['orig']}{f['start']}{f['alt']} ({tag})"
                tiers.append((2, "Tier 2 - variant region"))
                details.append(f"Overlaps variant position {f['start']} "
                               f"({f['orig']}->{f['alt']}, {tag}); residue match unconfirmed.")
            elif f["type"] in ("Modified residue", "Glycosylation", "Lipidation",
                               "Cross-link", "Disulfide bond"):
                if not res["ptm_site"]:
                    res["ptm_site"] = f"{f['type']} @ {f['start']} ({f['note'][:40]})"
                    tiers.append((2, "Tier 2 - PTM site"))
                    details.append(f"Contains {f['type'].lower()} at {f['start']} "
                                   f"({f['note'][:40]}).")

    if tiers:
        tiers.sort(key=lambda t: t[0])
        res["evidence_tier"] = tiers[0][1]
    else:
        details.append("No isoform/variant/PTM annotation overlaps this peptide — "
                       "consider interference, a novel proteoform, or an artifact.")
    res["details"] = " ".join(details)
    return res


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------

def _first_acc(pg):
    if not isinstance(pg, str) or not pg:
        return ""
    for sep in (";", ","):
        if sep in pg:
            return pg.split(sep)[0].strip()
    return pg.strip()


def _load_divergent(assessment_xlsx):
    xls = pd.ExcelFile(assessment_xlsx)
    sheet = ("All peptides (detail)" if "All peptides (detail)" in xls.sheet_names
             else "Divergent peptides")
    df = pd.read_excel(xls, sheet)
    if "Assessment" in df.columns:
        df = df[df["Assessment"] == "DIVERGENT"].copy()
    return df


def _read_peptide_table(path):
    """Read a peptide table from .csv or from a workbook's Data sheet (.xlsx)."""
    path = Path(path)
    if path.suffix.lower() in (".xlsx", ".xls"):
        xls = pd.ExcelFile(path)
        sheet = "Data" if "Data" in xls.sheet_names else xls.sheet_names[-1]
        return pd.read_excel(xls, sheet)
    return pd.read_csv(path)


def _concordance(conf_df, peptides_csv):
    """Group divergent peptides per protein that share evidence and (if peptide
    intensities are available) co-vary across samples."""
    groups = []
    pep_intens = None
    run_cols = []
    if peptides_csv and Path(peptides_csv).exists():
        pdf = _read_peptide_table(peptides_csv)
        run_cols = [c for c in pdf.columns if c not in META_COLS
                    and pd.api.types.is_numeric_dtype(pd.to_numeric(pdf[c], errors="coerce"))
                    and pd.to_numeric(pdf[c], errors="coerce").notna().mean() > 0.5]
        pep_intens = pdf

    for acc, g in conf_df.groupby("accession"):
        keyed = g[g["_group_key"] != ""]
        for key, gg in keyed.groupby("_group_key"):
            if len(gg) < 2:
                continue
            peps = gg["peptide"].tolist()
            corr = ""
            if pep_intens is not None and run_cols:
                sub = pep_intens[pep_intens["Stripped.Sequence"].isin(peps)]
                mat = np.log2(sub[run_cols].apply(pd.to_numeric, errors="coerce")
                              .where(lambda x: x > 0))
                if len(mat) >= 2:
                    cc = mat.T.corr(method="spearman").to_numpy()
                    iu = np.triu_indices_from(cc, k=1)
                    vals = cc[iu]
                    vals = vals[np.isfinite(vals)]
                    if vals.size:
                        corr = round(float(np.mean(vals)), 2)
            groups.append(dict(
                accession=acc, gene=gg["gene"].iloc[0] if "gene" in gg else "",
                shared_evidence=key, n_peptides=len(gg),
                peptides="; ".join(peps),
                mean_pairwise_corr=corr,
                interpretation=("Concordant proteoform group — peptides share the "
                                "same isoform/variant evidence"
                                + (" and co-vary across samples." if corr != "" and corr and corr > 0.5
                                   else ".")),
            ))
    return pd.DataFrame(groups)


def run(assessment_xlsx, peptides_csv=None, output_path=None, client=None,
        progress=None):
    div = _load_divergent(assessment_xlsx)
    if client is None:
        client = UniProtClient()
    rows = []
    accs = div["Protein.Group"].map(_first_acc) if "Protein.Group" in div.columns else []
    genes = div["Gene"] if "Gene" in div.columns else ["" for _ in range(len(div))]
    peps = div["Peptide"] if "Peptide" in div.columns else div.get("Stripped.Sequence")
    n = len(div)
    for i, (acc, gene, pep) in enumerate(zip(accs, genes, peps)):
        if progress:
            progress(f"Confirming {i+1}/{n}: {gene} {pep}", i / max(n, 1))
        if not acc or not isinstance(pep, str):
            continue
        r = confirm_peptide(pep, acc, client)
        r["gene"] = gene
        rows.append(r)
    conf_df = pd.DataFrame(rows)

    groups_df = _concordance(conf_df, peptides_csv) if not conf_df.empty else pd.DataFrame()

    if output_path is None:
        output_path = Path(assessment_xlsx).parent / "isoform_variant_confirmation.xlsx"
    write_excel(conf_df, groups_df, client, output_path,
                n_div=n)
    return output_path, conf_df, groups_df, client


# --------------------------------------------------------------------------
# Excel report
# --------------------------------------------------------------------------

def write_excel(conf_df, groups_df, client, output_path, n_div):
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    from openpyxl.utils import get_column_letter

    HEADER_FILL = PatternFill("solid", fgColor="1F2E5C")
    HEADER_FONT = Font(color="FFFFFF", bold=True, size=11)
    TITLE = Font(color="1F2E5C", bold=True, size=14)
    SUB = Font(color="55617D", size=10, italic=True)
    H2 = Font(color="1F2E5C", bold=True, size=12)
    BOLD = Font(bold=True, color="1F2E5C")
    T1_FILL = PatternFill("solid", fgColor="E3F7EC")   # green - strongest
    T2_FILL = PatternFill("solid", fgColor="FFF3DA")   # amber
    NONE_FILL = PatternFill("solid", fgColor="FDE8EB")  # red - no evidence
    thin = Side(style="thin", color="E0E6F0")
    BORDER = Border(left=thin, right=thin, top=thin, bottom=thin)
    WRAP = Alignment(wrap_text=True, vertical="top")

    def header(ws, ncol):
        for c in range(1, ncol + 1):
            cell = ws.cell(row=1, column=c)
            cell.fill = HEADER_FILL
            cell.font = HEADER_FONT
            cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            cell.border = BORDER

    def table(ws, df, tier_col=None, widths=None):
        ws.sheet_view.showGridLines = False
        if df is None or df.empty:
            ws.cell(row=1, column=1, value="(none)").font = SUB
            return
        for j, col in enumerate(df.columns, start=1):
            ws.cell(row=1, column=j, value=str(col))
        header(ws, len(df.columns))
        for i, (_, row) in enumerate(df.iterrows(), start=2):
            for j, col in enumerate(df.columns, start=1):
                v = row[col]
                if isinstance(v, float) and (np.isnan(v) or np.isinf(v)):
                    v = ""
                cell = ws.cell(row=i, column=j, value=v)
                cell.border = BORDER
                if col in ("details", "interpretation", "peptides"):
                    cell.alignment = WRAP
            if tier_col and tier_col in df.columns:
                t = str(row[tier_col])
                fill = (T1_FILL if t.startswith("Tier 1")
                        else NONE_FILL if t.startswith("No ")
                        else T2_FILL)
                for j in range(1, len(df.columns) + 1):
                    ws.cell(row=i, column=j).fill = fill
        for j, col in enumerate(df.columns, start=1):
            w = (widths or {}).get(col)
            if not w:
                sample = [len(str(col))] + [len(str(x)) for x in df[col].head(120).tolist()]
                w = min(max(max(sample) + 2, 10), 48)
            ws.column_dimensions[get_column_letter(j)].width = w
        ws.freeze_panes = "A2"
        ws.auto_filter.ref = f"A1:{get_column_letter(len(df.columns))}{len(df)+1}"

    from openpyxl import Workbook
    wb = Workbook()
    wb.remove(wb.active)

    # Read me
    ws = wb.create_sheet("Read me")
    ws.sheet_view.showGridLines = False
    lines = [
        ("Isoform / variant / PTM confirmation", TITLE),
        ("Sequence-level evidence for each divergent peptide, from live UniProt.", SUB),
        ("", None),
        ("What this is", H2),
        ("Each peptide your consistency check flagged as DIVERGENT is matched here "
         "against UniProt isoform sequences and feature annotations, to test WHY it "
         "behaves differently from the rest of its protein.", None),
        ("", None),
        ("Evidence tiers (colour-coded in the Confirmation tab)", H2),
        ("  Tier 1 (green) — direct sequence proof: the peptide is unique to a "
         "specific isoform, or carries a single residue change matching a curated "
         "variant (with rsID). This is confirmation.", None),
        ("  Tier 2 (amber) — regional overlap: the peptide sits on an "
         "alternatively-spliced region, a variant position, or a known PTM site. "
         "Strong corroboration; confirm the exact form by targeted MS.", None),
        ("  No evidence (red) — nothing in UniProt explains it: consider residual "
         "isobaric interference, a novel/unannotated proteoform, or an artifact.", None),
        ("", None),
        ("Concordance tab", H2),
        ("Tier 3: groups of >=2 divergent peptides from the same protein that share "
         "the same evidence and (if peptide intensities were supplied) co-vary across "
         "samples — the quantitative signature of a single proteoform.", None),
        ("", None),
        ("Recommended follow-up for Tier 1/2 hits: targeted PRM on the divergent "
         "peptide vs a canonical-region sibling, and/or correlation with RNA-seq "
         "isoform ratios.", Font(italic=True, color="B3243C")),
        ("", None),
        ("Source: UniProt REST (rest.uniprot.org), queried live for the flagged "
         "accessions only. Generated separately; no other output file is changed.", SUB),
    ]
    for i, (txt, font) in enumerate(lines, start=1):
        c = ws.cell(row=i, column=1, value=txt)
        if font:
            c.font = font
        c.alignment = WRAP
    ws.column_dimensions["A"].width = 112

    # Summary
    ws = wb.create_sheet("Summary")
    ws.sheet_view.showGridLines = False
    ws.cell(row=1, column=1, value="Confirmation summary").font = TITLE
    def tier_count(prefix):
        if conf_df.empty:
            return 0
        return int(conf_df["evidence_tier"].astype(str).str.startswith(prefix).sum())
    srows = [
        ("Divergent peptides submitted", n_div),
        ("Peptides with a result", 0 if conf_df.empty else len(conf_df)),
        ("Tier 1 — direct sequence proof", tier_count("Tier 1")),
        ("Tier 2 — regional overlap", tier_count("Tier 2")),
        ("No sequence evidence", tier_count("No ")),
        ("Proteins with a concordant group", 0 if groups_df.empty else groups_df["accession"].nunique()),
        ("UniProt fetch errors", len(client.errors)),
    ]
    for k, (label, val) in enumerate(srows):
        ws.cell(row=3 + k, column=1, value=label).font = BOLD
        ws.cell(row=3 + k, column=2, value=val)
    ws.column_dimensions["A"].width = 44
    ws.column_dimensions["B"].width = 18

    # Confirmation (main)
    show = ["gene", "accession", "peptide", "in_canonical", "canonical_pos",
            "isoform_match", "splice_region", "variant_match", "ptm_site",
            "evidence_tier", "details"]
    cdf = (conf_df[[c for c in show if c in conf_df.columns]].copy()
           if not conf_df.empty else pd.DataFrame(columns=show))
    if not cdf.empty:
        order = {"Tier 1": 0, "Tier 2": 1, "No ": 2}
        cdf["_o"] = cdf["evidence_tier"].astype(str).map(
            lambda t: next((v for k, v in order.items() if t.startswith(k)), 3))
        cdf = cdf.sort_values(["_o", "gene"]).drop(columns="_o")
    table(wb.create_sheet("Confirmation"), cdf, tier_col="evidence_tier",
          widths={"details": 60, "peptide": 24, "evidence_tier": 26,
                  "isoform_match": 22, "splice_region": 24, "variant_match": 24})

    # Concordance
    table(wb.create_sheet("Concordance (proteoform groups)"), groups_df,
          widths={"peptides": 50, "interpretation": 52})

    # UniProt errors (only if any)
    if client.errors:
        ws = wb.create_sheet("UniProt errors")
        ws.sheet_view.showGridLines = False
        ws.cell(row=1, column=1, value="Accessions that could not be fetched").font = H2
        for i, e in enumerate(client.errors, start=2):
            ws.cell(row=i, column=1, value=e)
        ws.column_dimensions["A"].width = 90

    order = ["Read me", "Summary", "Confirmation",
             "Concordance (proteoform groups)", "UniProt errors"]
    wb._sheets.sort(key=lambda s: order.index(s.title) if s.title in order else 99)
    wb.save(output_path)
    return output_path


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

if __name__ == "__main__":
    p = argparse.ArgumentParser(
        description="Confirm divergent peptides against UniProt isoforms / "
                    "variants / PTMs (live REST).")
    p.add_argument("--assessment", type=Path, required=True,
                   help="peptide_consistency_assessment.xlsx from a previous run")
    p.add_argument("--peptides", type=Path, default=None,
                   help="proteotypic_peptides.xlsx/.csv (optional; Tier-3 co-variation)")
    p.add_argument("--out", type=Path, default=None)
    p.add_argument("--offline", action="store_true",
                   help="Match against local files instead of the UniProt website.")
    p.add_argument("--isoform-fasta", type=Path, action="append", default=None,
                   help="Local isoform FASTA (repeatable). Use with --offline.")
    p.add_argument("--humsavar", type=Path, default=None,
                   help="Local humsavar.txt for variant matching. Use with --offline.")
    args = p.parse_args()

    def cb(msg, frac):
        print(f"  [{frac*100:5.1f}%] {msg}", file=sys.stderr)

    _client = None
    if args.offline:
        _client = OfflineClient(isoform_fastas=args.isoform_fasta,
                                humsavar=args.humsavar)

    out, conf, groups, client = run(
        args.assessment, peptides_csv=args.peptides, output_path=args.out,
        client=_client, progress=cb)
    n1 = int(conf["evidence_tier"].astype(str).str.startswith("Tier 1").sum()) if not conf.empty else 0
    n2 = int(conf["evidence_tier"].astype(str).str.startswith("Tier 2").sum()) if not conf.empty else 0
    print(f"\nConfirmed: {n1} Tier-1, {n2} Tier-2 of {len(conf)} divergent peptides.",
          file=sys.stderr)
    if client.errors:
        print(f"UniProt fetch errors: {len(client.errors)}", file=sys.stderr)
    print(f"Report: {out}", file=sys.stderr)
