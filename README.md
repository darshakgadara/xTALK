# xTALK

**Detecting and filtering Leu/Ile cross-talk peptides in DIA-based protein quantification.**

Leucine (Leu) and isoleucine (Ile) are isomeric residues with identical elemental
composition and mass. Two peptides from *different* proteins that differ only by a
Leu/Ile substitution therefore produce identical precursor and b-/y-fragment ion
masses, and cannot be distinguished by conventional collision-based fragmentation.
Such peptides can still be reported as proteotypic, so signal from one protein may
be assigned to another. We call this **Leu/Ile cross-talk**.

xTALK screens a DIA-NN peptide report for these ambiguities, excludes the affected
peptides, and recalculates protein abundance by the total protein approach (TPA).

---

## What it does

1. Reads a DIA-NN precursor-level report and the FASTA used for the search.
2. Replaces every Ile with Leu in each stripped peptide sequence.
3. Compares each detected peptide against an *in silico* tryptic digest of all
   proteins identified in the dataset. A peptide is flagged when, after
   substitution, it matches a peptide from a different identified protein.
   The counterpart peptide does **not** need to have been detected.
4. Excludes flagged peptides, then computes TPA abundance (pmol/mg protein) both
   with and without filtering, so the effect on every protein can be inspected.

**In silico digest:** cleavage C-terminal to Lys and Arg except before Pro,
up to 2 missed cleavages, peptides of 6–30 residues.

**Default identification filters:** precursor q ≤ 0.01, protein-group q ≤ 0.01,
precursors classified as proteotypic by DIA-NN, quantity from
`Precursor.Normalised` summed across charge states and modified forms.

---

## Installation

Requires Python 3.9 or later.

```bash
git clone https://github.com/darshakgadara/xTALK.git
cd xTALK
pip install -r requirements.txt
```

All processing runs locally; no data leaves your computer.

---

## Usage

### Graphical interface

```bash
streamlit run app.py
```

On Windows you can instead double-click `Launch_App.bat`.

Select the DIA-NN report folder or file and one or more FASTA files. Results are
written to `<data_folder>/xTalk output/`.

### Command line

```bash
python pipeline.py \
    --report    path/to/report.parquet \
    --fasta     path/to/uniprot_human.fasta \
    --output-dir path/to/output
```

Optional: `--quant-col` (default `Precursor.Normalised`),
`--q-value` (default 0.01), `--pg-q-value` (default 0.01).

---

## Inputs

| Input | Format | Notes |
|---|---|---|
| DIA-NN report | `.parquet`, `.tsv`, or `.csv` | Precursor-level report |
| Sequence database | `.fasta` | UniProt format; the same database used for the search |

Only DIA-NN output is supported. Spectronaut, MaxQuant and FragPipe reports are not
currently read.

---

## Outputs

Written to the chosen output directory:

| File | Contents |
|---|---|
| `proteotypic_peptides.xlsx` | Peptide-level table: retained or excluded, with the isomeric counterpart peptide and its protein accession |
| `protein_TPA_all_peptides.xlsx` | TPA abundance using all peptides |
| `protein_TPA_filtered.xlsx` | TPA abundance after cross-talk filtering |
| `protein_TPA_comparison.csv` | Protein-level comparison of unfiltered and filtered estimates |
| `protein_SCTPA_filtered.xlsx` | Sequence-coverage-weighted TPA (optional; the slowest step) |
| `sample_QC.xlsx` | Per-sample quality-control metrics |
| `run_settings.json` | All analysis parameters and package versions, for reproducibility |

Each `.xlsx` output contains a plain-language "Read me" tab, a summary tab, the
formulas used, and the data table.

**TPA abundance** for protein group *i* in sample *s*:

```
TPA[i,s] = ( intensity[i,s] / Σ intensity[·,s] ) × 1e9 / MW[i]
```

where `MW[i]` is the molecular weight of the first-listed accession in the protein
group, calculated from its FASTA sequence using average residue masses.

---

## Additional modules

These are not required for cross-talk filtering and are provided for further
exploration of the peptide-level data:

- `proteoform_assessment.py` — flags peptides whose abundance does not track the
  rest of their protein across samples (possible proteoforms, splice isoforms,
  sequence variants, or modified forms).
- `confirm_isoforms.py` — matches those divergent peptides against UniProt isoform
  sequences and feature annotations to suggest an explanation.

---

## Repository layout

```
xTALK/
├── app.py                     Streamlit graphical interface
├── pipeline.py                Processing pipeline (also a command-line entry point)
├── scripts/process_diann.py   DIA-NN report loading, filtering, peptide aggregation
├── output_docs.py             Self-documenting Excel output writer
├── proteoform_assessment.py   Optional: peptide-consistency assessment
├── confirm_isoforms.py        Optional: UniProt isoform/variant confirmation
├── examples/                  Example input format (see examples/README.md)
├── brand/                     Logo files
└── requirements.txt
```

---

## Citation

If you use xTALK, please cite:

> Gadara, D.; Shaffer, G.; Prasad, B. xTALK: An Open-Source Tool for Detecting and
> Filtering Cross-Talk Peptides in DIA-Based Protein Quantification. *Manuscript
> submitted.*

This citation will be updated when the paper is published.

---

## License

Released under the MIT License. See [LICENSE](LICENSE).

---

## Contact

Bhagwat Prasad — Division of Translational and Clinical Pharmacology,
Cincinnati Children's Hospital Medical Center, Cincinnati, OH, USA.

Please open an issue on this repository for bug reports and feature requests.
