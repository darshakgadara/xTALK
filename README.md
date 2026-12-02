# xTALK

Filters Leu/Ile cross-talk peptides from a DIA-NN report and recalculates protein abundance by the total protein approach (TPA), before and after filtering.

## Install

Python 3.9 or later.

```bash
git clone https://github.com/darshakgadara/xTALK.git
cd xTALK
pip install -r requirements.txt
```

Everything runs locally; no data leaves your computer.

## Run

App:

```bash
streamlit run app.py
```

On Windows, double-click `Launch_App.bat` instead. In the app, pick the DIA-NN report (or its folder) and one or more FASTA files, then run. Results go to `<data_folder>/xTalk output/`.

Command line:

```bash
python pipeline.py --report report.parquet --fasta uniprot_human.fasta --output-dir out
```

Options: `--quant-col` (default `Precursor.Normalised`), `--q-value` (0.01), `--pg-q-value` (0.01).

## What you need

| Input | Notes |
|---|---|
| DIA-NN precursor report | `.parquet`, `.tsv`, or `.csv`. Other search engines are not supported |
| FASTA | The same UniProt database used for the search |

Required report columns: `Run`, `Protein.Group`, `Stripped.Sequence`, `Precursor.Normalised`, `Q.Value`, `PG.Q.Value`, `Proteotypic`.

## What you get

| File | Contents |
|---|---|
| `proteotypic_peptides.xlsx` | Every peptide, retained or excluded, with its cross-talk counterpart and that counterpart's protein |
| `protein_TPA_all_peptides.xlsx` | TPA (pmol/mg) before filtering |
| `protein_TPA_filtered.xlsx` | TPA after filtering |
| `protein_TPA_comparison.csv` | Per-protein before/after comparison |
| `protein_SCTPA_filtered.xlsx` | Sequence-coverage-weighted TPA (optional, slowest step) |
| `sample_QC.xlsx` | Per-sample QC metrics |
| `run_settings.json` | All parameters and package versions |

Each `.xlsx` has a read-me tab, a summary tab, the formulas used, and the data table.

## Optional modules

- `proteoform_assessment.py` — flags peptides whose abundance does not track the rest of their protein across samples.
- `confirm_isoforms.py` — matches those peptides against UniProt isoform sequences and annotations.

## Citation

> Gadara, D.; Shaffer, G.; Prasad, B. xTALK: An Open-Source Tool for Detecting and Filtering Cross-Talk Peptides in DIA-Based Protein Quantification. *Manuscript submitted.*

MIT licensed. Please open a GitHub issue for bugs and feature requests.
