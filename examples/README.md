# Example dataset

This folder will hold a small example dataset so that a new user can run xTALK
end to end without supplying their own data.

## Expected inputs

Place two files here:

| File | Description |
|---|---|
| `example_report.parquet` | A DIA-NN precursor-level report. A few runs are enough. |
| `example.fasta` | The UniProt FASTA used for that search. |

## Running the example

```bash
python ../pipeline.py \
    --report     example_report.parquet \
    --fasta      example.fasta \
    --output-dir example_output
```

## Required columns in the DIA-NN report

| Column | Used for |
|---|---|
| `Run` | Sample identifier |
| `Protein.Group` | Protein group accession(s) |
| `Stripped.Sequence` | Peptide sequence without modifications |
| `Precursor.Normalised` | Quantity (summed across charge states and modified forms) |
| `Q.Value` | Precursor-level q-value (filtered at ≤ 0.01) |
| `PG.Q.Value` | Protein-group q-value (filtered at ≤ 0.01) |
| `Proteotypic` | Proteotypic flag assigned by DIA-NN |

## Before adding data here

Example data must not contain donor identifiers, and must be small enough for a
Git repository (tens of megabytes at most). Raw MS files and full reports are
excluded by `.gitignore`.
