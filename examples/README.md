# Example dataset

Put a small DIA-NN report and its FASTA here, then run:

```bash
python ../pipeline.py --report example_report.parquet --fasta example.fasta --output-dir example_output
```

Example data must contain no donor identifiers. Raw MS files and full reports are excluded by `.gitignore`.
