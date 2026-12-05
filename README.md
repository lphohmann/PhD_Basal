# Molecular Profiling of Basal-like Tumors in ER+/HER2− Breast Cancer

Code for the multi-omics profiling of the Basal-like subtype in ER+/HER2− breast cancer, using clinical, transcriptomic, whole-genome sequencing and copy-number data from SCAN-B, METABRIC and BASIS.

## Repository structure

```
.
├── scripts/
│   ├── 1_clinical/        # Clinical variables, survival analysis, cohort sample files, supplementary tables
│   ├── 2_transcriptomic/  # Preprocessing, differential expression, UMAP, metagenes, single-gene analyses
│   ├── 3_WGS/             # Mutations, drivers, signatures, HRD, kataegis, mutational burden
│   ├── 4_CN/              # Copy-number profiles, frequencies, gene-level tests
│   ├── src/               # Shared general functions
│   └── LICENSE
└── .gitignore
```

Each analysis folder has its own `src/` with module helper functions where needed. Scripts are prefixed by module (`clin_`, `tscr_`, `wgs_`, `cn_`) and by cohort (`SCANB`, `METABRIC`, `BASIS`); `_TNBC` and `_All` suffixes mark the TNBC subset and the full cohort analyses.

## Data availability

Patient-level data are not included in this repository due to privacy and data-governance restrictions. *(Add access instructions / accession numbers.)*

## License

See [`scripts/LICENSE`](scripts/LICENSE).
