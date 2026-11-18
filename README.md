# Coagulation and thrombin/PAR-associated gene expression in colorectal cancer

This repository contains the computational workflows for an integrated analysis of coagulation- and thrombin/PAR-associated gene expression across four independent colorectal cancer RNA-seq cohorts, using paired DESeq2 and edgeR pseudobulk models.

## Datasets

| Accession                                                                          | Data type           | Matched tumor–NAT pairs |
| ---------------------------------------------------------------------------------- | ------------------- | ----------------------- |
| [E-MTAB-12862](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-12862) | Bulk RNA-seq        | 120                     |
| [GSE251845](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE251845)          | Bulk RNA-seq        | 22                      |
| [GSE132465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465)          | Single-cell RNA-seq | 10                      |
| [GSE294300](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294300)          | Single-cell RNA-seq | 18                      |

## Repository structure

- `scripts/` — Analysis workflows
- `R/` — Shared functions
- `config/` — Analysis settings and gene panels
- `metadata/` — Cell-type annotations and marker definitions
- `tools/` — Data processing and verification utilities
- `environment/` — Software requirements
- `provenance/` — Data sources and checksums

## Reproducibility

The workflows were validated using R 4.6.1, Bioconductor 3.23 and Python 3.13.0.



Initialize the project using `scripts/shared/00_prepare_project.R`. Execute the numbered cohort-specific scripts, followed by the cross-cohort workflow, using a consistent `CRC_RUN_ID` for the latter.



Publication figures and supplementary tables are generated in `results/figures/` and `results/tables/`, respectively.

## Data availability

All input datasets are publicly available. Download scripts, software requirements and input provenance are provided in the repository. Raw data and generated results are excluded from version control.
