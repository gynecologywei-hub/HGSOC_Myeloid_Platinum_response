# HGSOC Myeloid Heterogeneity and Platinum Response Analysis

This repository contains the R source code for the study of myeloid cell heterogeneity in High-Grade Serous Ovarian Cancer (HGSOC) across different platinum response states.

## Project Overview
The analysis focuses on the tumor microenvironment (TME), specifically identifying key macrophage sub-populations (e.g., TREM2+, SPP1+, FOLR2+) and their roles in platinum resistance through single-cell RNA sequencing (scRNA-seq) data.

## Key Scripts
- **HGSOC.R**: Main preprocessing, integration (Seurat), and initial clustering.
- **HGSOC_myeloid_Platinum.R**: Detailed sub-clustering and differential expression analysis for myeloid lineages across platinum-sensitive and resistant samples.

## Dependencies
- R (>= 4.0)
- Seurat
- tidyverse
- ggplot2
- (Include other key packages like CellChat or Harmony if used)

## Data Availability
The raw sequencing data and processed Seurat objects (.h5ad/.rds) are available at:
- **GEO**: [GSEXXXXXX] (Replace with your actual ID)
- **Zenodo/Figshare**: [Link if applicable]

## Contact
For any questions regarding the code, please contact [Your Name/Email].
