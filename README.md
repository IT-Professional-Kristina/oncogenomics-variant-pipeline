# Oncogenomics Variant Analysis Pipeline

**Author:** Kristina Ankrah  
**Language:** R 4.6.0  
**Data Source:** NCBI ClinVar (GRCh38)  
**Target Role:** Statistical Programmer — Clinical Bioinformatics

---

## Overview

A five-phase clinical bioinformatics pipeline built in R analyzing **611 
pathogenic and likely pathogenic variants** across six high-priority oncology 
genes: BRAF, TP53, KRAS, EGFR, ERBB2, and ABL1. Data sourced from the NCBI 
ClinVar database and processed through quality control, annotation, pathway 
analysis, and evidence-based clinical classification — mirroring the workflow 
of a statistical programmer supporting clinical tumor sequencing programs.

---

## Pipeline Phases

| Phase | Script | Description |
|-------|--------|-------------|
| 1 | `01_load_data.R` | ClinVar data ingestion and filtering — 36,934 → 611 variants |
| 2 | `02_visualize.R` | QC profiling — 4 publication-quality figures |
| 3 | `03_annotation.R` | Protein consequence derivation from allele data |
| 4 | `04_pathway_analysis.R` | Oncology pathway mapping and burden analysis |
| 5 | `05_classification.R` | Evidence-based clinical confidence scoring (0–11 points) |
| 6 | `06_clinical_report.Rmd` | R Markdown reproducible clinical report |

---

## Key Findings

- TP53 carries the highest variant burden (437) with the most diverse 
  consequence landscape including 166 frameshift deletions
- BRAF and KRAS are dominated by point mutations (SNVs) — consistent 
  with their single-codon hotspot biology (V600E, G12D)
- Only 4 of 611 variants (0.7%) achieve Tier A — High Confidence 
  classification under the multi-criterion evidence scoring system
- ABL1 T315I represents the gatekeeper resistance mechanism in CML — 
  blocking imatinib binding through a single amino acid substitution

---

## Skills Demonstrated

- R programming: dplyr, ggplot2, tidyr, knitr, R Markdown
- Clinical bioinformatics: variant annotation, QC pipeline logic, 
  ACMG-style classification
- Oncology domain knowledge: signaling pathways, targeted therapies, 
  variant consequence interpretation
- Reproducible research: structured project layout, documented code, 
  published clinical report

---

## Repository Structure

oncogenomics-variant-pipeline/
├── 01_load_data.R
├── 02_visualize.R
├── 03_annotation.R
├── 04_pathway_analysis.R
├── 05_classification.R
├── 06_clinical_report.Rmd
├── clinvar_cancer_variants.csv
├── clinvar_annotated.csv
├── clinvar_classified.csv
├── plot1_top_genes.png
├── plot2_variant_types.png
├── plot3_review_quality.png
├── plot4_azure_variants.png
├── plot5_protein_consequences.png
├── plot6_pathogenic_burden.png
├── plot7_tier_distribution.png
├── plot8_confidence_tiers.png
└── 06_clinical_report.html

---

## Data Source

NCBI ClinVar variant_summary.txt.gz (GRCh38). Raw file not included 
in repository due to size (418 MB). Download from: 
https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/

