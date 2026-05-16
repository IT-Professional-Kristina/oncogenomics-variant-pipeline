# =======================================
# Oncogenomics Variant Analysis Pipeline
# Phase 1: Load ClinVar Data
# Author: Kristina Ankrah
# =======================================

# Step 1: Install required packages (only need to run once)
install.packages(c("tidyverse", "data.table", "janitor"))

# Step 2: Load libraries
library(tidyverse)
library(data.table)
library(janitor)

# Step 3: Download ClinVar variant summary from NCBI
# This is the same database clinical labs use to classify variants

clinvar_url <- "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"

download.file(
  url = clinvar_url,
  destfile = "variant_summary.txt.gz",
  mode = "wb"
)

message("Download complete.")

# Step 4: Read ClinVar data into R
clinvar_raw <- fread(
  "variant_summary.txt.gz",
  sep = "\t",
  quote = "",
  fill = TRUE,
  na.strings = c("", ".", "-1", "na", "NA")
)

message(paste("Rows loaded:", nrow(clinvar_raw)))
message(paste("Columns loaded:", ncol(clinvar_raw)))

# Step 5: First look at the data
glimpse(clinvar_raw)

# See the column names cleanly
colnames(clinvar_raw)

# Preview first 6 rows
head(clinvar_raw)

# Step 6: Filter to human pathogenic cancer variants
clinvar_cancer <- clinvar_raw |>
  clean_names() |>
  filter(
    assembly == "GRCh38",
    origin_simple == "germline" | origin_simple == "somatic",
    str_detect(clinical_significance, "Pathogenic|Likely pathogenic"),
    str_detect(phenotype_list, regex(
      "cancer|tumor|carcinoma|leukemia|lymphoma|melanoma|sarcoma|glioma|neoplasm",
      ignore_case = TRUE
    ))
  ) |>
  select(
    gene_symbol,
    clinical_significance,
    phenotype_list,
    chromosome,
    start,
    stop,
    reference_allele_vcf,
    alternate_allele_vcf,
    type,
    review_status,
    number_submitters,
    oncogenicity,
    somatic_clinical_impact
  )
message(paste("Oncology variants:", nrow(clinvar_cancer)))

# Step 7: Preview the filtered oncology dataset
glimpse(clinvar_cancer)

# Check which genes appear most frequently
clinvar_cancer |>
  count(gene_symbol, sort = TRUE) |>
  head(20)
# Check your known variants are in here
clinvar_cancer |>
  filter(gene_symbol%in% c("BRAF", "TP53", "KRAS", "EGFR", "ERBB2", "ABL1"))

# Step 8: Save the clean oncology dataset
write_csv(clinvar_cancer, "clinvar_cancer_variants.csv")

message("Dataset saved.")
