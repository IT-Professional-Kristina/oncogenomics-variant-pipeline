# ==================================================
# Phase 3: Variant Annotation + Protein Consequences
# Author: Kristina Ankrah
# ==================================================

library(tidyverse)

# Load clean dataset
clinvar_cancer <- read_csv("clinvar_cancer_variants.csv")
message(paste("Variants loaded:", nrow(clinvar_cancer)))

# ___________STEP 1: Explore variant types ________________________
# First see what values exist in the 'type' column
clinvar_cancer %>%
  count(type, sort = TRUE)
# ___________STEP 2: Explore oncogenicity values____________________
clinvar_cancer %>%
  count(oncogenicity, sort = TRUE)
# ___________STEP 3: Explore somatic clinical impact values_________
clinvar_cancer %>%
  count(somatic_clinical_impact, sort = TRUE)
# ___________STEP 4: Filter to your 6 Azure portfolio genes__________
azure_genes <- clinvar_cancer %>%
  filter(gene_symbol %in% c("BRAF","TP53", "KRAS", "EGFR", "ERBB2", "ABL1"))
message(paste("Variants in Azure portfolio: ", nrow(azure_genes)))
# ── STEP 5: Derive protein consequences from variant type + allele data ───────
# In VCF format: net change = alt_length - ref_length
# Negative = deletion, Positive = insertion
# If abs(net_change) is divisible by 3 = in-frame (protein survives)
# If not divisible by 3 = frameshift (protein is scrambled downstream)

annotated <- azure_genes %>%
  mutate(
    ref_len    = nchar(reference_allele_vcf),
    alt_len    = nchar(alternate_allele_vcf),
    net_change = alt_len - ref_len,
    protein_consequence = case_when(
      type == "single nucleotide variant"              ~ "Point Mutation (SNV)",
      type == "Deletion"  & abs(net_change) %% 3 != 0 ~ "Frameshift Deletion",
      type == "Deletion"  & abs(net_change) %% 3 == 0 ~ "In-frame Deletion",
      type == "Insertion" & abs(net_change) %% 3 != 0 ~ "Frameshift Insertion",
      type == "Insertion" & abs(net_change) %% 3 == 0 ~ "In-frame Insertion",
      type == "Duplication"                            ~ "Duplication",
      type == "Indel"                                  ~ "Complex Indel",
      type == "Microsatellite"                         ~ "Microsatellite",
      type == "Inversion"                              ~ "Inversion",
      TRUE                                             ~ type
    ),
    clinical_tier = case_when(
      str_detect(clinical_significance, "Pathogenic")       ~ "Pathogenic",
      str_detect(clinical_significance, "Likely pathogenic") ~ "Likely Pathogenic",
      str_detect(clinical_significance, "Uncertain")         ~ "VUS",
      str_detect(clinical_significance, "Benign")            ~ "Benign/Likely Benign",
      TRUE                                                   ~ "Other"
    )
  )

# ── STEP 6: Check annotation results ─────────────────────────────────────────
annotated %>%
  count(gene_symbol, protein_consequence, sort = TRUE) %>%
  print(n = 30)

# ── STEP 7: Visualize consequence types by gene ───────────────────────────────
consequence_summary <- annotated %>%
  count(gene_symbol, protein_consequence) %>%
  group_by(gene_symbol) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()

ggplot(consequence_summary,
       aes(x = reorder(gene_symbol, -n),
           y = n,
           fill = protein_consequence)) +
  geom_col(position = "stack") +
  labs(
    title    = "Protein Consequence Types by Gene",
    subtitle = "Derived from variant type and allele length — 6 Azure Portfolio Genes",
    x        = "Gene",
    y        = "Number of ClinVar Variants",
    fill     = "Consequence Type",
    caption  = "Source: NCBI ClinVar | Annotation: Oncogenomics Variant Pipeline"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title    = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave("plot5_protein_consequences.png", width = 10, height = 7, dpi = 300)
message("Plot 5 saved.")

# ── STEP 8: Save the annotated dataset ───────────────────────────────────────
write_csv(annotated, "clinvar_annotated.csv")
message(paste("Annotated dataset saved:", nrow(annotated), "variants"))
