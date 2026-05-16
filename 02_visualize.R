# ===========================================
# Oncogenomics Variant Analysis Pipeline
# Phase 2: QC Metrics + Visualizations
# Author: Kristina Ankrah
# ===========================================

library(tidyverse)
library(janitor)

# Load your clean dataset
clinvar_cancer <- read_csv("clinvar_cancer_variants.csv")

message(paste("Variants loaded:", nrow(clinvar_cancer)))

# Visualization 1: Top 20 cancer genes by pathogenic variant count
top_genes <- clinvar_cancer |>
  count(gene_symbol, sort = TRUE) |>
  head(20)

ggplot(top_genes, aes(x = reorder(gene_symbol, n), y = n, fill = n)) +
  geom_col() +
  coord_flip() +
  scale_fill_gradient(low = "#2196F3", high = "#B71C1C") +
  labs(
    title = "Top 20 Genes by Pathogenic Variant Count",
    subtitle = "ClinVar | Human Oncology Variants | GRCh38",
    x = "Gene",
    y = "Number of Pathogenic Variants",
    fill = "Count",
    caption = "Source: NCBI ClinVar"

  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "none"

  )
ggsave("plot1_top_genes.png", width = 10, height = 7, dpi = 300)

# Visualization 2: Variant type distribution
variant_types <- clinvar_cancer |>
  count(type, sort = TRUE) |>
  mutate(percent = round(n / sum(n) * 100, 1))
ggplot(variant_types, aes(x = reorder(type, n), y = n, fill = type)) +
  geom_col(show.legend = FALSE) +
  geom_text(aes(label = paste0(percent, "%")),
           hjust = -0.1, size = 3.5) +
  coord_flip() +
  scale_fill_brewer(palette = "Set2") +
  scale_y_continuous(expand = expansion(mult = c(0,0.15))) +
  labs(
    title = "Pathogenic Variant Types in Cancer Genes",
    subtitle = "ClinVar | Human Oncology Variants | GRCh38",
    x = "Variant Type",
    y = "Count",
    caption = "Source: NCBI ClinVar"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"))

ggsave("plot2_variant_types.png", width = 10, height = 7, dpi = 300)

# Visualization 3: Evidence quality distribution
review_quality <- clinvar_cancer |>
  count(review_status, sort = TRUE) |>
  mutate(
    percent = round(n /sum(n) * 100, 1),
    quality_tier = case_when(
      str_detect(review_status, "practice guidelines") ~ "Tier 1: Highest",
      str_detect(review_status, "expert panel") ~ "Tier 2: Expert",
      str_detect(review_status, "multiple submitters") ~ "Tier 3: Multi-Lab",
      str_detect(review_status, "single submitter") ~ "Tier 4: Single Lab",
      TRUE ~ "Tier 5: No Criteria"
    )
  )
ggplot(review_quality,
       aes(x = reorder(review_status, n), y = n, fill = quality_tier)) +
  geom_col() +
  geom_text(aes(label = paste0(percent, "%")),
            hjust = -0.1, size = 3.5) +
  coord_flip() +
  scale_fill_manual(values = c(
    "Tier 1: Highest" ="#1B5E20",
    "Tier 2: Expert"  ="#388E3C",
    "Tier 3: Mult-Lab" = "#F9A825",
    "Tier 4: Single Lab" = "#EF6C00",
    "Tier 5: No Criteria" = "#B71C1C"
  )) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = "Variant Evidence Quality by Review Status",
    subtitle = "ClinVar | Human Oncology Variants | GRCh38",
    x = "Review Status",
    y = "Number of Variants",
    fill = "Quality Tier",
    caption = "Source: NCBI ClinVar"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))
ggsave("plot3_review_quality.png", width = 11, height = 7, dpi = 300)

# Visualization 4: Azure portfolio variants in real ClinVar data
azure_variants <- clinvar_cancer |>
  filter(gene_symbol %in% c("BRAF", "TP53", "KRAS", "EGFR", "ERBB2", "ABL1")) |>
  count(gene_symbol, clinical_significance, sort = TRUE)

ggplot(azure_variants,
       aes(x = reorder(gene_symbol, n), y = n, fill = clinical_significance))  +
  geom_col(position = "stack") +
  geom_text(aes(label = n),
            position = position_stack(vjust = 0.5),
            color = "white", fontface = "bold", size = 4) +
  coord_flip() +
  scale_fill_manual(values = c(
    "Pathogenic" ="#B71C1C",
    "Likely pathogenic" = "#E57373"

  )) +
  labs(
    title = "Pathogenic Variants in Azure Portfolio Genes",
    subtitle = "BRAF | TP53 | KRAS | EGFR | ERBB2 | ABL1 - ClinVar GRCh38 ",
    x = "Gene",
    y = "Number of ClinVar Entries",
    fill = "Classification",
    caption = "Source: NCBI ClinVar | Genes from Azure Genomics Research Platform"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"))
ggsave("plot4_azure_variants.png", width = 11, height = 7, dpi = 300)
