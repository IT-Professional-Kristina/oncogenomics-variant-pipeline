# ============================================================
# Oncogenomics Variant Analysis Pipeline
# Phase 4: Oncology Pathway Analysis
# Author: Kristina Ankrah
# ============================================================

library(tidyverse)

# Load the annotated dataset from Phase 3
annotated <- read_csv("clinvar_annotated.csv")
message(paste("Annotated variants loaded:", nrow(annotated)))

# ── STEP 1: Map each gene to its biological pathway ──────────────────────────
# These assignments are based on established cancer biology:
# RAS-MAPK is the growth signaling highway — BRAF and KRAS are
# both accelerators on this same road. EGFR and ERBB2 sit upstream
# as the on-ramps. TP53 is a completely separate DNA damage system.
# ABL1 is driven by chromosomal translocation (BCR-ABL1 fusion).

pathway_map <- tibble(
  gene_symbol = c("BRAF",    "KRAS",    "EGFR",                    "ERBB2",                   "TP53",                 "ABL1"),
  pathway     = c("RAS-MAPK","RAS-MAPK","Receptor Tyrosine Kinase","Receptor Tyrosine Kinase","DNA Damage Response",  "Fusion Kinase Signaling"),
  gene_role   = c("Oncogene","Oncogene","Oncogene",                "Oncogene",                "Tumor Suppressor",     "Fusion Oncogene"),
  drug_target = c("Vemurafenib / Dabrafenib",
                  "Sotorasib / Adagrasib",
                  "Osimertinib / Erlotinib",
                  "Trastuzumab / T-DXd",
                  "MDM2 inhibitors (clinical trials)",
                  "Imatinib / Ponatinib")
)

# Join pathway data onto annotated variants
pathway_data <- annotated %>%
  left_join(pathway_map, by = "gene_symbol")

# Verify the join worked
pathway_data %>%
  count(gene_symbol, pathway, gene_role) %>%
  print()

# ── STEP 3: Pathogenic burden by gene and pathway ────────────────────────────
pathogenic_burden <- pathway_data %>%
  filter(clinical_tier %in% c("Pathogenic", "Likely Pathogenic")) %>%
  count(gene_symbol, pathway, gene_role,
        name = "pathogenic_count") %>%
  arrange(desc(pathogenic_count))

print(pathogenic_burden)

# ── STEP 4: Clinical tier distribution across all genes ──────────────────────
tier_distribution <- pathway_data %>%
  count(gene_symbol, clinical_tier) %>%
  group_by(gene_symbol) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()

print(tier_distribution)

# ── PLOT 6: Pathogenic burden by gene colored by pathway ─────────────────────
ggplot(pathogenic_burden,
       aes(x = reorder(gene_symbol, pathogenic_count),
           y = pathogenic_count,
           fill = pathway)) +
  geom_col() +
  geom_text(aes(label = pathogenic_count),
            hjust = -0.2, fontface = "bold", size = 4) +
  coord_flip() +
  scale_fill_manual(values = c(
    "RAS-MAPK"                 = "#B71C1C",
    "Receptor Tyrosine Kinase" = "#1565C0",
    "DNA Damage Response"      = "#4A148C",
    "Fusion Kinase Signaling"  = "#E65100"
  )) +
  labs(
    title    = "Pathogenic Variant Burden by Gene and Pathway",
    subtitle = "Pathogenic + Likely Pathogenic variants from ClinVar GRCh38",
    x = "Gene", y = "Number of Pathogenic Variants",
    fill = "Biological Pathway",
    caption  = "Source: NCBI ClinVar | Oncogenomics Variant Pipeline"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "bottom") +
  expand_limits(y = max(pathogenic_burden$pathogenic_count) * 1.15)

ggsave("plot6_pathogenic_burden.png", width = 10, height = 7, dpi = 300)
message("Plot 6 saved.")

# ── PLOT 7: Clinical tier distribution by gene ────────────────────────────────
ggplot(tier_distribution,
       aes(x = reorder(gene_symbol, -n),
           y = pct,
           fill = clinical_tier)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = c(
    "Pathogenic"           = "#B71C1C",
    "Likely Pathogenic"    = "#E57373",
    "VUS"                  = "#FFA000",
    "Benign/Likely Benign" = "#388E3C",
    "Other"                = "#90A4AE"
  )) +
  labs(
    title    = "Clinical Significance Distribution by Gene",
    subtitle = "Percentage of variants per ACMG tier — 6 Azure Portfolio Genes",
    x = "Gene", y = "Percentage of Variants (%)",
    fill = "Clinical Tier",
    caption  = "Source: NCBI ClinVar | Oncogenomics Variant Pipeline"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title    = element_text(face = "bold"),
        legend.position = "right")

ggsave("plot7_tier_distribution.png", width = 10, height = 7, dpi = 300)
message("Plot 7 saved.")
