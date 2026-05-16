# ============================================================
# Oncogenomics Variant Analysis Pipeline
# Phase 5: Clinical Classification Logic
# Author: Kristina Ankrah
# ============================================================

library(tidyverse)

# Load annotated dataset from Phase 3
annotated <- read_csv("clinvar_annotated.csv")
message(paste("Variants loaded:", nrow(annotated)))

# ── STEP 1: Check review status values in your data ──────────────────────────
# Review status tells you HOW the classification was determined
annotated %>%
  count(review_status, sort = TRUE) %>%
  print()

# ── STEP 2: Build clinical confidence scoring system ─────────────────────────
# Each criterion adds points — higher total = stronger clinical evidence
# Maximum possible score = 11 points

classified <- annotated %>%
  mutate(
    # Evidence quality from review status (0-4 points)
    review_score = case_when(
      review_status == "reviewed by expert panel"               ~ 4,
      review_status == "criteria provided, multiple submitters" ~ 3,
      review_status == "criteria provided, single submitter"    ~ 2,
      review_status == "no assertion criteria provided"         ~ 1,
      TRUE                                                      ~ 0
    ),

    # Corroborating submitter count (0-3 points)
    submitter_score = case_when(
      number_submitters >= 10 ~ 3,
      number_submitters >= 5  ~ 2,
      number_submitters >= 2  ~ 1,
      TRUE                    ~ 0
    ),

    # Oncogenicity evidence (0-2 points)
    oncogenicity_score = case_when(
      oncogenicity == "Oncogenic"        ~ 2,
      oncogenicity == "Likely oncogenic" ~ 1,
      TRUE                               ~ 0
    ),

    # Somatic impact tier (0-2 points)
    somatic_score = case_when(
      somatic_clinical_impact == "Tier I - Strong"     ~ 2,
      somatic_clinical_impact == "Tier II - Potential" ~ 1,
      TRUE                                             ~ 0
    ),

    # Total confidence score
    confidence_score = review_score + submitter_score +
      oncogenicity_score + somatic_score,

    # Assign final confidence tier
    confidence_tier = case_when(
      confidence_score >= 7 ~ "Tier A — High Confidence",
      confidence_score >= 4 ~ "Tier B — Moderate Confidence",
      confidence_score >= 2 ~ "Tier C — Limited Evidence",
      TRUE                  ~ "Tier D — Minimal Evidence"
    )
  )

message(paste("Classified variants:", nrow(classified)))

# ── STEP 3: Summary by gene and confidence tier ───────────────────────────────
confidence_summary <- classified %>%
  count(gene_symbol, confidence_tier) %>%
  arrange(gene_symbol, confidence_tier)

print(confidence_summary)

# ── STEP 4: Show the highest confidence variants ──────────────────────────────
# These are the most actionable — what a clinical team acts on first
top_confidence <- classified %>%
  filter(confidence_tier == "Tier A — High Confidence") %>%
  select(gene_symbol, clinical_significance, protein_consequence,
         review_status, number_submitters, confidence_score) %>%
  arrange(desc(confidence_score))

print(top_confidence, n = 20)

# ── STEP 5: Visualize confidence tier distribution ───────────────────────────
tier_colors_confidence <- c(
  "Tier A — High Confidence"     = "#1B5E20",
  "Tier B — Moderate Confidence" = "#388E3C",
  "Tier C — Limited Evidence"    = "#FFA000",
  "Tier D — Minimal Evidence"    = "#B71C1C"
)

ggplot(confidence_summary,
       aes(x = reorder(gene_symbol, -n),
           y = n,
           fill = confidence_tier)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = tier_colors_confidence) +
  labs(
    title    = "Clinical Confidence Tier Distribution by Gene",
    subtitle = "Scored on: review status · submitter count · oncogenicity · somatic impact",
    x        = "Gene",
    y        = "Number of Variants",
    fill     = "Confidence Tier",
    caption  = "Source: NCBI ClinVar | Oncogenomics Variant Pipeline — Phase 5"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title      = element_text(face = "bold"),
        legend.position = "right")

ggsave("plot8_confidence_tiers.png", width = 11, height = 7, dpi = 300)
message("Plot 8 saved.")

# ── STEP 6: Save the fully classified dataset ─────────────────────────────────
write_csv(classified, "clinvar_classified.csv")
message(paste("Classified dataset saved:",
              nrow(classified), "variants,",
              ncol(classified), "variables"))
