# ==============================================================================
# 01_CBASS_Full_and_Common6_Comparison.R
# Reproducible batch processing of ALL site CBASS PAM files:
#   1) Full ramp (All available temps per run: 7-8 temps)
#   2) Common 6-temperature subset (29, 35, 36, 37, 38, 39 C)
#   3) Colony-level agreement & side-by-side LMM sensitivity check
# ==============================================================================

rm(list = ls())

# 1. Load packages
library(tidyverse)
library(CBASSED50)
library(lme4)
library(lmerTest)
library(MuMIn)
library(emmeans)
library(here)

# 2. Discover & read all site *_PAM.csv files automatically (no manual picking)
data_dir <- here("Data")
pam_files <- list.files(path = data_dir, pattern = "_PAM\\.csv$", full.names = TRUE)

if (length(pam_files) == 0) {
  stop("No '*_PAM.csv' files found in: ", data_dir)
}

cat("Found", length(pam_files), "PAM files:\n")
print(basename(pam_files))

raw_all <- map_dfr(pam_files, function(f) {
  df <- read.csv(f)
  df %>% dplyr::select(-any_of(c("PAM1", "PAM2", "comments")))
})

# 3. Helper function to run the exact CBASSED50 workflow on any subset
run_cbass_eds <- function(df, dataset_label, grouping_properties = c("Site", "Species"),
                          drm_formula = "Pam_value ~ Temperature") {
  cat("\n--- Fitting CBASS curves for:", dataset_label, "---\n")
  
  cbass_ds <- preprocess_dataset(df)
  validate_cbass_dataset(cbass_ds)
  
  models <- fit_drms(cbass_ds, grouping_properties, drm_formula, is_curveid = TRUE)
  eds <- get_all_eds_by_grouping_property(models)
  
  # Manual fix for single-replicate species in a run (e.g., Site 1 AHYA)
  eds$GroupingProperty[eds$GroupingProperty == "1_AHYA"] <- "1_AHYA_1"
  
  cbass_keys <- define_grouping_property(cbass_ds, grouping_properties) %>%
    mutate(GroupingProperty = paste(GroupingProperty, Genotype, sep = "_")) %>%
    dplyr::select(GroupingProperty, all_of(grouping_properties)) %>%
    distinct()
  
  eds %>%
    left_join(cbass_keys, by = "GroupingProperty") %>%
    mutate(
      Dataset        = dataset_label,
      SampleID_clean = toupper(trimws(GroupingProperty)),
      DW             = ED95 - ED5
    ) %>%
    relocate(Dataset, SampleID_clean, Site, Species, ED5, ED50, ED95, DW)
}

# 4. Run BOTH datasets: Full (7-8 temps) and Common 6 (29, 35, 36, 37, 38, 39 C)
common_6 <- c(29, 35, 36, 37, 38, 39)

eds_all <- run_cbass_eds(raw_all, dataset_label = "All")

eds_6t <- raw_all %>%
  filter(Temperature %in% common_6) %>%
  run_cbass_eds(dataset_label = "Common_6")

eds_combined <- bind_rows(eds_all, eds_6t)

# Save combined table
out_csv <- here("Data", "EDsdf_all_and_common6.csv")
write.csv(eds_combined, out_csv, row.names = FALSE)
cat("\nSaved combined ED table to:", out_csv, "\n")

# 5. Colony-level agreement check (All vs Common_6)
ed50_wide <- eds_combined %>%
  dplyr::select(SampleID_clean, Site, Species, Dataset, ED50) %>%
  pivot_wider(names_from = Dataset, values_from = ED50, names_prefix = "ED50_")

cat("\n==================== COLONY-LEVEL ED50 AGREEMENT (All vs Common_6) ====================\n")
agreement_summary <- ed50_wide %>%
  summarise(
    n            = sum(!is.na(ED50_All) & !is.na(ED50_Common_6)),
    r            = cor(ED50_All, ED50_Common_6, use = "complete.obs"),
    mean_bias    = mean(ED50_Common_6 - ED50_All, na.rm = TRUE),
    mean_abs_dif = mean(abs(ED50_Common_6 - ED50_All), na.rm = TRUE),
    max_abs_dif  = max(abs(ED50_Common_6 - ED50_All), na.rm = TRUE)
  )
print(agreement_summary)

# 6. Optional: Side-by-side LMM sensitivity check (runs if MAPP RData exists)
rdata_candidates <- c(
  here("Outputs", "iqr_winsor", "photophys_preprocessed_data2.RData"),
  here("Outputs", "photophys_preprocessed_data2.RData")
)
rdata_path <- rdata_candidates[file.exists(rdata_candidates)][1]

if (!is.na(rdata_path)) {
  cat("\nLoading MAPP phenotype assignments from:", rdata_path, "\n")
  load(rdata_path)
  
  df_sens <- meta_filteredK2 %>%
    filter(!is.na(Site), !is.na(Species), !is.na(K_3)) %>%
    mutate(
      SampleID_clean = toupper(trimws(SampleID_clean)),
      Species        = as.factor(Species),
      Site           = droplevels(as.factor(Site)),
      K_3            = droplevels(as.factor(K_3))
    ) %>%
    left_join(
      ed50_wide %>% dplyr::select(SampleID_clean, ED50_All, ED50_Common_6),
      by = "SampleID_clean"
    )
  
  m_full <- lmer(ED50_All      ~ Species + K_3 + (1 | Site), data = df_sens, REML = TRUE)
  m_6t   <- lmer(ED50_Common_6 ~ Species + K_3 + (1 | Site), data = df_sens, REML = TRUE)
  
  cat("\n--- FULL (7-8 temps) Type II ANOVA & R2 ---\n")
  print(anova(m_full, type = 2))
  print(r.squaredGLMM(m_full))
  
  cat("\n--- COMMON 6 (29,35,36,37,38,39 C) Type II ANOVA & R2 ---\n")
  print(anova(m_6t, type = 2))
  print(r.squaredGLMM(m_6t))
  
  cat("\n--- TUKEY CONTRASTS: SPECIES ---\n")
  cat("Full:\n");     print(pairs(emmeans(m_full, ~ Species), adjust = "tukey"))
  cat("Common 6:\n"); print(pairs(emmeans(m_6t,   ~ Species), adjust = "tukey"))
  
  cat("\n--- TUKEY CONTRASTS: PHENOTYPE (K_3) ---\n")
  cat("Full:\n");     print(pairs(emmeans(m_full, ~ K_3), adjust = "tukey"))
  cat("Common 6:\n"); print(pairs(emmeans(m_6t,   ~ K_3), adjust = "tukey"))
} else {
  cat("\nNote: photophys_preprocessed_data2.RData not found; skipping LMM comparison.\n")
}