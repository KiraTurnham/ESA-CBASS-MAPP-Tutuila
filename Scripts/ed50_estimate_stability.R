# Exhaustive evaluation of all 57 endpoint-anchored temperature combinations (Nt = 4:8)

library(tidyverse)
library(readxl)
library(rstudioapi)
library(RColorBrewer)
library(CBASSED50) # Voolstra R package
library(lme4)
library(lmerTest)
library(emmeans)
library(patchwork)
library(here)

rm(list = ls())

##### 1. Load raw CBASS run data -----------------------------
S1  <- read.csv(here("Data", "RAW_ESA-001_20260214_PAM.csv"))
S3  <- read.csv(here("Data", "RAW_ESA-003_20260219_PAM.csv"))
S4  <- read.csv(here("Data", "RAW_ESA-004_20260220_PAM.csv"))
S5  <- read.csv(here("Data", "RAW_ESA-005_20260223_PAM.csv"))
S7  <- read.csv(here("Data", "RAW_ESA-007_20260213_PAM.csv"))
S9  <- read.csv(here("Data", "RAW_ESA-009_20260216_PAM.csv"))
S10 <- read.csv(here("Data", "RAW_ESA-010_20260217_PAM.csv"))
S11 <- read.csv(here("Data", "RAW_ESA-011_20260210_PAM.csv"))

dat <- dplyr::bind_rows(S1, S3, S4, S5, S7, S9, S10, S11) %>%
  dplyr::mutate(
    Site     = as.character(Site),
    Genotype = as.character(Genotype)
  )

##### 2. Define custom processing function --------------------
process_cbass_dataset <- function(dat, temps, dataset_name) {
  
  cbass_subset <- dat %>%
    dplyr::filter(Temperature %in% temps)
  
  # Enforce that every retained site has all temperatures in the specified combination
  if (dataset_name != "All") {
    cbass_subset <- cbass_subset %>%
      dplyr::group_by(Site) %>%
      dplyr::filter(all(temps %in% unique(Temperature))) %>%
      dplyr::ungroup()
  }
  
  cbass_subset <- cbass_subset %>%
    dplyr::select(-dplyr::any_of(c("PAM1", "PAM2", "comments"))) %>%
    droplevels()
  
  # Preprocess and validate CBASS dataset
  cbass_subset <- preprocess_dataset(cbass_subset)
  validate_cbass_dataset(cbass_subset)
  
  # Fit DRM models
  grouping_properties <- c("Site", "Species")
  drm_formula <- "Pam_value ~ Temperature"
  
  models <- fit_drms(
    cbass_subset,
    grouping_properties,
    drm_formula,
    is_curveid = TRUE
  )
  
  # Extract ED5, ED50, ED95
  eds <- get_all_eds_by_grouping_property(models)
  
  # Extract ED50 95% CI width directly from each drc model using drc::ED()
  ci_list <- lapply(names(models), function(m_name) {
    ed_mat <- tryCatch(
      drc::ED(models[[m_name]], respLev = 50, interval = "delta", display = FALSE),
      error = function(e) NULL
    )
    if (is.null(ed_mat)) return(NULL)
    
    rn <- rownames(ed_mat)
    geno_part <- sub("^e:", "", sub(":50$", "", rn))
    
    data.frame(
      Site_Sp          = m_name,
      Genotype         = geno_part,
      ED50ci95         = as.numeric(ed_mat[, "Upper"] - ed_mat[, "Lower"]) / 2,
      stringsAsFactors = FALSE
    )
  })
  ci_df <- dplyr::bind_rows(ci_list)
  
  eds_df <- eds %>%
    tidyr::separate(
      GroupingProperty,
      into = c("Site", "Species", "Genotype"),
      sep  = "_",
      fill = "right"
    ) %>%
    dplyr::mutate(
      Genotype = ifelse(is.na(Genotype), "1", Genotype),
      Site_Sp  = paste(Site, Species, sep = "_")
    ) %>%
    dplyr::left_join(ci_df, by = c("Site_Sp", "Genotype")) %>%
    dplyr::mutate(
      DW      = ED95 - ED5,
      Dataset = dataset_name
    ) %>%
    dplyr::select(ED5, ED50, ED95, DW, ED50ci95, Site, Species, Genotype, Dataset)
  
  return(eds_df)
}

##### 3. Generate all 57 endpoint-anchored combinations (Nt = 4:8) + All ---------
anchor_temps <- c(29, 39)
mid_temps    <- c(35, 36, 37, 37.5, 38, 38.5)

combo_list <- unlist(lapply(2:length(mid_temps), function(k) {
  combn(mid_temps, k, simplify = FALSE)
}), recursive = FALSE)

temp_sets <- setNames(
  lapply(combo_list, function(m) sort(c(anchor_temps, m))),
  sapply(combo_list, function(m) {
    t_vec <- sort(c(anchor_temps, m))
    paste0("Nt", length(t_vec), "_", paste(t_vec, collapse = "-"))
  })
)

# Add full dataset across all 8 sites so EDsdf-all.csv for 03_MAPP_DataCompiler.Rmd is unchanged
temp_sets[["All"]] <- sort(unique(dat$Temperature))

set.seed(123)
eds_all <- dplyr::bind_rows(lapply(names(temp_sets), function(name) {
  process_cbass_dataset(dat, temps = temp_sets[[name]], dataset_name = name)
}))

write.csv(eds_all, here("Data", "EDsdf_all_combos.csv"), row.names = FALSE)

# Refresh EDsdf-all.csv for downstream compiler
ed_all <- eds_all %>%
  dplyr::filter(Dataset == "All") %>%
  dplyr::mutate(SampleID_clean = toupper(paste(Site, Species, Genotype, sep = "_"))) %>%
  dplyr::select(ED5, ED50, ED95, SampleID_clean, Site, Species)

write.csv(ed_all, here("Data", "EDsdf-all.csv"), row.names = FALSE, quote = FALSE)

##### 4. Evaluate All 57 Combinations on Paired 8-Temp Sites (3, 4, 5, 9, 10) ---
shared_sites <- c("3", "4", "5", "9", "10")

dat_combos <- eds_all %>%
  dplyr::filter(
    as.character(Site) %in% shared_sites,
    Dataset != "All",
    Species %in% c("AGLO", "ICRA")
  ) %>%
  dplyr::mutate(
    Nt     = as.integer(stringr::str_extract(Dataset, "(?<=Nt)\\d+")),
    Colony = paste(Site, Species, Genotype, sep = "_")
  )

# Benchmark each colony against its true 8-temp ED50
ref_8 <- dat_combos %>%
  dplyr::filter(Nt == 8) %>%
  dplyr::select(Colony, ED50_8 = ED50, CI95_8 = ED50ci95)

dat_combos <- dat_combos %>%
  dplyr::left_join(ref_8, by = "Colony") %>%
  dplyr::mutate(
    ED50_diff = ED50 - ED50_8,
    abs_bias  = abs(ED50_diff),
    in_bounds = is.finite(ED50) & ED50 >= 29 & ED50 <= 39,
    poor_fit  = !is.finite(ED50ci95) | ED50ci95 >= 2 | !in_bounds
  )

# Table A: Performance across step counts (Nt = 4 to 8, all 57 combinations)
step_summary <- dat_combos %>%
  dplyr::group_by(Nt) %>%
  dplyr::summarize(
    n_designs     = dplyr::n_distinct(Dataset),
    n_fits        = dplyr::n(),
    mean_abs_bias = mean(abs_bias[in_bounds], na.rm = TRUE),
    median_CI95   = median(ED50ci95[is.finite(ED50ci95)], na.rm = TRUE),
    pct_poor_fit  = mean(poor_fit, na.rm = TRUE) * 100,
    .groups       = "drop"
  )
print(step_summary)

# Table B: Rank all 15 possible 4-temperature designs by precision & bias
rank_4tank <- dat_combos %>%
  dplyr::filter(Nt == 4) %>%
  dplyr::group_by(Dataset) %>%
  dplyr::summarize(
    mean_bias     = mean(ED50_diff[in_bounds], na.rm = TRUE),
    mean_abs_bias = mean(abs_bias[in_bounds], na.rm = TRUE),
    median_CI95   = median(ED50ci95[is.finite(ED50ci95)], na.rm = TRUE),
    pct_poor_fit  = mean(poor_fit, na.rm = TRUE) * 100,
    .groups       = "drop"
  ) %>%
  dplyr::arrange(median_CI95)
print(rank_4tank, n = 15)

# LMM testing bounded ED50 across Nt = 4:8 (with Colony nested in Site & Dataset random effect)
mod_all_combos <- lmer(
  ED50 ~ factor(Nt) * Species + (1 | Site/Colony) + (1 | Dataset),
  data = dat_combos %>% dplyr::filter(in_bounds)
)
print(anova(mod_all_combos))
print(pairs(emmeans(mod_all_combos, ~ factor(Nt) | Species), adjust = "tukey"))

##### 5. Plot Bias & Precision Across All 57 Combinations ----------------------
p_bias <- dat_combos %>%
  dplyr::filter(in_bounds, Nt < 8) %>%
  ggplot(aes(x = factor(Nt), y = abs_bias, fill = Species)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.35) +
  geom_jitter(aes(color = Species), width = 0.15, alpha = 0.15, size = 1.2) +
  facet_wrap(~ Species) +
  theme_classic(base_size = 13) +
  labs(
    x = NULL,
    y = expression(paste("|ED50 Deviation from 8-Temp| (", degree, "C)")),
    title = "Exhaustive Subsampling Across All 57 Endpoint-Anchored Temperature Combinations"
  ) +
  theme(strip.text = element_text(face = "bold"), legend.position = "none")

p_ci_all <- dat_combos %>%
  dplyr::filter(is.finite(ED50ci95), ED50ci95 > 0) %>%
  dplyr::mutate(ED50ci95_plot = pmin(ED50ci95, 10)) %>%
  ggplot(aes(x = factor(Nt), y = ED50ci95_plot, fill = Species)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.35) +
  geom_jitter(aes(color = Species), width = 0.15, alpha = 0.12, size = 1.2) +
  geom_hline(yintercept = 2, linetype = "dashed", color = "darkred", linewidth = 0.6) +
  facet_wrap(~ Species) +
  scale_y_log10(breaks = c(0.05, 0.1, 0.5, 1, 2, 10)) +
  theme_classic(base_size = 13) +
  labs(
    x = "Number of Temperature Treatments (Baseline 29°C & Max 39°C Anchored)",
    y = expression(paste("ED50 95% CI Width (", degree, "C)"))
  ) +
  theme(strip.text = element_blank(), legend.position = "none")

g_exhaustive <- p_bias / p_ci_all + plot_layout(heights = c(1.1, 1))
if (interactive()) print(g_exhaustive)

ggsave(
  filename = here("Plots", "Exhaustive_57Combos_Bias_and_CI.jpeg"),
  plot     = g_exhaustive,
  width    = 10,
  height   = 7.5,
  dpi      = 300
)