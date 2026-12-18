# ==============================================================================
# Linear Mixed-Effects Modeling, Variance Partitioning & Post-Hoc Analysis
# Models:
#   Table 1A (Species Only):        YY ~ Species + (1 | Site)           [ED50, color_slope]
#   Table 1B (Species + Phenotype): YY ~ Species + Phenotype + (1|Site) [ED50]
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. LOAD PACKAGES & DATA
# ------------------------------------------------------------------------------
library(dplyr)
library(purrr)
library(tibble)
library(stringr)
library(here)
library(lme4)
library(lmerTest)
library(performance)
library(partR2)
library(emmeans)

source(here("Scripts/00_visualization_prep.R"))
load(here("Outputs/iqr_winsor/", "photophys_preprocessed_data2.RData"))
meta_filteredK <- prepare_site_metadata(meta_filteredK2)

# ------------------------------------------------------------------------------
# 1. PREPARE DATA & RENAME K_3 CLUSTERS TO PHENOTYPES
# ------------------------------------------------------------------------------
# Explicit mapping verified against Table S2 contrasts:
#   Cluster_2 -> Phenotype I   (n = 69; I. crateriformis-dominated)
#   Cluster_1 -> Phenotype II  (n = 62)
#   Cluster_3 -> Phenotype III (n = 27)
phenotype_map <- c(
  "Cluster_2" = "Phenotype I",
  "Cluster_1" = "Phenotype II",
  "Cluster_3" = "Phenotype III"
)

df_modeling <- meta_filteredK %>%
  filter(!is.na(ED50), !is.na(Site), !is.na(Species)) %>%
  mutate(
    YY        = ED50,
    Species   = droplevels(as.factor(Species)),
    Site      = droplevels(as.factor(Site)),
    Phenotype = factor(
      unname(phenotype_map[as.character(K_3)]),
      levels = c("Phenotype I", "Phenotype II", "Phenotype III")
    ),
    across(starts_with("K_"), ~ droplevels(as.factor(.)))
  )

# Sanity check: verify cluster counts match manuscript Methods (69 / 62 / 27)
cat("\n--- PHENOTYPE DISTRIBUTION ACROSS SPECIES ---\n")
print(table(df_modeling$Phenotype, df_modeling$Species))
print(table(df_modeling$Phenotype))

# ------------------------------------------------------------------------------
# 2. OPTIONAL: EVALUATE OPTIMAL K (K = 2:15, ML COMPARISON)
# ------------------------------------------------------------------------------
evaluate_k_models <- function(metric_name, data = meta_filteredK) {
  df_sub <- data %>%
    filter(!is.na(.data[[metric_name]]), !is.na(Site), !is.na(Species)) %>%
    mutate(
      YY      = .data[[metric_name]],
      Species = droplevels(as.factor(Species)),
      Site    = droplevels(as.factor(Site)),
      across(starts_with("K_"), ~ droplevels(as.factor(.)))
    )
  
  k_ms_models <- list()
  
  # Base Model (K = 0: Species only)
  k_ms_models[["K_0"]] <- tryCatch(
    lmer(YY ~ Species + (1 | Site), data = df_sub, REML = FALSE),
    error = function(e) NULL
  )
  
  # Candidate K Models (K = 2 to 15)
  for (k in 2:15) {
    k_col <- paste0("K_", k)
    if (k_col %in% names(df_sub)) {
      f_kms <- as.formula(paste0("YY ~ Species + ", k_col, " + (1 | Site)"))
      k_ms_models[[paste0("K_", k)]] <- tryCatch(
        lmer(f_kms, data = df_sub, REML = FALSE),
        error = function(e) NULL
      )
    }
  }
  
  k_ms_models <- compact(k_ms_models)
  
  imap_dfr(k_ms_models, function(model_obj, model_name) {
    perf    <- model_performance(model_obj, estimator = "ML")
    r2_vals <- tryCatch(r2(model_obj), error = function(e) list(R2_marginal = NA, R2_conditional = NA))
    
    tibble(
      Metric         = metric_name,
      K              = model_name,
      AIC            = round(perf$AIC, 1),
      BIC            = round(perf$BIC, 1),
      Marginal_R2    = round(as.numeric(r2_vals$R2_marginal), 3),
      Conditional_R2 = round(as.numeric(r2_vals$R2_conditional), 3)
    )
  }) %>% arrange(BIC)
}

res_ed50_k  <- evaluate_k_models("ED50")
res_color_k <- evaluate_k_models("color_slope")

cat("\n--- K SELECTION (TOP 6 BY BIC: ED50) ---\n")
print(head(res_ed50_k, 6), width = Inf)
# write.csv(res_ed50_k, here("Outputs/iqr_winsor/", "Table_K_selection_ED50.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. TABLE 1A & 1B: REML TYPE II ANOVA + NAKAGAWA / partR2 VARIANCE PARTITIONING
# ------------------------------------------------------------------------------
get_lmm_table_row <- function(data, metric_col_name, include_phenotype = FALSE, nboot_pr2 = 10) {
  
  # 1. Prepare data (identical N across all models if Phenotype has no NAs)
  df_sub <- data %>%
    filter(
      !is.na(.data[[metric_col_name]]),
      !is.na(Site),
      !is.na(Species),
      if (include_phenotype) !is.na(Phenotype) else TRUE
    ) %>%
    mutate(
      YY        = .data[[metric_col_name]],
      Species   = droplevels(as.factor(Species)),
      Site      = droplevels(as.factor(Site)),
      Phenotype = if (include_phenotype) droplevels(Phenotype) else Phenotype
    )
  
  # 2. Fit REML model
  form <- if (include_phenotype) {
    YY ~ Species + Phenotype + (1 | Site)
  } else {
    YY ~ Species + (1 | Site)
  }
  mod <- lmer(form, data = df_sub, REML = TRUE)
  
  # 3. Nakagawa R2 (all on the SAME total-variance denominator)
  r2_vals   <- r2_nakagawa(mod)
  r2_marg   <- as.numeric(r2_vals$R2_marginal)
  r2_cond   <- as.numeric(r2_vals$R2_conditional)
  site_pct  <- (r2_cond - r2_marg) * 100
  resid_pct <- (1 - r2_cond) * 100
  
  # 4. Partition fixed-effect variance (Panel B only)
  if (include_phenotype) {
    pr2 <- partR2(
      mod,
      partvars = c("Species", "Phenotype"),
      R2_type  = "marginal",
      data     = df_sub,
      nboot    = nboot_pr2 # set to 1000 if you also want bootstrapped CIs
    )
    spp_pct   <- pr2$R2$estimate[pr2$R2$term == "Species"] * 100
    pheno_pct <- pr2$R2$estimate[pr2$R2$term == "Phenotype"] * 100
  } else {
    spp_pct   <- r2_marg * 100
    pheno_pct <- NA_real_
  }
  
  # 5. Type II Satterthwaite ANOVA
  anova_res <- as.data.frame(anova(mod, type = 2))
  
  format_f <- function(term) {
    if (term %in% rownames(anova_res)) {
      sprintf("F(%.0f, %.1f) = %.2f, p = %.4f",
              anova_res[term, "NumDF"], anova_res[term, "DenDF"],
              anova_res[term, "F value"], anova_res[term, "Pr(>F)"])
    } else {
      "—"
    }
  }
  
  tibble(
    Metric          = metric_col_name,
    Model           = ifelse(include_phenotype, "Species + Phenotype", "Species Only"),
    N               = nrow(df_sub),
    Marginal_R2_Pct = round(r2_marg * 100, 1),
    Species_Var_Pct = round(spp_pct, 1),
    Pheno_Var_Pct   = ifelse(is.na(pheno_pct), NA_real_, round(pheno_pct, 1)),
    Site_Run_Pct    = round(site_pct, 1),
    Residual_Pct    = round(resid_pct, 1),
    Species_Effect  = format_f("Species"),
    Pheno_Effect    = format_f("Phenotype")
  )
}

# --- Run Table 1A: Species Only (ED50 & color_slope) ---
table_1a <- map_dfr(
  c("ED50", "color_slope"),
  ~ get_lmm_table_row(df_modeling, .x, include_phenotype = FALSE)
)

# --- Run Table 1B: Combined Species + Phenotype (ED50) ---
table_1b <- get_lmm_table_row(df_modeling, "ED50", include_phenotype = TRUE)

cat("\n--- TABLE 1A: SPECIES-ONLY MODELS ---\n")
print(table_1a, width = Inf)

cat("\n--- TABLE 1B: COMBINED SPECIES + PHENOTYPE MODEL (ED50) ---\n")
print(table_1b, width = Inf)

# ------------------------------------------------------------------------------
# 4. TABLE 2 & TABLE S2: POST-HOC EMMs & TUKEY PAIRWISE CONTRASTS
# ------------------------------------------------------------------------------
run_posthoc_lmm <- function(data, metric_col_name, include_phenotype = FALSE) {
  
  df_sub <- data %>%
    filter(
      !is.na(.data[[metric_col_name]]),
      !is.na(Site),
      !is.na(Species),
      if (include_phenotype) !is.na(Phenotype) else TRUE
    ) %>%
    mutate(
      YY        = .data[[metric_col_name]],
      Species   = droplevels(as.factor(Species)),
      Site      = droplevels(as.factor(Site)),
      Phenotype = if (include_phenotype) droplevels(Phenotype) else Phenotype
    )
  
  form <- if (include_phenotype) {
    YY ~ Species + Phenotype + (1 | Site)
  } else {
    YY ~ Species + (1 | Site)
  }
  mod <- lmer(form, data = df_sub, REML = TRUE)
  
  terms_to_test <- if (include_phenotype) c("Species", "Phenotype") else "Species"
  model_label   <- ifelse(include_phenotype, "Species + Phenotype", "Species Only")
  
  emms_list      <- list()
  contrasts_list <- list()
  
  for (trm in terms_to_test) {
    emm_obj <- emmeans(
      mod,
      specs   = as.formula(paste("~", trm)),
      lmer.df = "satterthwaite"
    )
    
    emms_list[[trm]] <- as.data.frame(emm_obj) %>%
      rename(Level = all_of(trm)) %>%
      mutate(Metric = metric_col_name, Model = model_label, Factor = trm, .before = 1) %>%
      as_tibble()
    
    contrasts_list[[trm]] <- as.data.frame(pairs(emm_obj, adjust = "tukey")) %>%
      mutate(Metric = metric_col_name, Model = model_label, Factor = trm, .before = 1) %>%
      as_tibble()
  }
  
  list(
    model     = mod,
    emms      = bind_rows(emms_list),
    contrasts = bind_rows(contrasts_list)
  )
}

# --- Run post-hoc for all three models ---
ph_ed50_spp  <- run_posthoc_lmm(df_modeling, "ED50",        include_phenotype = FALSE)
ph_color_spp <- run_posthoc_lmm(df_modeling, "color_slope", include_phenotype = FALSE)
ph_ed50_full <- run_posthoc_lmm(df_modeling, "ED50",        include_phenotype = TRUE)
all_emms %>% mutate(across(c(emmean, SE), ~ sprintf("%.2f", .x)))
# --- Combine into clean tables ---
all_emms <- bind_rows(
  ph_ed50_spp$emms,
  ph_color_spp$emms,
  ph_ed50_full$emms
)

all_contrasts <- bind_rows(
  ph_ed50_spp$contrasts,
  ph_color_spp$contrasts,
  ph_ed50_full$contrasts
)
options(scipen = 999)
view(all_emms)

view(all_contrasts)

all_contrasts_clean <- all_contrasts %>%
  mutate(
    across(c(estimate, SE, t.ratio), ~ round(.x, 3)),
    df = round(df, 1),
    p_formatted = ifelse(p.value < 0.001, "< 0.001", sprintf("%.3f", p.value))
  )

print(all_contrasts_clean, width = Inf, n = 50)
# ------------------------------------------------------------------------------
# 5. OPTIONAL: EXPORT CSVs FOR MANUSCRIPT TABLES
# ------------------------------------------------------------------------------
# write.csv(bind_rows(table_1a, table_1b), here("Outputs/iqr_winsor/", "Table1_LMM_ANOVA_Variance.csv"), row.names = FALSE)
# write.csv(all_emms,                      here("Outputs/iqr_winsor/", "Table2_EMMs.csv"),               row.names = FALSE)
# write.csv(all_contrasts,                 here("Outputs/iqr_winsor/", "TableS2_Posthoc_Tukey.csv"),     row.names = FALSE)