library(tidyverse)
library(lme4)
library(lmerTest)
library(MuMIn)
library(here)

k_selected <- 3 # <-- Change to 3, 4, etc.
load(here("Outputs", "photophys_preprocessed_data2.RData"))

k_col <- paste0("K_", k_selected)
metrics_all <- c("ED5", "ED50", "ED95", "DW", "color_slope")

df_mod <- meta_filteredK2 %>%
  mutate(
    Species   = factor(as.character(Species), levels = c("ICRA", "AGLO", "AABR", "AHYA")),
    Site      = factor(as.character(Site)),
    Phenotype = factor(as.character(.data[[k_col]]))
  )

summary_table <- map_dfr(metrics_all, function(resp) {
  sub <- df_mod %>%
    filter(!is.na(.data[[resp]]), !is.na(Species), !is.na(Phenotype), !is.na(Site))
  
  m_spp  <- lmer(reformulate(c("Species", "(1 | Site)"), response = resp), data = sub, REML = FALSE)
  m_phen <- lmer(reformulate(c("Phenotype", "(1 | Site)"), response = resp), data = sub, REML = FALSE)
  m_comb <- lmer(reformulate(c("Species", "Phenotype", "(1 | Site)"), response = resp), data = sub, REML = FALSE)
  
  # Select lowest AIC model (using ML)
  aic_vals <- c(Species = AIC(m_spp), Phenotype = AIC(m_phen), Combined = AIC(m_comb))
  best_name <- names(which.min(aic_vals))
  
  # Refit best model with REML = TRUE for unbiased F-tests (lmerTest) and R2 (MuMIn)
  best_mod <- switch(
    best_name,
    Species   = lmer(reformulate(c("Species", "(1 | Site)"), response = resp), data = sub, REML = TRUE),
    Phenotype = lmer(reformulate(c("Phenotype", "(1 | Site)"), response = resp), data = sub, REML = TRUE),
    Combined  = lmer(reformulate(c("Species", "Phenotype", "(1 | Site)"), response = resp), data = sub, REML = TRUE)
  )
  
  r2  <- r.squaredGLMM(best_mod)
  an  <- as.data.frame(anova(best_mod, type = 3)) # Type III F-tests with Satterthwaite df
  
  fmt_f <- function(term) {
    if (!term %in% rownames(an)) return("—")
    sprintf("%.2f (%d, %.1f)", an[term, "F value"], an[term, "NumDF"], an[term, "DenDF"])
  }
  fmt_p <- function(term) {
    if (!term %in% rownames(an)) return("—")
    p <- an[term, "Pr(>F)"]
    ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))
  }
  
  tibble(
    Metric        = resp,
    Best_Model    = best_name,
    Rm2           = round(r2[1, "R2m"], 3),
    Rc2           = round(r2[1, "R2c"], 3),
    `Species F`   = fmt_f("Species"),
    `Species p`   = fmt_p("Species"),
    `Phenotype F` = fmt_f("Phenotype"),
    `Phenotype p` = fmt_p("Phenotype")
  )
})

print(summary_table, n = Inf)

library(glmm.hp)  # Hierarchical & commonality variance partitioning for lmer models
library(MuMIn)
library(vegan)
library(MuMIn)
library(vegan)

# =========================================================================
# 5. UNIVARIATE VARIANCE PARTITIONING (Species vs. Phenotype vs. Site)
# =========================================================================
varpart_univariate <- map_dfr(c("ED5", "ED50", "ED95", "DW", "color_slope"), function(resp) {
  sub <- model_df %>%
    filter(!is.na(.data[[resp]]), !is.na(Species), !is.na(Phenotype), !is.na(Site))
  
  # Fit nested mixed models (REML = TRUE for unbiased variance components)
  f_full <- as.formula(paste(resp, "~ Species + Phenotype + (1 | Site)"))
  f_spp  <- as.formula(paste(resp, "~ Species + (1 | Site)"))
  f_phen <- as.formula(paste(resp, "~ Phenotype + (1 | Site)"))
  
  m_full <- lmer(f_full, data = sub, REML = TRUE)
  m_spp  <- lmer(f_spp,  data = sub, REML = TRUE)
  m_phen <- lmer(f_phen, data = sub, REML = TRUE)
  
  # Marginal R2 (fixed effects) and Conditional R2 (fixed + Site random effect)
  r2_full <- r.squaredGLMM(m_full)
  r2_spp  <- r.squaredGLMM(m_spp)[1, "R2m"]
  r2_phen <- r.squaredGLMM(m_phen)[1, "R2m"]
  
  r2_m <- r2_full[1, "R2m"]
  r2_c <- r2_full[1, "R2c"]
  
  # Commonality / Semi-partial R2 decomposition of Marginal R2
  u_spp  <- max(0, r2_m - r2_phen)           # Unique to Host Species
  u_phen <- max(0, r2_m - r2_spp)            # Unique to Photophysiological Phenotype
  shared <- max(0, r2_spp + r2_phen - r2_m)  # Shared (collinear) between Species & Phenotype
  
  # Rescale fixed components so u_spp + u_phen + shared == r2_m exactly
  fixed_sum <- u_spp + u_phen + shared
  if (fixed_sum > 0) {
    u_spp  <- u_spp  * (r2_m / fixed_sum)
    u_phen <- u_phen * (r2_m / fixed_sum)
    shared <- shared * (r2_m / fixed_sum)
  }
  
  tibble(
    Metric           = resp,
    K                = k_selected,
    Unique_Species   = round(u_spp * 100, 1),
    Unique_Phenotype = round(u_phen * 100, 1),
    Shared_Spp_Phen  = round(shared * 100, 1),
    Site_Random      = round((r2_c - r2_m) * 100, 1),
    Residual         = round((1 - r2_c) * 100, 1)
  )
})

cat("\n--- VARIANCE PARTITIONING (% OF TOTAL VARIANCE, K =", k_selected, ") ---\n")
print(varpart_univariate, n = Inf)

# =========================================================================
# 6. STACKED BAR PLOT OF VARIANCE COMPONENTS
# =========================================================================
varpart_long <- varpart_univariate %>%
  pivot_longer(
    cols = c(Unique_Species, Unique_Phenotype, Shared_Spp_Phen, Site_Random, Residual),
    names_to = "Component",
    values_to = "Pct_Variance"
  ) %>%
  mutate(
    Component = factor(
      Component,
      levels = c("Residual", "Site_Random", "Shared_Spp_Phen", "Unique_Phenotype", "Unique_Species"),
      labels = c("Residual (Colony)", "Site (Random)", "Shared (Species + Phenotype)",
                 "Unique: Phenotype", "Unique: Host Species")
    )
  )

p_varpart <- ggplot(varpart_long, aes(x = Metric, y = Pct_Variance, fill = Component)) +
  geom_col(width = 0.65, color = "white") +
  scale_fill_manual(values = c(
    "Unique: Host Species"         = "#046E8F",
    "Unique: Phenotype"            = "#E69F00",
    "Shared (Species + Phenotype)" = "#56B4E9",
    "Site (Random)"                = "grey70",
    "Residual (Colony)"            = "grey90"
  )) +
  theme_classic() +
  labs(
    title = paste0("Partition of Variance Across Thermal & Bleaching Metrics (K = ", k_selected, ")"),
    x     = NULL,
    y     = "Percentage of Total Variance (%)",
    fill  = "Variance Component"
  )

print(p_varpart)

#only fixed effect variance:
# Plot only the biological fixed-effect variance (Unique Species, Unique Phenotype, Shared)
varpart_bio <- varpart_univariate %>%
  pivot_longer(
    cols = c(Unique_Species, Unique_Phenotype, Shared_Spp_Phen),
    names_to = "Component",
    values_to = "Pct_Variance"
  ) %>%
  mutate(
    Component = factor(
      Component,
      levels = c("Shared_Spp_Phen", "Unique_Phenotype", "Unique_Species"),
      labels = c("Shared (Species + Phenotype)", "Unique: MAPP Phenotype", "Unique: Host Species")
    ),
    Metric = factor(Metric, levels = c("ED50", "ED5", "ED95", "DW", "color_slope"))
  )

ggplot(varpart_bio, aes(x = Metric, y = Pct_Variance, fill = Component)) +
  geom_col(width = 0.6, color = "white") +
  geom_text(
    aes(label = ifelse(Pct_Variance >= 1.5, paste0(Pct_Variance, "%"), "")),
    position = position_stack(vjust = 0.5),
    color = "white", fontface = "bold", size = 3.5
  ) +
  scale_fill_manual(values = c(
    "Unique: Host Species"         = "#046E8F",
    "Unique: MAPP Phenotype"       = "#E69F00",
    "Shared (Species + Phenotype)" = "#56B4E9"
  )) +
  theme_classic() +
  labs(
    title    = paste0("Biological Variance Explained by Host Species vs. MAPP Phenotype (K = ", k_selected, ")"),
    subtitle = "Percentage of total variance (Site/Run random effects [23.6–46.4%] and residual variance omitted for clarity)",
    x        = NULL,
    y        = "Variance Explained (% of Total)",
    fill     = "Predictor"
  )

#posthocs 
library(lmerTest)
library(car)
library(emmeans)
library(broom)
library(tidyverse)

all_metrics <- c("ED5", "ED50", "ED95", "DW", "color_slope")

sig_posthocs <- map_dfr(all_metrics, function(resp) {
  sub <- model_df %>%
    filter(!is.na(.data[[resp]]), !is.na(Species), !is.na(Phenotype), !is.na(Site))
  
  m_add <- lmer(as.formula(paste(resp, "~ Species + Phenotype + (1 | Site)")),
                data = sub, REML = TRUE)
  
  an <- car::Anova(m_add, type = "II")
  p_spp  <- an["Species", "Pr(>Chisq)"]
  p_phen <- an["Phenotype", "Pr(>Chisq)"]
  
  out <- tibble()
  
  if (!is.na(p_spp) && p_spp < 0.05) {
    out <- bind_rows(
      out,
      tidy(emmeans(m_add, pairwise ~ Species)$contrasts) %>%
        mutate(Metric = resp, Factor = "Species", Omnibus_p = p_spp, .before = 1)
    )
  }
  
  if (!is.na(p_phen) && p_phen < 0.05) {
    out <- bind_rows(
      out,
      tidy(emmeans(m_add, pairwise ~ Phenotype)$contrasts) %>%
        mutate(Metric = resp, Factor = "Phenotype", Omnibus_p = p_phen, .before = 1)
    )
  }
  
  out
})

print(sig_posthocs, n = Inf)

#tables 
library(tidyverse)
library(lme4)
library(lmerTest)
library(MuMIn)
library(emmeans)
library(here)

# =========================================================================
# 1. SET K & LOAD PREPROCESSED DATA
# =========================================================================
k_selected <- 3  # <-- Change to 3 or 4 as needed
load(here("Outputs", "photophys_preprocessed_data2.RData"))
source(here("Scripts/00_visualization_prep.R"))

k_col <- paste0("K_", k_selected)
stopifnot(k_col %in% names(meta_filteredK2))

# Full species names & Roman numeral phenotype labels
spp_full_names <- c(
  "AABR" = "Acropora abrotanoides",
  "AGLO" = "Acropora globiceps",
  "AHYA" = "Acropora hyacinthus",
  "ICRA" = "Isopora crateriformis"
)

# Map Cluster_1..K to Phenotype I..K (adjust if your manuscript swaps I and II)
phen_levels <- paste("Phenotype", as.roman(seq_len(k_selected)))

model_df <- meta_filteredK2 %>%
  mutate(
    Species = factor(as.character(Species), levels = c("AABR", "AGLO", "AHYA", "ICRA")),
    Site    = factor(as.character(Site)),
    Phenotype = factor(
      paste("Phenotype", as.roman(as.integer(gsub("Cluster_", "", as.character(.data[[k_col]]))))),
      levels = phen_levels
    )
  )

metrics_order <- c("ED5", "ED50", "ED95", "DW", "color_slope")
metric_labels <- c(
  "ED5"         = "ED5 (°C)",
  "ED50"        = "ED50 (°C)",
  "ED95"        = "ED95 (°C)",
  "DW"          = "DW (°C)",
  "color_slope" = "Color slope"
)

# =========================================================================
# 2. FIT ADDITIVE MIXED MODELS FOR ALL METRICS
# =========================================================================
fitted_models <- map(set_names(metrics_order), function(resp) {
  sub <- model_df %>%
    filter(!is.na(.data[[resp]]), !is.na(Species), !is.na(Phenotype), !is.na(Site))
  
  lmer(as.formula(paste(resp, "~ Species + Phenotype + (1 | Site)")),
       data = sub, REML = TRUE)
])

# =========================================================================
# 3. BUILD TABLE 1: MODEL R2 & SATTERTHWAITE TYPE II F-TESTS
# =========================================================================
table1_models <- imap_dfr(fitted_models, function(mod, resp) {
  r2 <- r.squaredGLMM(mod)
  an <- as.data.frame(anova(mod, type = 2))
  
  fmt_f <- function(term) {
    if (!term %in% rownames(an)) return("—")
    sprintf("%.2f (%d, %.1f)", an[term, "F value"], round(an[term, "NumDF"]), an[term, "DenDF"])
  }
  fmt_p <- function(term) {
    if (!term %in% rownames(an)) return("—")
    p <- an[term, "Pr(>F)"]
    ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))
  }
  
  tibble(
    Metric             = dplyr::recode(resp, !!!metric_labels),
    Model              = "Combined",
    Rm2                = sprintf("%.3f", r2[1, "R2m"]),
    Rc2                = sprintf("%.3f", r2[1, "R2c"]),
    `Species F (df)`   = fmt_f("Species"),
    `Species p`        = fmt_p("Species"),
    `Phenotype F (df)` = fmt_f("Phenotype"),
    `Phenotype p`      = fmt_p("Phenotype")
  )
})

cat("\n==================== TABLE 1: MODEL SUMMARY ====================\n")
print(as.data.frame(table1_models), row.names = FALSE)

# =========================================================================
# 4. BUILD TABLE 2: ESTIMATED MARGINAL MEANS (EMM ± SE)
# =========================================================================

extract_emm_col <- function(mod, resp, spec_formula) {
  emm_df <- as.data.frame(emmeans(mod, spec_formula))
  digits <- ifelse(resp == "color_slope", 3, 2)
  fmt_str <- paste0("%.", digits, "f ± %.", digits, "f")
  
  out <- emm_df %>%
    transmute(
      Level = as.character(.data[[1]]),
      Value = sprintf(fmt_str, emmean, SE)
    )
  names(out)[2] <- metric_labels[resp]
  out
}

spp_block <- map(metrics_order, ~ extract_emm_col(fitted_models[[.x]], .x, ~ Species)) %>%
  reduce(left_join, by = "Level") %>%
  mutate(Factor = dplyr::recode(Level, !!!spp_full_names), .before = 1) %>%
  dplyr::select(-Level)

phen_block <- map(metrics_order, ~ extract_emm_col(fitted_models[[.x]], .x, ~ Phenotype)) %>%
  reduce(left_join, by = "Level") %>%
  dplyr::rename(Factor = Level)

header_row <- function(label) {
  tibble(
    Factor        = label,
    `ED5 (°C)`    = "",
    `ED50 (°C)`   = "",
    `ED95 (°C)`   = "",
    `DW (°C)`     = "",
    `Color slope` = ""
  )
}

table2_emmeans <- bind_rows(
  header_row("A. Species"),
  spp_block,
  header_row("B. Phenotype"),
  phen_block
)

cat("\n==================== TABLE 2: EMM ± SE ====================\n")
print(as.data.frame(table2_emmeans), row.names = FALSE)


# Optional: export both tables as clean CSVs for manuscript formatting
# write.csv(table1_models,  here("Outputs", paste0("Table1_Models_K", k_selected, ".csv")), row.names = FALSE)
# write.csv(table2_emmeans, here("Outputs", paste0("Table2_EMMeans_K", k_selected, ".csv")), row.names = FALSE)