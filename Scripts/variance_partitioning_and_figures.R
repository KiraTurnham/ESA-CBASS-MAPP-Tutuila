# ==============================================================================
# COMPLETE MIXED-EFFECTS MODELING, MODEL COMPARISON, VARIANCE PARTITIONING,
# POST-HOC CONTRASTS & PUBLICATION FIGURES (K = 3)
# ==============================================================================
rm(list = ls())

library(tidyverse)
library(lme4)
library(lmerTest)
library(MuMIn)
library(car)
library(emmeans)
library(multcomp)
library(broom)
library(broom.mixed)
library(performance)
library(patchwork)
library(here)
library(multcompView)




# 1. Load visualization settings & preprocessed K=3 data
source(here("Scripts/00_visualization_prep.R"))
load(here("Outputs/iqr_winsor/", "photophys_preprocessed_data2.RData"))

# If prepare_site_metadata() exists in 00_visualization_prep.R, apply it safely
if (exists("prepare_site_metadata")) {
  meta_filteredK2 <- prepare_site_metadata(meta_filteredK2)
}

#double check cluster and phenotype names
print(roman_map)
table(
  Phenotype = roman_map[as.character(meta_filteredK2$K_3)],
  Species   = meta_filteredK2$Species
)

# 2. Clean master modeling dataframe (N = 158)
df_modeling <- meta_filteredK2 %>%
  filter(!is.na(Site), !is.na(Species), !is.na(K_3)) %>%
  mutate(
    Species       = factor(as.character(Species), levels = species_order),
    Site          = droplevels(as.factor(Site)),
    K_3           = droplevels(as.factor(K_3)),
    Cluster_Label = factor(roman_map[as.character(K_3)], levels = target_levels)
  )

metrics_all <- c("ED5", "ED50", "ED95", "DW", "color_slope")
metric_pretty <- c(
  "ED5"         = "ED5 (°C)",
  "ED50"        = "ED50 (°C)",
  "ED95"        = "ED95 (°C)",
  "DW"          = "DW (°C)",
  "color_slope" = "Color slope"
)

# ==============================================================================
# PART A: 3-MODEL COMPARISON (ML AIC / BIC / LRTs -> Supplemental Table S5)
# ==============================================================================
model_comp_s5 <- map_dfr(metrics_all, function(resp) {
  sub <- df_modeling %>%
    filter(!is.na(.data[[resp]])) %>%
    mutate(YY = .data[[resp]])
  
  # Fit 3 candidate models with ML = TRUE for valid AIC/BIC/LRT comparison
  m_spp  <- lmer(YY ~ Species + (1 | Site),         data = sub, REML = FALSE)
  m_phen <- lmer(YY ~ K_3 + (1 | Site),             data = sub, REML = FALSE)
  m_comb <- lmer(YY ~ Species + K_3 + (1 | Site),   data = sub, REML = FALSE)
  
  # Nested Likelihood Ratio Tests against Combined Additive model
  lrt_add_phen <- anova(m_spp, m_comb)  # Does adding Phenotype improve over Species alone?
  lrt_add_spp  <- anova(m_phen, m_comb) # Does adding Species improve over Phenotype alone?
  
  models_list <- list(
    "Species Only"      = m_spp,
    "Phenotype Only"    = m_phen,
    "Combined Additive" = m_comb
  )
  
  aics <- sapply(models_list, AIC)
  bics <- sapply(models_list, BIC)
  
  imap_dfr(models_list, function(mod, m_name) {
    r2 <- r.squaredGLMM(mod)
    tibble(
      Metric       = unname(metric_pretty[resp]),
      Candidate    = m_name,
      n            = nrow(sub),
      df           = attr(logLik(mod), "df"),
      AIC          = round(AIC(mod), 2),
      Delta_AIC    = round(AIC(mod) - min(aics), 2),
      BIC          = round(BIC(mod), 2),
      Delta_BIC    = round(BIC(mod) - min(bics), 2),
      R2m          = round(r2[1, "R2m"], 3),
      R2c          = round(r2[1, "R2c"], 3),
      LRT_vs_Comb_p = case_when(
        m_name == "Species Only"   ~ ifelse(lrt_add_phen$`Pr(>Chisq)`[2] < 0.001, "< 0.001", sprintf("%.4f", lrt_add_phen$`Pr(>Chisq)`[2])),
        m_name == "Phenotype Only" ~ ifelse(lrt_add_spp$`Pr(>Chisq)`[2]  < 0.001, "< 0.001", sprintf("%.4f", lrt_add_spp$`Pr(>Chisq)`[2])),
        TRUE                       ~ "—"
      )
    )
  })
})

cat("\n==================== SUPPLEMENTAL TABLE S5: 3-MODEL COMPARISON ====================\n")
print(as.data.frame(model_comp_s5), row.names = FALSE)

# ==============================================================================
# PART B: COMBINED ADDITIVE REML MODELS, VARIANCE PARTITIONING & TYPE II ANOVA
# ==============================================================================
reml_models <- map(set_names(metrics_all), function(resp) {
  sub <- df_modeling %>%
    filter(!is.na(.data[[resp]])) %>%
    mutate(YY = .data[[resp]])
  
  lmer(YY ~ Species + K_3 + (1 | Site), data = sub, REML = TRUE)
})

table1_varpart_anova <- imap_dfr(reml_models, function(mod, resp) {
  sub <- df_modeling %>%
    filter(!is.na(.data[[resp]])) %>%
    mutate(YY = .data[[resp]])
  
  m_spp  <- lmer(YY ~ Species + (1 | Site), data = sub, REML = TRUE)
  m_phen <- lmer(YY ~ K_3 + (1 | Site),     data = sub, REML = TRUE)
  
  r2_full <- r.squaredGLMM(mod)
  r2_m    <- r2_full[1, "R2m"]
  r2_c    <- r2_full[1, "R2c"]
  r2_spp  <- r.squaredGLMM(m_spp)[1, "R2m"]
  r2_phen <- r.squaredGLMM(m_phen)[1, "R2m"]
  
  u_spp  <- max(0, r2_m - r2_phen)
  u_phen <- max(0, r2_m - r2_spp)
  shared <- max(0, r2_spp + r2_phen - r2_m)
  
  fixed_sum <- u_spp + u_phen + shared
  if (fixed_sum > 0) {
    u_spp  <- u_spp  * (r2_m / fixed_sum)
    u_phen <- u_phen * (r2_m / fixed_sum)
    shared <- shared * (r2_m / fixed_sum)
  }
  
  an <- as.data.frame(anova(mod, type = 2)) # Satterthwaite Type II F-tests
  
  tibble(
    Metric             = unname(metric_pretty[resp]),
    Rm2                = sprintf("%.3f", r2_m),
    Rc2                = sprintf("%.3f", r2_c),
    `Unique Spp (%)`   = sprintf("%.1f", u_spp * 100),
    `Unique Phen (%)`  = sprintf("%.1f", u_phen * 100),
    `Shared (%)`       = sprintf("%.1f", shared * 100),
    `Site/Run (%)`     = sprintf("%.1f", (r2_c - r2_m) * 100),
    `Residual (%)`     = sprintf("%.1f", (1 - r2_c) * 100),
    `Species F (df)`   = sprintf("%.2f (%d, %.1f)", an["Species", "F value"], round(an["Species", "NumDF"]), an["Species", "DenDF"]),
    `Species p`        = ifelse(an["Species", "Pr(>F)"] < 0.001, "< 0.001", sprintf("%.3f", an["Species", "Pr(>F)"])),
    `Phenotype F (df)` = sprintf("%.2f (%d, %.1f)", an["K_3", "F value"], round(an["K_3", "NumDF"]), an["K_3", "DenDF"]),
    `Phenotype p`      = ifelse(an["K_3", "Pr(>F)"] < 0.001, "< 0.001", sprintf("%.3f", an["K_3", "Pr(>F)"]))
  )
})

cat("\n==================== TABLE 1: VARIANCE PARTITIONING & ANOVA ====================\n")
print(as.data.frame(table1_varpart_anova), row.names = FALSE)

# ==============================================================================
# PART C: POST-HOC TUKEY CONTRASTS (ONLY FOR SIGNIFICANT TERMS, p < 0.05)
# ==============================================================================
sig_posthocs <- imap_dfr(reml_models, function(mod, resp) {
  an <- as.data.frame(anova(mod, type = 2))
  p_spp  <- an["Species", "Pr(>F)"]
  p_phen <- an["K_3", "Pr(>F)"]
  
  out <- tibble()
  
  if (!is.na(p_spp) && p_spp < 0.05) {
    out <- bind_rows(
      out,
      as.data.frame(emmeans(mod, pairwise ~ Species, adjust = "tukey")$contrasts) %>%
        mutate(Metric = unname(metric_pretty[resp]), Factor = "Species", Omnibus_p = round(p_spp, 4), .before = 1)
    )
  }
  
  if (!is.na(p_phen) && p_phen < 0.05) {
    # Map Cluster_1..3 to Phenotype I..III in contrast labels for readability
    phen_c <- as.data.frame(emmeans(mod, pairwise ~ K_3, adjust = "tukey")$contrasts) %>%
      mutate(
        contrast = str_replace_all(contrast, roman_map),
        Metric   = unname(metric_pretty[resp]),
        Factor   = "Phenotype",
        Omnibus_p = round(p_phen, 4)
      ) %>%
      dplyr::select(Metric, Factor, Omnibus_p, contrast, estimate, SE, df, t.ratio, p.value)
    
    out <- bind_rows(out, phen_c)
  }
  
  out
}) %>%
  mutate(
    estimate = round(estimate, 3),
    SE       = round(SE, 3),
    df       = round(df, 1),
    t.ratio  = round(t.ratio, 2),
    p.value  = ifelse(p.value < 0.001, "< 0.001", sprintf("%.4f", p.value))
  )

cat("\n==================== SIGNIFICANT POST-HOC TUKEY CONTRASTS ====================\n")
print(as.data.frame(sig_posthocs), row.names = FALSE)

# ==============================================================================
# PART D: EXTRACT EMMs & CLDs FOR ALL METRICS (FOR TABLE 2 & PLOTS)
# ==============================================================================
library(multcompView)

# Ensure Cluster_1..3 maps cleanly to target_levels ("Phenotype I", "Phenotype II", "Phenotype III")
# regardless of whether roman_map uses "Cluster I" or "Phenotype I"
clean_phen_label <- function(k_vec) {
  raw <- unname(roman_map[as.character(k_vec)])
  raw <- sub("^Cluster\\s+", "Phenotype ", raw)
  factor(raw, levels = target_levels)
}

df_modeling <- df_modeling %>%
  mutate(Cluster_Label = clean_phen_label(K_3))

# Helper function to compute reliable Tukey CLD letters
get_tukey_cld <- function(mod, specs_formula, omnibus_p) {
  emm <- emmeans(mod, specs_formula)
  df_out <- as.data.frame(emm)
  
  if (is.na(omnibus_p) || omnibus_p >= 0.05) {
    df_out$.group <- ""
    return(df_out)
  }
  
  # Compute pairwise Tukey p-values and convert via multcompLetters4
  prs <- pairs(emm, adjust = "tukey")
  p_vec <- summary(prs)$p.value
  names(p_vec) <- gsub(" - ", "-", as.character(summary(prs)$contrast))
  
  lets <- multcompView::multcompLetters(p_vec, threshold = 0.05)$Letters
  df_out$.group <- unname(lets[as.character(df_out[[1]])])
  df_out
}

# ==============================================================================
# PART D: EXTRACT EMMs & VERIFIED CLDs FOR ALL METRICS
# ==============================================================================
emm_results <- imap(reml_models, function(mod, resp) {
  an <- as.data.frame(anova(mod, type = 2))
  
  spp_cld <- get_tukey_cld(mod, ~ Species, an["Species", "Pr(>F)"]) %>%
    mutate(Metric = resp)
  
  phen_cld <- get_tukey_cld(mod, ~ K_3, an["K_3", "Pr(>F)"]) %>%
    mutate(
      Metric        = resp,
      Cluster_Label = clean_phen_label(K_3)
    )
  
  list(spp = spp_cld, phen = phen_cld)
})

# Print letters to console to confirm they match the Tukey p-values!
cat("\n--- VERIFIED ED50 SPECIES LETTERS ---\n")
print(emm_results$ED50$spp %>% dplyr::select(Species, emmean, SE, .group))

cat("\n--- VERIFIED ED50 PHENOTYPE LETTERS ---\n")
print(emm_results$ED50$phen %>% dplyr::select(Cluster_Label, emmean, SE, .group))

# ==============================================================================
# PART E: PUBLICATION PLOTS (FIXED LETTERS, COLORS & AXIS MARGINS)
# ==============================================================================

# 1. ED50 by Species (plot_k3spp)
cld_spp_ed50 <- emm_results$ED50$spp
y_min_spp <- min(df_modeling$ED50, na.rm = TRUE) - 0.5
y_max_spp <- max(cld_spp_ed50$upper.CL, na.rm = TRUE) + 0.8

plot_k3spp <- ggplot(cld_spp_ed50, aes(x = Species, y = emmean)) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.15, linewidth = 0.8, color = "black") +
  geom_point(aes(fill = Species, shape = Species), size = 5, color = "black") +
  geom_text(aes(y = upper.CL + 0.25, label = .group), hjust = 0.5, size = 5.5, fontface = "bold", color = "black") +
  coord_cartesian(ylim = c(y_min_spp, y_max_spp)) +
  labs(x = NULL, y = expression("ED50 (°C)")) +
  scale_x_discrete(limits = species_order, labels = species_labels) +
  scale_fill_manual(values = species_colors, limits = species_order, labels = species_labels) +
  scale_shape_manual(values = species_shapes, limits = species_order, labels = species_labels) +
  theme_classic(base_size = 12, base_family = "sans") +
  theme(
    axis.title      = element_text(face = "bold", size = 13, color = "black"),
    axis.text       = element_text(size = 11, color = "black"),
    axis.text.x     = element_text(face = "italic", vjust = 1, hjust = 1, angle = 30, size = 11, color = "black"),
    axis.line       = element_line(linewidth = 0.6, color = "black"),
    axis.ticks      = element_line(linewidth = 0.6, color = "black"),
    legend.position = "none",
    plot.margin     = margin(t = 10, r = 10, b = 5, l = 15, unit = "pt")
  )

# 2. ED50 by MAPP Phenotype (plot_k3msr)
cld_phen_ed50 <- emm_results$ED50$phen
y_min_phen <- min(df_modeling$ED50, na.rm = TRUE) - 0.5
y_max_phen <- max(cld_phen_ed50$upper.CL, na.rm = TRUE) + 0.8

plot_k3msr <- ggplot(cld_phen_ed50, aes(x = Cluster_Label, y = emmean)) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.15, linewidth = 0.8, color = "black") +
  geom_point(aes(fill = Cluster_Label), size = 5, shape = 21, color = "black") +
  geom_text(aes(y = upper.CL + 0.25, label = .group), hjust = 0.5, size = 5.5, fontface = "bold", color = "black") +
  scale_fill_manual(name = "Phenotype", values = cluster_colors, limits = target_levels) +
  coord_cartesian(ylim = c(y_min_phen, y_max_phen)) +
  labs(x = "Photophysiological Phenotype (K = 3)", y = expression("ED50 (°C)")) +
  scale_x_discrete(
    limits = target_levels,
    labels = c("Phenotype I" = "I", "Phenotype II" = "II", "Phenotype III" = "III")
  ) +
  theme_classic(base_size = 12, base_family = "sans") +
  theme(
    axis.title      = element_text(face = "bold", size = 13, color = "black"),
    axis.text       = element_text(size = 11, color = "black"),
    axis.text.x     = element_text(face = "bold", size = 11, color = "black"),
    axis.line       = element_line(linewidth = 0.6, color = "black"),
    axis.ticks      = element_line(linewidth = 0.6, color = "black"),
    legend.position = "right",
    legend.title    = element_text(face = "bold", size = 11),
    legend.text     = element_text(size = 11),
    plot.margin     = margin(t = 10, r = 10, b = 5, l = 20, unit = "pt")
  )

print(plot_k3spp)
print(plot_k3msr)

#########
#COLOR###
########
# 1. Load preprocessed data & visual palette
clean_phen_label <- function(k_vec) {
  raw <- unname(roman_map[as.character(k_vec)])
  raw <- sub("^Cluster\\s+", "Phenotype ", raw)
  factor(raw, levels = target_levels)
}

df_color <- meta_filteredK2 %>%
  filter(!is.na(color_slope), !is.na(color_int), !is.na(Site), !is.na(Species), !is.na(K_3)) %>%
  mutate(
    Species       = factor(as.character(Species), levels = species_order),
    Site          = droplevels(as.factor(Site)),
    K_3           = droplevels(as.factor(K_3)),
    Cluster_Label = clean_phen_label(K_3)
  )

# Helper to compute EMMs + verified Tukey CLDs
get_color_emm <- function(mod, specs_formula, omnibus_p) {
  emm <- emmeans(mod, specs_formula)
  df_out <- as.data.frame(emm)
  
  if (is.na(omnibus_p) || omnibus_p >= 0.05) {
    df_out$.group <- ""
    return(df_out)
  }
  
  prs <- pairs(emm, adjust = "tukey")
  p_vec <- summary(prs)$p.value
  names(p_vec) <- gsub(" - ", "-", as.character(summary(prs)$contrast))
  
  lets <- multcompView::multcompLetters(p_vec, threshold = 0.05)$Letters
  df_out$.group <- unname(lets[as.character(df_out[[1]])])
  df_out
}

# 2. Fit models for Color Slope & Baseline Color (color_int)
color_metrics_vec <- c("color_slope", "color_int")

color_results <- map(set_names(color_metrics_vec), function(resp) {
  mod <- lmer(as.formula(paste(resp, "~ Species + K_3 + (1 | Site)")), data = df_color, REML = TRUE)
  an  <- as.data.frame(anova(mod, type = 2))
  r2  <- r.squaredGLMM(mod)
  
  cat(sprintf("\n=== %s (R2m = %.3f, R2c = %.3f) ===\n", resp, r2[1, "R2m"], r2[1, "R2c"]))
  print(an)
  
  spp_df <- get_color_emm(mod, ~ Species, an["Species", "Pr(>F)"])
  phen_df <- get_color_emm(mod, ~ K_3, an["K_3", "Pr(>F)"]) %>%
    mutate(Cluster_Label = clean_phen_label(K_3))
  
  list(mod = mod, anova = an, spp = spp_df, phen = phen_df)
})

# 3. Build 4-Panel Color Figure (Slope & Baseline Color across Species & Phenotypes)
make_spp_panel <- function(df_emm, ylab_expr, add_zero_line = FALSE) {
  y_span <- max(df_emm$upper.CL) - min(df_emm$lower.CL)
  p <- ggplot(df_emm, aes(x = Species, y = emmean)) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.15, linewidth = 0.8, color = "black") +
    geom_point(aes(fill = Species, shape = Species), size = 4.5, color = "black") +
    geom_text(aes(y = upper.CL + y_span * 0.12, label = .group), fontface = "bold", size = 5, color = "black") +
    scale_x_discrete(limits = species_order, labels = species_labels) +
    scale_fill_manual(values = species_colors, limits = species_order, labels = species_labels) +
    scale_shape_manual(values = species_shapes, limits = species_order, labels = species_labels) +
    coord_cartesian(ylim = c(min(df_emm$lower.CL) - y_span * 0.1, max(df_emm$upper.CL) + y_span * 0.25)) +
    labs(x = NULL, y = ylab_expr) +
    theme_classic(base_size = 12, base_family = "sans") +
    theme(
      axis.title      = element_text(face = "bold", size = 12, color = "black"),
      axis.text       = element_text(size = 11, color = "black"),
      axis.text.x     = element_text(face = "italic", vjust = 1, hjust = 1, angle = 30, size = 11),
      legend.position = "none"
    )
  if (add_zero_line) p <- p + geom_hline(yintercept = 0, linetype = "dashed", color = "grey60")
  p
}

make_phen_panel <- function(df_emm, ylab_expr, add_zero_line = FALSE) {
  y_span <- max(df_emm$upper.CL) - min(df_emm$lower.CL)
  p <- ggplot(df_emm, aes(x = Cluster_Label, y = emmean)) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.15, linewidth = 0.8, color = "black") +
    geom_point(aes(fill = Cluster_Label), size = 4.5, shape = 21, color = "black") +
    geom_text(aes(y = upper.CL + y_span * 0.12, label = .group), fontface = "bold", size = 5, color = "black") +
    scale_fill_manual(name = "Phenotype", values = cluster_colors, limits = target_levels) +
    scale_x_discrete(limits = target_levels, labels = c("Phenotype I" = "I", "Phenotype II" = "II", "Phenotype III" = "III")) +
    coord_cartesian(ylim = c(min(df_emm$lower.CL) - y_span * 0.1, max(df_emm$upper.CL) + y_span * 0.25)) +
    labs(x = "Photophysiological Phenotype (K = 3)", y = ylab_expr) +
    theme_classic(base_size = 12, base_family = "sans") +
    theme(
      axis.title      = element_text(face = "bold", size = 12, color = "black"),
      axis.text       = element_text(size = 11, color = "black"),
      axis.text.x     = element_text(face = "bold", size = 11),
      legend.position = "none"
    )
  if (add_zero_line) p <- p + geom_hline(yintercept = 0, linetype = "dashed", color = "grey60")
  p
}

p_slope_spp  <- make_spp_panel(color_results$color_slope$spp,  expression("Color Slope (°C"^-1*")"), add_zero_line = TRUE)


print(p_slope_spp)
ggsave(here("Outputs/iqr_winsor/", "Figure_Color_Slope.png"), p_slope_spp)

# ==============================================================================
# PART G: TABLE 2 — ESTIMATED MARGINAL MEANS (EMM ± SE) + TUKEY LETTERS
# ==============================================================================
spp_full_names <- c(
  "AABR" = "Acropora abrotanoides",
  "AGLO" = "Acropora globiceps",
  "AHYA" = "Acropora hyacinthus",
  "ICRA" = "Isopora crateriformis"
)

# Helper to format EMM ± SE + CLD letter (if omnibus p < 0.05)
format_emm_table_col <- function(df_emm, resp, id_col) {
  digits <- ifelse(resp == "color_slope", 3, 2)
  fmt_str <- paste0("%.", digits, "f ± %.", digits, "f")
  
  out <- tibble(
    Level = as.character(df_emm[[id_col]]),
    Val   = sprintf(fmt_str, df_emm$emmean, df_emm$SE),
    Grp   = trimws(df_emm$.group)
  ) %>%
    mutate(
      Formatted = ifelse(Grp != "", paste0(Val, " (", Grp, ")"), Val)
    ) %>%
    dplyr::select(Level, Formatted)
  
  names(out)[2] <- unname(metric_pretty[resp])
  out
}

# Section A: Species EMMs across all 5 metrics
spp_table_block <- map(metrics_all, ~ format_emm_table_col(emm_results[[.x]]$spp, .x, "Species")) %>%
  reduce(left_join, by = "Level") %>%
  mutate(Factor = unname(spp_full_names[Level]), .before = 1) %>%
  dplyr::select(-Level)

# Section B: Phenotype EMMs across all 5 metrics
phen_table_block <- map(metrics_all, ~ format_emm_table_col(emm_results[[.x]]$phen, .x, "Cluster_Label")) %>%
  reduce(left_join, by = "Level") %>%
  dplyr::rename(Factor = Level)

# Combine with section header rows
make_header <- function(txt) {
  tibble(
    Factor        = txt,
    `ED5 (°C)`    = "",
    `ED50 (°C)`   = "",
    `ED95 (°C)`   = "",
    `DW (°C)`     = "",
    `Color slope` = ""
  )
}

table2_emmeans <- bind_rows(
  make_header("A. Species"),
  spp_table_block,
  make_header("B. Phenotype"),
  phen_table_block
)

cat("\n==================== TABLE 2: ESTIMATED MARGINAL MEANS (EMM ± SE) ====================\n")
print(as.data.frame(table2_emmeans), row.names = FALSE)

# Export to CSV
write.csv(table2_emmeans, here("Outputs", "Table2_EMMeans_K3.csv"), row.names = FALSE)

# Save plots & tables
saveRDS(plot_k3spp,      here("Outputs/iqr_winsor/", "plot_ed50K_spp.rds"))
saveRDS(plot_k3msr,      here("Outputs/iqr_winsor/", "plot_ed50K_3.rds"))
saveRDS(plot_color_spp,  here("Outputs/iqr_winsor/", "plot_color_spp.rds"))
saveRDS(plot_faceted_dr, here("Outputs/iqr_winsor/", "plot_faceted_dr.rds"))

ggsave(here("Outputs/iqr_winsor/", "Figure_Faceted_DoseResponse_Clusters.png"), plot_faceted_dr, width = 8.5, height = 7.0, dpi = 300)
write.csv(model_comp_s5,        here("Outputs/iqr_winsor/", "SuppTableS_ModelComparison_K3.csv"), row.names = FALSE)
write.csv(table1_varpart_anova, here("Outputs/iqr_winsor/", "Table_VarPart_ANOVA_K3.csv"),       row.names = FALSE)
write.csv(sig_posthocs,         here("Outputs/iqr_winsor/", "Table_Sig_PostHocs_K3.csv"),        row.names = FALSE)