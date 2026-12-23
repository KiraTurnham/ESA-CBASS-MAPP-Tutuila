
##### revised: Generate all endpoint-constrained subsets --------

rm(list = ls())

# Load packages
library(dplyr)
library(purrr)
library(tidyr)
library(ggplot2)
library(readxl)
library(rstudioapi)
library(RColorBrewer)
library(CBASSED50) # Voolstra R package
library(emmeans)
library(lmerTest)
library(patchwork)

# 1. Load and combine raw PAM CSV files --------------------------------
fl <- list.files(path = "./Data/", pattern = "_PAM.csv", full.names = TRUE)
raw_df <- NULL
for (i in seq_along(fl)) {
  this_df <- read.csv(fl[i])
  raw_df <- rbind(raw_df, this_df)
}

MC <- as.vector(mandatory_columns())
names(raw_df)

points <- raw_df %>%
  dplyr::select(any_of(MC)) %>%
  mutate(
    Colony = paste0(
      Species, "_s", formatC(Site, flag = 0, width = 2),
      "_c", formatC(Genotype, flag = 0, width = 2)
    ),
    Genotype = Colony
  ) %>%
  dplyr::select(-Colony)

# Process and validate CBASS dataset
PPpoints <- preprocess_dataset(points)
validate_cbass_dataset(PPpoints)

grouping_properties <- c("Genotype")
drm_formula <- "Pam_value ~ Temperature"

# 2. Generate all endpoint-constrained subsets -------------------------
minrare <- 4
maxrare <- 8

resampled_points <- PPpoints %>%
  group_by(Genotype) %>%
  group_modify(~ {
    colony_data <- .x
    # Identify intermediate temperatures (excluding fixed 29 and 39 anchors)
    intermediate <- colony_data %>%
      filter(!Temperature %in% c(29, 39)) %>%
      distinct(Temperature) %>%
      arrange(Temperature) %>%
      pull(Temperature)
    
    # Generate all combinations for each total treatment number (Nt)
    map_dfr(minrare:maxrare, function(r) {
      n_intermediate <- r - 2
      
      # Skip if this colony does not have enough intermediate temperatures
      if (n_intermediate > length(intermediate)) {
        return(tibble())
      }
      combos <- combn(intermediate,n_intermediate,simplify = FALSE )
      
      map_dfr(seq_along(combos), function(i) {
        selected_temps <- c(29, combos[[i]], 39)
        
        colony_data %>% filter(Temperature %in% selected_temps) %>%
          mutate(Nt = r,Subset = i)
      })
    })
  }) %>%
  ungroup()

# 3. Prepare lists and preserve exact temperatures used ----------------
resampled_ids <- resampled_points %>%
  group_by(Genotype, Nt, Subset) %>%
  summarise(temps_used = paste(sort(unique(Temperature)), collapse = ", "),.groups = "drop") %>%
  arrange(Genotype, Nt, Subset)

# Split into one dataset per colony x treatment number x subset; matches the ascending sort order of Genotype, Nt, Subset
resampled_data <- resampled_points %>%
  arrange(Genotype, Nt, Subset) %>%
  group_by(Genotype, Nt, Subset) %>%
  group_split()

# 4. fit dose-response models and extract ED50 per dataset------------------
safe_fit_drm <- function(df) {
  tryCatch(fit_drms( df, grouping_properties,drm_formula,is_curveid = TRUE )[[1]], error = function(e) NULL)
}

extract_ed50 <- function(mod) {
  if (is.null(mod)) {
    return(tibble(ED50 = NA_real_, ED50_SE = NA_real_, BIC = NA_real_))
  }
  tryCatch({
    coefs <- summary(mod)$coefficients
    # Extract the inflection point (e / ED50) row by name; fallback to row 3
    e_row <- grep("^e:", rownames(coefs))
    if (length(e_row) == 0) e_row <- 3
    
    tibble(
      ED50 = coefs[e_row[1], 1],
      ED50_SE = coefs[e_row[1], 2],
      BIC = BIC(mod)
    )
  }, error = function(e) {
    tibble(ED50 = NA_real_, ED50_SE = NA_real_, BIC = NA_real_)
  })
}

resampled_models <- purrr::map(resampled_data, safe_fit_drm)

resampled_results <- bind_cols(
  resampled_ids,
  purrr::map_dfr(resampled_models, extract_ed50)
) %>%
  mutate(ED50ci95 = 1.96 * ED50_SE)

# 5. Final rarefaction summary tables ----------------------------------
full_reference <- PPpoints %>%
  distinct(Genotype, Temperature) %>%
  count(Genotype, name = "Nt_full") %>%
  left_join(
    resampled_results %>%
      group_by(Genotype) %>%
      filter(Nt == max(Nt)) %>%
      slice(1) %>%
      ungroup() %>%
      dplyr::select(Genotype, ED50_full = ED50),
    by = "Genotype"
  )

# Join reference estimates and calculate deviation/bias from full-series ED50
rarefaction_results <- resampled_results %>%
  left_join(full_reference, by = "Genotype") %>%
  mutate(
    ED50_bias = ED50 - ED50_full,
    abs_ED50_deviation = abs(ED50 - ED50_full),
    is_full_reference = (Nt == Nt_full)
  )

# Summary table across treatment resolution (Nt)
rarefaction_summary <- rarefaction_results %>%
  group_by(Nt) %>%
  summarise(
    n_models = n(),
    n_finite_ED50 = sum(is.finite(ED50)),
    n_finite_SE = sum(is.finite(ED50_SE)),
    n_finite_CI = sum(is.finite(ED50ci95)),
    pct_undefined_CI = mean(!is.finite(ED50ci95)) * 100,
    median_CI = median(ED50ci95, na.rm = TRUE),
    Q25_CI = quantile(ED50ci95, 0.25, na.rm = TRUE),
    Q75_CI = quantile(ED50ci95, 0.75, na.rm = TRUE),
    mean_bias = mean(ED50_bias, na.rm = TRUE),
    median_abs_dev = median(abs_ED50_deviation, na.rm = TRUE),
    .groups = "drop"
  )

print(rarefaction_summary)


####statistical analysis-------------------

# Test directional bias vs 0 at each Nt (4 to 7)
# (Uses ED50_bias = ED50 - ED50_full; excludes Nt == Nt_full where bias is 0 by definition)
bias_tests <- rarefaction_results %>%
  filter(!is_full_reference, is.finite(ED50_bias)) %>%
  group_by(Nt) %>%
  summarise(
    n = n(),
    median_bias = median(ED50_bias),
    Q25_bias = quantile(ED50_bias, 0.25),
    Q75_bias = quantile(ED50_bias, 0.75),
    median_abs_dev = median(abs_ED50_deviation),
    wilcox_p_vs_zero = wilcox.test(ED50_bias, mu = 0)$p.value,
    .groups = "drop"
  )

print(bias_tests)

#Pairwise Wilcoxon FDR on absolute ED50 deviation across Nt (4 to 7)
dev_df <- rarefaction_results %>%filter(!is_full_reference, is.finite(abs_ED50_deviation))
pairwise.wilcox.test(dev_df$abs_ED50_deviation, dev_df$Nt,p.adjust.method = "fdr")


#Quantify instability & implausible fits across ALL attempted models
rarefaction_instability <- rarefaction_results %>%
  mutate(
    undefined_ci = !is.finite(ED50ci95),
    # Outside assayed range (29–39 °C) or extreme extrapolation
    outside_assayed = ED50 < 29 | ED50 > 39,
    extreme_ed50 = ED50 < 25 | ED50 > 45,
    any_failure = undefined_ci | extreme_ed50
  ) %>%
  group_by(Nt) %>%
  summarise(
    n_models = n(),
    min_ED50 = min(ED50, na.rm = TRUE),
    max_ED50 = max(ED50, na.rm = TRUE),
    n_undefined_CI = sum(undefined_ci),
    pct_undefined_CI = mean(undefined_ci) * 100,
    n_outside_assayed = sum(outside_assayed, na.rm = TRUE),
    pct_outside_assayed = mean(outside_assayed, na.rm = TRUE) * 100,
    pct_any_failure = mean(any_failure) * 100,
    .groups = "drop"
  )

print(rarefaction_instability)


#Poor-fit & instability metrics 

fit_metrics <- rarefaction_results %>%
  mutate( ci_full_width = 2 * ED50ci95, #  full 95% CI width = 2 * ED50ci95)
    poor_fit = !is.finite(ci_full_width) | ci_full_width > 2 | ED50 < 25 | ED50 > 45
  ) %>%
  group_by(Nt) %>%
  summarise(
    n_models = n(),
    pct_undefined_CI = mean(!is.finite(ED50ci95)) * 100,
    pct_poor_fit = mean(poor_fit) * 100,
    median_CI_half = median(ED50ci95, na.rm = TRUE),
    median_CI_full = median(ci_full_width, na.rm = TRUE),
    .groups = "drop"
  )

print(fit_metrics)

#Pairwise Wilcoxon tests with FDR correction on CI width
pairwise.wilcox.test(2*rarefaction_results$ED50ci95, rarefaction_results$Nt, p.adjust.method = "fdr")


#biological sensitivity analysis

# 1. Extract Species 
sens_df <- rarefaction_results %>%
  mutate(Species = sub("_s[0-9]+_c[0-9]+$", "", Genotype), ED50_valid = is.finite(ED50)) %>%
  filter(Species %in% c("AGLO", "ICRA"), is.finite(ED50))

print(unique(sens_df$Species))

# 2. Define the two precision datasets (a) Unfiltered & (b) High-precision filter: CI half-width <= 0.3 °C (equivalent to 8-tank median)
df_unfiltered <- sens_df
df_filtered <- sens_df %>%filter(is.finite(ED50ci95), ED50ci95 <= 0.3)

# 3. Compare A. globiceps vs I. crateriformis (Unfiltered vs Filtered)
run_species_test <- function(df, label) {
  tt <- t.test(ED50 ~ Species, data = df)
  tibble(
    Analysis   = label,
    n_models   = nrow(df),
    AGLO_mean  = unname(tt$estimate["mean in group AGLO"]),
    ICRA_mean  = unname(tt$estimate["mean in group ICRA"]),
    Est_Diff_C = unname(tt$estimate["mean in group AGLO"] - tt$estimate["mean in group ICRA"]),
    p_value    = tt$p.value
  )
}

# Run both
sens_results <- bind_rows(
  run_species_test(df_unfiltered, "Unfiltered (CI half-width = Inf)"),
  run_species_test(df_filtered,   "Filtered (CI half-width <= 0.3 °C)")
)

print(sens_results)

####plots----------------------
plot_df <- rarefaction_results %>% mutate( Nt_f = factor(Nt, levels = 4:8), ci_full_width = 2 * ED50ci95)

# Summary stats for annotations
annot_df <- rarefaction_summary %>%
  mutate(
    Nt_f = factor(Nt, levels = 4:8),
    label_n = paste0("n = ", n_finite_CI),
    label_fail = sprintf("%.2f%%", pct_undefined_CI)
  )

# Color palette (colorblind-friendly sequential blues)
pal <- RColorBrewer::brewer.pal(7, "Blues")[3:7]

# --- Panel A: 95% CI Full Width with FDR Significance Brackets ---
# Manual bracket dataframe matching your pairwise.wilcox.test output
brackets_df <- tibble(
  x     = c(1, 1, 1),       # Nt = 4
  xend  = c(2, 3, 4),       # Nt = 5, 6, 7
  y     = c(2, 2.3, 2.6),
  label = c("p = 0.0004***", "p = 0.0001***", "p = 0.0034**")
)

p_ci <- ggplot(plot_df %>% filter(is.finite(ci_full_width)),
               aes(x = Nt_f, y = ci_full_width, fill = Nt_f)) +
  geom_violin(alpha = 0.35, color = NA, trim = TRUE, scale = "width") +
  geom_boxplot(width = 0.28, outlier.shape = NA, alpha = 0.85, linewidth = 0.45) +
  # Pairwise FDR brackets
  geom_segment(
    data = brackets_df,
    aes(x = x, xend = xend, y = y, yend = y),
    inherit.aes = FALSE, linewidth = 0.45, color = "grey20"
  ) +
  geom_segment(
    data = brackets_df,
    aes(x = x, xend = x, y = y, yend = y - 0.06),
    inherit.aes = FALSE, linewidth = 0.45, color = "grey20"
  ) +
  geom_segment(
    data = brackets_df,
    aes(x = xend, xend = xend, y = y, yend = y - 0.06),
    inherit.aes = FALSE, linewidth = 0.45, color = "grey20"
  ) +
  geom_text(
    data = brackets_df,
    aes(x = (x + xend) / 2, y = y + 0.12, label = label),
    inherit.aes = FALSE, size = 3.1, color = "grey15"
  ) +
  # Sample size labels along the bottom
  geom_text(
    data = annot_df,
    aes(x = Nt_f, y = -0.10, label = label_n),
    inherit.aes = FALSE, size = 3.0, color = "grey30"
  ) +
  scale_fill_manual(values = pal) +
  coord_cartesian(ylim = c(-0.18, 2.75)) +
  labs(
    title = "B. ED50 95% CI Width",
    x = expression("Number of temperature treatments ("*N[t]*")"),
    y = expression("Full 95% CI width ("*degree*"C)")
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 12)
  )

fit_class_df <- rarefaction_results %>%
  mutate(
    Nt_f = factor(Nt, levels = 4:8),
    ci_full_width = 2 * ED50ci95,
    fit_category = case_when(
      !is.finite(ED50ci95) ~ "Failed fit (undefined CI)",
      !is.finite(ED50) | ED50 < 29 | ED50 > 39 | ci_full_width > 2 ~ "Poor fit (wide CI / extreme ED50)",
      TRUE ~ "Good fit"
    ),
    fit_category = factor(
      fit_category,
      levels = c("Failed fit (undefined CI)", "Poor fit (wide CI / extreme ED50)", "Good fit")
    )
  ) %>%
  count(Nt_f, fit_category) %>%
  group_by(Nt_f) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()

# Colorblind-friendly status colors
fit_cols <- c(
  "Failed (undefined CI)"              = "#D73027", # red
  "Poor (wide CI / extreme ED50)"  = "#FDAE61", # amber
  "Good"                           = "#4575B4"  # blue
)

p_fail <- ggplot(fit_class_df, aes(x = Nt_f, y = pct, fill = fit_category)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.4) +
  scale_fill_manual(values = fit_cols, name = "Model fit quality") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(
    #title = "C. ED50 Model Fit Quality",
    x = expression("Number of temperature treatments ("*N[t]*")"),
    y = "Percentage of models (%)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    legend.position = "bottom",
    legend.direction = "vertical"
  )

# Combine with Panel B from before
fig_rarefaction <- p_ci + p_fail + plot_layout(widths = c(1.25, 1), guides = "keep")
print(fig_rarefaction)


####ED50 Bias & Absolute Deviation plot----

dev_df <- rarefaction_results %>%
  filter(!is_full_reference, is.finite(ED50_bias), is.finite(abs_ED50_deviation)) %>%
  mutate(Nt_f = factor(Nt, levels = 4:7))

pal_4 <- RColorBrewer::brewer.pal(7, "Blues")[3:6]

# --- Panel A: Directional ED50 Bias (centered at 0 °C) ---
p_zero_labels <- bias_tests %>%
  mutate(
    Nt_f = factor(Nt, levels = 4:7),
    sig_label = ifelse(wilcox_p_vs_zero < 0.001, "***",
                       ifelse(wilcox_p_vs_zero < 0.01,  "**",
                              ifelse(wilcox_p_vs_zero < 0.05,  "*", "ns")))
  )

p_bias <- ggplot(dev_df, aes(x = Nt_f, y = ED50_bias, fill = Nt_f)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.5) +
  geom_boxplot(width = 0.28, outlier.shape = NA, alpha = 0.85, linewidth = 0.45) +
  geom_text(
    data = p_zero_labels,
    aes(x = Nt_f, y = 0.6, label = sig_label),
    inherit.aes = FALSE, size = 3.5, fontface = "bold", color = "grey20"
  ) +
  scale_fill_manual(values = pal_4) +
  coord_cartesian(ylim = c(-0.7, 0.55)) +
  labs(
    #title = "A. Directional ED50 Bias",
    x = expression("Number of temperature treatments ("*N[t]*")"),
    y = expression("ED50 bias vs. full series ("*degree*"C)")
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 12));p_bias

# --- Panel B: Absolute ED50 Deviation ---
p_abs <- ggplot(dev_df, aes(x = Nt_f, y = abs_ED50_deviation, fill = Nt_f)) +
  geom_boxplot(width = 0.28, outlier.shape = NA, alpha = 0.85, linewidth = 0.45) +
  # Bracket annotation summarizing all pairwise comparisons (p < 2e-16)
  annotate(
    "text", x = 2.5, y = 0.80,
    label = "All pairwise FDR p < 2e-16",
    size = 3.3, fontface = "italic", color = "grey20"
  ) +
  scale_fill_manual(values = pal_4) +
  coord_cartesian(ylim = c(0, 0.88)) +
  labs(
    title = "B. Absolute ED50 Deviation",
    x = expression("Number of temperature treatments ("*N[t]*")"),
    y = expression("|ED50 − "*ED50[full]*"| ("*degree*"C)")
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 12))

# Combine side-by-side
fig_bias_dev <- p_bias + p_abs
print(fig_bias_dev)


#figs for paper
library(ggplot2)
library(patchwork)

# =========================================================================
# PANEL B: Directional ED50 Bias (top of right stack, shared x-axis)
# =========================================================================
p_bias <- ggplot(dev_df, aes(x = Nt_f, y = ED50_bias, fill = Nt_f)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.5) +
  geom_boxplot(width = 0.35, outlier.shape = NA, alpha = 0.85, linewidth = 0.45) +
  geom_text(
    data = p_zero_labels,
    aes(x = Nt_f, y = 0.58, label = sig_label),
    inherit.aes = FALSE, size = 3.5, fontface = "bold", color = "grey20"
  ) +
  scale_x_discrete(limits = as.character(4:8), drop = FALSE) +
  scale_fill_manual(values = pal_4) +
  coord_cartesian(ylim = c(-0.7, 0.65), clip = "off") +
  labs(
    x = NULL,
    y = expression("ED50 bias vs. full series ("*degree*"C)")
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x     = element_blank(),
    axis.ticks.x    = element_blank(),
    axis.title.x    = element_blank(),
    plot.margin     = margin(t = 8, r = 8, b = 2, l = 6)
  )

# =========================================================================
# PANEL C: ED50 Model Fit Quality (bottom of right stack)
# =========================================================================
p_fail <- ggplot(fit_class_df, aes(x = Nt_f, y = pct, fill = fit_category)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.4) +
  scale_x_discrete(limits = as.character(4:8), drop = FALSE) +
  scale_fill_manual(values = fit_cols, name = "Model fit quality") +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(
    x = expression("Number of temperature treatments ("*N[t]*")"),
    y = "Percentage of models (%)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position   = "bottom",
    legend.direction  = "vertical",
    legend.title      = element_text(size = 10, face = "bold"),
    legend.text       = element_text(size = 9.5),
    legend.key.size   = unit(0.45, "cm"),
    legend.margin     = margin(t = 2),
    plot.margin       = margin(t = 2, r = 8, b = 6, l = 6)
  )