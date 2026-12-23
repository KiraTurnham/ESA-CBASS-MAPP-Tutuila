library(dplyr)
library(ggplot2)
library(broom)
library(here)

# 1. Load & join using the exact paths/columns from 03_MAPP_DataCompiler.Rmd
ed50  <- read.csv(here("Data", "EDsdf-all.csv"))
color <- read.csv(here("Outputs", "color_slope.csv"))

df_cor <- ed50 %>%
  left_join(
    color %>% dplyr::select(SampleID, color_slope = slope),
    by = c("SampleID_clean" = "SampleID")
  ) %>%
  filter(!is.na(ED50), !is.na(color_slope)) %>%
  mutate(Species = factor(Species, levels = c("ICRA", "AGLO", "AABR", "AHYA")))

# 2. Compute pooled + per-species OLS regressions (fills in your R2 = xx, p = xx)
stats_pooled <- lm(ED50 ~ color_slope, data = df_cor) %>%
  glance() %>%
  transmute(Species = "All colonies", r2 = r.squared, p = p.value, n = df_cor %>% nrow())

stats_spp <- df_cor %>%
  group_by(Species) %>%
  group_modify(~ {
    m <- lm(ED50 ~ color_slope, data = .x)
    g <- glance(m)
    tibble(r2 = g$r.squared, p = g$p.value, n = nrow(.x))
  }) %>%
  ungroup()

cat("\n--- ED50 vs. COLOR SLOPE REGRESSIONS ---\n")
print(bind_rows(stats_pooled, stats_spp))

# 3. Clean annotation labels for each facet
species_colors <- c("ICRA" = "#462255", "AGLO" = "#6BA35B", "AABR" = "#046E8F", "AHYA" = "#D44D5C")
species_labels <- c(
  "ICRA" = "I. crateriformis",
  "AGLO" = "A. globiceps",
  "AABR" = "A. abrotanoides",
  "AHYA" = "A. hyacinthus"
)

label_df <- stats_spp %>%
  mutate(
    p_txt = ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)),
    lab = sprintf("R² = %.3f\n%s", r2, p_txt)
  )

# 4. Faceted scatter plot (1 panel per species, shared axes for honest comparison)
p_ed_color <- ggplot(df_cor, aes(x = ED50, y = color_slope, color = Species, fill = Species)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey55", linewidth = 0.45) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.18, linewidth = 0.85) +
  geom_point(size = 2.1, alpha = 0.75) +
  geom_text(
    data = label_df,
    aes(x = Inf, y = Inf, label = lab),
    inherit.aes = FALSE,
    hjust = 1.08, vjust = 1.25, size = 3.1, color = "grey20"
  ) +
  facet_wrap(~ Species, nrow = 1, labeller = labeller(Species = species_labels)) +
  scale_color_manual(values = species_colors) +
  scale_fill_manual(values = species_colors) +
  labs(
    x = expression("ED50 ("*degree*"C)"),
    y = expression("Color slope (color units "*degree*"C"^{-1}*")")
  ) +
  scale_y_continuous(
    breaks = c(-0.4, -0.2, 0.0, 0.1),
    labels = c("-0.4\n(faster paling)", "-0.2", "0.0\n(no paling)", "0.1")
  ) +
  theme_bw(base_size = 11.5) +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey94", color = "grey40"),
    strip.text       = element_text(face = "bold.italic", size = 10.5)
  )

print(p_ed_color)

