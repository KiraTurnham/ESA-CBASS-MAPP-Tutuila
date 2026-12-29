library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
# =========================================================================
# FIG. 2
# =========================================================================
# Option 1 (recommended): muted slate gradient for Panel B
# pal_4 <- c(
#   "4" = "#D8DEE3",
#   "5" = "#AEBCC7",
#   "6" = "#7F94A4",
#   "7" = "#52687A"
# )
pal_4 <- c(
  "4" = "#AEBCC7",
  "5" = "#AEBCC7",
  "6" = "#AEBCC7",
  "7" = "#AEBCC7"
)

# Option 2 (encodes significance vs. ns):
# pal_4 <- c("4" = "#708DA8", "5" = "#708DA8", "6" = "#708DA8", "7" = "#D3D6DA")

# Option 3 (recommended): Neutral greys + dark charcoal (zero clash with Panel A)
# fit_cols <- c(
#   "Failed (undefined CI)"             = "#222222", # near-black (draws eye cleanly to top sliver)
#   "Poor fit (wide CI / extreme ED50)" = "#8C8C8C", # medium grey
#   "Good fit"                          = "#D9D9D9"  # light grey
# )

# Option 4: Earthy / sage-neutral (a bit warmer than pure greyscale)
# fit_cols <- c(
#   "Failed (undefined CI)"             = "#2B2D42", # deep charcoal-plum
#   "Poor fit (wide CI / extreme ED50)" = "#B5A898", # warm taupe
#   "Good fit"                          = "#E5E2DC"  # pale stone
# )
# Option 5 Muted intuitive palette for Panel C (distinct from Figs. 1, 3, 4)
# fit_cols <- c(
#   "Failed (undefined CI)"              = "#B84A4A",
#   "Poor (wide CI / extreme ED50)"  = "#E0A85C",
#   "Good"                           = "#6D8E9B"
# )

fit_cols <- c(
  "Failed fit (undefined CI)"         = "black",
  "Poor fit (wide CI / extreme ED50)"  = "#F6c531", #F6c531
  "Good fit"                           = "#D8DEE3"  # #3c5a3c #ABA784
)

# fit_cols <- c(
#   "Failed (undefined CI)"              = "darkorange",
#   "Poor fit (wide CI / extreme ED50)"  = "goldenrod",
#   "Good fit"                           = "black" #"#E5E7EB" or "#DDE1E6"
# )

p_bias <- ggplot(dev_df, aes(x = Nt_f, y = ED50_bias, fill = Nt_f)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.5) +
  geom_boxplot(width = 0.65, outlier.shape = NA, alpha = 0.9, linewidth = 0.45) +
  geom_text(
    data = p_zero_labels,
    aes(x = Nt_f, y = 0.8, label = sig_label),
    inherit.aes = FALSE, size = 3.5, fontface = "bold", color = "grey20"
  ) +
  scale_x_discrete(expand = expansion(add = 0.5)) +
  scale_fill_manual(values = pal_4) +
  coord_cartesian(ylim = c(-0.7, 0.75)) +
  labs(
    x = expression("Number of temperature treatments ("*N[t]*")"),
    y = expression(ED[50] ~ "bias vs. full series ("*degree*"C)")
  ) +
  theme_classic(base_size = 15) +
  theme(
    legend.position = "none",
    plot.margin     = margin(t = 8, r = 10, b = 6, l = 6)
  )

p_fail <- ggplot(fit_class_df, aes(x = Nt_f, y = pct, fill = fit_category)) +
  geom_col(width = 0.80, color = "white", linewidth = 0.4) +
  scale_x_discrete(expand = expansion(add = 0.5)) +
  scale_fill_manual(values = fit_cols, name = NULL)+ #"Model fit quality") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(
    x = expression("Number of temperature treatments ("*N[t]*")"),
    y = "Percentage of models (%)"
  ) +
  theme_classic(base_size = 15) +
  theme(
    legend.position  = "top",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 10, face = "bold"),
    legend.text      = element_text(size = 9.5),
    legend.key.size  = unit(0.45, "cm"),
    plot.margin      = margin(t = 8, r = 6, b = 6, l = 10)
  );p_fail

fig2_bc <- (p_bias | p_fail) +
  plot_layout(widths = c(1, 1.12)) +
  plot_annotation(tag_levels = list(c("B", "C"))) &
  theme(plot.tag = element_text(face = "bold", size = 14))

print(fig2_bc)
#ggsave("Outputs/Fig2_BC_sidebyside.png", plot = fig2_bc, width = 10, height = 5.2, dpi = 300, bg = "white")
# =========================================================================
# 2. BUILD EXACT REFINED 8-TANK PROFILE DATA (from Table S1)
# =========================================================================
temps_refined <- c(29, 35, 36, 37, 37.5, 38, 38.5, 39)

# Timing (hours): 0-3 h ramp up (30-min steps), 3-6 h hold, 6-7 h ramp down, 7-8 h recovery
step_times <- seq(0, 3, by = 0.5) # 7 points: 0, 0.5, 1.0, ..., 3.0 h

profile_df <- bind_rows(lapply(temps_refined, function(t_max) {
  # Linear 30-min stepwise ramp from 29 C to t_max (matching ITC-308 30-min increments)
  ramp_vals <- seq(29, t_max, length.out = length(step_times))
  
  data.frame(
    Target_Temp = t_max,
    Time_hr     = c(step_times, 6.0, 7.0, 8.0),
    Temp_C      = c(ramp_vals, t_max, 29, 29)
  )
})) %>%
  mutate(Temp_f = factor(Target_Temp, levels = temps_refined))

# Color ramp for the 8 tanks (cold blue -> hot dark red)
# temp_cols <- c(
#   "29"   = "#1D3557",
#   "35"   = "#457B9D",
#   "36"   = "#56B4D3",
#   "37"   = "#A8DADC",
#   "37.5" = "#F4D35E",
#   "38"   = "#EE964B",
#   "38.5" = "#E05A47",
#   "39"   = "#9E2A2B"
# )

# Color ramp for the 8 tanks (reds)
# temp_cols <- c(
#   "29"   = "#F4CCCC",
#   "35"   = "#F2A6A2",
#   "36"   = "#EC7D76",
#   "37"   = "#E2554C",
#   "37.5" = "#CE3730",
#   "38"   = "#B0231F",
#   "38.5" = "#8B1714",
#   "39"   = "#5E0E0C"
# )
temp_cols <- c(
  "29"   = "lightblue",
  "35"   = "#F9C08B",
  "36"   = "#F59D56",
  "37"   = "#ED7D31",
  "37.5" = "#DD661C",
  "38"   = "#C24E11",
  "38.5" = "#9E3B0A",
  "39"   = "#732905"
)
# =========================================================================
# 2. PLOT PANEL A: REFINED 8-TANK CBASS PROFILE
# =========================================================================
p_profile <- ggplot() +
  # Dark phase shading (cooling starts at 6 h -> dark recovery)
  annotate("rect", xmin = 6.0, xmax = 8.0, ymin = -Inf, ymax = Inf,
           fill = "grey88", alpha = 0.7) +
  # Optional subtle vertical line for blue lights off (6.5 h)
  geom_vline(xintercept = 6.5, linetype = "dotted", color = "grey45", linewidth = 0.45) +
  
  # Temperature trajectories (line + subtle point on hold so 0.5 C clustering is clear)
  geom_line(
    data = profile_df,
    aes(x = Time_hr, y = Temp_C, color = Temp_f, group = Temp_f),
    linewidth = 1.05
  ) +
  
  # Right-side direct temperature labels (avoids a bulky legend)
  # geom_text(
  #   data = data.frame(Target_Temp = temps_refined, x = 6.08, y = temps_refined),
  #   aes(x = x, y = y, label = paste0(Target_Temp, "°"), color = factor(Target_Temp)),
  #   hjust = 0, vjust = 0.5, size = 2.6, fontface = "bold", show.legend = FALSE
  # ) +
  
  # Phase annotations
  #annotate("text", x = 1.5, y = 40.0, label = "3 h ramp up", size = 3.1, color = "grey25") +
  #annotate("text", x = 4.5, y = 40.0, label = "3 h hold",    size = 3.1, color = "grey25") +
  annotate("text", x = 7.0, y = 40.0, label = "Dark",        size = 3.1, color = "grey25") +
  annotate("text", x = 0.3, y = 39.2, label = "Light",       size = 2.9, color = "grey45", hjust = 0) +
  #annotate("text", x = 6.5, y = 33.0, label = "1 h ramp\ndown", size = 2.6, color = "grey30",
           #hjust = 0, lineheight = 0.9) +
  
  # PAM* measurement marker after ramp down / dark acclimation
  annotate("text", x = 7.35, y = 30.3, label = "PAM*", size = 3.3, fontface = "bold", color = "black") +
  annotate("segment", x = 7.35, xend = 7.35, y = 29.8, yend = 29.15,
           arrow = arrow(length = unit(0.12, "cm")), linewidth = 0.5) +
  
  # MMM label
  annotate("text", x = 0.1, y = 28.4, label = "MMM = 29 °C", size = 2.8,
           color = "black", hjust = 0, fontface = "bold") +
  
  scale_color_manual(values = temp_cols) +
  scale_x_continuous(breaks = 0:8, limits = c(0, 8.0), expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(breaks = c(29, 32, 35, 37, 39), limits = c(28.0, 40.5)) +
  labs(
    x       = "Time (hours)",
    y       = expression("Temperature ("*degree*"C)"),
    #caption = "Refined 8-tank profile shown; see Table S1 for all runs"
  ) +
  theme_classic(base_size = 15) +
  theme(
    legend.position = "none",
    plot.caption    = element_text(size = 8.5, color = "grey35", hjust = 0, margin = margin(t = 4)),
    plot.margin     = margin(t = 8, r = 10, b = 6, l = 6)
  )

print(p_profile)

# =========================================================================
# 3. COMBINE WITH YOUR SIDE-BY-SIDE B (p_bias) & C (p_fail) PANELS
# =========================================================================
fig2_full <- (p_profile | p_bias | p_fail) +
  plot_layout(widths = c(1.15, 1.0, 1.12)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 14))

print(fig2_full)
ggsave("Outputs/Fig2_Full.png", plot = fig2_full, width = 14, height = 5.2, dpi = 300, bg = "white")

#
library(ggplot2)
library(dplyr)
library(patchwork)

# Idealized 3-parameter log-logistic curve (LL.3, lower asymptote = 0)
ed50_demo <- 37.9
curve_df  <- data.frame(Temp = seq(29, 39, length.out = 200)) %>%
  mutate(FvFm = 0.62 / (1 + exp(1.7 * (Temp - ed50_demo))))

tank_pts <- data.frame(Temp = temps_refined) %>%
  mutate(
    FvFm   = 0.62 / (1 + exp(1.7 * (Temp - ed50_demo))),
    Temp_f = factor(Temp, levels = temps_refined)
  )

p_drc_bridge <- ggplot() +
  # Shaded inflection zone where intermediate steps cluster
  annotate("rect", xmin = 36, xmax = 39, ymin = -Inf, ymax = Inf,
           fill = "grey92", alpha = 0.8) +
  annotate("text", x = 38.0, y = 0.68, label = "Inflection\nzone",
           size = 2.7, color = "grey35", lineheight = 0.9) +
  # Conceptual LL.3 curve
  geom_line(data = curve_df, aes(x = Temp, y = FvFm),
            color = "grey25", linewidth = 0.95) +
  # Dashed ED50 crosshair (50% of upper asymptote = 0.31)
  annotate("segment", x = 29, xend = ed50_demo, y = 0.31, yend = 0.31,
           linetype = "dashed", color = "grey40", linewidth = 0.45) +
  annotate("segment", x = ed50_demo, xend = ed50_demo, y = 0, yend = 0.31,
           linetype = "dashed", color = "grey40", linewidth = 0.45) +
  annotate("text", x = ed50_demo - 0.15, y = 0.05, label = "ED50",
           hjust = 1, size = 3.2, fontface = "bold", color = "#5C7A99") +
  # Refined 8-tank points colored to match Panel A
  geom_point(data = tank_pts, aes(x = Temp, y = FvFm, fill = Temp_f),
             shape = 21, color = "grey20", size = 3.0, stroke = 0.4) +
  scale_fill_manual(values = temp_cols) +
  scale_x_continuous(breaks = c(29, 32, 35, 37, 39), limits = c(28.8, 39.3)) +
  scale_y_continuous(breaks = c(0, 0.2, 0.4, 0.6), limits = c(0, 0.72),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(
    x = expression("Temperature ("*degree*"C)"),
    y = expression("Illustrative" ~ (italic(F)[v] / italic(F)[m]))
  ) +
  theme_classic(base_size = 15) +
  theme(
    legend.position = "none",
    plot.margin     = margin(t = 8, r = 10, b = 6, l = 6)
  )

# Recommended 2x2 layout (top = methods, bottom = rarefaction results)
fig2_2x2 <- ((p_profile | p_drc_bridge) / (p_bias | p_fail)) +
  plot_layout(heights = c(1, 1.05)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 15))

print(fig2_2x2)
ggsave("Outputs/Fig2_2x2.png", plot = fig2_2x2, width = 10.5, height = 8.2, dpi = 300, bg = "white")
