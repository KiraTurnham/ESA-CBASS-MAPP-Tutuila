library(dplyr)
library(tidyr)
library(ggplot2)
library(here)
library(patchwork)
library(CBASSED50)
library(readr)

rm(list = ls())

# -----------------------------------------------------------------------------
# 1. LOAD PREPROCESSED METADATA & RAW PAM DATA
# -----------------------------------------------------------------------------
source(here("Scripts/00_visualization_prep.R"))
load(here("Outputs", "photophys_preprocessed_data2.RData"))

# Read the same raw PAM file used in your color/ED50 script
fvfm_raw <- read_csv(here("Data/TUT_CBASS_raw_PAM_fvfm.csv"), show_col_types = FALSE) %>%
  mutate(
    Site           = as.character(Site_number),
    Species        = trimws(toupper(Species)),
    Temperature    = as.numeric(Temperature),
    Pam_value      = as.numeric(Pam_value),
    SampleID_clean = trimws(toupper(SampleID_clean))
  ) %>%
  filter(!is.na(Temperature), !is.na(Pam_value))

# Restrict to the 158 colonies included in your manuscript/MAPP analyses
fvfm_158 <- fvfm_raw %>%
  filter(SampleID_clean %in% meta_filteredK2$SampleID_clean)

# -----------------------------------------------------------------------------
# 2. PREPARE FOR CBASSED50 & FIT SPECIES-LEVEL LL.3 MODELS
# -----------------------------------------------------------------------------
# CBASSED50::fit_drms() expects PAM1/PAM2 or Pam_value after preprocess_dataset()
df_cbass <- fvfm_158 %>%
  mutate(
    PAM1 = Pam_value,
    PAM2 = Pam_value
  ) %>%
  preprocess_dataset()

temp_ranges <- define_temperature_ranges(df_cbass$Temperature, n = 100)

# Fit one global LL.3 curve per Species (lower asymptote fixed at 0)
models_sp <- fit_drms(
  df_cbass,
  grouping_properties = c("Species"),
  drm_formula         = "Pam_value ~ Temperature",
  is_curveid          = FALSE,
  LL.4                = FALSE
)

preds_sp <- get_predicted_pam_values(models_sp, temp_ranges) %>%
  rename(Species = GroupingProperty) %>%
  mutate(Species = factor(Species, levels = species_order))

#cap at 29 and 39
preds_sp  <- preds_sp  %>% filter(Temperature <= 39)

# Plot species-level curves + raw colony points
p_drc_sp <- ggplot() +
  geom_point(
    data = df_cbass %>% mutate(Species = factor(Species, levels = species_order)),
    aes(x = Temperature, y = Pam_value, color = Species),
    alpha = 0.18, size = 1.2
  ) +
  geom_line(
    data = preds_sp,
    aes(x = Temperature, y = PredictedPAM, color = Species),
    linewidth = 1.1
  ) +
  scale_color_manual(values = species_colors, labels = species_labels, name = "Species") +
  scale_x_continuous(breaks = seq(29, 39, by = 2)) +
  labs(
    x = expression("Temperature ("*degree*"C)"),
    y = expression("Maximum quantum yield ("*F[v]/F[m]*")")
  ) +
  theme_classic(base_size = 12) +
  theme(legend.text = element_text(face = "italic"))

print(p_drc_sp)

# -----------------------------------------------------------------------------
# 3. OPTIONAL: FIT PER-COLONY MODELS & JOIN K_3 PHENOTYPES
# -----------------------------------------------------------------------------
models_col <- fit_drms(
  df_cbass,
  grouping_properties = c("SampleID_clean"),
  drm_formula         = "Pam_value ~ Temperature",
  is_curveid          = FALSE,
  LL.4                = FALSE
)

cluster_lookup <- meta_filteredK2 %>%
  dplyr::select(SampleID_clean, Species, Site, K_3) %>%
  mutate(
    K_3 = factor(roman_map[as.character(K_3)], levels = target_levels)
  ) %>%
  distinct()

preds_col <- get_predicted_pam_values(models_col, temp_ranges) %>%
  left_join(cluster_lookup, by = c("GroupingProperty" = "SampleID_clean")) %>%
  filter(!is.na(Species))

#cap at 29 and 39
preds_col <- preds_col %>% filter(Temperature <= 39)
# Example: facet by Species, colored by Phenotype I-III
p_drc_pheno <- ggplot(preds_col, aes(x = Temperature, y = PredictedPAM, group = GroupingProperty, color = K_3)) +
  geom_line(alpha = 0.35, linewidth = 0.5) +
  facet_wrap(~ Species, nrow = 1, labeller = labeller(Species = species_labels)) +
  scale_color_manual(values = phenotype_colors, name = "Phenotype") +
  scale_x_continuous(breaks = seq(29, 39, by = 2)) +
  labs(
    x = expression("Temperature ("*degree*"C)"),
    y = expression("Predicted "*F[v]/F[m])
  ) +
  theme_classic(base_size = 11.5) +
  theme(
    strip.text      = element_text(face = "bold.italic"),
    legend.position = "bottom"
  )

print(p_drc_pheno)
##showcasing out configurations:
library(ggplot2)
library(dplyr)

# 1. Exact configurations from Table S1
config_pts <- bind_rows(
  data.frame(Config = "Initial (n = 1 site; 20 colonies)",      Temp = c(29, 32, 34, 35, 36, 37, 38, 39)),
  data.frame(Config = "Intermediate (n = 2 sites; 38 colonies)", Temp = c(29, 34, 35, 36, 37, 38, 39)),
  data.frame(Config = "Refined (n = 5 sites; 100 colonies)",     Temp = c(29, 35, 36, 37, 37.5, 38, 38.5, 39))
) %>%
  mutate(
    Config = factor(Config, levels = c(
      "Refined (n = 5 sites; 100 colonies)",
      "Intermediate (n = 2 sites; 38 colonies)",
      "Initial (n = 1 site; 20 colonies)"
    ))
  )

# 2. Faint idealized sigmoidal curve centered on the study's ~38.1 °C inflection zone
curve_df <- data.frame(Temp = seq(29, 39, length.out = 200)) %>%
  mutate(FvFm = 0.62 / (1 + exp(1.8 * (Temp - 38.1))))

# 3. Plot: Configuration temperature placement vs. inflection zone
p_config_sketch <- ggplot() +
  # Shaded inflection region (37–39 °C)
  annotate("rect", xmin = 37, xmax = 39, ymin = -Inf, ymax = Inf,
           fill = "#E8EEF2", alpha = 0.8) +
  annotate("text", x = 38, y = 0.67, label = "Inflection zone",
           size = 2.8, fontface = "italic", color = "grey35") +
  # Idealized curve overlay (subtle reference)
  geom_line(data = curve_df, aes(x = Temp, y = FvFm),
            color = "grey50", linetype = "dashed", linewidth = 0.7) +
  # Configuration lines & points along separate horizontal tracks
  geom_line(data = config_pts, aes(x = Temp, y = as.numeric(Config) * 0.14 + 0.05, group = Config),
            color = "grey70", linewidth = 0.5) +
  geom_point(data = config_pts, aes(x = Temp, y = as.numeric(Config) * 0.14 + 0.05, color = Config),
             size = 3.2) +
  scale_color_manual(values = c(
    "Refined (n = 5 sites; 100 colonies)"     = "#1D3557",
    "Intermediate (n = 2 sites; 38 colonies)" = "#5C7A99",
    "Initial (n = 1 site; 20 colonies)"       = "#A3B8C8"
  )) +
  scale_x_continuous(breaks = seq(29, 39, by = 1), limits = c(28.7, 39.3)) +
  scale_y_continuous(
    breaks = c(1, 2, 3) * 0.14 + 0.05,
    labels = levels(config_pts$Config),
    limits = c(0.0, 0.72)
  ) +
  labs(
    x = expression("Temperature treatment ("*degree*"C)"),
    y = NULL
  ) +
  theme_classic(base_size = 11.5) +
  theme(
    legend.position = "none",
    axis.line.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    axis.text.y     = element_text(size = 9.5, color = "black")
  )

print(p_config_sketch)
ggsave("Outputs/FigS_TempConfigs_Schematic.png", p_config_sketch,
       width = 8.2, height = 3.3, dpi = 300, bg = "white")