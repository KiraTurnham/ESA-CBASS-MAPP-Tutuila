library(ggplot2)
library(patchwork)
library(here)

source(here("Scripts/00_visualization_prep.R"))

# 1. Load saved ggplot objects
plot_k3spp    <- readRDS(here("Outputs", "plot_ed50K_spp.rds"))
plot_k3msr    <- readRDS(here("Outputs", "plot_ed50K_3.rds"))
plot_sppslope <- readRDS(here("Outputs", "plot_colorK_spp.rds"))

# 2. Clean up Panel A (hide redundant x-axis labels/title)
plot_k3spp_clean <- plot_k3spp +
  labs(x = NULL) +
  theme(
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank()
  )

# 3. Update Panel B x-axis title
plot_k3msr_clean <- plot_k3msr +
  labs(x = "Light-response phenotype")

# 4. Panel C keeps the shared Species x-axis labels
plot_sppslope_clean <- plot_sppslope +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1)
  )

# 5. Lock A and C onto the exact same column using a 2x2 design matrix
layout_design <- "
  AB
  C#
"

combined_ed50_color <- wrap_plots(
  A = plot_k3spp_clean,
  B = plot_k3msr_clean,
  C = plot_sppslope_clean,
  design = layout_design
) +
  plot_layout(
    widths  = c(1.1, 1),
    heights = c(1, 1.05)
  ) +
  plot_annotation(
    tag_levels = "A",
    tag_suffix = ")"
  ) &
  theme(
    legend.position = "none",
    plot.tag        = element_text(face = "bold", size = 13)
  )

print(combined_ed50_color)

# 6. Export high-resolution figure
ggsave(
  filename = here("Plots", "Fig_ED50_ColorSlope_Combined.png"),
  plot     = combined_ed50_color,
  width    = 10.5,
  height   = 8,
  dpi      = 300,
  units    = "in"
)