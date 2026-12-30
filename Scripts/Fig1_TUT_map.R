rm(list = ls())
library(here)
library(sf)
library(ggplot2)
library(dplyr)
library(tidyr)
library(scatterpie)
library(ggspatial)
library(ggrepel)
library(rnaturalearth)
library(patchwork)

# =========================================================================
# 1. Load prep script, data, and Tutuila shapefile
# =========================================================================
source(here("Scripts", "00_visualization_prep.R"))
load(here("Outputs", "photophys_preprocessed_data2.RData"))
meta_filteredK <- prepare_site_metadata(meta_filteredK2)

tutuila_shape <- st_read(here("Data", "Tut_shapefiles", "TUT.shp"), quiet = TRUE) %>%
  st_transform(crs = 4326)

bbox <- st_bbox(tutuila_shape)

# =========================================================================
# 2. Prepare pie chart data + custom label offsets (no overlaps!)
# =========================================================================
pie_data <- meta_filteredK %>%
  mutate(
    Longitude = -abs(as.numeric(Longitude)),
    Latitude  = as.numeric(Latitude)
  ) %>%
  group_by(Site, Village, Longitude, Latitude, Species) %>%
  summarise(N = n(), .groups = "drop") %>%
  pivot_wider(
    names_from  = Species,
    values_from = N,
    values_fill = 0
  ) %>%
  mutate(
    # Plotmath label: bold "Site X" on top, regular village name below
    Site_Label = paste0('atop(bold("', Site, '"), "', Village, '")'),
    # Per-site manual nudges (in degrees) to push labels cleanly offshore
    nudge_x = case_when(
      Site == "Site 1" ~ -0.009,
      Site == "Site 2" ~ -0.011,
      Site == "Site 3" ~  -0.004,
      Site == "Site 4" ~  0.009,
      Site == "Site 5" ~  0.012,
      Site == "Site 6" ~ -0.012,
      Site == "Site 7" ~  0.009,
      Site == "Site 8" ~  0.013,
      TRUE             ~  0.000
    ),
    nudge_y = case_when(
      Site == "Site 1" ~ -0.013,
      Site == "Site 2" ~ -0.012,
      Site == "Site 3" ~ -0.014,
      Site == "Site 4" ~ -0.013,
      Site == "Site 5" ~ -0.011,
      Site == "Site 6" ~ -0.012,
      Site == "Site 7" ~ -0.013,
      Site == "Site 8" ~  0.006,
      TRUE             ~ -0.011
    )
  )

spp_cols <- names(species_colors)

# =========================================================================
# 3. Build circular globe inset centered on Tutuila (orthographic)
# =========================================================================
tutuila_lat <- -14.30
tutuila_lon <- -170.70
ortho_crs   <- paste0("+proj=ortho +lat_0=", tutuila_lat, " +lon_0=", tutuila_lon)

# Disable s2 temporarily so cropping/reprojecting world polygons never errors
old_s2 <- sf_use_s2()
sf_use_s2(FALSE)

world_ortho <- ne_countries(scale = "medium", returnclass = "sf") %>%
  st_transform(crs = ortho_crs)

# Circular ocean disc (Earth radius in meters = 6,371,000)
globe_circle <- st_point(c(0, 0)) %>%
  st_sfc(crs = ortho_crs) %>%
  st_buffer(dist = 6371000)

tutuila_pt <- st_sfc(st_point(c(tutuila_lon, tutuila_lat)), crs = 4326) %>%
  st_transform(crs = ortho_crs)

tutuila_coords <- as.data.frame(st_coordinates(tutuila_pt))

sf_use_s2(old_s2)

p_globe <- ggplot() +
  geom_sf(data = globe_circle, fill = "#EEF3F7", color = "grey45", linewidth = 0.35) +
  geom_sf(data = world_ortho, fill = "grey78", color = "grey60", linewidth = 0.12) +
  geom_point(
    data  = tutuil_coords <- tutuila_coords,
    aes(x = X, y = Y),
    shape = 1,         # star/asterisk (use shape = 23 for diamond or pch = 8 for star)
    color = "#1D3557",
    size  = 2.6,
    stroke = 0.9
  ) +
  annotate(
    "text",
    x = tutuila_coords$X + 1.4e6,
    y = tutuila_coords$Y + 0.9e6,
    label = "Tutuila",
    size = 2.6,
    fontface = "bold",
    color = "#1D3557"
  ) +
  annotate(
    "segment",
    x = tutuila_coords$X + 0.25e6, xend = tutuila_coords$X + 0.75e6,
    y = tutuila_coords$Y + 0.20e6, yend = tutuila_coords$Y + 0.65e6,
    color = "#1D3557", linewidth = 0.35
  ) +
  coord_sf(crs = ortho_crs, expand = FALSE) +
  theme_void() +
  theme(plot.background = element_rect(fill = "transparent", color = NA))
p_globe
# =========================================================================
# 4. Main Tutuila map (Fig. 1a)
# =========================================================================
# =========================================================================
# 4. Main Tutuila map (Fig. 1a)
# =========================================================================
p_map <- ggplot() +
  geom_sf(data = tutuila_shape, fill = "grey90", color = "grey40", linewidth = 0.3) +
  geom_scatterpie(
    data      = pie_data,
    aes(x = Longitude, y = Latitude, group = Site),
    cols      = spp_cols,
    r         = 0.001,     # Adjust between 0.001 and 0.003 if needed
    color     = "black",
    linewidth = 0.2
  ) +
  
  # 1. Site name (bigger & bold)
  geom_text(
    data     = pie_data,
    aes(x = Longitude + nudge_x, y = Latitude + nudge_y + 0.0022, label = Site),
    size     = 3.3,
    fontface = "bold",
    color    = "black"
  ) +
  # 2. Village name (same smaller size, regular)
  geom_text(
    data     = pie_data,
    aes(x = Longitude + nudge_x, y = Latitude + nudge_y - 0.003, label = Village),
    size     = 3,
    color    = "black"
  ) +
  # lines to connect to site
  # geom_segment(
  #   data = pie_data,
  #   aes(
  #     x    = Longitude,
  #     y    = Latitude,
  #     xend = Longitude + nudge_x * 0.65,
  #     yend = Latitude  + nudge_y * 0.65
  #   ),
  #   color     = "grey40",
  #   linewidth = 0.25
  # ) +
  
  # Scale bar (bottom left) & north arrow (top right)
  annotation_scale(
    location   = "bl",
    width_hint = 0.18,
    text_cex   = 0.75,
    bar_cols   = c("black", "white"),
    line_width = 0.5,
    pad_x      = unit(0.4, "cm"),
    pad_y      = unit(0.35, "cm")
  ) +
  annotation_north_arrow(
    location    = "tr",
    which_north = "true",
    height      = unit(0.85, "cm"),
    width       = unit(0.60, "cm"),
    pad_x       = unit(0.4, "cm"),
    pad_y       = unit(0.35, "cm"),
    style       = north_arrow_orienteering(
      text_size  = 8,
      line_width = 0.5
    )
  ) +
  
  # Color palette & italicized species names in legend
  scale_fill_manual(
    values = species_colors,
    labels = species_labels,
    name   = species_title
  ) +
  
  # Lock coordinate limits to Tutuila bounding box
  coord_sf(
    xlim   = c(bbox["xmin"] - 0.018, bbox["xmax"] + 0.018),
    ylim   = c(bbox["ymin"] - 0.024, bbox["ymax"] + 0.018),
    expand = FALSE
  ) +
  
  theme_coral_pub() +
  theme(
    plot.tag = element_text(face = "bold", size = 14),
    #panel.border = element_blank(),
    axis.line    = element_line(color = "black", linewidth = 0.4),
    legend.position        = "inside",
    legend.position.inside = c(0.84, 0.22),
    legend.justification   = c(0.5, 0.5),
    legend.background      = element_rect(fill = "white", color = "black", linewidth = 0.3),
    legend.key             = element_blank(),
    legend.margin          = ggplot2::margin(t = 5, r = 8, b = 5, l = 8, unit = "pt")
  ) +
  labs(
    x = "Longitude",
    y = "Latitude",
  tag = "a"
  );p_map

# =========================================================================
# 5. Composite globe inset into upper-left corner & export
# =========================================================================
fig1a <- p_map +
  inset_element(
    p_globe,
    left   = 0.01,
    bottom = 0.58,
    right  = 0.29,
    top    = 0.99,
    align_to = "panel"
  )

print(fig1a)

ggsave(
  filename = here("Outputs", "Fig1a_Tutuila_Map.png"),
  plot     = fig1a,
  width    = 8.5,
  height   = 4.8,
  dpi      = 300,
  bg       = "white"
)
