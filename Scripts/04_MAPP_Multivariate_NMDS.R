rm(list = ls())
library(tidyverse)
library(vegan)
library(here)
library(ggplot2)
library(ggnewscale)
library(pheatmap)
library(viridis)
library(caret)
library(pvclust)
library(patchwork)
library(factoextra)
library(dplyr)
library(pairwiseAdonis)

source(here("Scripts/00_visualization_prep.R"))
load(here("Outputs/iqr_winsor/", "photophys_preprocessed_data2.RData"))
#load(here("Outputs/iqr_removal/", "photophys_preprocessed_data2.RData"))
metric_lookup<-read.csv(here("Data","MAPP_Metric_Lookup_Table_Compact.csv"))

##############################################################################
#### MULTIVARIATE ANALYSIS####################################################
##############################################################################
# =========================================================================
# PERMANOVA & Dispersion Tests
# =========================================================================
# Homogeneity test of Multivariate Dispersion (BETADISPER)
dist_filtered <- vegdist(permanova_matrix_filtered2, method = "euclidean")
bd_filtered   <- betadisper(dist_filtered, meta_filteredK2$Species)
bd_filtered_site  <- betadisper(dist_filtered, meta_filteredK2$Site)
anova_bd      <- anova(bd_filtered)
anova_bd_site <- anova(bd_filtered_site)

cat("\n--- FILTERED species DISPERSION TEST p-value:", anova_bd[1, "Pr(>F)"], "---\n")
#pass
cat("\n--- FILTERED site DISPERSION TEST p-value:", anova_bd_site[1, "Pr(>F)"], "---\n")
#pass for IQR filtered df
#passes for winsor IQR filtered df
#does not pass for no IQR filtering

# # spp PERMANOVA
# permanova_filtered <- adonis2(
#   permanova_matrix_filtered ~ Species, 
#   data         = meta_filtered, 
#   method       = "euclidean", 
#   permutations = 999
# )
# cat("\n--- FILTERED PERMANOVA RESULTS ---\n")
# print(permanova_filtered)

meta_filtered2 <- meta_filtered2 %>%
  mutate(
    Site    = factor(as.character(Site), levels = c("1", "3", "4", "5", "7", "9", "10", "11")),
    Species = factor(as.character(Species), levels = c("ICRA", "AGLO", "AABR", "AHYA"))
  )
stopifnot(identical(rownames(permanova_matrix_filtered2), meta_filteredK2$SampleID_clean))

# type 1 species and site global PERMANOVA
permanova_spp_filtered2 <- adonis2(
  permanova_matrix_filtered2 ~ Site + Species,
  data         = meta_filtered2,
  method       = "euclidean",
  by = "terms", #site then spp
  permutations = 999
)
cat("\n--- FILTERED PERMANOVA RESULTS w spp  ---\n")
print(permanova_spp_filtered2)

#BH notes:  vegan can't do random effects AND the order of the factors matter when running by = "terms". So this model design asks:
#how much multivariate variation in the photophys data is explained first by Site?, and then
#how much additional variation is explained by Species, after Site has already be accounted for?
#in other words: "Does a species effect persist after accounting for site-to-site variation?"

# Run pairwise PERMANOVA between all species pairs
spp_pairwise <- pairwise.adonis2(
  permanova_matrix_filtered2 ~ Species, 
  data = meta_filtered2, 
  method = "euclidean",
  p.adjust.m = "bonferroni" # Adjusts p-values for multiple comparisons
)

# View the results
print(spp_pairwise)

# Run pairwise PERMANOVA between all site pairs
site_pairwise <- pairwise.adonis2(
  permanova_matrix_filtered2 ~ Site, 
  data = meta_filtered2, 
  method = "euclidean",
  p.adjust.m = "bonferroni" # Adjusts p-values for multiple comparisons
)

# View the results
print(site_pairwise)
# =========================================================================
# 3. nMDS & Trait Vector Fitting
# =========================================================================
set.seed(123)
nmds_filtered <- metaMDS(
  permanova_matrix_filtered2, 
  distance      = "euclidean", 
  k             = 2, 
  trymax        = 200, 
  maxit         = 500, 
  autotransform = FALSE,
  trace         = 0
)

cat("\nFiltered nMDS Stress Value:", nmds_filtered$stress, "\n")

set.seed(123)
ef_filtered2 <- envfit(
  nmds_filtered,
  permanova_matrix_filtered2,
  permutations = 999
)
saveRDS(ef_filtered2, here("Outputs/iqr_winsor/", "ef_filtered2.rds"))

#loadRDS(here("Outputs/iqr_winsor/ef_filtered2.rds"))
nmds_scores2 <- as.data.frame(scores(nmds_filtered, display = "sites")) %>%
  mutate(SampleID_clean = rownames(permanova_matrix_filtered2)) %>%
  left_join(meta_filteredK2, by = "SampleID_clean")

# Join lookup table directly to vector_scores2
vector_scores2 <- as.data.frame(scores(ef_filtered2, display = "vectors")) %>%
  rownames_to_column("Metric") %>%
  mutate(
    r2    = ef_filtered2$vectors$r,
    p_val = ef_filtered2$vectors$pvals
  ) %>%
  left_join(metric_lookup, by = c("Metric" = "Metric.Name"))

#Filter all metric drivers
top_vectors <- vector_scores2 %>%
  filter(p_val < 0.05) %>%
  arrange(desc(r2)) 

write.csv(top_vectors, file = here("Outputs/iqr_winsor/", "Table_all_sig_vectors.csv"),
          row.names = FALSE
)

#Filter top metric drivers
top_vectors2 <- vector_scores2 %>%
  filter(p_val < 0.002) %>%
  arrange(desc(r2)) %>%
  head(5)

#Calculate arrow scaling
max_site_coord   <- max(abs(c(nmds_scores2$NMDS1, nmds_scores2$NMDS2)))
max_vector_coord <- max(sqrt(top_vectors2$NMDS1^2 + top_vectors2$NMDS2^2))
arrow_mult       <- (max_site_coord * 0.8) / max_vector_coord

#Build clean labels & categories directly from lookup columns
# Match each Root.Metric to the exact key name defined in metric_colors
top_vectors_clean2 <- top_vectors2 %>%
  mutate(
    Trait_Family = Root.Metric,
    Phase = case_when(
      !is.na(Comparison.Point.B) & Comparison.Point.B != "" ~ paste0(Phase...Comparison.Point.A, " vs ", Comparison.Point.B),
      !is.na(Phase...Comparison.Point.A) & Phase...Comparison.Point.A != "" ~ Phase...Comparison.Point.A,
      TRUE ~ str_extract(Metric, "^[A-Za-z0-9]+")
    ),
    Metric_Category = sapply(Root.Metric, function(rm) {
      hit <- names(metric_colors)[startsWith(names(metric_colors), paste0(rm, " ")) | names(metric_colors) == rm]
      if (length(hit) > 0) hit[1] else "Other Metric"
    }),
    Clean_Label  = paste0(Trait_Family, " (", Phase, ")"),
    NMDS1_scaled = NMDS1 * arrow_mult,
    NMDS2_scaled = NMDS2 * arrow_mult
  )
# Merge top_vectors with the lookup table
top_vectors_merged2 <- top_vectors2 %>%
  left_join(metric_lookup, by = c("Metric" = "Metric.Name"))

print(top_vectors_merged2)
write.csv(
  top_vectors_merged2,
  file = here("Outputs/iqr_winsor/", "Table_Top_Vectors2.csv"),
  row.names = FALSE
)
saveRDS(top_vectors_merged2, file = here("Outputs/iqr_winsor/", "top_vectors2.rds"))

############################################
#plot w no ellipses
# p <- ggplot() +
#   geom_point(
#     data = nmds_scores, 
#     aes(x = NMDS1, y = NMDS2, color = Species, shape = factor(Site)), 
#     size = 2.8, alpha = 0.75
#   ) + 
#   scale_shape_manual(values = custom_shapes, name = "Site") +
#   scale_color_manual(values = species_colors, name = "Species") +
#   scale_fill_manual(values = species_colors, name = "Species") +
#   new_scale_color() +
#   geom_segment(
#     data = top_vectors_clean, 
#     aes(x = 0, y = 0, xend = NMDS1_scaled, yend = NMDS2_scaled, color = Metric_Category),
#     arrow = arrow(length = unit(0.20, "cm")), linewidth = 0.85
#   ) +
#   geom_text(
#     data = top_vectors_clean,
#     aes(x = NMDS1_scaled * 1.10, y = NMDS2_scaled * 1.10, label = Metric),
#     size = 3
#   ) +
#   scale_color_manual(values = metric_colors, name = "Trait Family") +
#   coord_cartesian(clip = "off") +
#   theme_bw() +
#   theme(plot.margin = unit(c(15, 25, 15, 25), "pt"))+
#   labs( x = "nMDS Dimension 1", y = "nMDS Dimension 2")
# p

centroid_colors <- species_colors
centroid_colors["AGLO"] <-  "#5C8252FF"

# =========================================================================
# plot spp ellipses
# =========================================================================
#calc centroids
spp_centroids <- nmds_scores2 %>%
  filter(!is.na(Species)) %>%
  group_by(Species) %>%
  summarize(
    NMDS1 = mean(NMDS1, na.rm = TRUE),
    NMDS2 = mean(NMDS2, na.rm = TRUE),
    .groups = "drop"
  )
spp <- ggplot() +
  geom_point(
    data = nmds_scores2, 
    aes(x = NMDS1, y = NMDS2, color= Species, fill = Species, shape = Species), 
    size = 3, alpha = 0.7
  ) + 
  stat_ellipse(
    data = nmds_scores2, 
    aes(x = NMDS1, y = NMDS2, color = Species, fill = Species), 
    geom = "polygon", alpha = 0.3, level = 0.70
  ) +
  #centroid :
  geom_point(
    data = spp_centroids,
    aes(x = NMDS1, y = NMDS2, color = Species, fill = Species),
    shape = 4,        
    #color = "black",  
    size = 5,        
    stroke = 4,    
    show.legend = FALSE
  ) +
 # scale_fill_manual(values = centroid_colors, limits = species_order) +
  #scale_shape_manual(values = custom_shapes, name = "Site") +
  scale_color_manual(
    name   = "Species",
    values = species_colors, 
    limits = species_order, 
    labels = species_labels
  ) +
  scale_fill_manual(
    name   = "Species",
    values = species_colors, 
    limits = species_order, 
    labels = species_labels
  ) +
  scale_shape_manual(
    name   = "Species",
    values = species_shapes, 
    limits = species_order, 
    labels = species_labels
  ) +
  theme_classic()+
  theme(
    legend.position = "right",
    legend.title    = element_text(face = "bold", size = 11),
    legend.text     = element_text(size = 11, face = "italic"))+
  new_scale_color() +
  
  # geom_segment(
  #   data = top_vectors_clean, 
  #   aes(x = 0, y = 0, xend = NMDS1_scaled, yend = NMDS2_scaled, color = Metric_Category),
  #   arrow = arrow(length = unit(0.20, "cm")), linewidth = 0.85
  # ) +
  # geom_text(
  #   data = top_vectors_clean,
  #   aes(x = NMDS1_scaled * 1.10, y = NMDS2_scaled * 1.10, label = Metric),
  #   size = 3
  # ) +
  #scale_color_manual(values = metric_colors, name = "Trait Family") +
  coord_cartesian(clip = "off") +
  theme(plot.margin = unit(c(15, 25, 15, 25), "pt"))+
  labs( x = "nMDS Dimension 1", y = "nMDS Dimension 2")

spp
# =========================================================================
# plot by K-3 ellipses
# =========================================================================
#prep labels
nmds_scores2 <- nmds_scores2 %>%
  mutate(
    Cluster_Label = roman_map[as.character(K_3)],
    Cluster_Label = factor(Cluster_Label, levels = target_levels),
    Site          = factor(as.character(Site), levels = c("1", "3", "4", "5", "7", "9", "10", "11"))
  )
#calc centroids
k3_centroids <- nmds_scores2 %>%
  filter(!is.na(Cluster_Label)) %>%
  group_by(Cluster_Label) %>%
  summarize(
    NMDS1 = mean(NMDS1, na.rm = TRUE),
    NMDS2 = mean(NMDS2, na.rm = TRUE),
    .groups = "drop"
  )

# prep labels
nmds_scores2 <- nmds_scores2 %>%
  mutate(
    Cluster_Label = roman_map[as.character(K_3)],
    Cluster_Label = factor(Cluster_Label, levels = target_levels),
    Site          = factor(as.character(Site), levels = c("1", "3", "4", "5", "7", "9", "10", "11"))
  )

# calc centroids
k3_centroids <- nmds_scores2 %>%
  filter(!is.na(Cluster_Label)) %>%
  group_by(Cluster_Label) %>%
  summarize(
    NMDS1 = mean(NMDS1, na.rm = TRUE),
    NMDS2 = mean(NMDS2, na.rm = TRUE),
    .groups = "drop"
  )

kplot <- ggplot() +
  # Points: Color/Fill by Phenotype (Cluster_Label), Shape by Species
  geom_point(
    data = nmds_scores2, 
    aes(x = NMDS1, y = NMDS2, color = Cluster_Label, fill = Cluster_Label, shape = Species), 
    size = 3, 
    alpha = 0.5
  ) + 
  # Confidence Ellipses
  stat_ellipse(
    data = nmds_scores2 %>% filter(!is.na(Cluster_Label)),
    aes(x = NMDS1, y = NMDS2, color = Cluster_Label, fill = Cluster_Label),
    geom = "polygon", 
    alpha = 0.1, 
    level = 0.7
  ) +
  # Centroid Markers
  geom_point(
    data = k3_centroids,
    aes(x = NMDS1, y = NMDS2, color = Cluster_Label),
    shape = 4,        
    size = 5,          
    stroke = 4, 
    show.legend = FALSE
  ) +
  # Use phenotype_colors (which matches target_levels: "Phenotype I", "II", "III")
  scale_color_manual(values = phenotype_colors, limits = target_levels, name = "Photophysiological Phenotype") +
  scale_fill_manual(values = phenotype_colors, limits = target_levels, name = "Photophysiological Phenotype") +
  scale_shape_manual(
    name   = "Species",
    values = species_shapes, 
    limits = species_order, 
    labels = species_labels
  ) +
  # Scale layer for envfit vectors
  # new_scale_color() +
  # geom_segment(
  #   data = top_vectors_clean2, 
  #   aes(x = 0, y = 0, xend = NMDS1_scaled, yend = NMDS2_scaled, color = Metric_Category),
  #   arrow = arrow(length = unit(0.20, "cm")), 
  #   linewidth = 1
  # ) +
  # scale_color_manual(values = metric_colors, name = "Trait Family", drop = FALSE) +
   coord_cartesian(clip = "off") +
  theme_classic() +
  theme(
    legend.position = "right",
    legend.title    = element_text(face = "bold", size = 11),
    legend.text     = element_text(size = 11)
  ) +
  labs(
    x = "nMDS Dimension 1", 
    y = "nMDS Dimension 2"
  );kplot

#plot just vectors
vplot <- ggplot() +
  geom_segment(
    data = top_vectors_clean2, 
    aes(x = 0, y = 0, xend = NMDS1_scaled, yend = NMDS2_scaled, color = Metric_Category),
    arrow = arrow(length = unit(0.20, "cm")), 
    linewidth = 1
  ) +
  scale_color_manual(values = metric_colors, name = "Trait Family", drop = FALSE) +
  coord_cartesian(clip = "off") +
  theme_classic() +
  theme(
    legend.position = "right",
    legend.title    = element_text(face = "bold", size = 11),
    legend.text     = element_text(size = 11)
  ) +
  labs(
    x = "nMDS Dimension 1", 
    y = "nMDS Dimension 2"
  );vplot
(spp / kplot / vplot)

#  plot by K-3 ellipses
# =========================================================================
#prep labels
nmds_scores2 <- nmds_scores2 %>%
  mutate(
    Cluster_Label = roman_map[as.character(K_3)],
    Cluster_Label = factor(Cluster_Label, levels = target_levels),
    Site          = factor(as.character(Site), levels = c("1", "3", "4", "5", "7", "9", "10", "11"))
  )
#calc centroids
k3_centroids <- nmds_scores2 %>%
  filter(!is.na(Cluster_Label)) %>%
  group_by(Cluster_Label) %>%
  summarize(
    NMDS1 = mean(NMDS1, na.rm = TRUE),
    NMDS2 = mean(NMDS2, na.rm = TRUE),
    .groups = "drop"
  )
# Reusable function to plot NMDS ordination for any K (e.g., k_val = 2, 3, 4, 5...)
plot_nmds_k <- function(k_val, show_labels = FALSE) {
  k_col <- paste0("K_", k_val)
  stopifnot(k_col %in% names(nmds_scores2))
  
  # 1. Dynamically build Roman numeral levels ("Phenotype I", "Phenotype II", ...)
  # Matches whatever prefix roman_map uses (e.g., "Phenotype I" or "Cluster I")
  prefix <- sub(" I$", "", roman_map["Cluster_1"])
  levels_k <- paste(prefix, as.roman(seq_len(k_val)))
  
  # 2. Map cluster labels dynamically
  df_k <- nmds_scores2 %>%
    mutate(
      Cluster_Label = factor(
        paste(prefix, as.roman(as.integer(gsub("Cluster_", "", as.character(.data[[k_col]]))))),
        levels = levels_k
      ),
      Site = factor(as.character(Site), levels = c("1", "3", "4", "5", "7", "9", "10", "11"))
    )
  
  # 3. Calculate centroids for this K
  centroids_k <- df_k %>%
    filter(!is.na(Cluster_Label)) %>%
    group_by(Cluster_Label) %>%
    summarize(
      NMDS1 = mean(NMDS1, na.rm = TRUE),
      NMDS2 = mean(NMDS2, na.rm = TRUE),
      .groups = "drop"
    )
  
  # 4. Build color palette (reuses phenotype_colors for 1:3, extends cleanly for K >= 4)
  base_cols <- unname(phenotype_colors)
  if (k_val <= length(base_cols)) {
    pal_k <- setNames(base_cols[seq_len(k_val)], levels_k)
  } else {
    extra_cols <- scales::hue_pal()(k_val - length(base_cols))
    pal_k <- setNames(c(base_cols, extra_cols), levels_k)
  }
  
  # 5. Build ggplot
  p <- ggplot() +
    geom_point(
      data = df_k,
      aes(x = NMDS1, y = NMDS2, color = Cluster_Label, fill = Cluster_Label, shape = Species),
      size = 3,
      alpha = 0.5
    ) +
    stat_ellipse(
      data = df_k %>% filter(!is.na(Cluster_Label)),
      aes(x = NMDS1, y = NMDS2, color = Cluster_Label, fill = Cluster_Label),
      geom = "polygon",
      alpha = 0.1,
      level = 0.7
    ) +
    geom_point(
      data = centroids_k,
      aes(x = NMDS1, y = NMDS2, color = Cluster_Label),
      shape = 4,
      size = 5,
      stroke = 4,
      show.legend = FALSE
    ) +
    scale_color_manual(values = pal_k, limits = levels_k, name = paste0("Phenotype (K = ", k_val, ")")) +
    scale_fill_manual(values = pal_k, limits = levels_k, name = paste0("Phenotype (K = ", k_val, ")")) +
    scale_shape_manual(
      name   = "Species",
      values = species_shapes,
      limits = species_order,
      labels = species_labels
    ) +
    new_scale_color() +
    geom_segment(
      data = top_vectors_clean2,
      aes(x = 0, y = 0, xend = NMDS1_scaled, yend = NMDS2_scaled, color = Metric_Category),
      arrow = arrow(length = unit(0.20, "cm")),
      linewidth = 1
    ) +
    scale_color_manual(values = metric_colors, name = "Trait Family", drop = FALSE) +
    coord_cartesian(clip = "off") +
    theme_classic() +
    theme(
      legend.position = "right",
      legend.title    = element_text(face = "bold", size = 11),
      legend.text     = element_text(size = 11)
    ) +
    labs(
      title = paste0("K = ", k_val),
      x     = "nMDS Dimension 1",
      y     = "nMDS Dimension 2"
    )
  
  if (show_labels) {
    p <- p + ggrepel::geom_text_repel(
      data = top_vectors_clean2,
      aes(x = NMDS1_scaled * 1.05, y = NMDS2_scaled * 1.05, label = Clean_Label),
      size = 3.5,
      fontface = "bold",
      box.padding = 0.5,
      point.padding = 0.3,
      segment.color = "grey50",
      segment.size = 0.3,
      max.overlaps = Inf
    )
  }
  
  return(p)
}

# Plot individual Ks or compare side-by-side with patchwork:
kplot2 <- plot_nmds_k(2)
kplot3 <- plot_nmds_k(3)
kplot4 <- plot_nmds_k(4)
kplot5 <- plot_nmds_k(5)

(kplot2 + kplot3) / (kplot4 + kplot5)
##########
combined_plot <- ((spp / kplot / vplot)) +
  plot_layout(ncol = 1, guides = "collect") +
  plot_annotation(tag_levels = list(c("b", "c", "d"))) &
  theme(legend.position = "none")
 
 print(combined_plot)
 #pdf(here("Plots", "NMDS_combined.png"), width = 5, height = 13.33)
ggsave(filename = here("Plots", paste0("combined_plot",".png")), width = 4.5, height = 11)
 grid.newpage()
 grid.draw(combined_plot)
 dev.off()
# 
# ggsave(
#   filename = here("Plots", paste0("Fig4_nMDS_filtered_top10",".png")),
#   plot     = combined_plot,
#   width    = 16.0,
#   height   = 9.0,
#   dpi      = 300,
#   units    = "in"
# )
# 
# #all 3
# # combined_plot3 <- p + spp + kplot + 
# #   plot_layout(
# #     ncol   = 3, 
# #     guides = "collect" # Keeps specific legends per panel; use "collect" to combine shared legends
# #   ) + 
# #   plot_annotation(
# #     title    = "Multivariate Photophysiological Separation across Coral Species and Clusters",
# #     tag_levels = "A" # Automatically labels panels A, B, C
# #   )
# # 
# # print(combined_plot3)
# # 
# # ggsave(
# #   filename = here("Plots", paste0("nMDS_3combined",".png")),
# #   plot     = combined_plot3,
# #   width    = 16.0,
# #   height   = 9.0,
# #   dpi      = 300,
# #   units    = "in"
# # )
# 
# # # 1. Clear stuck graphics devices
# while(!is.null(dev.list())) dev.off()
# 
# # 2. Re-open a clean graphics device
# dev.new()
# 
# # 3. Print your plot object directly
# print(p)

cat("p <= 0.05:", sum(ef_filtered2$vectors$pvals <= 0.05), "\n")
cat("p <= 0.001:", sum(ef_filtered2$vectors$pvals <= 0.001), "\n")
