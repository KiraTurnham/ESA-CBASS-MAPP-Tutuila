library(ggplot2)
library(here)
library(dplyr)
library(sf)

site_title    <- "Site"
species_title <- "Species"

site_rename_map <- c(
  "1"  = "Site 6",
  "3"  = "Site 1",
  "4"  = "Site 3",
  "5"  = "Site 2",
  "7"  = "Site 8",
  "9"  = "Site 4",
  "10" = "Site 7",
  "11" = "Site 5"
)

# --- Village / Area Lookup (keyed by original ESA-TUT / OCC-TUT code) ---
site_village_lookup <- tibble::tribble(
  ~Site_Code,     ~Village,              ~Ref_Lat,   ~Ref_Lon,
  "ESA-TUT-001",  "Alofau",              -14.28361,  -170.60696,
  "ESA-TUT-002",  "Aʻasu",               -14.28964,  -170.75946,
  "ESA-TUT-003",  "Amanave",             -14.32920,  -170.83196,
  "ESA-TUT-004",  "Vailoatai/Taputimu",  -14.36102,  -170.78142,
  "ESA-TUT-005",  "Leone",               -14.33810,  -170.79341,
  "ESA-TUT-006",  "Leone",               -14.34404,  -170.78910,
  "ESA-TUT-007",  "Vatia",               -14.24378,  -170.66918,
  "ESA-TUT-008",  "Faga'itua/Alofau",    -14.27687,  -170.61161,
  "ESA-TUT-009",  "Futiga/Vaitogi",      -14.36045,  -170.74851,
  "ESA-TUT-010",  "Amouli",              -14.27898,  -170.58630,
  "ESA-TUT-011",  "Fogagogo/Tafuna",              -14.33699,  -170.71101,
  "OCC-TUT-002",  "Vatia/Amalau",        -14.24475,  -170.66008,
  "OCC-TUT-007",  "Anu'u",               -14.28533,  -170.56400,
  "OCC-TUT-017",  "Taputimu/Futiga",     -14.36353,  -170.76311,
  "OCC-TUT-022",  "Fagamalo",            -14.29462,  -170.81200
)

# Named vector for quick lookup by paper Site label (Sites 1–8)
village_by_site <- site_village_lookup %>%
  mutate(
    Site_orig = ifelse(
      grepl("^ESA-TUT-", Site_Code),
      as.character(as.numeric(sub("^ESA-TUT-", "", Site_Code))),
      NA_character_
    ),
    Site = unname(site_rename_map[Site_orig])
  ) %>%
  filter(!is.na(Site)) %>%
  dplyr::select(Site, Site_Code, Village)

prepare_site_metadata <- function(metadata) {
  if (all(c("Latitude", "Longitude", "Village") %in% names(metadata))) {
    return(metadata)
  }
  
  geo_metadata <- read.csv(here("Data", "fixed_sites_sdmtmb_predicted_density_2025.csv")) %>%
    mutate(
      Site_orig = gsub(".*-", "", as.character(Site)),
      Site_orig = as.character(as.numeric(Site_orig))
    ) %>%
    group_by(Site_orig) %>%
    summarise(
      Latitude  = first(Lat),
      Longitude = first(Long),
      .groups   = "drop"
    )
  
  out <- metadata %>%
    mutate(
      Site_orig = as.character(Site),
      Site = ifelse(
        !is.na(site_rename_map[Site_orig]),
        unname(site_rename_map[Site_orig]),
        Site_orig
      )
    )
  
  if (!all(c("Latitude", "Longitude") %in% names(out))) {
    out <- out %>% left_join(geo_metadata, by = "Site_orig")
  }
  
  out %>%
    left_join(village_by_site, by = "Site") %>%
    dplyr::select(-Site_orig)
}

theme_coral_pub <- function(base_size = 12) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      legend.position = "right",
      legend.title    = element_text(face = "bold", size = 11),
      legend.text     = element_text(size = 10, face = "italic"),
      axis.title      = element_text(face = "bold", size = 12, color = "black"),
      axis.text.y     = element_text(size = 11, color = "black"),
      axis.text.x     = element_text(size = 11, color = "black", face = "bold"),
      axis.line       = element_line(linewidth = 0.6, color = "black"),
      axis.ticks      = element_line(linewidth = 0.6, color = "black"),
      plot.margin     = ggplot2::margin(t = 8, r = 8, b = 5, l = 8, unit = "pt") # Namespaced fix
    )
}
# --- Aesthetic Mappings & Palettes ---

custom_shapes <- c(23, 22, 15, 16, 17, 18, 21, 24)
site_shapes   <- c(23, 22, 15, 16, 17, 18, 21, 24)
all_sites     <- paste("Site", 1:8)

species_colors <- c(
  "AABR" =   "#046E8F",#"royalblue3",
  "AGLO" = "#83BA75FF",
  "AHYA" = "#D44D5C",
  "ICRA" = "#462255" #"mediumpurple3" 
)

species_order  <- c("ICRA", "AGLO", "AABR", "AHYA")

species_shapes <- c(
  "ICRA" = 23,
  "AGLO" = 24,
  "AABR" = 22,
  "AHYA" = 25
)

species_labels <- c(
  "AGLO" = "A. globiceps",
  "AABR" = "A. abrotanoides",
  "AHYA" = "A. hyacinthus",
  "ICRA" = "I. crateriformis"
)

# Cluster & Interaction Mappings
K_names <- c("2" = "Group I", "1" = "Group II", "3" = "Group III")
K_names_order <- c("Group I", "Group II", "Group III")

roman_map <- c(
  "Cluster_1" = "Phenotype II", "Cluster_2" = "Phenotype I", "Cluster_3" = "Phenotype III",
  "1" = "Phenotype II", "2" = "Phenotype I", "3" = "Phenotype III"
)

target_levels <- c("Phenotype I", "Phenotype II", "Phenotype III")

# --- Cluster / Phenotype Mappings ---
# Keep raw data as Cluster_1, Cluster_2, Cluster_3 for all stats!
# Use this map ONLY inside ggplot scale_*_manual(..., labels = phenotype_labels)

phenotype_labels <- c(
  "Cluster_2" = "Phenotype I",    # ICRA-dominated (n = 64 ICRA + 5 others)
  "Cluster_1" = "Phenotype II",   # Mixed Acroporid/Poritid primary group
  "Cluster_3" = "Phenotype III"   # AABR/AGLO secondary group (8 AABR, 19 AGLO)
)

phenotype_order <- c("Cluster_2", "Cluster_1", "Cluster_3") # Order I -> II -> III in legends

# Keyed by raw Cluster_1/2/3 so you don't even have to mutate your dataframe before plotting
cluster_colors <- c(
  "Cluster_2" = "violet",   # Phenotype I
  "Cluster_1" = "orange",   # Phenotype II
  "Cluster_3" = "cyan"      # Phenotype III
)

# Also provide display-named colors if a script explicitly renames the column
phenotype_colors <- c(
  "Phenotype I"   = "violet",
  "Phenotype II"  = "orange",
  "Phenotype III" = "cyan"
)

phenotype_colors4 <- c(
  "Phenotype I"   = "violet",
  "Phenotype II"  = "orange",
  "Phenotype III" = "cyan",
  "Phenotype IIII" = "purple"
)

# Metric & Annotation Palettes
metric_colors <- c(
  "Quant (Quantum Yield)"             = "darkslategray3", #"#5D4827",
  #"Sigma (Antenna Size)"              = "#FCF340",
 # "Connect (Connectivity)"            = "#1F77B4",
 # "Connect (Normalized Curves)"       = "blue",
  "Tau1 (Transport Kinetics 1)"       = "lightgoldenrod", #"#E1AD01",
  "Tau2 (Transport Kinetics 2)"       = "cornsilk4",
  #"NPQ (Non-Photochemical Quenching)" = "#8C564B",
  #"qP (Photochemical Quenching)"      = "#E377C2",
  "ABQ (Antenna Bed Quenching)"       = "rosybrown2"# "deeppink3"#"#c19f7f",
  # "qm (Max Quenching)"                = "#FF13F0",
  # "OJIP Kinetics (Derivatives)"       = "#98DF8A",
  # "OJIP Ratios & Area"                = "#FFBB78",
  # "Other Metric"                      = "#7F7F7F"
)


site_colors <- c(
  "Site 1" = "#E41A1C", "Site 2" = "#FF7F00", "Site 3" = "#FFD700", "Site 4" = "#4DAF4A", 
  "Site 5" = "green",   "Site 6" = "#377EB8", "Site 7" = "#4B0082", "Site 8" = "#984EA3"
)


theme_coral_pub <- function(base_size = 12) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      legend.position = "right",
      legend.title    = element_text(face = "bold", size = 11),
      legend.text     = element_text(size = 10, face = "italic"),
      axis.title      = element_text(face = "bold", size = 12, color = "black"),
      axis.text.y     = element_text(size = 11, color = "black"),
      axis.text.x     = element_text(size = 11, color = "black", face = "bold"),
      axis.line       = element_line(linewidth = 0.6, color = "black"),
      axis.ticks      = element_line(linewidth = 0.6, color = "black"),
      plot.margin     = ggplot2::margin(t = 8, r = 8, b = 5, l = 8, unit = "pt") # Namespaced fix
    )
}

ann_colors <- list(
  Family  = metric_colors,
  Species = species_colors,
  K_3     = cluster_colors,
  Site    = site_colors
)

