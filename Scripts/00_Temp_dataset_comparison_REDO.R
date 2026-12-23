#Code for exploring how ED values vary depending on which temp data is included.

#load packages
library(tidyverse)
library(readxl)
library(rstudioapi)
library(RColorBrewer)
library(CBASSED50) #Voolstra R package
library(lmerTest)
library(emmeans)
library(here)
library(knitr)

rm(list = ls())
#####Load raw CBASS run data-----------------------------
S1 <- read.csv(here("Data", "RAW_ESA-001_20260214_PAM.csv"))
S3 <- read.csv(here("Data", "RAW_ESA-003_20260219_PAM.csv"))
S4 <- read.csv(here("Data", "RAW_ESA-004_20260220_PAM.csv"))
S5 <- read.csv(here("Data", "RAW_ESA-005_20260223_PAM.csv"))
S7 <- read.csv(here("Data", "RAW_ESA-007_20260213_PAM.csv"))
S9 <- read.csv(here("Data", "RAW_ESA-009_20260216_PAM.csv"))
S10 <- read.csv(here("Data", "RAW_ESA-010_20260217_PAM.csv"))
S11 <- read.csv(here("Data", "RAW_ESA-011_20260210_PAM.csv"))


dat <- bind_rows(S1,S3, S4, S5, S7, S9, S10, S11)
dat <- dat %>% mutate(across(where(is.character), as.factor))
dat$Site <- as.character(dat$Site)
dat$Genotype <- as.character(dat$Genotype )
colnames(dat)



#define ramp temp datasets------------------------
temp_sets <- list(
  Classic = c(29,36,38,39),
  Refined = c(29,35,36,37,37.5,38,38.5,39),
  Max_common = c(29,35,36,37,38,39),
  All = sort(unique(dat$Temperature))
)
tmin <- min(temp_sets$Classic, na.rm = TRUE)
tmax <- max(temp_sets$Classic, na.rm = TRUE)

#create function to process a ramp dataset
process_cbass_dataset <- function(dat, temps, dataset_name){
  
  # subset ramp temps and ensure full ramp exists for each site
  cbass_subset <- dat %>%
    filter(Temperature %in% temps)
  
  # Only enforce full ramp for specific ramp designs
  if(dataset_name != "All"){
    cbass_subset <- cbass_subset %>%
      group_by(Site) %>%
      filter(all(temps %in% unique(Temperature))) %>%
      ungroup()
  }
  
  cbass_subset <- cbass_subset %>%
    select(-PAM1, -PAM2, -comments)
  
  cbass_subset %>%
    group_by(Site) %>%
    summarise(n_temps = n_distinct(Temperature))
  
  # preprocess CBASS dataset
  cbass_subset <- preprocess_dataset(cbass_subset)
  validate_cbass_dataset(cbass_subset)
  
  # fit DRM models
  grouping_properties <- c("Site","Species")
  drm_formula <- "Pam_value ~ Temperature"
  
  models <- fit_drms(cbass_subset,
                     grouping_properties,
                     drm_formula,
                     is_curveid = TRUE)
  
  # extract ED values
  eds <- get_all_eds_by_grouping_property(models)
  
  # separate grouping property safely
  eds <- eds %>%
    separate(GroupingProperty,
             into = c("Site","Species","Genotype"),
             sep="_",
             fill="right") %>%
    mutate(Genotype = ifelse(is.na(Genotype),"1",Genotype))
  
  # keep relevant columns
  eds_df <- eds %>%
    select(ED5,ED50,ED95,Site,Species,Genotype) %>%
    mutate(Dataset = dataset_name)
  
  return(eds_df)
}

#run fuction across all ramp designs
eds_all <- bind_rows(lapply(names(temp_sets), function(name){
    process_cbass_dataset(dat,
                          temps = temp_sets[[name]],
                          dataset_name = name)
     })
)

#save combined dataset
#write.csv(eds_all, here ("Data", "EDsdf_all_ramps.csv"), row.names = FALSE)


#Comparison A: delta ED50= ED50ALL-ED50common_six---------------------

# Identify each colony
eds_all <- eds_all %>% mutate(ColonyID = interaction(Site, Species, Genotype, drop = TRUE) )

# Match all-available and common-six estimates for each colony
eds_paired <- eds_all %>%
  filter(Dataset %in% c("All", "Max_common")) %>%
  select(ColonyID, Site, Species, Genotype, Dataset, ED50) %>%
  pivot_wider(
    names_from = Dataset,
    values_from = ED50
  ) %>%
  filter(!is.na(All), !is.na(Max_common)) %>%
  mutate(
    Delta_ED50 = All - Max_common
  )


# Summary of paired ED50 differencese & proportion of colonies with small ED50 difference
ed_paired <- eds_paired %>%
  group_by(Species) %>%
  summarise(
    n = n(),
    mean_delta = mean(Delta_ED50),
    sd_delta = sd(Delta_ED50),
    median_delta = median(Delta_ED50),
    within_0.1 = sum(abs(Delta_ED50) <= 0.1),
    pct_within_0.1 = mean(abs(Delta_ED50) <= 0.1) * 100,
    within_0.2 = sum(abs(Delta_ED50) <= 0.2),
    pct_within_0.2 = mean(abs(Delta_ED50) <= 0.2) * 100,
  )

#outputs for supplemental (table and figure)
eds_paired_summary <- eds_paired %>%
  group_by(Species) %>%
  summarise(
    n = n(),
    mean_diff = mean(Delta_ED50, na.rm = TRUE),
    sd_diff = sd(Delta_ED50, na.rm = TRUE),
    median_diff = median(Delta_ED50, na.rm = TRUE),
    pct_within_0.1 = mean(abs(Delta_ED50) <= 0.1, na.rm = TRUE) * 100,
    pct_within_0.2 = mean(abs(Delta_ED50) <= 0.2, na.rm = TRUE) * 100,
    .groups = "drop"
  ) %>%
  mutate(
    across(c(mean_diff, sd_diff, median_diff),
           ~ round(.x, 2)),
    pct_within_0.1 = round(pct_within_0.1, 1),
    pct_within_0.2 = round(pct_within_0.2, 1)
  )

write.csv(eds_paired_summary, here ("Outputs", "ED50_paired_table_supplement.csv"), row.names = FALSE)


g1 <- ggplot(eds_paired, aes(x = Max_common, y = All)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "grey50") +
  geom_point(alpha = 0.7, size = 2) +
  facet_wrap(~ Species) +
  coord_equal() +
  labs(
    x = "ED50 (common six temperatures, °C)",
    y = "ED50 (all available temperatures, °C)"
  ) +
  theme_classic()

ggsave(filename =  here ("Plots", "ED50_paired_supplement.jpg"), g1, width = 8, height = 6, units = "in", dpi = 300)




#Comparison B: comparing ED50 estimate from same sites calculated under max_common vs refined model------------------------------

refined_sites <- c("3", "4", "5", "9", "10")

dat_shared <- eds_all%>%filter(Site %in% refined_sites, Dataset %in% c("Max_common","Refined"))%>%
  mutate_if(is.character, as.factor)
dat_shared_ESAonly <- dat_shared%>%filter(Species %in% c("AGLO","ICRA"))


# Fit paired mixed-effects model: all 4 species
mod_paired_all <- lmer(ED50 ~ Dataset * Species + Site + (1 | ColonyID), data = dat_shared)
anova(mod_paired_all, type = 3, ddf = "Satterthwaite")

# Fit paired mixed-effects model: only ESA species
mod_paired_esa <- lmer(ED50 ~ Dataset * Species + Site + (1 | ColonyID), data = dat_shared_ESAonly)
anova(mod_paired_esa) #dataset still not significant
emm_esa <- emmeans(mod_paired_esa, ~ Dataset | Species)
diff_esa <- contrast(emm_esa, method = list("Refined - Max_common" = c(-1, 1)),adjust = "none")
summary(diff_esa)
confint(diff_esa)

eds_paired_B <- eds_all %>%
  filter( Site %in% refined_sites, Dataset %in% c("All", "Max_common") ) %>%
  select(Site, Species, Genotype, Dataset, ED50) %>%
  pivot_wider(
    names_from = Dataset,
    values_from = ED50 ) %>%
  filter(!is.na(All), !is.na(Max_common)) %>%
  mutate(Delta_ED50 = All - Max_common)

eds_paired_B_summary <- eds_paired_B %>%
  group_by(Species) %>%
  summarise(
    n = n(),
    mean_diff = mean(Delta_ED50),
    sd_diff = sd(Delta_ED50),
    median_diff = median(Delta_ED50),
    pct_within_0.1 = mean(abs(Delta_ED50) <= 0.1) * 100,
    pct_within_0.2 = mean(abs(Delta_ED50) <= 0.2) * 100,
    .groups = "drop"
  ) %>%
  mutate(
    across(c(mean_diff, sd_diff, median_diff),
           ~ round(.x, 2)),
    pct_within_0.1 = round(pct_within_0.1, 1),
    pct_within_0.2 = round(pct_within_0.2, 1)
  )

write.csv(eds_paired_B_summary, here ("Outputs", "ED50_paired_B_table_supplement.csv"), row.names = FALSE)


gB <- ggplot(eds_paired_B, aes(x = Max_common, y = All)) +
  geom_abline(
    slope = 1, intercept = 0,
    linetype = "dashed", color = "grey50"
  ) +
  geom_point(alpha = 0.7, size = 2) +
  facet_wrap(~ Species) +
  coord_equal() +
  labs(
    x = "ED50 (common six temperatures, °C)",
    y = "ED50 (all eight temperatures, °C)"
  ) +
  theme_classic()

ggsave(
  here("Plots", "ED50_paired_refined_supplement.jpg"),
  plot = gB,
  width = 8,
  height = 6,
  units = "in",
  dpi = 300
)
