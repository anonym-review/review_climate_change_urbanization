library(sf)
library(terra)
library(tidyverse)
library(ggpubr)

# ---- Analysis settings ------------------------------------------------------
cities <- c("Geneva", "Lugano", "Zurich")
ugs_types <- c("Allotment", "Garden", "Park", "Real Estate", "Ruderal")

# Climate scenarios: CHELSA file code -> label used in this figure
# (this figure uses "Medium"/"High", not "Medium emission"/"High emission")
climate_scenarios <- c(ssp370 = "Medium", ssp585 = "High")
climate_models <- c("MPI-ESM1-2-HR", "GFDL-ESM4", "UKESM1")

# -----------------------------------------------------------------------------
# 1. STUDY SITES
# -----------------------------------------------------------------------------

# Spatial polygons of all study sites (used later to get site centroids)
sites.sf <- st_read("01_raw/gis/sites.shp")
sites.df <- read.csv("01_raw/sites.csv")

# -----------------------------------------------------------------------------
# 2. CURRENT AND FUTURE CLIMATE AT EACH SITE
# -----------------------------------------------------------------------------
# Downscaled CHELSA rasters, one folder per city: current climate (1981-2010)
# and future climate (2041-2070).
#   bio01 = mean annual temperature                          -> column `mat`
#   bio05 = warm-season temperature (CHELSA bio05 is the max. temperature of
#           the warmest month) - called `mtwq` throughout this script

# One row per climate run: current climate + future (2 emission scenarios x 3 climate models)
climate.runs.df <- bind_rows(tibble(climate_scenario = "hist",
                                    climate_model = "Historical",
                                    emission = "Historical",
                                    file_tag = "hist_1981-2010_CHELSA_V2.1"),
                             crossing(climate_scenario = names(climate_scenarios),
                                      climate_model = climate_models) %>%
                               mutate(emission = unname(climate_scenarios[climate_scenario]),
                                      file_tag = paste0(climate_scenario, "_2041-2070_", climate_model)))

# Extract the raster value at each site centroid, for every run and city
climate.list <- list()
for (city in cities) {
  
  centroids.sf <- st_centroid(sites.sf[sites.sf$city == city, ])
  raster_prefix <- paste0("01_raw/microclimate/", city, "/pred_value_corrected_")
  
  for (i in seq_len(nrow(climate.runs.df))) {
    
    mat.rast <- rast(paste0(raster_prefix, "bio01_", climate.runs.df$file_tag[i], ".tif"))
    mtwq.rast <- rast(paste0(raster_prefix, "bio05_", climate.runs.df$file_tag[i], ".tif"))
    
    climate.list[[length(climate.list) + 1]] <- tibble(ugs = centroids.sf$ugs,
                                                       climate_scenario = climate.runs.df$climate_scenario[i],
                                                       climate_model = climate.runs.df$climate_model[i],
                                                       mat = terra::extract(mat.rast,  centroids.sf)[, 2],
                                                       mtwq = terra::extract(mtwq.rast, centroids.sf)[, 2])
  }
}

# Long table: one row per site x climate run, with columns `mat` and `mtwq`
climate.df <- bind_rows(climate.list)

# -----------------------------------------------------------------------------
# 3. SPECIES DATA
# -----------------------------------------------------------------------------

# Thermal niche of each species: lower / upper limit of the temperature range in which the species currently occurs (mat_lo, mat_hi, mtwq_lo, mtwq_hi)
# This can be recreated by exectuting script "extract_gbif.R"
thermal.niche.df <- read.csv("02_processed/thermal_niche_per_species.csv")

native.mat <- read.csv("01_raw/native_mat.csv", check.names = F) 
nonnative.mat <- read.csv("01_raw/nonnative_mat.csv", check.names = F) 

flora.mat <- merge(native.mat, nonnative.mat, by = "ugs") %>% column_to_rownames("ugs")

# -----------------------------------------------------------------------------
# 4. SPECIES COUNTS PER SITE, FOR EVERY CLIMATE RUN
# -----------------------------------------------------------------------------
# For every climate run (Historical + 6 future) and every site: how many species are present, 
# of which how many are inside their thermal niche (persistent), and how many have no thermal niche on record (unknown).

run.grid.df <- distinct(climate.runs.df, emission, climate_scenario, climate_model)

present.mat <- as.matrix(flora.mat) > 0   # site x species presence/absence

# Thermal niche of each species (columns in the same order as flora.mat)
niche.df    <- thermal.niche.df[match(colnames(flora.mat), thermal.niche.df$species), ]
known.niche <- !is.na(niche.df$mat_lo)

persistence.list <- list()
for (i in seq_len(nrow(run.grid.df))) {
  
  run <- run.grid.df[i, ]
  
  # Climate of each site in this run (rows in the same order as flora.mat)
  site.climate.df <- climate.df %>%
    filter(climate_scenario == run$climate_scenario,
           climate_model == run$climate_model)
  site.climate.df <- site.climate.df[match(rownames(flora.mat), site.climate.df$ugs), ]
  
  # Site x species matrices of TRUE/FALSE: is the site's climate inside # the species' niche?
  within.mat.mat  <- outer(site.climate.df$mat,  niche.df$mat_lo,  ">=") &
    outer(site.climate.df$mat,  niche.df$mat_hi,  "<=")
  within.mtwq.mat <- outer(site.climate.df$mtwq, niche.df$mtwq_lo, ">=") &
    outer(site.climate.df$mtwq, niche.df$mtwq_hi, "<=")
  
  # A species is persistent if it is present AND inside BOTH niche ranges.
  # Unknown niche (NA) -> not persistent (and counted separately below).
  persist.mat <- present.mat & within.mat.mat & within.mtwq.mat
  persist.mat[is.na(persist.mat)] <- FALSE
  
  persistence.list[[i]] <- tibble(ugs = rownames(flora.mat),
                                  emission = run$emission,
                                  climate_model = run$climate_model,
                                  n_species = unname(rowSums(present.mat)),
                                  n_unknown = unname(rowSums(present.mat[, !known.niche, drop = FALSE])),
                                  n_persistent = unname(rowSums(persist.mat)))
}

persistence.df <- bind_rows(persistence.list) %>%
  left_join(sites.df, by = "ugs") %>%
  mutate(n_vulnerable = n_species - n_unknown - n_persistent,
         emission     = factor(emission, levels = c("Historical", "Medium", "High")))

# -----------------------------------------------------------------------------
# 5. POOL COUNTS PER CITY x UGS TYPE x SCENARIO x MODEL -> PROPORTIONS
# -----------------------------------------------------------------------------

status_levels <- c("Persistent", "Vulnerable", "Unknown (no GBIF data)")

# Pooled proportion per model: sum species counts across sites within each city x ugs_type x emission x model cell, then convert to proportions
model_props.df <- persistence.df %>%
  pivot_longer(cols = c(n_persistent, n_vulnerable, n_unknown),
               names_to = "status",
               values_to = "n") %>%
  mutate(status = recode(status,
                         n_persistent = "Persistent",
                         n_vulnerable = "Vulnerable",
                         n_unknown = "Unknown (no GBIF data)"),
         status = factor(status, levels = status_levels)) %>%
  group_by(city, ugs_type, emission, climate_model, status) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  group_by(city, ugs_type, emission, climate_model) %>%
  mutate(prop = n / sum(n)) %>%
  arrange(status, .by_group = TRUE) %>%
  mutate(stack_top = cumsum(prop)) %>%
  ungroup()

# Average (and SD) across the 3 GCMs per city x ugs_type x emission x status.
# Historical has only 1 "model" -> sd_stack_top is NA -> set to 0.
summary_props.df <- model_props.df %>%
  group_by(city, ugs_type, emission, status) %>%
  summarise(mean_prop = mean(prop),
            mean_stack_top = mean(stack_top),
            sd_stack_top = sd(stack_top),
            .groups = "drop") %>%
  mutate(sd_stack_top = replace_na(sd_stack_top, 0),
         ugs_type = factor(ugs_type, levels = ugs_types))

# -----------------------------------------------------------------------------
# 6. PLOT
# -----------------------------------------------------------------------------

ggplot(summary_props.df, aes(x = ugs_type, y = mean_prop, fill = status)) +
  geom_col(position = position_stack(reverse = TRUE),
           alpha = 0.8) +
  geom_errorbar(aes(ymin = pmax(mean_stack_top - sd_stack_top, 0), ymax = pmin(mean_stack_top + sd_stack_top, 1)),
                width = 0.25,
                colour = "black",
                linewidth = 0.8) +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values = c("Persistent" = "#2166ac",
                               "Vulnerable" = "#b2182b",
                               "Unknown (no GBIF data)" = "grey70")) +
  facet_grid(city ~ emission) +
  labs(x = NULL,
       y = "Proportion of species",
       fill = "Thermal status") +
  theme_pubclean(base_size = 16) +
  theme(strip.background = element_blank(),
        strip.text = element_text(size = 16),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 16))

ggsave("figures/figS6.png", height = 9, width = 10)
