library(sf)
library(terra)
library(ggdist)
library(tidyverse)
library(ggpubr)

# ---- Analysis settings ------------------------------------------------------
cities <- c("Geneva", "Lugano", "Zurich")
ugs_types <- c("Allotment", "Garden", "Park", "Real Estate", "Ruderal")

# Climate scenarios: CHELSA file code -> label used in results
climate_scenarios <- c(ssp370 = "Medium emission", ssp585 = "High emission")
climate_models    <- c("MPI-ESM1-2-HR", "GFDL-ESM4", "UKESM1")

emission_colours <- c("Historical" = "grey60",
                      "Medium emission" = "#f4a582",
                      "High emission" = "#b2182b")

# -----------------------------------------------------------------------------
# 1. STUDY SITES
# -----------------------------------------------------------------------------

# Spatial polygons of all study sites
sites.sf <- st_read("01_raw/gis/sites.shp")

# One row per site: ID, city and UGS type
sites.df <- read.csv("01_raw/sites.csv") 

# -----------------------------------------------------------------------------
# 2. CURRENT AND FUTURE CLIMATE AT EACH SITE
# -----------------------------------------------------------------------------
# Downscaled CHELSA rasters, one folder per city: current climate (1981-2010) and future climate (2041-2070).
#   bio01 = mean annual temperature                          -> column `mat`
#   bio05 = warm-season temperature (CHELSA bio05 is the max. temperature of the warmest month) - called `mtwq` throughout this script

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
    
    mat.rast  <- rast(paste0(raster_prefix, "bio01_", climate.runs.df$file_tag[i], ".tif"))
    mtwq.rast <- rast(paste0(raster_prefix, "bio05_", climate.runs.df$file_tag[i], ".tif"))
    
    climate.list[[length(climate.list) + 1]] <- tibble(
      ugs = centroids.sf$ugs,
      climate_scenario = climate.runs.df$climate_scenario[i],
      climate_model = climate.runs.df$climate_model[i],
      mat = terra::extract(mat.rast,  centroids.sf)[, 2],
      mtwq = terra::extract(mtwq.rast, centroids.sf)[, 2]
    )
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

native.mat <- read.csv("01_raw/native_mat.csv", check.names = F) %>% column_to_rownames("ugs")
nonnative.mat <- read.csv("01_raw/nonnative_mat.csv", check.names = F) %>% column_to_rownames("ugs")

# -----------------------------------------------------------------------------
# 4. PROPORTION OF SPECIES AT RISK PER SITE
# -----------------------------------------------------------------------------
# For every analysis run (climate run x origin) and every site we count
#   n_species : species present at the site
#   n_unknown : number of species without a known thermal niche (left out below)
#   n_persistent : number of species still inside their thermal niche (MAT AND MTWQ)
#   n_vulnerable : number of species outside their thermal niche and derive the proportion of species that persist / are at risk:
#   prop_persistent : proportion of species that are still inside their thermal niche (MAT AND MTWQ)
#   prop_at_risk : proportion of species that are at risk

analysis.runs.df <- select(climate.runs.df, emission, climate_scenario, climate_model) %>%
  cross_join(tibble(origin = c("Native", "Non-native")))    # 7 climate runs x 2 origins = 14

persistence.list <- list()
for (i in seq_len(nrow(analysis.runs.df))) {
  
  run <- analysis.runs.df[i, ]
  if(run$origin == "Native") {species.mat <- native.mat} else {species.mat <- nonnative.mat}
  
  # ---- 4a. Which species are inside their thermal niche at which site? -------
  
  # Climate of each site in this run (rows in the same order as species.mat)
  site.climate.df <- climate.df %>%
    filter(climate_scenario == run$climate_scenario,
           climate_model == run$climate_model)
  site.climate.df <- site.climate.df[match(rownames(species.mat), site.climate.df$ugs), ]
  
  # Thermal niche of each species (rows in the same order as species.mat columns)
  niche.df <- thermal.niche.df[match(colnames(species.mat), thermal.niche.df$species), ]
  
  # Site x species matrices of TRUE/FALSE: is the site's climate inside the species' niche?
  within.mat.mat  <- outer(site.climate.df$mat,  niche.df$mat_lo,  ">=") &
    outer(site.climate.df$mat,  niche.df$mat_hi,  "<=")
  within.mtwq.mat <- outer(site.climate.df$mtwq, niche.df$mtwq_lo, ">=") &
    outer(site.climate.df$mtwq, niche.df$mtwq_hi, "<=")
  
  # Site x species matrix: TRUE = species recorded at the site
  present.mat <- as.matrix(species.mat) > 0
  
  # A species persists if it is present AND inside BOTH niche ranges.
  # Unknown niche (NA) -> not persisting (and counted as `n_unknown` below).
  persist.mat <- present.mat & within.mat.mat & within.mtwq.mat
  persist.mat[is.na(persist.mat)] <- FALSE
  
  # Species with a known niche (a niche is known if its lower MAT limit exists)
  known.niche <- !is.na(niche.df$mat_lo)
  
  # ---- 4b. Count species per site ---------------------------------------------
  persistence.list[[i]] <- tibble(ugs = rownames(species.mat),
                                  origin = run$origin,
                                  emission = run$emission,
                                  climate_model = run$climate_model,
                                  n_species = unname(rowSums(present.mat)),
                                  n_unknown = unname(rowSums(present.mat[, !known.niche, drop = FALSE])),
                                  n_persistent = unname(rowSums(persist.mat)))
}

persistence.df <- bind_rows(persistence.list) %>%
  left_join(sites.df, by = "ugs") %>%
  mutate(n_vulnerable    = n_species - n_unknown - n_persistent,
         # Sites without any species get a proportion of 0 (rather than NaN),
         # i.e. they count as 100% "at risk". Species with unknown niche are excluded.
         prop_persistent = if_else(n_species == 0, 0, n_persistent / (n_species - n_unknown)),
         prop_at_risk = 1 - prop_persistent,
         origin = factor(origin, levels = c("Native", "Non-native")),
         emission = factor(emission, levels = c("Historical", "Medium emission", "High emission")),
         ugs_type = factor(ugs_type, levels = ugs_types))

# -----------------------------------------------------------------------------
# 5. PLOT
# -----------------------------------------------------------------------------

ggplot(persistence.df, aes(x = ugs_type, y = prop_at_risk, fill = emission, color = emission)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_point(position = position_jitterdodge(jitter.width = 0.3,
                                             dodge.width = 0.8),
             size = 0.6, 
             alpha = 0.2) +
  stat_pointinterval(point_interval = "mean_qi",
                     .width = c(0.5, 0.75),
                     position = position_dodge(width = 0.8),
                     point_size = 3) + 
  facet_wrap( ~ origin, nrow = 2, strip.position = "right") +
  scale_x_discrete(expand = expansion(mult = c(0.01, 0.01))) + 
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1)) +
  scale_color_manual(values = emission_colours) + 
  scale_fill_manual(values = emission_colours) + 
  labs(x = NULL,
       y = "Proportion of species at risk", 
       color = "Emission") +
  theme_pubclean(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(size = 12),
        axis.text.x = element_text(size = 12),
        legend.key        = element_rect(fill = "transparent", color = NA),
        legend.background = element_blank(),
        legend.box.background = element_blank()) +
  guides(fill = "none", color = guide_legend(override.aes = list(fill = NA)))

ggsave("figures/fig3.png", height = 6, width = 8)
