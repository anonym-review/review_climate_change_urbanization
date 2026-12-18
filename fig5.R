library(sf)
library(terra)
library(iNEXT)
library(tidyverse)
library(ggpubr)

set.seed(123)

# ---- Analysis settings ------------------------------------------------------
n_iter <- 1000   # number of simulated urban futures
baseline_year <- 2025   # reference year for "today"
projection_year <- 2055   # year the future is projected to

cities <- c("Geneva", "Lugano", "Zurich")
ugs_types <- c("Allotment", "Garden", "Park", "Real Estate", "Ruderal")

# Urban growth scenarios (these labels must match those in fitted.df, which is created in the fig3 script)
urban_scenarios <- c("Low growth", "Current growth", "High growth")

# Climate scenarios: CHELSA file code -> label used in results
climate_scenarios <- c(ssp370 = "Medium emission", ssp585 = "High emission")
climate_models <- c("MPI-ESM1-2-HR", "GFDL-ESM4", "UKESM1")

emission_colours <- c("Historical" = "grey60",
                      "Medium emission" = "#f4a582",
                      "High emission" = "#b2182b")

# -----------------------------------------------------------------------------
# 1. STUDY SITES
# -----------------------------------------------------------------------------

# Spatial polygons of all study sites (used later to get site centroids)
sites.sf <- st_read("01_raw/gis/sites.shp")
sites.df <- read.csv("01_raw/sites.csv")

# -----------------------------------------------------------------------------
# 2. FUTURE CLIMATE AT EACH SITE
# -----------------------------------------------------------------------------
# Downscaled CHELSA rasters, one folder per city, for the period 2041-2070.
#   bio01 = mean annual temperature                          -> column `mat`
#   bio05 = warm-season temperature (CHELSA bio05 is the max. temperature of
#           the warmest month) - called `mtwq` throughout this script

# One row per future climate run (2 emission scenarios x 3 climate models)
climate.runs.df <- crossing(climate_scenario = names(climate_scenarios),
                            climate_model    = climate_models) %>%
  mutate(emission = unname(climate_scenarios[climate_scenario]),
         file_tag = paste0(climate_scenario, "_2041-2070_", climate_model))

# Extract the raster value at each site centroid, for every run and city
climate.list <- list()
for (city in cities) {
  
  centroids.sf <- st_centroid(sites.sf[sites.sf$city == city, ])
  raster_prefix <- paste0("01_raw/microclimate/", city, "/pred_value_corrected_")
  
  for (i in seq_len(nrow(climate.runs.df))) {
    
    mat.rast  <- rast(paste0(raster_prefix, "bio01_", climate.runs.df$file_tag[i], ".tif"))
    mtwq.rast <- rast(paste0(raster_prefix, "bio05_", climate.runs.df$file_tag[i], ".tif"))
    
    climate.list[[length(climate.list) + 1]] <- tibble(
      ugs              = centroids.sf$ugs,
      climate_scenario = climate.runs.df$climate_scenario[i],
      climate_model    = climate.runs.df$climate_model[i],
      mat              = terra::extract(mat.rast,  centroids.sf)[, 2],
      mtwq             = terra::extract(mtwq.rast, centroids.sf)[, 2]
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
# 4. URBAN GROWTH: HOW WILL THE NUMBER OF SITES PER UGS TYPE CHANGE?
# -----------------------------------------------------------------------------

# ---- 4a. Load the predicted % cover -------------------------------------------
# The % of each city covered by each UGS type was modelled against population size (one mixed model per UGS type) and projected to the future.  
# This can be recreated by exectuting script "lulc_change.R"
load("02_processed/lulcc.RData")

# fitted.df: one row per city (or "Consensus") x urban scenario x year x UGS type.
# fit = predicted % cover (negative values already set to 0)
# We use the city rows only: they include each city's own baseline cover.

# ---- 4b. Relative change in % cover -> site removal / addition probabilities --
# Reference: today's % cover (baseline year, "current growth" projection)
baseline.cover.df <- fitted.df %>%
  filter(city %in% cities, year == baseline_year, urban_scenario == "Current growth") %>%
  select(city, ugs_type, pct_baseline = fit)

# Relative change in % cover between today and the projection year:
#   shrinking type -> every existing site has probability p_removal of being lost
#   growing type   -> every existing site has probability p_addition of being "duplicated" (i.e. one extra site of the same type appears)
urban.change.df <- fitted.df %>%
  filter(city %in% cities, year == projection_year) %>%
  select(city, ugs_type, urban_scenario, pct_future = fit) %>%
  left_join(baseline.cover.df, by = c("city", "ugs_type")) %>%
  mutate(rel_change  = (pct_future - pct_baseline) / pct_baseline,
         p_removal   = pmax(0, pmin(1, -rel_change)),
         p_addition  = pmax(0, pmin(1,  rel_change)))   # capped at 1 (binomial needs prob <= 1)

# -----------------------------------------------------------------------------
# 5. SIMULATE URBAN FUTURES (number of sites per city x UGS type)
# -----------------------------------------------------------------------------
# For every city x UGS type x urban scenario we draw n_iter random futures.
# Each existing site is removed / duplicated independently with probability p_removal / p_addition, so the number of removed / added sites is Binomial.
# Only the NUMBER of sites matters (richness is read from an accumulation curve in step 7), so we don't need to track which sites are removed.
# The same simulated futures are re-used for every climate run in step 7, so differences between climate runs are not caused by random noise.

n.sites.df <- count(sites.df, city, ugs_type, name = "n_sites")

urban.sim.df <- urban.change.df %>%
  left_join(n.sites.df, by = c("city", "ugs_type")) %>%
  uncount(n_iter) %>%                                   # repeat each row n_iter times
  group_by(city, ugs_type, urban_scenario) %>%
  mutate(iter = row_number()) %>%
  ungroup() %>%
  mutate(n_removed      = rbinom(n(), size = n_sites, prob = p_removal),
         n_added        = rbinom(n(), size = n_sites, prob = p_addition),
         n_sites_future = n_sites - n_removed + n_added)

### If one wishes to visualize how many sites are gained/lost in each scenarios
# type_colors <- c("Allotment"   = "#FEC601",
#                  "Garden"      = "#072AC8",
#                  "Park"        = "#594F3B",
#                  "Real Estate" = "#3DA5D9",
#                  "Ruderal"     = "#DD403A")
# 
# ggplot(urban.sim.df, aes(x = n_sites_future, color = ugs_type, fill = ugs_type)) + 
#   geom_vline(aes(xintercept = 12), lwd = 1, color = "black") +
#   geom_bar(stat = "count", position = position_dodge(0.6), alpha = 0.3, width = 0.5) + 
#   scale_color_manual(values = type_colors) +
#   scale_fill_manual(values = type_colors) +
#   labs(x = "Number of sites per iteration", 
#        y = "Iteration")
#   theme_pubclean()

# -----------------------------------------------------------------------------
# 6. SPECIES ACCUMULATION CURVES PER CITY x UGS TYPE x CLIMATE RUN
# -----------------------------------------------------------------------------
# An accumulation curve shows how many species we would find in n sites of a UGS type. 
# Reading it at fewer sites than today = sites lost (rarefaction); at more sites = sites added (extrapolation).
#
# We compute one set of curves for every "analysis run":
# - "Historical": all observed species (no climate filter) -> effect of urban growth only 
# - each future climate run (2 emission scenarios x 3 GCMs): only species whose thermal niche still includes the site's future climate are kept -> effect of urban growth + climate change and for each origin (native / non-native).

analysis.runs.df <- bind_rows(tibble(emission = "Historical", climate_scenario = NA_character_, climate_model = "Historical"),
                              select(climate.runs.df, emission, climate_scenario, climate_model)) %>%
  cross_join(tibble(origin = c("Native", "Non-native")))    # 7 climate runs x 2 origins = 14

groups.df <- distinct(sites.df, city, ugs_type)          # the 15 city x UGS type combinations

# Curves are computed for every whole number of sites up to twice the largest group (adding sites can at most double a group, since p_addition <= 1)
max_size <- 2 * max(n.sites.df$n_sites)

curves.list <- list()
for (i in seq_len(nrow(analysis.runs.df))) {
  
  run         <- analysis.runs.df[i, ]
  if(run$origin == "Native") {species.mat <- native.mat} else {species.mat <- nonnative.mat}
  
  # ---- 6a. Climate filter: which species persist at which site? --------------
  if (run$emission != "Historical") {
    
    # Future climate of each site (rows in the same order as species.mat)
    site.climate.df <- climate.df %>%
      filter(climate_scenario == run$climate_scenario,
             climate_model    == run$climate_model)
    site.climate.df <- site.climate.df[match(rownames(species.mat), site.climate.df$ugs), ]
    
    # Thermal niche of each species (rows in the same order as species.mat columns)
    niche.df <- thermal.niche.df[match(colnames(species.mat), thermal.niche.df$species), ]
    
    # Site x species matrices of TRUE/FALSE: is the site's future climate inside
    # the species' niche? (outer() compares every site with every species)
    within.mat.mat  <- outer(site.climate.df$mat,  niche.df$mat_lo,  ">=") &
      outer(site.climate.df$mat,  niche.df$mat_hi,  "<=")
    within.mtwq.mat <- outer(site.climate.df$mtwq, niche.df$mtwq_lo, ">=") &
      outer(site.climate.df$mtwq, niche.df$mtwq_hi, "<=")
    
    # A species persists if it is present today AND inside BOTH niche ranges.
    # Unknown niche (NA) -> not persisting. Empty sites stay in the matrix as rows of zeros.
    species.mat <- species.mat * (within.mat.mat & within.mtwq.mat)
    species.mat[is.na(species.mat)] <- 0
  }
  
  # ---- 6b. One species x sites matrix per city x UGS type ----------------------
  assemblages.list <- list()
  for (g in seq_len(nrow(groups.df))) {
    
    group_sites <- sites.df$ugs[sites.df$city == groups.df$city[g] &
                                  sites.df$ugs_type == groups.df$ugs_type[g]]
    
    group.mat <- species.mat[group_sites, , drop = FALSE]
    group.mat <- group.mat[, colSums(group.mat) > 0, drop = FALSE]  # drop species absent from this group
    
    if (ncol(group.mat) > 0) {   # groups without any species get richness 0 in step 7
      assemblages.list[[paste(groups.df$city[g], groups.df$ugs_type[g], sep = "|")]] <- t(group.mat)
    }
  }
  
  # ---- 6c. Accumulation curves (q = 0: species richness) -----------------------
  # nboot = 0: no bootstrap confidence intervals (they were never used)
  inext.out <- iNEXT(assemblages.list, q = 0, datatype = "incidence_raw",
                     size = 1:max_size, nboot = 0)
  
  curves.list[[i]] <- inext.out$iNextEst$size_based %>%
    transmute(origin = run$origin,
              emission = run$emission,
              climate_model  = run$climate_model,
              city = str_split_fixed(Assemblage, "\\|", 2)[, 1],
              ugs_type = str_split_fixed(Assemblage, "\\|", 2)[, 2],
              n_sites_future = t, # number of sites on the curve
              richness = qD) # expected number of species
}

curves.df <- bind_rows(curves.list)

# -----------------------------------------------------------------------------
# 7. RICHNESS LOSS = TODAY'S RICHNESS - FUTURE RICHNESS
# -----------------------------------------------------------------------------

# Today's richness = "Historical" curve read at today's number of sites
baseline.richness.df <- curves.df %>%
  filter(emission == "Historical") %>%
  inner_join(n.sites.df, by = c("city", "ugs_type")) %>%
  filter(n_sites_future == n_sites) %>%
  select(origin, city, ugs_type, richness_baseline = richness)

# Evaluate every simulated urban future under every climate run:
# read the curve at the simulated number of sites.
results.df <- urban.sim.df %>%
  select(city, ugs_type, urban_scenario, iter, n_sites, n_sites_future) %>%
  cross_join(analysis.runs.df) %>%
  left_join(curves.df,
            by = c("origin", "emission", "climate_model", "city", "ugs_type", "n_sites_future")) %>%
  rename(richness_future = richness) %>%
  left_join(baseline.richness.df, by = c("origin", "city", "ugs_type")) %>%
  mutate(
    # 0 sites, or a group without any persisting species, has no curve -> richness 0
    richness_future = replace_na(richness_future, 0),
    loss            = richness_baseline - richness_future,
    rel_loss        = loss / richness_baseline
  )  

# Summary across cities, climate models and iterations.
richness.summary_per_city.df <- results.df %>%
  group_by(origin, emission, urban_scenario, ugs_type, climate_model, city) %>%
  summarise(n = n(),
            richness_baseline = mean(richness_baseline),
            richness_future_mean = mean(richness_future),
            richness_future_sd = sd(richness_future),
            loss_mean = mean(loss),
            loss_sd = sd(loss),
            rel_loss_mean = mean(rel_loss),
            rel_loss_sd = sd(rel_loss))  %>%
  mutate(urban_scenario = factor(urban_scenario, levels = urban_scenarios),
         emission = factor(emission, levels = c("Historical", "Medium emission", "High emission")),
         ugs_type = factor(ugs_type, levels = ugs_types))

richness.summary.df <- results.df %>%
  group_by(origin, emission, urban_scenario, ugs_type) %>%
  summarise(richness_baseline = mean(richness_baseline),
            richness_future_mean = mean(richness_future),
            richness_future_sd = sd(richness_future),
            loss_mean = mean(loss),
            loss_sd = sd(loss),
            rel_loss_mean = mean(rel_loss),
            rel_loss_sd = sd(rel_loss)) %>%
  mutate(urban_scenario = factor(urban_scenario, levels = urban_scenarios),
         emission = factor(emission, levels = c("Historical", "Medium emission", "High emission")),
         ugs_type = factor(ugs_type, levels = ugs_types))

# -----------------------------------------------------------------------------
# 8. PLOT
# -----------------------------------------------------------------------------

ggplot(richness.summary_per_city.df, aes(x = ugs_type, y = rel_loss_mean*-1, color = emission, shape = urban_scenario)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_point(position = position_jitterdodge(jitter.width = 0.5, 
                                             dodge.width = 0.8),
             size = 1, 
             alpha = 0.3) +
  geom_point(data = richness.summary.df,
             position = position_dodge(0.8),
             size = 3) +  
  geom_errorbar(data = richness.summary.df,
                aes(ymax = (rel_loss_mean + rel_loss_sd)*-1, ymin = (rel_loss_mean - rel_loss_sd)*-1),
                position = position_dodge(0.8),
                width = 0.3,
                lwd = 0.8) +
  facet_wrap( ~ origin, nrow = 2, strip.position = "right") +
  scale_color_manual(values = emission_colours) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = c(+0.2, 0, -0.2, -0.4, -0.6, -0.8, -1)) +
  labs(x = NULL,
       y = "Projected proportions of species at risk", 
       color = "Emission",
       shape = "Urban growth") +
  theme_pubclean(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(size = 12),
        axis.text.x = element_text(size = 12),
        panel.spacing.y = unit(1, "cm"),
        legend.box.background = element_blank(),
        legend.box = "vertical", 
        legend.margin = ggplot2::margin(0, 0, 0, 0)) 

ggsave("figures/fig5.png", height = 7, width = 9)
