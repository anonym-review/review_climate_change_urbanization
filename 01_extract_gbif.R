library(rgbif)
library(terra)
library(tidyverse)

# -----------------------------------------------------------------------------
# 1. MATCH SPECIES NAMES TO THE GBIF TAXONOMIC BACKBONE
# -----------------------------------------------------------------------------
# GBIF's download API filters by taxonKey (a stable numeric ID), not by name string, so every species name first needs its matching backbone key.
native.mat <- read.csv("01_raw/native_mat.csv", check.names = F) %>% column_to_rownames("ugs")
nonnative.mat <- read.csv("01_raw/nonnative_mat.csv", check.names = F) %>% column_to_rownames("ugs")
species_list <- unique(c(colnames(native.mat), colnames(nonnative.mat)))

name_match.df <- map_dfr(species_list, function(sp) {
  match <- name_backbone(name = sp, rank = "species")
  tibble(species = sp,
         usage_key = match$usageKey %||% NA,
         match_type = match$matchType %||% NA,
         confidence = match$confidence %||% NA)
})

# Keep only confident, unambiguous matches
good_keys <- name_match.df %>%
  filter(match_type %in% c("EXACT", "FUZZY"), confidence >= 80, !is.na(usage_key)) %>%
  pull(usage_key)

# -----------------------------------------------------------------------------
# 2. SUBMIT AND RETRIEVE A BULK GBIF OCCURRENCE DOWNLOAD
# -----------------------------------------------------------------------------
# GBIF prepares bulk downloads server-side.
download <- occ_download(pred_in("taxonKey", good_keys),
                         pred("hasCoordinate", TRUE),
                         pred("hasGeospatialIssue", FALSE),
                         pred_gte("year", 1970),
                         # Keep only human observations and living specimens
                         pred_in("basisOfRecord", c("HUMAN_OBSERVATION", "MACHINE_OBSERVATION", "LIVING_SPECIMEN","OBSERVATION")),
                         pred_lte("coordinateUncertaintyInMeters", 500), # max 500 m uncertainty
                         format = "SIMPLE_CSV",
                         user = Sys.getenv("GBIF_USER"), # To be modified file via usethis::edit_r_environ():
                         pwd = Sys.getenv("GBIF_PWD"), # To be modified file via usethis::edit_r_environ():
                         email = Sys.getenv("GBIF_EMAIL")) # To be modified file via usethis::edit_r_environ():


occ_download_wait(download)   # blocks until status = SUCCEEDED
download_path <- occ_download_get(download, path = "01_raw/")

gbif.df <- occ_download_import(download_path) %>%
  select(species, decimalLongitude, decimalLatitude, countryCode, year) %>%
  filter(!is.na(decimalLongitude), !is.na(decimalLatitude),
         decimalLongitude >= -180, decimalLongitude <= 180,
         decimalLatitude  >= -90,  decimalLatitude <= 90)

# saveRDS(gbif.df, "01_raw/gbif_occurrences_raw.rds")

# -----------------------------------------------------------------------------
# 3. DROP SPECIES WITH TOO FEW OCCURRENCES
# -----------------------------------------------------------------------------
# A 95%-quantile niche estimate (step 5) is unreliable from very few points, 
# so species with fewer than 500 GBIF records are excluded. 
uncertain_species <- gbif.df %>%
  count(species) %>%
  filter(n < 500) %>%
  pull(species)

gbif.df <- gbif.df %>%
  filter(!species %in% uncertain_species)

# -----------------------------------------------------------------------------
# 4. EXTRACT CLIMATE AT EACH OCCURRENCE POINT
# -----------------------------------------------------------------------------
# Global CHELSA rasters (not the city-specific microclimate rasters used elsewhere in this project): 
#   bio01 = mean annual temperature (MAT), 
#   bio05 = mean temperature of the warmest quarter (MTWQ). 

mat_global.rast  <- rast("01_raw/microclimate/CHELSA_bio01_1981-2010_V.2.1.tif")
mtwq_global.rast <- rast("01_raw/microclimate/CHELSA_bio05_1981-2010_V.2.1.tif")

occurrence.sv <- vect(gbif.df, geom = c("decimalLongitude", "decimalLatitude"), crs = "EPSG:4326")

gbif.df$mat_global  <- terra::extract(mat_global.rast,  occurrence.sv)[, 2]
gbif.df$mtwq_global <- terra::extract(mtwq_global.rast, occurrence.sv)[, 2]

# Points outside the raster extent (ocean, ice, no data) get NA and are dropped
gbif.df <- gbif.df %>%
  filter(!is.na(mat_global), !is.na(mtwq_global))

# -----------------------------------------------------------------------------
# 5. THERMAL NICHE PER SPECIES
# -----------------------------------------------------------------------------
# For each species: the mean and the 95% empirical range of MAT and MTWQ across its occurrence points, and the breadth of that range. 
thermal_niche.df <- gbif.df %>%
  group_by(species) %>%
  summarise(n_occ = n(),
            mat_mean = mean(mat_global, na.rm = TRUE),
            mat_sd = sd(mat_global, na.rm = TRUE),
            mat_lo = quantile(mat_global, 0.025, na.rm = TRUE),
            mat_hi = quantile(mat_global, 0.975, na.rm = TRUE),
            mat_breadth = mat_hi - mat_lo,
            mtwq_mean = mean(mtwq_global, na.rm = TRUE),
            mtwq_sd = sd(mtwq_global, na.rm = TRUE),
            mtwq_lo = quantile(mtwq_global, 0.025, na.rm = TRUE),
            mtwq_hi = quantile(mtwq_global, 0.975, na.rm = TRUE),
            mtwq_breadth = mtwq_hi - mtwq_lo,
            .groups = "drop")

write.csv(thermal_niche.df, "02_processed/thermal_niche_per_species.csv", row.names = FALSE)
