library(sf)
library(terra)
library(vegan)
library(adespatial)
library(lme4)
library(lmerTest)
library(emmeans)
library(multcomp)
library(ggspatial)
library(cowplot)
library(ggforce)
library(tidyverse)
library(ggpubr)
 
set.seed(123)   # LCBD p-values come from a permutation test

# ---- Analysis settings ------------------------------------------------------
n_perm    <- 999   # permutations used for the LCBD significance test
cities    <- c("Geneva", "Lugano", "Zurich")
ugs_types <- c("Allotment", "Garden", "Park", "Real Estate", "Ruderal")

type_colors <- c("Allotment" = "#FEC601",
                 "Garden" = "#072AC8",
                 "Park" = "#594F3B",
                 "Real Estate" = "#3DA5D9",
                 "Ruderal" = "#DD403A",
                 "Impervious" = "grey80")

# -----------------------------------------------------------------------------
# 1. STUDY SITES
# -----------------------------------------------------------------------------

# Spatial polygons of all study sites 
sites.sf <- st_read("01_raw/gis/sites.shp")
sites.df <- read.csv("01_raw/sites.csv")

sites.sf <- merge(sites.sf, sites.df %>% select(ugs, ugs_type), by = "ugs")

# -----------------------------------------------------------------------------
# 2. SPECIES DATA
# -----------------------------------------------------------------------------
# Three community matrices (rows = sites, columns = species): all recorded species, native species only, non-native species only. 
# Used for both richness (step 3) and LCBD (step 4) below.

native.mat <- read.csv("01_raw/native_mat.csv", check.names = F) %>% column_to_rownames("ugs")
nonnative.mat <- read.csv("01_raw/nonnative_mat.csv", check.names = F) %>% column_to_rownames("ugs")

species.mat.list <- list("Native" = native.mat, "Non-native" = nonnative.mat)

# -----------------------------------------------------------------------------
# 3. SPECIES RICHNESS PER SITE
# -----------------------------------------------------------------------------

richness.df <- rbind(tibble(ugs = rownames(species.mat.list[[1]]),
                            richness = specnumber(species.mat.list[[1]]),
                            origin = names(species.mat.list)[1]),
                     tibble(ugs = rownames(species.mat.list[[2]]),
                            richness = specnumber(species.mat.list[[2]]),
                            origin = names(species.mat.list)[2])) %>%
  left_join(sites.df, by = "ugs") %>%
  mutate(origin = factor(origin, levels = c("All", "Native", "Non-native")),
         ugs_type = factor(ugs_type, levels = ugs_types))

# -----------------------------------------------------------------------------
# 4. LCBD PER SITE, COMPUTED SEPARATELY FOR EACH CITY x ORIGIN
# -----------------------------------------------------------------------------

calculate_lcbd <- function(species.mat) {
  beta.out <- beta.div(species.mat, method = "hellinger", nperm = n_perm)
  tibble(ugs = rownames(species.mat),
         LCBD = beta.out$LCBD,
         p.LCBD = beta.out$p.LCBD,
         p.adj = beta.out$p.adj)
}

beta.list <- list()
for (origin in names(species.mat.list)) {
  species.mat <- species.mat.list[[origin]]
  
  for (city in cities) {
    city_sites <- sites.df$ugs[sites.df$city == city]
    city.mat <- species.mat[rownames(species.mat) %in% city_sites, , drop = FALSE]
    
    beta.list[[paste(origin, city)]] <- calculate_lcbd(city.mat) %>%
      mutate(origin = origin, city = city)
  }
}

beta.df <- bind_rows(beta.list) %>%
  left_join(select(sites.df, ugs, ugs_type), by = "ugs") %>%
  mutate(sign = if_else(p.LCBD < 0.05, "Significant", "Non-significant"),
         origin = factor(origin, levels = c("Native", "Non-native")),
         ugs_type = factor(ugs_type, levels = ugs_types))

# -----------------------------------------------------------------------------
# 5. SMALL PER-CITY RICHNESS / LCBD PANELS (USED INSIDE THE COMPOSITE)
# -----------------------------------------------------------------------------
# One small panel per city x metric, each split into Native / Non-native. 

make_city_panel <- function(df, city_name, y_var, y_label) {
  ggplot(filter(df, origin != "All", city == city_name),
         aes(x = ugs_type, y = .data[[y_var]], color = ugs_type, fill = ugs_type, group = ugs_type)) + 
    geom_point(position = position_jitter(0.15), size = 1, alpha = 0.15) + 
    stat_summary(fun = mean, 
                 fun.min = function(x) mean(x) - sd(x),
                 fun.max = function(x) mean(x) + sd(x),
                 geom = "pointrange", position = position_dodge(0.9),
                 size = 0.5, linewidth = 1, alpha = 1) +
    facet_wrap(~ origin) + 
    labs(x = NULL, y = y_label) + 
    scale_color_manual(values = type_colors) + 
    scale_fill_manual(values = type_colors) + 
    scale_y_continuous(position = "right") + 
    theme_pubr(base_size = 16) + 
    theme(strip.background = element_blank(), 
          strip.text = element_text(size = 16),
          axis.text.y = element_text(size = 12)) + 
    guides(fill = "none", color = "none")
}

alpha_panels <- setNames(map(cities, ~ make_city_panel(richness.df, .x, "richness", "Species\nrichness")), cities)
beta_panels <- setNames(map(cities, ~ make_city_panel(beta.df, .x, "LCBD", "LCBD")), cities)

# -----------------------------------------------------------------------------
# 6. LAND-COVER MAPS PER CITY
# -----------------------------------------------------------------------------

# City boundaries (built-up area + 500 m buffer), used both to crop the land-cover data and as the map's outline
city_boundaries.sf <- st_read("01_raw/gis/city_boundaries.shp") %>%
  st_transform(2056) %>%
  filter(City %in% cities)

map_panels <- list()
for (city in cities) {
  
  boundary.sf <- filter(city_boundaries.sf, City == city)
  climate.rast <- rast(paste0("01_raw/microclimate/", city, "/pred_value_corrected_bio01_ssp370_2041-2070_GFDL-ESM4.tif"))
  climate.df <- as.data.frame(climate.rast, xy = TRUE, na.rm = TRUE) %>%
    mutate(temperature = bruceR::scaler(last))
  
  p <- ggplot() +
    geom_raster(data = climate.df, aes(x = x, y = y, fill = temperature)) +
    scale_fill_viridis_c(name = "Mean annual temperature",
                         option = "magma",
                         limits = c(0, 1),
                         breaks = c(0, 1),
                         labels = c("Min", "Max"),
                         guide = guide_colorbar(direction = "horizontal",
                                                title.position = "top",
                                                barwidth = unit(5, "cm"),
                                                barheight = unit(0.35, "cm"))) +
    ggnewscale::new_scale_fill() +
    geom_sf(data = boundary.sf,
            inherit.aes = FALSE,
            fill = NA, 
            color = "black", 
            linewidth = 0.6) +
    geom_sf(data = st_centroid(sites.sf[sites.sf$city == city, ]),
            inherit.aes = FALSE,
            aes(color = ugs_type),
            shape = 16, size = 3) +
    coord_sf(datum = NA) +
    annotation_scale(location = "br", width_hint = 0.2,
                     text_cex = 1, pad_y = unit(0.1, "cm")) +
    scale_color_manual(values = type_colors) +
    labs(color = "UGS type", title = city) +
    theme_void(base_size = 16) +
    theme(aspect.ratio = 1,
          plot.title = element_text(size = 20, hjust = 0.5))
  
  if (city == "Geneva") {
    p <- p + annotation_north_arrow(location = "tl",
                                    style = north_arrow_orienteering)
  }
  
  map_panels[[city]] <- p
}


# -----------------------------------------------------------------------------
# 7. SWITZERLAND OVERVIEW MAP
# -----------------------------------------------------------------------------

city_centroids.sf <- city_boundaries.sf %>%
  st_centroid() %>%
  mutate(nudge_x = c(60000, 0, -60000),
         nudge_y = c(0, -25000, 15000))

speak_ch.sf <- st_read("01_raw/gis/ch_languages.shp") %>%
  mutate(name = recode(name, 
                       "Italienisches Sprachgebiet" = "Italian-speaking", 
                       "Deutsches Sprachgebiet"     = "German-speaking", 
                       "Französisches Sprachgebiet" = "French-speaking"))
ch_hull.sf <- speak_ch.sf %>% st_union() %>% st_concave_hull(ratio = 0.05)

eu.sf <- st_read("01_raw/gis/eu_boundaries.gpkg") %>%
  st_transform(st_crs(speak_ch.sf))
eu_crop.sf <- st_crop(eu.sf, st_bbox(st_buffer(ch_hull.sf, 150000)))

country_labels.df <- data.frame(country = c("FR", "DE", "AU", "IT"), 
                                x = c(2480000, 2800000, 2860000, 2800000),
                                y = c(1260000, 1310000, 1230000, 1050000))

p0 <- ggplot() +
  geom_sf(data = eu_crop.sf, fill = NA, color = "black", size = 0.8) +
  geom_sf(data = filter(speak_ch.sf, name != "Rätoromanisches Sprachgebiet"),
          aes(fill = name), linewidth = 0, alpha = 0.4, size = 0.8) +
  geom_sf(data = city_centroids.sf, color = "black", fill = "black", size = 5, show.legend = FALSE) +
  geom_text(data = country_labels.df, aes(x = x, y = y, label = country), size = 3.5, color = "grey40") + 
  geom_sf_text(data = city_centroids.sf, aes(label = City),
               nudge_x = city_centroids.sf$nudge_x, nudge_y = city_centroids.sf$nudge_y,
               size = 5.5, color = "black") +
  coord_sf(xlim = st_bbox(st_buffer(ch_hull.sf, 70000))[c("xmin", "xmax")], 
           ylim = st_bbox(st_buffer(ch_hull.sf, 40000))[c("ymin", "ymax")]) +
  labs(fill = "Region") +
  theme_void(base_size = 16)

# -----------------------------------------------------------------------------
# 8. ASSEMBLE THE COMPOSITE FIGURE
# -----------------------------------------------------------------------------

make_bg_rect <- function(xmin, xmax) tibble(x = c(xmin, xmin, xmax, xmax), y = c(0, 2.5, 2.5, 0))

bg_rects.df <- bind_rows(make_bg_rect(2.15, 3.15) %>% mutate(panel = "Geneva"),
                         make_bg_rect(1.05, 2.1)  %>% mutate(panel = "Lugano"),
                         make_bg_rect(0, 1)       %>% mutate(panel = "Zurich"))

# Climate legend from Lugano, without the UGS-type legend
ugs_legend <- cowplot::get_legend(
  map_panels[["Geneva"]] +
    theme(legend.position = "right",
          legend.margin = margin(10, 0, 0, 20), 
          legend.title = element_text(size = 14),
          legend.text = element_text(size = 12)))

region_legend <- as_grob(get_legend(p0 + theme(legend.position = "right", legend.text = element_text(size = 16))))

ggplot() +
  geom_shape(data = bg_rects.df, aes(x = x, y = y, group = panel),
             radius = unit(0.02, "npc"), fill = "grey98", color = "black", linewidth = 0.6) +
  
  annotation_custom(ggplotGrob(p0 + guides(fill = "none")), ymin = 2.5, ymax = 3.7, xmin = 0.7, xmax = 2.5) +
  annotation_custom(region_legend, ymin = 2.4, ymax = 3.9, xmin = 0.4, xmax = 1) +
  annotation_custom(ugs_legend,    ymin = 2.6, ymax = 3.7, xmin = 2.5, xmax = 2.5) +
  
  # ---- Geneva column ----
  annotation_custom(ggplotGrob(map_panels[["Geneva"]] + theme(legend.position = "none")),
                    ymin = 1.5, ymax = 2.5, xmin = 0, xmax = 1) +
  annotation_custom(ggplotGrob(alpha_panels[["Geneva"]] + 
                                 theme(axis.text.x = element_blank(), 
                                       strip.text.y = element_text(size = 14),
                                       axis.title = element_text(size = 14),
                                       axis.text.y = element_text(size = 10),
                                       plot.background = element_blank(), 
                                       panel.background = element_blank())),
                    ymin = 0.85, ymax = 1.5, xmin = 0.07, xmax = 1) +
  annotation_custom(ggplotGrob(beta_panels[["Geneva"]] + 
                                 theme(strip.text = element_blank(), 
                                       axis.title = element_text(size = 14),
                                       axis.text.x = element_text(size = 12, angle = 45, hjust = 1, vjust = 1),
                                       axis.text.y = element_text(size = 10),
                                       plot.background = element_blank(), 
                                       panel.background = element_blank())),
                    ymin = 0, ymax = 0.9, xmin = 0.07, xmax = 1) +
  
  # ---- Lugano column ----
  annotation_custom(ggplotGrob(map_panels[["Lugano"]] + theme(legend.position = "none")),
                    ymin = 1.5, ymax = 2.5, xmin = 1.05, xmax = 2.1) +
  annotation_custom(ggplotGrob(alpha_panels[["Lugano"]] + 
                                 theme(axis.text.x = element_blank(), 
                                       axis.title = element_text(size = 14),
                                       strip.text.y = element_text(size = 14),
                                       axis.text.y = element_text(size = 10),
                                       plot.background = element_blank(), 
                                       panel.background = element_blank())),
                    ymin = 0.85, ymax = 1.5, xmin = 1.12, xmax = 2.1) +
  annotation_custom(ggplotGrob(beta_panels[["Lugano"]] + 
                                 theme(strip.text = element_blank(), 
                                       axis.title = element_text(size = 14),
                                       axis.text.x = element_text(size = 12, angle = 45, hjust = 1, vjust = 1),
                                       axis.text = element_text(size = 10),
                                       plot.background = element_blank(), 
                                       panel.background = element_blank()) +
                                 guides(alpha = "none")),
                    ymin = 0, ymax = 0.9, xmin = 1.12, xmax = 2.1) +
  
  # ---- Zurich column ----
  annotation_custom(ggplotGrob(map_panels[["Zurich"]] + theme(legend.position = "none")),
                  ymin = 1.5, ymax = 2.5, xmin = 2.15, xmax = 3.15) +
  annotation_custom(ggplotGrob(alpha_panels[["Zurich"]] +
                                 theme(axis.text.x = element_blank(), 
                                       axis.title = element_text(size = 14),
                                       strip.text.y = element_text(size = 14),
                                       axis.text.y = element_text(size = 10),
                                       plot.background = element_blank(),
                                       panel.background = element_blank())),
                    ymin = 0.85, ymax = 1.5, xmin = 2.22, xmax = 3.15) +
  annotation_custom(ggplotGrob(beta_panels[["Zurich"]] + 
                                 theme(strip.text = element_blank(), 
                                       axis.title = element_text(size = 14),
                                       axis.text.x = element_text(size = 12, angle = 45, hjust = 1, vjust = 1),
                                       axis.text.y = element_text(size = 10),
                                       plot.background = element_blank(), 
                                       panel.background = element_blank()) + 
                                 guides(alpha = "none")),
                    ymin = 0, ymax = 0.9, xmin = 2.22, xmax = 3.15) +
  coord_cartesian(xlim = c(0, 3.15),
                  ylim = c(0, 3.9),
                  clip = "off",
                  expand = FALSE) + 
  theme_void() + 
  theme(panel.background = element_rect(fill = "white"))

ggsave("figures/fig2.png", height = 10, width = 13)
