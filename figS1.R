library(iNEXT)
library(tidyverse)
library(ggpubr)

set.seed(123)

type_colors <- c("Allotment" = "#FEC601",
                 "Garden" = "#072AC8",
                 "Park" = "#594F3B",
                 "Real Estate" = "#3DA5D9",
                 "Ruderal" = "#DD403A")

# ---- Analysis settings ------------------------------------------------------
n_boot <- 100   # bootstrap replicates used for the confidence intervals

cities <- c("Geneva", "Lugano", "Zurich")
ugs_types <- c("Allotment", "Garden", "Park", "Real Estate", "Ruderal")

# -----------------------------------------------------------------------------
# 1. STUDY SITES
# -----------------------------------------------------------------------------

sites.df <- read.csv("01_raw/sites.csv")

# -----------------------------------------------------------------------------
# 2. SPECIES DATA
# -----------------------------------------------------------------------------

native.mat <- read.csv("01_raw/native_mat.csv", check.names = F) %>% column_to_rownames("ugs")
nonnative.mat <- read.csv("01_raw/nonnative_mat.csv", check.names = F) %>% column_to_rownames("ugs")

# -----------------------------------------------------------------------------
# 3. SPECIES ACCUMULATION CURVES PER ORIGIN x CITY x UGS TYPE
# -----------------------------------------------------------------------------
# An accumulation curve shows how many species we would find in n sites of a UGS type. 
# We use all observed species, separately for native and non-native species.

n.sites.df <- count(sites.df, city, ugs_type, name = "n_sites")

groups.df <- distinct(sites.df, city, ugs_type) # the 15 city x UGS type combinations

# Curves are computed for every whole number of sites up to 1.5 times the largest group (= extrapolation range shown in the figure)
max_size <- ceiling(1.5 * max(n.sites.df$n_sites))

origins <- c("Native", "Non-native")

curves.list <- list()
for (origin in origins) {
  
  if(origin == "Native") {species.mat <- native.mat} else {species.mat <- nonnative.mat}
  
  # ---- 3a. One species x sites matrix per city x UGS type ----------------------
  assemblages.list <- list()
  for (g in seq_len(nrow(groups.df))) {
    
    group_sites <- sites.df$ugs[sites.df$city     == groups.df$city[g] &
                                  sites.df$ugs_type == groups.df$ugs_type[g]]
    
    group.mat <- species.mat[group_sites, , drop = FALSE]
    group.mat <- group.mat[, colSums(group.mat) > 0, drop = FALSE]  # drop species absent from this group
    
    # iNEXT wants species x sites
    if (ncol(group.mat) > 0) { # groups without any species have no curve
      assemblages.list[[paste(groups.df$city[g], groups.df$ugs_type[g], sep = "|")]] <- 1 * t(group.mat > 0)
    }
  }
  
  # ---- 3b. Accumulation curves (q = 0: species richness) -----------------------
  # Bootstrap (n_boot replicates) gives the 95% confidence intervals
  inext.out <- iNEXT(assemblages.list, q = 0, datatype = "incidence_raw",
                     size = 1:max_size, nboot = n_boot)
  
  curves.list[[origin]] <- inext.out$iNextEst$size_based %>%
    transmute(city = str_split_fixed(Assemblage, "\\|", 2)[, 1],
              ugs_type = str_split_fixed(Assemblage, "\\|", 2)[, 2],
              n_sites = t, # number of sites on the curve
              method = Method, # Rarefaction / Observed / Extrapolation
              richness = qD, # expected number of species
              richness_lwr = qD.LCL, # 95% confidence interval
              richness_upr = qD.UCL)
}

curves.df <- bind_rows(curves.list, .id = "origin") %>%
  mutate(origin = factor(origin, levels = origins),
         city = factor(city, levels = cities),
         ugs_type = factor(ugs_type, levels = ugs_types))

# -----------------------------------------------------------------------------
# 4. PLOT
# -----------------------------------------------------------------------------

ggplot(curves.df, aes(x = n_sites, y = richness, colour = ugs_type, fill = ugs_type)) +
  geom_ribbon(aes(ymin = richness_lwr, ymax = richness_upr),
              alpha = 0.2,
              colour = NA) +
  geom_line(data = filter(curves.df, method != "Extrapolation"),
            aes(linetype = "Rarefaction"),
            linewidth = 1) +
  geom_line(data = filter(curves.df, method != "Rarefaction"),
            aes(linetype = "Extrapolation"),
            linewidth = 1) +
  geom_point(data = filter(curves.df, method == "Observed"),
             size = 2.8) +
  facet_grid(origin ~ city, scales = "free") +
  scale_linetype_manual(values = c(Rarefaction = "solid", Extrapolation = "22")) +
  scale_color_manual(values = type_colors) +
  scale_fill_manual(values = type_colors) +
  labs(x = "Number of sites", 
       y = "Species richness",
       linetype = NULL,
       colour = NULL,
       fill = NULL) +
  theme_pubr(base_size = 14) +
  theme(strip.background = element_blank(),
        strip.text = element_text(size = 14))

ggsave("figures/figS1.png", height = 8, width = 12)
