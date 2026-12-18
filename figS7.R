library(lme4)
library(lmerTest)
library(multcompView)
library(tidyverse)
library(ggpubr)

type_colors <- c("Allotment" = "#FEC601",
                 "Garden" = "#072AC8",
                 "Park" = "#594F3B",
                 "Real Estate" = "#3DA5D9",
                 "Ruderal" = "#DD403A")

# ---- Analysis settings ------------------------------------------------------
cities    <- c("Geneva", "Lugano", "Zurich")
ugs_types <- c("Allotment", "Garden", "Park", "Real Estate", "Ruderal")

# -----------------------------------------------------------------------------
# 1. STUDY SITES
# -----------------------------------------------------------------------------

sites.df <- read.csv("01_raw/sites.csv")

# -----------------------------------------------------------------------------
# 2. SPECIES DATA
# -----------------------------------------------------------------------------

# Thermal niche of each species: lower / upper limit and mean of the temperature range in which the species currently occurs, and its breadth (mat_lo, mat_hi, mat_mean, mat_breadth, mtwq_lo, mtwq_hi, mtwq_mean, mtwq_breadth)
# This can be recreated by exectuting script "extract_gbif.R"
thermal.niche.df <- read.csv("02_processed/thermal_niche_per_species.csv")

native.mat <- read.csv("01_raw/native_mat.csv", check.names = F) 
nonnative.mat <- read.csv("01_raw/nonnative_mat.csv", check.names = F) 

# -----------------------------------------------------------------------------
# 3. COMMUNITY-WEIGHTED THERMAL NICHE BREADTH PER SITE
# -----------------------------------------------------------------------------
# For each site: among the species present that have a known thermal niche,
# the mean (and SD) of their MAT breadth and MTWQ breadth, plus the mean of
# their niche position (mat_mean/mat_lo/mat_hi, mtwq_mean/mtwq_lo/mtwq_hi).
# Species without a known niche (mat_breadth is NA) are excluded.

compute_site_thermal <- function(species.mat) {
  species.mat %>%
    as.data.frame() %>%
    # rownames_to_column("ugs") %>%
    pivot_longer(-ugs, names_to = "species", values_to = "present") %>%
    filter(present > 0) %>%
    left_join(thermal.niche.df, by = "species") %>%
    filter(!is.na(mat_breadth)) %>%
    group_by(ugs) %>%
    summarise(n_species = n(),
              mat_breadth_mean = mean(mat_breadth, na.rm = TRUE),
              mat_breadth_sd = sd(mat_breadth, na.rm = TRUE),
              mtwq_breadth_mean = mean(mtwq_breadth, na.rm = TRUE),
              mtwq_breadth_sd = sd(mtwq_breadth, na.rm = TRUE))
}

species.mat.list <- list("Native" = native.mat, "Non-native" = nonnative.mat)

site_thermal.list <- list()
for (origin in names(species.mat.list)) {
  site_thermal.list[[origin]] <- compute_site_thermal(species.mat.list[[origin]]) %>%
    mutate(origin = origin)
}

site_thermal.df <- bind_rows(site_thermal.list) %>%
  left_join(sites.df, by = "ugs") %>%
  mutate(origin = factor(origin, levels = names(species.mat.list)),
         ugs_type = factor(ugs_type, levels = ugs_types))

# -----------------------------------------------------------------------------
# 4. MIXED MODELS (PRINTED TO CONSOLE)
# -----------------------------------------------------------------------------
# One model per origin: does MAT breadth depend on UGS type, after accounting for the number of species at the site (log-scaled) and a random city effect?

summary(lmer(mat_breadth_mean ~ ugs_type + log(n_species) + (1 | city),
             data = site_thermal.df %>% filter(origin == "Native")))
summary(lmer(mat_breadth_mean ~ ugs_type + log(n_species) + (1 | city),
             data = site_thermal.df %>% filter(origin == "Non-native")))

# -----------------------------------------------------------------------------
# 5. DIFFERENCES BETWEEN UGS TYPES (PAIRWISE WILCOXON + POST-HOC LETTERS)
# -----------------------------------------------------------------------------
# One set of pairwise Wilcoxon tests (BH-adjusted) per origin, turned into a compact letter display (UGS types sharing a letter are not significantly different). 
# Used for both MAT breadth and MTWQ breadth below.

compute_cld_wilcox <- function(value, group) {
  
  pw <- pairwise.wilcox.test(value, group, p.adjust.method = "BH")
  p_mat <- pw$p.value
  
  # multcompLetters() expects a named vector "A-B" = p-value
  p_vec <- as.vector(p_mat)
  names(p_vec) <- apply(expand.grid(rownames(p_mat), colnames(p_mat)), 1, paste, collapse = "-")
  p_vec <- p_vec[!is.na(p_vec)]   # the upper triangle of a pairwise test matrix is NA
  
  letters_out <- multcompLetters(p_vec)$Letters
  tibble(ugs_type = names(letters_out), cld = letters_out)
}

make_cld_df <- function(metric_col) {
  cld.list <- list()
  for (origin in levels(site_thermal.df$origin)) {
    sub.df <- filter(site_thermal.df, origin == !!origin)
    cld.list[[origin]] <- compute_cld_wilcox(sub.df[[metric_col]], sub.df$ugs_type) %>%
      mutate(origin = origin)
  }
  bind_rows(cld.list) %>%
    mutate(origin = factor(origin, levels = levels(site_thermal.df$origin)),
           ugs_type = factor(ugs_type, levels = ugs_types))
}

# y_position: same height across origins (as in the original figure)
mat.cld.df <- make_cld_df("mat_breadth_mean") %>%
  mutate(y_position = 1.05 * max(site_thermal.df$mat_breadth_mean + site_thermal.df$mat_breadth_sd, na.rm = TRUE))

mtwq.cld.df <- make_cld_df("mtwq_breadth_mean") %>%
  mutate(y_position = 1.05 * max(site_thermal.df$mtwq_breadth_mean + site_thermal.df$mtwq_breadth_sd, na.rm = TRUE))

# -----------------------------------------------------------------------------
# 6. PLOT
# -----------------------------------------------------------------------------

# ---- A. MAT breadth ---------------------------------------------------------
p1 <- ggplot(site_thermal.df,
             aes(x = ugs_type, y = mat_breadth_mean, fill = ugs_type, color = ugs_type)) +
  geom_point(position = position_jitterdodge(dodge.width = 1.2, jitter.width = 1.15, seed = 1),
             size = 2, alpha = 0.3) +
  geom_errorbar(aes(ymin = mat_breadth_mean - mat_breadth_sd, ymax = mat_breadth_mean + mat_breadth_sd),
                position = position_jitterdodge(dodge.width = 1.2, jitter.width = 1.15, seed = 1),
                width = 0, lwd = 0.5, alpha = 0.2) +
  stat_summary(fun = mean,
               fun.min = function(x) mean(x) - sd(x),
               fun.max = function(x) mean(x) + sd(x),
               geom = "pointrange",
               color = "black",
               shape = 21,
               size = 0.8, linewidth = 1.5) +
  geom_text(data = mat.cld.df,
            aes(x = ugs_type, y = y_position, label = cld),
            inherit.aes = FALSE,
            size = 5) +
  facet_wrap( ~ origin) +
  scale_color_manual(values = type_colors) + 
  scale_fill_manual(values = type_colors) + 
  labs(x = NULL, y = "Community-weighted\nmean MAT breadth") +
  theme_pubr(base_size = 16) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(size = 14),
        axis.text.x      = element_blank(),
        legend.position  = "right") +
  guides(fill = "none", color = "none")

# ---- B. MTWQ breadth --------------------------------------------------------
p2 <- ggplot(site_thermal.df,
             aes(x = ugs_type, y = mtwq_breadth_mean, fill = ugs_type, color = ugs_type)) +
  geom_point(position = position_jitterdodge(dodge.width = 1.2, jitter.width = 1.15, seed = 1),
             size = 2, alpha = 0.3) +
  geom_errorbar(aes(ymin = mtwq_breadth_mean - mtwq_breadth_sd, ymax = mtwq_breadth_mean + mtwq_breadth_sd),
                position = position_jitterdodge(dodge.width = 1.2, jitter.width = 1.15, seed = 1),
                width = 0, lwd = 0.5, alpha = 0.2) +
  stat_summary(fun = mean,
               fun.min = function(x) mean(x) - sd(x),
               fun.max = function(x) mean(x) + sd(x),
               geom = "pointrange",
               shape = 21,
               color = "black",
               size = 0.8, linewidth = 1.5) +
  geom_text(data = mtwq.cld.df,
            aes(x = ugs_type, y = y_position, label = cld),
            inherit.aes = FALSE,
            size = 5) +
  facet_wrap( ~ origin) +
  scale_color_manual(values = type_colors) + 
  scale_fill_manual(values = type_colors) + 
  labs(x = NULL, y = "Community-weighted\nmean MTWQ breadth") +
  theme_pubr(base_size = 16) +
  theme(strip.background = element_blank(),
        strip.text       = element_blank(),
        axis.text.x      = element_text(angle = 45, hjust = 1),
        legend.position  = "right") +
  guides(fill = "none", color = "none")

ggarrange(p1, p2, nrow = 2)

ggsave("figures/figS7.png", height = 8, width = 8)
