library(multcompView)
library(tidyverse)
library(ggpubr)

type_colors <- c("Allotment" = "#FEC601",
                 "Garden" = "#072AC8",
                 "Park" = "#594F3B",
                 "Real Estate" = "#3DA5D9",
                 "Ruderal" = "#DD403A")

# ---- Analysis settings ------------------------------------------------------
cities <- c("Geneva", "Lugano", "Zurich")
ugs_types <- c("Allotment", "Garden", "Park", "Real Estate", "Ruderal")
growth_forms <- c("Herb", "Liana", "Shrub", "Tree")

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

# Growth form of each species 
growth_form.lookup <- read.csv("01_raw/growth_form.csv") %>% 
  deframe()   # named vector: species -> growth form

native.mat <- read.csv("01_raw/native_mat.csv", check.names = F) %>% column_to_rownames("ugs")
nonnative.mat <- read.csv("01_raw/nonnative_mat.csv", check.names = F) %>% column_to_rownames("ugs")

# -----------------------------------------------------------------------------
# 3. COMMUNITY-WEIGHTED THERMAL NICHE BREADTH PER SITE x GROWTH FORM
# -----------------------------------------------------------------------------
# For each site x growth form: among the species present of that growth form with a known thermal niche, the mean (and SD) of their MAT breadth and MTWQ breadth.
# Species with no known growth form or no known niche are excluded. 

compute_site_growth_thermal <- function(species.mat) {
  species.mat %>%
    as.data.frame() %>%
    rownames_to_column("ugs") %>%
    pivot_longer(-ugs, names_to = "species", values_to = "present") %>%
    filter(present > 0) %>%
    mutate(growth_form = growth_form.lookup[species]) %>%
    filter(!is.na(growth_form)) %>%
    left_join(thermal.niche.df, by = "species") %>%
    filter(!is.na(mat_breadth)) %>%
    group_by(ugs, growth_form) %>%
    summarise(n_species = n(),
              mat_breadth_mean = mean(mat_breadth,  na.rm = TRUE),
              mat_breadth_sd = sd(mat_breadth,  na.rm = TRUE),
              mtwq_breadth_mean = mean(mtwq_breadth, na.rm = TRUE),
              mtwq_breadth_sd = sd(mtwq_breadth, na.rm = TRUE))
}

species.mat.list <- list("Native" = native.mat, "Non-native" = nonnative.mat)

site_thermal.list <- list()
for (origin in names(species.mat.list)) {
  site_thermal.list[[origin]] <- compute_site_growth_thermal(species.mat.list[[origin]]) %>%
    mutate(origin = origin)
}

site_thermal.df <- bind_rows(site_thermal.list) %>%
  left_join(sites.df, by = "ugs") %>%
  mutate(origin = factor(origin, levels = names(species.mat.list)),
         growth_form = factor(growth_form, levels = growth_forms),
         ugs_type = factor(ugs_type, levels = ugs_types)) %>%
  as.data.frame()

# -----------------------------------------------------------------------------
# 4. DIFFERENCES BETWEEN UGS TYPES (PAIRWISE WILCOXON + POST-HOC LETTERS)
# -----------------------------------------------------------------------------
# One set of pairwise Wilcoxon tests (BH-adjusted) per origin x growth form, turned into a compact letter display (UGS types sharing a letter are not significantly different). 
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

# One combination per origin x growth form actually present in the data
cld_groups.df <- dplyr::distinct(site_thermal.df, origin, growth_form) 

make_cld_df <- function(metric_col) {
  
  cld.list <- list()
  for (i in seq_len(nrow(cld_groups.df))) {
    
    grp <- cld_groups.df[i, ]
    sub.df <- filter(site_thermal.df, origin == grp$origin, growth_form == grp$growth_form)
    
    cld.list[[i]] <- compute_cld_wilcox(sub.df[[metric_col]], sub.df$ugs_type) %>%
      mutate(origin = grp$origin, growth_form = grp$growth_form)
  }
  
  # y_position: same height across every panel (as in the original figure)
  sd_col <- sub(pattern = "_mean$", replacement = "_sd", metric_col)
  y_max <- max(site_thermal.df[[metric_col]] + site_thermal.df[[sd_col]], na.rm = TRUE)
  
  bind_rows(cld.list) %>%
    mutate(origin = factor(origin, levels = levels(site_thermal.df$origin)),
           growth_form = factor(growth_form, levels = growth_forms),
           ugs_type = factor(ugs_type, levels = ugs_types),
           y_position  = 1.05 * y_max)
}

mat.cld.df <- make_cld_df("mat_breadth_mean")
mtwq.cld.df <- make_cld_df("mtwq_breadth_mean")

# -----------------------------------------------------------------------------
# 5. PLOT
# -----------------------------------------------------------------------------

plot_thermal <- function(response_var, cld.df, y_label) {
  
  sd_var <- sub(pattern = "_mean$", replacement = "_sd", response_var)
  
  ggplot(site_thermal.df, aes(x = ugs_type, y = .data[[response_var]], fill = ugs_type, color = ugs_type)) +
    geom_point(position = position_jitterdodge(dodge.width = 1.2, jitter.width = 1.15, seed = 1),
               size = 2, alpha = 0.3) +
    geom_errorbar(aes(ymin = .data[[response_var]] - .data[[sd_var]],
                      ymax = .data[[response_var]] + .data[[sd_var]]),
                  position = position_jitterdodge(dodge.width = 1.2, jitter.width = 1.15, seed = 1),
                  width = 0, lwd = 0.5, alpha = 0.2) +
    stat_summary(fun = mean,
                 fun.min = function(x) mean(x) - sd(x),
                 fun.max = function(x) mean(x) + sd(x),
                 geom = "pointrange", color = "black",
                 shape = 21, size = 0.8, linewidth = 1.5) +
    geom_text(data = cld.df,
              aes(x = ugs_type, y = y_position, label = cld),
              inherit.aes = FALSE, size = 5) +
    facet_grid(origin ~ growth_form) +
    scale_color_manual(values = type_colors) +
    scale_fill_manual(values  = type_colors) +
    labs(x = NULL, y = y_label) +
    theme_pubr(base_size = 16) +
    theme(strip.background = element_blank(),
          strip.text       = element_text(size = 14)) +
    guides(fill = "none", color = "none")
}

p_mat  <- plot_thermal("mat_breadth_mean",  mat.cld.df,  "Community mean MAT breadth")
p_mtwq <- plot_thermal("mtwq_breadth_mean", mtwq.cld.df, "Community mean MTWQ breadth")

ggarrange(p_mat + theme(axis.text.x = element_blank()), 
          p_mtwq + theme(strip.text.x = element_blank(), 
                         axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)), 
          heights = c(0.7, 1), 
          align = "v", 
          nrow = 2)

ggsave("figures/figS8.png", height = 10, width = 10)
