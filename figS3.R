library(tidyverse)
library(ggpubr)

growth_form_colors <- c("Herb" = "#5DCAA5",
                        "Liana" = "#7F77DD",
                        "Shrub" = "#D85A30",
                        "Tree" = "#378ADD")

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

native.mat <- read.csv("01_raw/native_mat.csv", check.names = F) %>% column_to_rownames("ugs")
nonnative.mat <- read.csv("01_raw/nonnative_mat.csv", check.names = F) %>% column_to_rownames("ugs")

# Growth form of each species.
# Species without a growth form, or with a growth form outside the 4 listed above, are left unmatched (NA below) and excluded from the counts.
growth_form.lookup <- read.csv("01_raw/growth_form.csv") %>%
  deframe()   # named vector: species -> growth form

# -----------------------------------------------------------------------------
# 3. % OF SPECIES RICHNESS PER GROWTH FORM, PER SITE
# -----------------------------------------------------------------------------
# For each site: how many of its species are herbs / lianas / shrubs / trees
# (richness per growth form), and what % of the CLASSIFIED species (their sum)
# each growth form represents.

richness_by_growth_form <- function(species.mat, origin_label) {
  
  # growth form of each column (species) of this matrix; NA if unclassified
  growth_form <- growth_form.lookup[match(colnames(species.mat), names(growth_form.lookup))]
  
  presence.mat <- as.matrix(species.mat) > 0
  
  richness.list <- list()
  for (gf in growth_forms) {
    cols <- which(growth_form == gf)                  # columns of this growth form
    richness.list[[gf]] <- rowSums(presence.mat[, cols, drop = FALSE])
  }
  
  as_tibble(richness.list) %>%
    mutate(ugs = rownames(species.mat),
           origin = origin_label,
           total = rowSums(across(all_of(growth_forms))))  # classified species only
}

richness.df <- bind_rows(richness_by_growth_form(native.mat,    "Native"),
                         richness_by_growth_form(nonnative.mat, "Non-native")) %>%
  pivot_longer(all_of(growth_forms), names_to = "growth_form", values_to = "richness_gf") %>%
  # % of the classified species; total == 0 (no classified species at the site) gives NaN, which summarise() below drops via na.rm = TRUE
  mutate(pct = richness_gf / total * 100) %>%
  left_join(sites.df, by = "ugs")

# -----------------------------------------------------------------------------
# 4. SUMMARY: MEAN +/- SD PER UGS TYPE x GROWTH FORM x ORIGIN
# -----------------------------------------------------------------------------

richness.summary.df <- richness.df %>%
  group_by(origin, ugs_type, growth_form) %>%
  summarise(mean_pct = mean(pct, na.rm = TRUE),
            sd_pct = sd(pct,   na.rm = TRUE),
            .groups = "drop") %>%
  mutate(ugs_type = factor(ugs_type, levels = ugs_types),
         growth_form = factor(growth_form, levels = growth_forms))

# -----------------------------------------------------------------------------
# 5. PLOT
# -----------------------------------------------------------------------------

growth_form_labels <- c("Herb" = "Herbs", "Liana" = "Liana", "Shrub" = "Shrubs", "Tree" = "Trees")

ggplot(richness.summary.df,
       aes(x = ugs_type, y = mean_pct, fill = growth_form)) +
  geom_col(position = position_stack(), width = 0.7) +
  facet_wrap(~ origin) +
  scale_fill_manual(values = growth_form_colors, labels = growth_form_labels) +
  labs(x = NULL, y = "Mean % of species richness", fill = NULL) +
  theme_pubr(base_size = 16) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(size = 16), 
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

ggsave("figures/figS3.png", height = 5, width = 8)
