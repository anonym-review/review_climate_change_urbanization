library(multcompView)
library(tidyverse)
library(ggpubr)

origin_colors <- c("Native" = "grey70", "Non-native" = "grey20")

# ---- Analysis settings ------------------------------------------------------
origins <- c("Native", "Non-native")

metrics_mean    <- c("Mean annual\ntemperature", "Mean temp.\nwarmest quarter")
metrics_breadth <- c("MAT breadth", "MTWQ breadth")

# -----------------------------------------------------------------------------
# 1. SPECIES DATA
# -----------------------------------------------------------------------------
# NOTE: this figure compares native vs. non-native species only, so no site,
# UGS type, or covariate data is needed - just the thermal niche of each
# species and whether it is native.

# Species in the native community matrix (columns = species; the first column
# is the site ID). Only the header is needed, not the site data.
native.species <- colnames(read.csv("01_raw/native_mat.csv", check.names = F))[-1]

# Thermal niche of each species: lower / upper limit of the temperature range in which the species currently occurs (mat_lo, mat_hi, mtwq_lo, mtwq_hi), and the mean and breadth of that range (mat_mean, mtwq_mean, mat_breadth, mtwq_breadth)
# This can be recreated by exectuting script "extract_gbif.R"
thermal.niche.df <- read.csv("02_processed//thermal_niche_per_species.csv") %>%
  # a species is native if it is in the native community matrix, else non-native
  mutate(origin = ifelse(species %in% native.species, "Native", "Non-native"))

# -----------------------------------------------------------------------------
# 2. NICHE PER ORIGIN
# -----------------------------------------------------------------------------

# ---- 2a. One row per species x metric ---------------------------------------
# `value` = the metric; `value_lo` / `value_hi` = niche limits (only for the two means)
niche.long.df <- thermal.niche.df %>%
  pivot_longer(cols = c(mat_mean, mtwq_mean, mat_breadth, mtwq_breadth),
               names_to = "metric",
               values_to = "value") %>%
  mutate(value_lo = case_when(metric == "mat_mean" ~ mat_lo,
                              metric == "mtwq_mean" ~ mtwq_lo),
         value_hi = case_when(metric == "mat_mean" ~ mat_hi,
                              metric == "mtwq_mean" ~ mtwq_hi),
         metric = recode(metric,
                         mat_mean = "Mean annual\ntemperature",
                         mtwq_mean = "Mean temp.\nwarmest quarter",
                         mat_breadth = "MAT breadth",
                         mtwq_breadth = "MTWQ breadth"),
         origin = factor(origin, levels = origins))

# ---- 2b. Mean per origin x metric --------------------------------------------
niche.summary.df <- niche.long.df %>%
  group_by(origin, metric) %>%
  summarise(value_avg = mean(value,    na.rm = TRUE),
            lo_avg = mean(value_lo, na.rm = TRUE),
            hi_avg = mean(value_hi, na.rm = TRUE))

# ---- 2c. Post-hoc tests: does the metric differ between origins? ------------
# One ANOVA + Tukey test per metric, turned into a compact letter display (origins sharing a letter are not significantly different).

compute_cld_aov <- function(value, group) {

  test.df <- tibble(value = value, group_clean = gsub("-", "_", group))
  
  tukey <- TukeyHSD(aov(value ~ group_clean, data = test.df))$group_clean
  p_values <- setNames(tukey[, "p adj"], rownames(tukey))
  cld.letters <- multcompLetters(p_values)$Letters
  
  tibble(origin = gsub("_", "-", names(cld.letters)), cld = unname(cld.letters))
}

metrics <- distinct(niche.long.df, metric)$metric

cld.list <- list()
for (metric in metrics) {
  
  metric.df <- filter(niche.long.df, metric == !!metric)
  
  cld.list[[metric]] <- compute_cld_aov(metric.df$value, metric.df$origin) %>%
    mutate(metric = metric,
           position = max(metric.df$value, na.rm = TRUE) * 1.2)
}

# Columns: origin, cld, metric, position
cld.df <- bind_rows(cld.list) %>%
  mutate(origin = factor(origin, levels = origins))

# -----------------------------------------------------------------------------
# 3. PLOT
# -----------------------------------------------------------------------------

# ---- A. Niche position ------------------------------------------------------
p1 <- ggplot(filter(niche.long.df, metric %in% metrics_mean),
             aes(x = value, y = metric, color = origin)) +
  geom_point(position = position_jitterdodge(dodge.width = 0.9, seed = 42, jitter.width = 0.85),
             alpha = 0.2, size = 0.5, shape = 16) +
  geom_errorbar(aes(xmin = value_lo, xmax = value_hi),
                lwd = 0.3, width = 0, alpha = 0.1,
                position = position_jitterdodge(dodge.width = 0.9, seed = 42, jitter.width = 0.85)) +
  geom_pointrange(data = filter(niche.summary.df, metric %in% metrics_mean),
                  aes(x = value_avg, xmin  = lo_avg, xmax  = hi_avg, y     = metric, fill  = origin),
                  color = "black", size = 0.8, shape = 21, stroke = 1.5, position = position_dodge(0.9),
                  fatten = 4) +
  geom_text(data = filter(cld.df, metric %in% metrics_mean),
            aes(x = position, y = metric, fill = origin, label = cld),
            position = position_dodge(0.9),
            vjust = 0.1, 
            inherit.aes = FALSE,
            size = 5) +
  scale_color_manual(values = origin_colors) +
  scale_fill_manual(values = origin_colors) +
  labs(y = NULL, x = "Temperature (°C)", fill = "Origin") +
  theme_pubr(base_size = 16) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(size = 14),
        axis.text.x      = element_text(angle = 45, hjust = 1)) +
  guides(color = "none")

# ---- B. Niche breadth -------------------------------------------------------
p2 <- ggplot(filter(niche.long.df, metric %in% metrics_breadth),
             aes(x = value, y = metric, color = origin, fill = origin,
                 group = interaction(origin, metric))) +
  geom_point(position = position_jitterdodge(dodge.width = 0.95, jitter.width = 0.85, seed = 42),
             alpha = 0.1, size = 0.6) +
  geom_boxplot(alpha = 0, outliers = F, width = 0.75, lwd = 1, position = position_dodge(0.95)) +
  geom_text(data = filter(cld.df, metric %in% metrics_breadth),
            aes(x = position, y = metric, group = origin, label = cld),
            color = "black", 
            position = position_dodge(0.9),
            size = 5) +
  scale_color_manual(values = origin_colors) +
  scale_fill_manual(values = origin_colors) +
  labs(x = "Temperature (°C)", y = NULL, fill = "Origin") +
  theme_pubr(base_size = 16) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(size = 14),
        axis.text.x      = element_text(angle = 45, hjust = 1)) +
  guides(color = "none", fill = "none")

ggarrange(p1, p2, labels = c("A", "B"), nrow = 2, align = "hv", common.legend = T)

ggsave("figures/figS9.png", height = 7, width = 7)
