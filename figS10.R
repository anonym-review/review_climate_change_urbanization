library(multcompView)
library(tidyverse)
library(ggpubr)

growth_form_colors <- c("Herb"  = "#5DCAA5",
                        "Liana" = "#7F77DD",
                        "Shrub" = "#D85A30",
                        "Tree"  = "#378ADD")

# ---- Analysis settings ------------------------------------------------------
growth_forms <- c("Herb", "Liana", "Shrub", "Tree")

# -----------------------------------------------------------------------------
# 1. SPECIES DATA
# -----------------------------------------------------------------------------

# Thermal niche of each species: lower / upper limit of the temperature range in which the species currently occurs.
# This can be recreated by exectuting script "extract_gbif.R"
thermal.niche.df <- read.csv("02_processed/thermal_niche_per_species.csv")

# Species in the native community matrix (columns = species; the first column is the site ID). Only the header is needed, not the site data.
native.species <- colnames(read.csv("01_raw/native_mat.csv", check.names = F, nrows = 1))[-1]

# Growth form of each species.
trait.df <- read.csv("01_raw/growth_form.csv")

thermal.niche.df <- thermal.niche.df %>%
  mutate(origin = ifelse(species %in% native.species, "Native", "Non-native")) %>% # a species is native if it is in the native community matrix, else non-native
  inner_join(trait.df, # add the growth form (species without trait information are dropped)
             by = "species") %>%
  mutate(growth_form = factor(str_to_title(growth_form), levels = growth_forms))

# -----------------------------------------------------------------------------
# 2. NICHE PER GROWTH FORM
# -----------------------------------------------------------------------------

# ---- 2a. One row per species x metric ---------------------------------------
niche.long.df <- thermal.niche.df %>%
  pivot_longer(cols = c(mat_mean, mtwq_mean, mat_breadth, mtwq_breadth),
               names_to = "metric",
               values_to = "value") %>%
  mutate(value_lo = case_when(metric == "mat_mean"  ~ mat_lo,
                              metric == "mtwq_mean" ~ mtwq_lo),
         value_hi = case_when(metric == "mat_mean"  ~ mat_hi,
                              metric == "mtwq_mean" ~ mtwq_hi),
         metric   = recode(metric,
                           mat_mean = "Mean annual\ntemperature",
                           mtwq_mean = "Mean temp.\nwarmest quarter",
                           mat_breadth = "MAT breadth",
                           mtwq_breadth = "MTWQ breadth"))

# ---- 2b. Mean per origin x growth form x metric ------------------------------
niche.summary.df <- niche.long.df %>%
  group_by(origin, growth_form, metric) %>%
  summarise(value_avg = mean(value,    na.rm = TRUE),
            lo_avg = mean(value_lo, na.rm = TRUE),
            hi_avg = mean(value_hi, na.rm = TRUE))

# ---- 2c. Post-hoc tests: which growth forms differ? -------------------------
# One ANOVA + Tukey test per origin x metric, turned into a compact letter display (growth forms sharing a letter are not significantly different).
tests.df <- distinct(niche.long.df, origin, metric)

cld.list <- list()
for (i in seq_len(nrow(tests.df))) {
  
  test <- tests.df[i, ]
  test.df <- niche.long.df %>%
    filter(origin == test$origin, metric == test$metric) %>%
    droplevels()                                            # drop growth forms absent from this group
  
  # ANOVA + Tukey post-hoc test: adjusted p-value of every pair of growth forms
  tukey <- TukeyHSD(aov(value ~ growth_form, data = test.df))$growth_form
  p_values <- setNames(tukey[, "p adj"], rownames(tukey))
  cld.letters <- multcompLetters(p_values)$Letters
  
  cld.list[[i]] <- tibble(origin = test$origin,
                          metric = test$metric,
                          growth_form = factor(names(cld.letters), levels = growth_forms),
                          cld = unname(cld.letters),
                          position = max(test.df$value, na.rm = TRUE) * 1.2)
}

# Columns: origin, metric, growth_form, cld, position
cld.df <- bind_rows(cld.list)

# -----------------------------------------------------------------------------
# 3. PLOT
# -----------------------------------------------------------------------------

metrics_mean <- c("Mean annual\ntemperature", "Mean temp.\nwarmest quarter")
metrics_breadth <- c("MAT breadth", "MTWQ breadth")

# ---- A. Niche position ------------------------------------------------------
p1 <- ggplot(filter(niche.long.df, metric %in% metrics_mean),
             aes(x = value, y = metric, color = growth_form)) +
  geom_point(position = position_jitterdodge(dodge.width = 0.9, seed = 42, jitter.width = 0.85),
             alpha = 0.2, size = 0.5, shape = 16) +
  geom_errorbar(aes(xmin = value_lo, xmax = value_hi),
                lwd = 0.3, width = 0, alpha = 0.1,
                position = position_jitterdodge(dodge.width = 0.9, seed = 42, jitter.width = 0.85)) +
  geom_pointrange(data = filter(niche.summary.df, metric %in% metrics_mean),
                  aes(x = value_avg, xmin  = lo_avg, xmax  = hi_avg, y = metric, fill = growth_form),
                  color = "black",
                  size = 0.8, shape = 21, stroke = 1.5, position = position_dodge(0.9),
                  fatten = 4) +
  ## Post-hoc letters
  geom_text(data = filter(cld.df, metric %in% metrics_mean),
            aes(x = position, y = metric, group = interaction(growth_form, metric), label = cld),
            position = position_dodge(0.9),
            vjust = 0.1, 
            inherit.aes = FALSE,
            size = 5) +
  facet_wrap( ~ origin, scales = "free_x", ncol = 2) +
  scale_color_manual(values = growth_form_colors) +
  scale_fill_manual(values = growth_form_colors) +
  labs(y = NULL, x = "Temperature (°C)", fill = "Growth form") +
  theme_pubr(base_size = 16) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(size = 14)) +
  guides(color = "none")

# ---- B. Niche breadth -------------------------------------------------------
p2 <- ggplot(filter(niche.long.df, metric %in% metrics_breadth),
             aes(x = value, y = metric, color = growth_form, fill = growth_form,
                 group = interaction(growth_form, metric))) +
  geom_point(position = position_jitterdodge(dodge.width = 0.95, jitter.width = 0.85, seed = 42),
             alpha = 0.1, size = 0.6) +
  geom_boxplot(alpha = 0, outliers = F, width = 0.75, lwd = 1, position = position_dodge(0.95)) +
  geom_text(data = filter(cld.df, metric %in% metrics_breadth),
            aes(x = position, y = metric, group = growth_form, label = cld),
            color = "black", 
            position = position_dodge(0.9),
            size = 5) +
  facet_wrap( ~ origin, scales = "free_x", ncol = 2) +
  scale_color_manual(values = growth_form_colors) +
  scale_fill_manual(values = growth_form_colors) +
  labs(x = "Temperature (°C)", y = NULL, fill = "Growth form") +
  theme_pubr(base_size = 16) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(size = 14)) +
  guides(color = "none", fill = "none")

ggarrange(p1, p2, labels = c("A", "B"), nrow = 2, align = "hv", common.legend = T)

ggsave("figures/figS10.png", height = 7, width = 7)
