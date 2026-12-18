library(vegan)
library(lme4)
library(emmeans)
library(multcomp)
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

# -----------------------------------------------------------------------------
# 1. STUDY SITES
# -----------------------------------------------------------------------------

sites.df <- read.csv("01_raw/sites.csv")

# -----------------------------------------------------------------------------
# 2. SPECIES DATA
# -----------------------------------------------------------------------------

native.mat <- read.csv("01_raw/native_mat.csv", check.names = F)
nonnative.mat <- read.csv("01_raw/nonnative_mat.csv", check.names = F) 

# -----------------------------------------------------------------------------
# 3. SPECIES RICHNESS PER SITE
# -----------------------------------------------------------------------------

richness_from_mat <- function(mat, origin) {
  tibble(ugs = mat$ugs,
         richness = specnumber(select(mat, -ugs)),
         origin = origin)
}

richness.df <- bind_rows(richness_from_mat(native.mat, "Native"),
                         richness_from_mat(nonnative.mat, "Non-native")) %>%
  left_join(sites.df, by = "ugs") %>%
  mutate(origin = factor(origin, levels = c("Native", "Non-native")),
         ugs_type = factor(ugs_type, levels = ugs_types))

# -----------------------------------------------------------------------------
# 4. DIFFERENCES BETWEEN UGS TYPES (GLMM + POST-HOC)
# -----------------------------------------------------------------------------
# One negative-binomial GLMM per origin: richness ~ UGS type + random intercept for city. 
# Estimated marginal means and BH-adjusted pairwise comparisons give a compact letter display per UGS type.

origins <- levels(richness.df$origin)

cld.list <- list()
for (origin in origins) {
  
  model <- glmer.nb(richness ~ ugs_type + (1 | city),
                    data = richness.df %>% filter(origin == origin))
  
  emm <- emmeans(model, ~ ugs_type)
  cld.out <- cld(emm, adjust = "BH", Letters = letters)
  
  cld.list[[origin]] <- tibble(origin = origin,
                               ugs_type = cld.out$ugs_type,
                               cld = cld.out$.group)
}

cld.df <- bind_rows(cld.list) %>%
  mutate(origin = factor(origin, levels = origins),
         ugs_type = factor(ugs_type, levels = ugs_types),
         y_position = 1.1 * max(richness.df$richness))

# -----------------------------------------------------------------------------
# 5. PLOT
# -----------------------------------------------------------------------------

ggplot(richness.df, aes(y = richness, x = ugs_type, color = ugs_type, fill = ugs_type, shape = city, group = ugs_type)) + 
  geom_boxplot(alpha = 0.3, width = 0.5, outliers = F, show.legend = FALSE) +
  geom_point(position = position_jitter(0.15), size = 2, alpha = 0.5) +
  geom_text(data = filter(cld.df, origin != "All"),
            aes(x = ugs_type, y = y_position, label = cld),
            inherit.aes = FALSE,
            hjust = 0.8,
            size = 5.5) +
  facet_wrap(~ origin) + 
  labs(x = NULL, y = "Species richness", shape = "City") + 
  scale_color_manual(values = type_colors) + 
  scale_fill_manual(values = type_colors) + 
  theme_pubclean(base_size = 16) + 
  theme(strip.background = element_blank(), 
        strip.text = element_text(size = 16)) + 
  guides(fill = "none", color = "none")

ggsave("figures/figS2.png", height = 6, width = 10)
