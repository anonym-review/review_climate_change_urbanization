library(adespatial)
library(lme4)
library(emmeans)
library(multcomp)
library(tidyverse)
library(ggpubr)

set.seed(123)   # LCBD p-values come from a permutation test (nperm below)

type_colors <- c("Allotment" = "#FEC601",
                 "Garden" = "#072AC8",
                 "Park" = "#594F3B",
                 "Real Estate" = "#3DA5D9",
                 "Ruderal" = "#DD403A")

# ---- Analysis settings ------------------------------------------------------
n_perm <- 999   # permutations used for the LCBD significance test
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
# 3. LCBD PER SITE, COMPUTED SEPARATELY FOR EACH CITY x ORIGIN
# -----------------------------------------------------------------------------

calculate_lcbd <- function(species.mat) {
  beta.out <- beta.div(species.mat, method = "hellinger", nperm = n_perm)
  tibble(ugs = rownames(species.mat),
         LCBD = beta.out$LCBD,
         p.LCBD = beta.out$p.LCBD,
         p.adj = beta.out$p.adj)
}

species.mat.list <- list("Native" = native.mat, "Non-native" = nonnative.mat)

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
# 4. DIFFERENCES BETWEEN UGS TYPES (MIXED MODEL + POST-HOC)
# -----------------------------------------------------------------------------
# One mixed model per origin: LCBD ~ UGS type + random intercept for city.
# Estimated marginal means and BH-adjusted pairwise comparisons give a compact letter display per UGS type.

origins <- levels(beta.df$origin)

cld.list <- list()
for (origin in origins) {
  
  model <- lmer(LCBD ~ ugs_type + (1 | city),
                data = filter(beta.df, origin == !!origin))
  
  emm <- emmeans(model, ~ ugs_type)
  cld.out <- cld(emm, adjust = "BH", Letters = letters)
  
  cld.list[[origin]] <- tibble(origin = origin,
                               ugs_type = cld.out$ugs_type,
                               cld = cld.out$.group)
}

cld.df <- bind_rows(cld.list) %>%
  mutate(origin = factor(origin, levels = origins),
         ugs_type = factor(ugs_type, levels = ugs_types),
         y_position = 1.05 * max(beta.df$LCBD))

# -----------------------------------------------------------------------------
# 5. PLOT
# -----------------------------------------------------------------------------

ggplot(filter(beta.df, origin != "All"), 
       aes(x = ugs_type, y = LCBD, color = ugs_type, fill = ugs_type, shape = city, group = ugs_type)) + 
  geom_boxplot(alpha = 0.3, width = 0.5, outliers = F, show.legend = F) +
  geom_point(aes(alpha = sign), position = position_jitter(0.15), size = 2) + 
  geom_text(data = filter(cld.df, origin != "All"),
            aes(x = ugs_type, y = y_position, label = cld),
            inherit.aes = FALSE,
            size = 5) +
  facet_wrap(~ origin) +
  labs(x = NULL, alpha = "p-LCBD", shape = "City") + 
  scale_color_manual(values = type_colors) + 
  scale_fill_manual(values = type_colors) + 
  scale_alpha_manual(values = c("Significant" = 1, "Non-significant" = 0.3)) + 
  theme_pubclean(base_size = 16) + 
  theme(strip.background = element_blank(), 
        strip.text = element_text(size = 16)) + 
  guides(fill = "none", color = "none")

ggsave("figures/figS4.png", height = 6, width = 10)
