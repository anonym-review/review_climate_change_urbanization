library(dplyr)
library(ggpubr)

# The % of each city covered by each UGS type was modelled against population size (one mixed model per UGS type) and projected to the future.  
# This can be recreated by exectuting script "lulc_change.R"
load("02_processed/lulcc.RData")

color_map <- c("Allotment" = "#FEC601",
               "Garden" = "#072AC8",
               "Park" = "#594F3B",
               "Real Estate" = "#3DA5D9",
               "Ruderal" = "#DD403A")

linetype_map <- c("Current growth" = "solid",
                  "High growth" = "dashed",
                  "Low growth" = "dotted")

# -----------------------------------------------------------------------------
# 1. PREDICTED COVER FOR THE HISTORICAL AND PROJECTED POPULATION
# -----------------------------------------------------------------------------

observed.consensus.df <- observed.city.df %>%
  group_by(ugs_type, year) %>%
  summarise(pct_cover = mean(pct_cover),
            total_pop = mean(total_pop),
            .groups = "drop") %>%
  mutate(city = "Consensus")

observed.df <- bind_rows(observed.city.df, observed.consensus.df) %>%
  filter(city == "Consensus")

# The historical fit and the "Current growth" projection form ONE continuous line
line.df <- fitted.df %>%
  filter(city == "Consensus") %>%
  mutate(line_type = if_else(urban_scenario == "Historical", "Current growth", urban_scenario))

# -----------------------------------------------------------------------------
# 2. MODEL ANNOTATION LABELS
# -----------------------------------------------------------------------------
model.labels.df <- growth.stats.df %>%
  select(ugs_type, r2_marginal, p_slope) %>%
  mutate(label = paste0("R\u00b2m = ", round(r2_marginal, 2),
                        "\np = ", ifelse(p_slope < 0.001, "<0.001", round(p_slope, 3))),
         label_x = if_else(ugs_type %in% c("Park", "Real Estate"), -Inf, Inf),
         label_hjust = if_else(ugs_type %in% c("Park", "Real Estate"), -0.1, 1.1))

# -----------------------------------------------------------------------------
# 3. PLOT
# -----------------------------------------------------------------------------
ggplot() +
  facet_wrap(~ ugs_type, nrow = 1, scales = "free_y") +
  geom_vline(xintercept = baseline_year, linetype = "dotted", colour = "grey50") +
  geom_line(data = line.df,
            aes(x = year, y = fit, colour = ugs_type, linetype = line_type, group = line_type),
            linewidth = 1) +
  geom_point(data = observed.df,
             aes(x = year, y = pct_cover, colour = ugs_type),
             size = 3.5) +
  geom_text(data = model.labels.df,
            aes(x = label_x, y = Inf, label = label, hjust = label_hjust, colour = ugs_type),
            vjust = 1.2, size = 4.5, show.legend = FALSE) +
  scale_colour_manual(values = color_map, guide = "none") +
  scale_fill_manual(values = color_map, guide = "none") +
  scale_linetype_manual(name   = "Growth scenario",
                        values = linetype_map,
                        breaks = c("Current growth", "Low growth", "High growth")) +
  scale_y_continuous(labels = \(x) round(x, 1)) +
  scale_x_continuous(breaks = c(2000, 2025, 2050)) +
  labs(x = NULL, y = "% of urban area") +
  theme_pubr(base_size = 18) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(size = 18),
        axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.margin      = margin(0, 2, 0, 2)) +
  guides(linetype = guide_legend(override.aes = list(colour = "black")))

ggsave("figures/fig4.png", height = 4.5, width = 16)
