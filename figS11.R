library(dplyr)
library(ggpubr)

# The % of each city covered by each UGS type was modelled against population size (one mixed model per UGS type) and projected to the future.  
# This can be recreated by exectuting script "lulc_change.R"
load("02_processed/lulcc.RData")

type_colors <- c("Allotment" = "#FEC601",
                 "Garden" = "#072AC8",
                 "Park" = "#594F3B",
                 "Real Estate" = "#3DA5D9",
                 "Ruderal" = "#DD403A")

linetype_map <- c("Current growth" = "solid",
                  "High growth" = "dashed",
                  "Low growth" = "dotted")

# -----------------------------------------------------------------------------
# 1. PLOT
# -----------------------------------------------------------------------------

make_panel_city <- function(lulc_type, show_y_label = FALSE) {
  
  col <- type_colors[lulc_type]
  ho  <- observed.city.df %>% filter(ugs_type == lulc_type)
  
  fa  <- fitted.df %>% filter(ugs_type == lulc_type, city != "Consensus")
  
  p <- ggplot() +
    facet_grid(city ~ ugs_type, scales = "free", axes = "all_x", axis.labels = "margins") +
    geom_vline(xintercept = 2025, linetype = "dotted", color = "grey50") +
    # Historical fitted line
    geom_line(data = fa %>% filter(urban_scenario %in% c("Historical", "Current growth")),
              aes(x = year, y = fit, linetype = "Current growth"),
              color = col, lwd = 1) +
    geom_point(data = ho,
               aes(x = year, y = pct_cover),
               color = col, size = 3.5) +
    geom_line(data = fa %>% filter(urban_scenario %in% c("High growth", "Low growth")),
              aes(x = year, y = fit, linetype = urban_scenario),
              color = col, lwd = 1) + 
    scale_linetype_manual(name = "Growth scenario",
                          values = linetype_map,
                          breaks = c("Current growth", "Low growth", "High growth")) +
    scale_y_continuous(labels = \(x) round(x, 1)) +
    labs(x = NULL,
         y = if (show_y_label) "% of urban area" else NULL) +
    theme_pubr(base_size = 16) +
    theme(strip.background = element_blank(),
          strip.text = element_text(size = 16),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          plot.margin = margin(0, 2, 0, 2)) +
    guides(linetype = guide_legend(override.aes = list(color = "black")))
  
  p
}

p1b <- make_panel_city("Allotment", show_y_label = TRUE) + theme(strip.text.y = element_blank())
p2b <- make_panel_city("Garden", show_y_label = FALSE) + theme(strip.text.y = element_blank()) + labs(y = NULL)
p3b <- make_panel_city("Park", show_y_label = FALSE) + theme(strip.text.y = element_blank()) + labs(y = NULL)
p4b <- make_panel_city("Real Estate", show_y_label = FALSE) + theme(strip.text.y = element_blank()) + labs(y = NULL)
p5b <- make_panel_city("Ruderal", show_y_label = FALSE) + labs(y = NULL)

ggarrange(p1b, p2b, p3b, p4b, p5b,
          common.legend = TRUE, 
          widths = c(1.1, 1, 1, 1, 1.1), nrow = 1)

ggsave("figures/figS11.png", height = 7, width = 12)
