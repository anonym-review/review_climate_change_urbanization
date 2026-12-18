library(vegan)
library(tidyverse)
library(ggpubr)

type_colors <- c("Allotment" = "#FEC601",
                 "Garden" = "#072AC8",
                 "Park" = "#594F3B",
                 "Real Estate" = "#3DA5D9",
                 "Ruderal" = "#DD403A")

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
# 3. PCoA + PERMANOVA PER ORIGIN (ALL CITIES POOLED)
# -----------------------------------------------------------------------------
# For each origin (native / non-native): 
#  - reduce the Bray-Curtis dissimilarity between sites to 2 axes (PCoA)
#  - test with a PERMANOVA whether UGS type explains a significant share of that compositional variance.

run_pcoa <- function(species.mat) {
  
  # Sites with no species at all cannot enter a Bray-Curtis distance matrix
  species.mat <- species.mat[rowSums(species.mat) > 0, , drop = FALSE]
  
  # Site metadata
  site.meta.df <- sites.df[match(rownames(species.mat), sites.df$ugs), ]
  
  dist.mat <- vegdist(species.mat, method = "bray")
  pcoa.out <- cmdscale(dist.mat, k = 2, eig = TRUE)
  
  # % of the total variance explained by each of the 2 axes shown in the plot
  pct.explained <- round(pcoa.out$eig / sum(pcoa.out$eig[pcoa.out$eig > 0]) * 100, 1)
  
  scores.df <- as.data.frame(pcoa.out$points)
  colnames(scores.df) <- c("axis1", "axis2")
  scores.df$ugs_type <- site.meta.df$ugs_type
  scores.df$city <- site.meta.df$city
  
  # Does composition differ between UGS types?
  permanova.out <- adonis2(dist.mat ~ ugs_type, data = site.meta.df)
  
  list(scores = scores.df, pct_explained = pct.explained, permanova = permanova.out)
}

pcoa.list <- list("Native" = run_pcoa(native.mat), "Non-native" = run_pcoa(nonnative.mat))

# -----------------------------------------------------------------------------
# 4. PLOT
# -----------------------------------------------------------------------------

# PERMANOVA result as a text label, placed in the panel's top-right corner
get_perm_label <- function(pcoa.out) {
  p_value <- pcoa.out$permanova$`Pr(>F)`[1]
  r2 <- pcoa.out$permanova$R2[1]
  paste0("PERMANOVA\nR\u00b2 = ", round(r2, 2), "\np = ", signif(p_value, 3))
}

make_pcoa_plot <- function(origin_label) {
  
  pcoa.out <- pcoa.list[[origin_label]]
  
  ggplot(mutate(pcoa.out$scores, origin = origin_label),
         aes(x = axis1, y = axis2, fill = ugs_type)) +
    geom_point(aes(shape = city, color = ugs_type)) +
    stat_ellipse(geom = "polygon", alpha = 0.1) +
    annotate("text", x = Inf, y = Inf, label = get_perm_label(pcoa.out),
             hjust = 1.1, vjust = 1.1, size = 5) +
    facet_wrap(~ origin) + 
    scale_color_manual(values = type_colors) + 
    scale_fill_manual(values = type_colors) + 
    labs(x = paste0("PCoA1 (", pcoa.out$pct_explained[1], "%)"),
         y = paste0("PCoA2 (", pcoa.out$pct_explained[2], "%)"),
         color = "UGS type", shape = "City") +
    theme_pubr(base_size = 16) +
    theme(strip.background = element_blank(),
          strip.text = element_text(size = 16)) +
    guides(fill = "none")
}

ggarrange(make_pcoa_plot("Native"), make_pcoa_plot("Non-native"), common.legend = TRUE)

ggsave("figures/figS5.png", height = 6, width = 12)
