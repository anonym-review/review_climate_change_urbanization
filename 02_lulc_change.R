library(sf)
library(lme4)
library(lmerTest)
library(tidyverse)
library(ggpubr)

# ---- Analysis settings ------------------------------------------------------
baseline_year <- 2025   # reference year for "today" (= start of the projections in the figure)

cities <- c("Geneva", "Lugano", "Zurich")
ugs_types <- c("Allotment", "Garden", "Park", "Real Estate", "Ruderal")

# -----------------------------------------------------------------------------
# 1. URBAN GROWTH: HOW DOES THE COVER OF EACH UGS TYPE CHANGE WITH POPULATION?
# -----------------------------------------------------------------------------
# Workflow: 
# (a) measure the % of each city covered by each UGS type over 5 past land-use surveys, 
# (b) relate this % to the population size of the canton,
# (c) use official population projections to predict the % in the future.

# ---- 1a. Land-use / land-cover (Arealstatistik, 100 m grid points) ----------
lulc.sf <- st_read("01_raw/gis/arealstatistik-zeitreihe_2056.gpkg") # time series 1985-2018: https://statistik.admin.ch/en/asset/36824946
lulc.current.sf <- st_read("01_raw/gis/arealstatistik_2056.gpkg") # latest survey (2020-25): https://statistik.admin.ch/de/asset/32376237
lulc.sf$AS25_72 <- lulc.current.sf$AS_72

# City boundaries (built-up area + 500 m buffer)
city.boundaries.sf <- st_read("01_raw/gis/city_boundaries.shp") %>%
  st_transform(2056) 

# Keep only grid points inside a city; this adds the column `City`
lulc.sf <- st_intersection(lulc.sf, city.boundaries.sf)

# One row per grid point x survey period, with the land-use class
lulc.long.df <- lulc.sf %>%
  st_drop_geometry() %>%
  select(City, AS85_72, AS97_72, AS09_72, AS18_72, AS25_72) %>%
  pivot_longer(-City, names_to = "period_code", values_to = "lulc_code") %>%
  mutate(period = recode(period_code,
                         "AS85_72" = "1979–85", "AS97_72" = "1992–97", "AS09_72" = "2004–09",
                         "AS18_72" = "2013–18", "AS25_72" = "2020–25"),
         # Reclassify the 72 Arealstatistik codes into our UGS types (everything
         # not listed as UGS / forest / water is treated as impervious)
         lulc_class = case_when(lulc_code == 35                ~ "Allotment",
                                lulc_code %in% c(4, 6)         ~ "Garden",
                                lulc_code %in% c(8, 10)        ~ "Real Estate",
                                lulc_code == 31                ~ "Park",
                                lulc_code %in% c(16, 18, 21, 30) ~ "Ruderal",
                                lulc_code %in% c(32, 33, 34, 36:41, 43, 45:60, 66:69, 71, 72,
                                                 42, 44, 64, 65, 70) ~ "Forest / crops",
                                lulc_code %in% c(61, 62, 63)   ~ "Water",
                                TRUE                           ~ "Impervious"))

# % of the (UGS + impervious) area covered by each UGS type, per city and period.
# Forest / crops and water are excluded from the denominator.
lulc.cover.df <- lulc.long.df %>%
  filter(lulc_class %in% c(ugs_types, "Impervious")) %>%
  count(City, period, lulc_class) %>%
  group_by(City, period) %>%
  mutate(pct_cover = n / sum(n) * 100) %>%
  ungroup() %>%
  filter(lulc_class %in% ugs_types) %>%
  rename(city = City, ugs_type = lulc_class)

# ---- 1b. Historical population (cantonal level) ------------------------------
# Survey periods and the years they cover; population is averaged over these years
periods.df <- tibble(period     = c("1979–85", "1992–97", "2004–09", "2013–18", "2020–25"),
                     year_first = c(1979, 1992, 2004, 2013, 2020),
                     year_last  = c(1985, 1997, 2009, 2018, 2024))

pop.hist.df <- read.csv("01_raw/population_hist.csv") %>% # see https://statistik.admin.ch/en/asset/36735051
  filter(Citizenship..category. == "Citizenship (category) - total",
         Sex == "Sex - total") %>%
  # Canton -> city (Zurich canton = Zurich, Ticino = Lugano, Geneva = Geneva)
  mutate(city = case_when(str_detect(Canton, "rich")   ~ "Zurich",
                          str_detect(Canton, "Ticino") ~ "Lugano",
                          str_detect(Canton, "Gen|enf") ~ "Geneva")) %>%
  filter(!is.na(city)) %>%
  select(Year, city, pop_jan1 = Population.on.1.January) %>%
  # attach each year to its survey period, then average population per period
  inner_join(periods.df, join_by(between(Year, year_first, year_last))) %>%
  group_by(city, period) %>%
  summarise(total_pop = mean(pop_jan1, na.rm = TRUE), .groups = "drop")

# Attach population to the cover data: this is the data set the models are fit on
lulc.cover.df <- left_join(lulc.cover.df, pop.hist.df, by = c("city", "period"))

# ---- 1c. Projected population (Swiss Federal Statistical Office scenarios) ---
pop.proj.file <- "01_raw/population_fut.csv" # see https://statistik.admin.ch/en/asset/36197557

pop.proj.df <- read.csv(pop.proj.file) %>%
  filter(Observation.unit == "Number of persons in private households",
         Swiss.cantons %in% c("Zurich", "Ticino", "Geneva")) %>%
  transmute(year      = as.numeric(TIME_PERIOD),
            city      = recode(Swiss.cantons, "Ticino" = "Lugano"),
            # AM-00 = reference scenario, BM-00 = high scenario, CM-00 = low scenario
            urban_scenario = case_when(str_detect(Scenario, "current|AM-00")    ~ "Current growth",
                                       str_detect(Scenario, "BM-00|high|haut")  ~ "High growth",
                                       str_detect(Scenario, "CM-00|low|bas")    ~ "Low growth"),
            total_pop = OBS_VALUE) %>%
  filter(!is.na(urban_scenario))

# ---- 1d. Model: % cover ~ population, one mixed model per UGS type -----------
# Random intercept for city; ML (REML = FALSE) as in the original analysis
growth.models.list <- list()
growth.stats.list  <- list()

for (type in ugs_types) {
  
  model <- lmer(pct_cover ~ total_pop + (1 | city),
                data = filter(lulc.cover.df, ugs_type == type),
                REML = FALSE)
  
  growth.models.list[[type]] <- model
  growth.stats.list[[type]]  <- tibble(ugs_type = type,
                                       slope = fixef(model)[["total_pop"]],
                                       p_slope = coef(summary(model))["total_pop", "Pr(>|t|)"],
                                       r2_marginal = as.numeric(MuMIn::r.squaredGLMM(model)[, "R2m"]))
}

growth.stats.df <- bind_rows(growth.stats.list)
print(growth.stats.df)

# -----------------------------------------------------------------------------
# 2. PREDICTED COVER FOR THE HISTORICAL AND PROJECTED POPULATION
# -----------------------------------------------------------------------------
# Two kinds of predictions, stored together in one table (column `city`):
#   - one curve per city: the model is applied to the city's own population and
#     INCLUDES the random intercept of that city (its own baseline cover);
#   - one "Consensus" curve: the model is applied to the population averaged
#     over the 3 cities and has NO city effect (population-level prediction).

# ---- 2a. Population series: each city + consensus ----------------------------
# Historical: population of each survey (dated at the last year of the survey)
# and projected: one series per urban growth scenario, for each city
pop.city.df <- bind_rows(pop.hist.df %>%
                           left_join(select(periods.df, period, year = year_last), by = "period") %>%
                           select(city, year, total_pop) %>%
                           mutate(urban_scenario = "Historical"),
                         pop.proj.df %>% filter(city %in% cities))

# Consensus = mean of the 3 cities
pop.consensus.df <- pop.city.df %>%
  group_by(urban_scenario, year) %>%
  summarise(total_pop = mean(total_pop), .groups = "drop") %>%
  mutate(city = "Consensus")

pop.all.df <- bind_rows(pop.city.df, pop.consensus.df)

# ---- 2b. Predictions +/- 1 standard error, per UGS type ----------------------
fitted.list <- list()
for (type in ugs_types) {
  
  model <- growth.models.list[[type]]
  
  # standard error of the fitted mean at each population value:
  # sqrt(x' V x), with x = (1, population) and V = covariance matrix of the
  # fixed effects (intercept, slope). It only reflects the uncertainty of the
  # fixed effects, also for the city curves (not that of the city intercepts).
  X <- cbind(1, pop.all.df$total_pop)
  se.fit <- sqrt(diag(X %*% as.matrix(vcov(model)) %*% t(X)))
  
  # Cities are levels of the random effect -> their own intercept is used.
  # "Consensus" is NOT a level of the model -> with allow.new.levels = TRUE it
  # gets a random effect of 0, i.e. the population-level prediction.
  fit.raw <- predict(model, newdata = pop.all.df, allow.new.levels = TRUE)
  
  fitted.list[[type]] <- pop.all.df %>%
    mutate(ugs_type = type,
           fit = pmax(fit.raw, 0),      # no negative cover
           lwr = fit.raw - se.fit,      # +/- 1 SE (a 95% CI would use qt(0.975, df) * se.fit)
           upr = fit.raw + se.fit)
}

fitted.df <- bind_rows(fitted.list)

# Observed % cover per survey, dated at the last year of the survey (like the historical population above): 
# each city + consensus (mean of the 3 cities)
observed.city.df <- lulc.cover.df %>%
  left_join(select(periods.df, period, year = year_last), by = "period") %>%
  select(city, ugs_type, year, pct_cover, total_pop)

# Save everything needed to redraw the figure without re-running sections 1-2 (no GIS data or model fitting needed). 
# To reload: load("fig3_inputs.RData"), which restores the objects under the same names.
save(fitted.df, observed.city.df, growth.stats.df, baseline_year,
     file = "submission/github/02_processed/lulcc.RData")
