# =============================================================================
# pollinator_visits.R
#
# Effect of the HaCWINV2 allele on bee and bumblebee visits. Per-image
# detections of the insect detection model (pollicrop) are summed per plant
# and clock-hour (daytime only), linked to the plant allele and NIL pair and
# to hourly weather records. Observations are kept up to the end of
# flowering; counts are analysed with negative-binomial GLMMs (allele x pair,
# weather covariates, random trial and plant intercepts, offset = log number
# of images), with model diagnostics, R2 and allele contrasts. The models are
# refitted on one image in three (15-min sampling).
#
# Produces:
#   Figure 4, Table S1
#   Dataset sizes, R2, estimated marginal means, allele contrasts, the
#   Poisson vs negative-binomial comparison, DHARMa residual plots and tests,
#   and the 15-min robustness check
#
# Input (data/pollinators/):
#   detections_2023.csv, detections_2024.csv, detections_2025.csv
#     one row per image (output of the detection model)
#     image.name          "<trial>_<plant>_<YYYY-MM-DD>_<HH-MM>..."; plant codes
#                         have 6 characters (7 in 2024)
#     Bee, Bumblebee      number of detections in the image
#   Metadata_2023.xlsx, Metadata_2024.xlsx, Metadata_2025.xlsx (first sheet)
#     Plant, GENO, Allele_HaCWINV2, Pair; PROJET in 2023 only
#   Meteo_2023.csv, Meteo_2024.csv, Meteo_2025.csv
#     semicolon-separated hourly records of weather station INRAE 31035002
#     AN, MOIS, JOUR, HEURE   year, month, day, hour
#     PAR_H, I5, U, VT        PAR, actinothermic index, relative humidity,
#                             wind run
#
# =============================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(lubridate)
library(ggplot2)
library(glmmTMB)
library(DHARMa)
library(performance)
library(emmeans)

theme_current <- theme_bw(base_size = 35) +
  theme(
    axis.title   = element_text(size = 36),
    axis.text.x  = element_text(size = 34, face = "italic"),
    axis.text.y  = element_text(size = 34),
    legend.title = element_text(size = 35),
    legend.text  = element_text(size = 34),
    strip.text   = element_text(size = 36, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.line    = element_line(linewidth = 0.7),
    axis.ticks   = element_line(linewidth = 0.7),
    plot.margin  = margin(4, 4, 4, 4, "mm")
  )


# --- Import ---
detections_2023 <- read.csv("data/pollinators/detections_2023.csv", header = TRUE)
detections_2024 <- read.csv("data/pollinators/detections_2024.csv", header = TRUE)
detections_2025 <- read.csv("data/pollinators/detections_2025.csv", header = TRUE)

metadata_2023 <- read_excel("data/pollinators/Metadata_2023.xlsx", sheet = 1)
metadata_2024 <- read_excel("data/pollinators/Metadata_2024.xlsx", sheet = 1)
metadata_2025 <- read_excel("data/pollinators/Metadata_2025.xlsx", sheet = 1)

meteo_2023 <- read.csv("data/pollinators/Meteo_2023.csv", header = TRUE, sep = ";")
meteo_2024 <- read.csv("data/pollinators/Meteo_2024.csv", header = TRUE, sep = ";")
meteo_2025 <- read.csv("data/pollinators/Meteo_2025.csv", header = TRUE, sep = ";")


# --- Images ---
# Trial, plant, date and time are read from the image names. Camera clock
# errors: 2023 images stamped 2024 are set back to 2023; images dated 2000
# (2024) or 2016 (2025) are dropped. Each image is assigned to its clock-hour
# (Europe/Paris), by truncation.
images_2023 <- detections_2023 %>%
  mutate(
    Year  = 2023,
    Trial = substr(image.name, 1, 6),
    Plant = substr(image.name, 8, 13),
    Date  = as.Date(substr(image.name, 15, 24), format = "%Y-%m-%d"),
    Hour  = substr(image.name, 26, 30),
    Date  = if_else(year(Date) == 2024, as.Date(format(Date, "2023-%m-%d")), Date)
  )

images_2024 <- detections_2024 %>%
  mutate(
    Year  = 2024,
    Trial = substr(image.name, 1, 6),
    Plant = substr(image.name, 8, 14),
    Date  = as.Date(substr(image.name, 16, 25), format = "%Y-%m-%d"),
    Hour  = substr(image.name, 27, 31)
  ) %>%
  filter(year(Date) != 2000)

images_2025 <- detections_2025 %>%
  mutate(
    Year  = 2025,
    Trial = substr(image.name, 1, 6),
    Plant = substr(image.name, 8, 13),
    Date  = as.Date(substr(image.name, 15, 24), format = "%Y-%m-%d"),
    Hour  = substr(image.name, 26, 30)
  ) %>%
  filter(year(Date) != 2016)

images <- bind_rows(images_2023, images_2024, images_2025) %>%
  mutate(
    Code_Plant   = paste0(Trial, "_", Plant),
    time_rounded = sprintf("%02d:00", as.integer(sub("-.*", "", Hour))),
    Time         = as.POSIXct(paste(Date, time_rounded), format = "%Y-%m-%d %H:%M", tz = "Europe/Paris")
  )


# --- Plants and weather ---
# Allele and pair of each plant, by year. Weather records are matched to the
# images by date and hour, both read as Europe/Paris time.
plants <- bind_rows(
  metadata_2023 %>% select(Plant, GENO, Allele_HaCWINV2, Pair, PROJET) %>% mutate(Year = 2023),
  metadata_2024 %>% select(Plant, GENO, Allele_HaCWINV2, Pair) %>% mutate(Year = 2024),
  metadata_2025 %>% select(Plant, GENO, Allele_HaCWINV2, Pair) %>% mutate(Year = 2025)
)

hourly_weather <- function(meteo, year) {
  meteo %>%
    mutate(
      Year = year,
      Time = as.POSIXct(paste(AN, MOIS, JOUR, sprintf("%02d:00", HEURE)),
                        format = "%Y %m %d %H:%M", tz = "Europe/Paris")
    ) %>%
    select(Year, Time, PAR_H, I5, U, VT)
}

weather <- bind_rows(
  hourly_weather(meteo_2023, 2023),
  hourly_weather(meteo_2024, 2024),
  hourly_weather(meteo_2025, 2025)
)


# --- Plant x hour dataset ---
# Detections summed per plant and clock-hour; log(number of images) is the
# model offset. Kept: NIL pairs 1 and 2 (plants of other projects grown in
# 2023, NAM and Demeler, are removed; in 2023, plants without a pair are also
# removed) and daytime hours 06:00-21:59.
plant_hour_dataset <- function(images) {
  images %>%
    group_by(Year, Trial, Code_Plant, Time) %>%
    summarise(
      total_bees      = sum(Bee, na.rm = TRUE),
      total_bumblebee = sum(Bumblebee, na.rm = TRUE),
      n_photos        = n(),
      Date            = first(Date),
      time_rounded    = first(time_rounded),
      Plant           = first(Plant),
      .groups = "drop"
    ) %>%
    mutate(log_offset = log(n_photos)) %>%
    left_join(plants, by = c("Year", "Plant")) %>%
    filter(
      !(PROJET %in% c("NAM", "Demeler")),
      !(Pair %in% c("Pair3", "Pair4")),
      Year != 2023 | !is.na(Pair)
    ) %>%
    left_join(weather, by = c("Year", "Time")) %>%
    filter(
      as.integer(substr(time_rounded, 1, 2)) >= 6,
      as.integer(substr(time_rounded, 1, 2)) <= 21
    )
}


# --- End of flowering ---
# For each plant, observations are kept up to the first date at which the
# cumulative number of bee + bumblebee visits reaches 99% of the plant total
# (plants without visits keep all dates). Only plants with a HaCWINV2+ or
# HaCWINV2- allele are analysed.
prepare_model_data <- function(df) {
  cut_dates <- df %>%
    group_by(Code_Plant, Date) %>%
    summarise(visits = sum(total_bees) + sum(total_bumblebee), .groups = "drop") %>%
    arrange(Date) %>%
    group_by(Code_Plant) %>%
    summarise(
      cut_date = if (sum(visits) == 0) max(Date) else Date[which(cumsum(visits) / sum(visits) >= 0.99)[1]],
      .groups = "drop"
    )
  
  df %>%
    inner_join(cut_dates, by = "Code_Plant") %>%
    filter(Date <= cut_date) %>%
    select(-cut_date) %>%
    mutate(
      Pair            = factor(Pair),
      Trial           = factor(Trial),
      Code_Plant      = factor(Code_Plant),
      Allele_HaCWINV2 = factor(Allele_HaCWINV2, levels = c("HaCWINV2+", "HaCWINV2-"))
    ) %>%
    filter(!is.na(Allele_HaCWINV2))
}

agg <- plant_hour_dataset(images) %>%
  filter(Date >= as.Date("2023-01-01"), Date <= as.Date("2025-12-31")) %>%
  prepare_model_data()


# --- Dataset size ---
# Plants, field trials, images, hours of observation per plant (one image
# every 5 min), detected bees and bumblebees, plant x hour observations, and
# plants per pair and allele.
n_plants <- n_distinct(agg$Code_Plant)
n_photos <- sum(agg$n_photos)

c(
  plants          = n_plants,
  trials          = n_distinct(agg$Trial),
  photos          = n_photos,
  hours_per_plant = n_photos * 5 / 60 / n_plants,
  bees            = sum(agg$total_bees),
  bumblebees      = sum(agg$total_bumblebee),
  plant_hours     = nrow(agg)
)

agg %>%
  distinct(Pair, Allele_HaCWINV2, Code_Plant) %>%
  count(Pair, Allele_HaCWINV2, name = "n_plants")


# --- Table S1 ---
# Per trial, pair and allele: plants, range of images per plant, dates,
# images.
agg %>%
  group_by(Trial, Pair, Allele_HaCWINV2) %>%
  summarise(
    n_plants               = n_distinct(Code_Plant),
    n_photos_per_plant_min = min(tapply(n_photos, as.character(Code_Plant), sum)),
    n_photos_per_plant_max = max(tapply(n_photos, as.character(Code_Plant), sum)),
    n_dates                = n_distinct(Date),
    n_photos_total         = sum(n_photos),
    .groups = "drop"
  )


# --- Bees: model ---
# NB2 GLMM (log link) with allele x pair, second-order orthogonal polynomials
# of the weather covariates, random intercepts for trial and plant, and
# log(number of images) as offset. The Poisson version is compared by AIC.
set.seed(1)

model_bee <- glmmTMB(
  total_bees ~ Allele_HaCWINV2 * Pair +
    poly(PAR_H, 2, raw = FALSE) + poly(I5, 2, raw = FALSE) +
    poly(U, 2, raw = FALSE) + poly(VT, 2, raw = FALSE) +
    (1 | Trial) + (1 | Code_Plant),
  offset = log_offset,
  family = nbinom2(),
  data = agg
)

summary(model_bee)

model_bee_poisson <- update(model_bee, family = poisson)
AIC(model_bee_poisson, model_bee)


# --- Bees: diagnostics ---
# DHARMa simulated residuals (10,000 simulations): residual plots,
# dispersion, zero-inflation, KS uniformity and bootstrapped outlier tests.
# Collinearity (VIF), singularity, and marginal / conditional R2.
sim_bee <- simulateResiduals(fittedModel = model_bee, n = 10000)
plot(sim_bee)
testDispersion(sim_bee)
testZeroInflation(sim_bee)
testUniformity(sim_bee)
testOutliers(sim_bee, plot = TRUE, type = "bootstrap")

check_collinearity(model_bee)
check_singularity(model_bee)
r2(model_bee)


# --- Bees: allele effect ---
# Estimated marginal means per photograph (offset set to log(1)), averaged over
# pairs and within each pair, and HaCWINV2+ / HaCWINV2- ratios.
emm_bee <- emmeans(model_bee, ~ Allele_HaCWINV2, type = "response", offset = log(1))
emm_bee
pairs(emm_bee)

emm_bee_pair <- emmeans(model_bee, ~ Allele_HaCWINV2 | Pair, type = "response", offset = log(1))
emm_bee_pair
pairs(emm_bee_pair)


# --- Bumblebees: model ---
# Same model as for bees, with the Poisson comparison.
model_bumblebee <- glmmTMB(
  total_bumblebee ~ Allele_HaCWINV2 * Pair +
    poly(PAR_H, 2, raw = FALSE) + poly(I5, 2, raw = FALSE) +
    poly(U, 2, raw = FALSE) + poly(VT, 2, raw = FALSE) +
    (1 | Trial) + (1 | Code_Plant),
  offset = log_offset,
  family = nbinom2(),
  data = agg
)

summary(model_bumblebee)

model_bumblebee_poisson <- update(model_bumblebee, family = poisson)
AIC(model_bumblebee_poisson, model_bumblebee)


# --- Bumblebees: diagnostics ---
# Same checks as for bees.
sim_bumblebee <- simulateResiduals(fittedModel = model_bumblebee, n = 10000)
plot(sim_bumblebee)
testDispersion(sim_bumblebee)
testZeroInflation(sim_bumblebee)
testUniformity(sim_bumblebee)
testOutliers(sim_bumblebee, plot = TRUE, type = "bootstrap")

check_collinearity(model_bumblebee)
check_singularity(model_bumblebee)
r2(model_bumblebee)


# --- Bumblebees: allele effect ---
# Same estimated marginal means and contrasts as for bees.
emm_bumblebee <- emmeans(model_bumblebee, ~ Allele_HaCWINV2, type = "response", offset = log(1))
emm_bumblebee
pairs(emm_bumblebee)

emm_bumblebee_pair <- emmeans(model_bumblebee, ~ Allele_HaCWINV2 | Pair, type = "response", offset = log(1))
emm_bumblebee_pair
pairs(emm_bumblebee_pair)


# --- Figure 4 ---
# Plant-level visits per photograph (detections summed over all images of a
# plant, divided by its number of images); black bars = estimated marginal
# means of the models.
plant_rates <- agg %>%
  group_by(Pair, Code_Plant, Allele_HaCWINV2) %>%
  summarise(
    Bees       = sum(total_bees) / sum(n_photos),
    Bumblebees = sum(total_bumblebee) / sum(n_photos),
    .groups = "drop"
  ) %>%
  pivot_longer(c(Bees, Bumblebees), names_to = "pollinator", values_to = "ratio") %>%
  mutate(
    pollinator = factor(pollinator, levels = c("Bees", "Bumblebees")),
    Pair       = factor(Pair, levels = c("Pair1", "Pair2"), labels = c("Pair 1", "Pair 2"))
  )

emm_df <- bind_rows(
  as.data.frame(emm_bee) %>% mutate(pollinator = "Bees"),
  as.data.frame(emm_bumblebee) %>% mutate(pollinator = "Bumblebees")
) %>%
  mutate(pollinator = factor(pollinator, levels = c("Bees", "Bumblebees")))

set.seed(1)
ggplot(plant_rates, aes(x = Allele_HaCWINV2, y = ratio, colour = Allele_HaCWINV2)) +
  geom_violin(trim = TRUE, linewidth = 1.0) +
  geom_point(
    aes(shape = Pair),
    position = position_jitter(width = 0.12, height = 0),
    size = 5,
    alpha = 0.9
  ) +
  geom_crossbar(
    data = emm_df,
    aes(x = Allele_HaCWINV2, y = response, ymin = response, ymax = response),
    inherit.aes = FALSE,
    width = 0.20,
    linewidth = 0.8,
    colour = "black",
    fill = NA
  ) +
  facet_wrap(~ pollinator, ncol = 1, scales = "free_y") +
  scale_color_manual(values = c("HaCWINV2+" = "grey30", "HaCWINV2-" = "grey70"), guide = "none") +
  scale_shape_manual(values = c("Pair 1" = 16, "Pair 2" = 17), name = "Pair") +
  scale_x_discrete(
    labels = c(
      "HaCWINV2+" = expression(italic(HaCWINV2) * "+"),
      "HaCWINV2-" = expression(italic(HaCWINV2) * "-")
    )
  ) +
  labs(x = NULL, y = "Visits per photo") +
  theme_current +
  theme(
    strip.background = element_rect(fill = "grey85", colour = "black", linewidth = 1),
    strip.text       = element_text(size = 36, face = "bold")
  )


# --- 15-min sampling ---
# One image in three per plant, in chronological order over the whole
# acquisition period (night included), before aggregation. Same dataset
# steps and models; allele contrasts averaged over pairs and within each pair.
agg_15 <- images %>%
  arrange(Year, Code_Plant, Time, Hour) %>%
  group_by(Year, Code_Plant) %>%
  slice(seq(1, n(), by = 3)) %>%
  ungroup() %>%
  plant_hour_dataset() %>%
  prepare_model_data()

model_bee_15 <- update(model_bee, data = agg_15)
pairs(emmeans(model_bee_15, ~ Allele_HaCWINV2, type = "response", offset = log(1)))
pairs(emmeans(model_bee_15, ~ Allele_HaCWINV2 | Pair, type = "response", offset = log(1)))

model_bumblebee_15 <- update(model_bumblebee, data = agg_15)
pairs(emmeans(model_bumblebee_15, ~ Allele_HaCWINV2, type = "response", offset = log(1)))
pairs(emmeans(model_bumblebee_15, ~ Allele_HaCWINV2 | Pair, type = "response", offset = log(1)))