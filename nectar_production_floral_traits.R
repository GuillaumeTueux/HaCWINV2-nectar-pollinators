# =============================================================================
# nectar_production_floral_traits.R
#
# Nectar volume, sugar mass, floret size and pollen mass in the two
# near-isogenic line (NIL) pairs. Within each pair, nectar volume and sugar
# mass (plant means) are analysed with linear models (allele + trial) and
# HaCWINV2+ vs HaCWINV2- contrasts of estimated marginal means, averaged over
# trials (residual Q-Q plots, Shapiro-Wilk and Levene tests); floret length
# and width (plant means) and pollen mass per head are compared between
# alleles with two-sided Welch t-tests.
#
# Produces:
#   Figure 3B, Figure S2C, Figure S2D
#   Estimated marginal means, contrast P values and % differences (pair 2) of
#   nectar volume and sugar mass; Welch t-test P values and mean lengths of
#   florets; numbers of plants per pair and allele and of florets per plant;
#   mean pollen mass per head and Welch t-test P values
#
# Input:
#   data/nectar/Data_Nectar_HaCWINV2.xlsx
#     one row per floret (capillary measurement), 17 columns read with fixed
#     types; columns used:
#     Plant, Trial, Pair (Pair1 or Pair2), Allele_HaCWINV2 (HaCWINV2+ or -)
#     Volume_Nectar_\u00b5l   nectar volume (microlitres; micro sign in the name)
#     Mass_sugar_\u00b5g      sugar mass (micrograms; micro sign in the name)
#   data/florets/24EV05_Floret_Size.csv
#     semicolon-separated, decimal comma; one row per floret
#     Sample, Pair, Allele_HaCWINV2
#     Length, Width          floret length and width (mm)
#   data/pollen/Data_Pollen_HaCWINV2.xlsx
#     one row per plant (one flower head), 2025 field trial
#     Etiquette, Pair, Allele_HaCWINV2
#     Poids_Pollen_g         dry pollen mass per head (g; "NA" = missing)
#
# =============================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(emmeans)

options(contrasts = c("contr.sum", "contr.poly"))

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
nectar <- read_excel(
  "data/nectar/Data_Nectar_HaCWINV2.xlsx",
  col_types = c("text", "text", "numeric",
                "text", "text", "numeric", "numeric",
                "text", "text", "text", "text", "numeric",
                "numeric", "numeric", "numeric",
                "numeric", "numeric")
)
florets <- read.csv2("data/florets/24EV05_Floret_Size.csv", header = TRUE, stringsAsFactors = FALSE)
pollen  <- read_excel("data/pollen/Data_Pollen_HaCWINV2.xlsx", na = "NA")


# --- Nectar: plant-level means ---
# Volume and sugar mass averaged over the florets of each plant
# (n_florets = florets with a volume measurement); plants per pair and allele.
nectar_plants <- nectar %>%
  rename(volume_ul = "Volume_Nectar_\u00b5l", sugar_mass_ug = "Mass_sugar_\u00b5g") %>%
  mutate(
    Allele_HaCWINV2 = factor(Allele_HaCWINV2, levels = c("HaCWINV2+", "HaCWINV2-")),
    Pair            = factor(Pair),
    Trial           = factor(Trial)
  ) %>%
  group_by(Plant, Allele_HaCWINV2, Pair, Trial) %>%
  summarise(
    n_florets     = sum(!is.na(volume_ul)),
    volume_ul     = mean(volume_ul, na.rm = TRUE),
    sugar_mass_ug = mean(sugar_mass_ug, na.rm = TRUE),
    .groups = "drop"
  )

range(nectar_plants$n_florets)

nectar_plants %>%
  distinct(Plant, Pair, Allele_HaCWINV2) %>%
  count(Pair, Allele_HaCWINV2, name = "n_plants")


# --- Nectar: pair 1 ---
# Linear models with allele and trial as fixed effects; Levene and
# Shapiro-Wilk tests on residuals; HaCWINV2+ vs HaCWINV2- contrast of
# estimated marginal means.
nectar_p1 <- filter(nectar_plants, Pair == "Pair1")

vol_p1 <- aov(volume_ul ~ Allele_HaCWINV2 + Trial, data = nectar_p1)
car::leveneTest(residuals(vol_p1) ~ nectar_p1$Allele_HaCWINV2)
shapiro.test(residuals(vol_p1))
emm_vol_p1 <- emmeans(vol_p1, ~ Allele_HaCWINV2)
emm_vol_p1
pairs(emm_vol_p1)

mass_p1 <- aov(sugar_mass_ug ~ Allele_HaCWINV2 + Trial, data = nectar_p1)
car::leveneTest(residuals(mass_p1) ~ nectar_p1$Allele_HaCWINV2)
shapiro.test(residuals(mass_p1))
emm_mass_p1 <- emmeans(mass_p1, ~ Allele_HaCWINV2)
emm_mass_p1
pairs(emm_mass_p1)


# --- Nectar: pair 2 ---
# Same models as pair 1.
nectar_p2 <- filter(nectar_plants, Pair == "Pair2")

vol_p2 <- aov(volume_ul ~ Allele_HaCWINV2 + Trial, data = nectar_p2)
car::leveneTest(residuals(vol_p2) ~ nectar_p2$Allele_HaCWINV2)
shapiro.test(residuals(vol_p2))
emm_vol_p2 <- emmeans(vol_p2, ~ Allele_HaCWINV2)
emm_vol_p2
pairs(emm_vol_p2)

mass_p2 <- aov(sugar_mass_ug ~ Allele_HaCWINV2 + Trial, data = nectar_p2)
car::leveneTest(residuals(mass_p2) ~ nectar_p2$Allele_HaCWINV2)
shapiro.test(residuals(mass_p2))
emm_mass_p2 <- emmeans(mass_p2, ~ Allele_HaCWINV2)
emm_mass_p2
pairs(emm_mass_p2)


# --- Nectar: percent differences, pair 2 ---
# HaCWINV2- relative to HaCWINV2+, from the estimated marginal means.
pct_difference <- function(emm) {
  means <- as.data.frame(emm)
  plus  <- means$emmean[means$Allele_HaCWINV2 == "HaCWINV2+"]
  minus <- means$emmean[means$Allele_HaCWINV2 == "HaCWINV2-"]
  100 * (minus / plus - 1)
}

pct_difference(emm_vol_p2)
pct_difference(emm_mass_p2)


# --- Nectar: residual Q-Q plots ---
# Visual check of residual normality for the four models.
qq_data <- bind_rows(
  data.frame(model = "Volume, Pair1",     residual = residuals(vol_p1)),
  data.frame(model = "Sugar mass, Pair1", residual = residuals(mass_p1)),
  data.frame(model = "Volume, Pair2",     residual = residuals(vol_p2)),
  data.frame(model = "Sugar mass, Pair2", residual = residuals(mass_p2))
)

ggplot(qq_data, aes(sample = residual)) +
  stat_qq(size = 3) +
  stat_qq_line(colour = "red", linewidth = 1.2) +
  facet_wrap(~ model, scales = "free") +
  labs(x = "Theoretical quantiles", y = "Sample quantiles") +
  theme_current


# --- Figure 3B ---
# Plant means per floret; point shapes = field trials.
nectar_long <- nectar_plants %>%
  pivot_longer(c(volume_ul, sugar_mass_ug), names_to = "Trait", values_to = "Value") %>%
  mutate(
    Trait = factor(
      Trait,
      levels = c("volume_ul", "sugar_mass_ug"),
      labels = c("Nectar volume (\u00b5l)", "Sugar mass (\u00b5g)")
    )
  )

set.seed(1)
ggplot(nectar_long, aes(x = Allele_HaCWINV2, y = Value)) +
  geom_boxplot(
    aes(fill = Allele_HaCWINV2),
    width = 0.6,
    linewidth = 0.6,
    color = "black",
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_jitter(
    aes(shape = Trial),
    color = "black",
    width = 0.15,
    size = 2.8,
    alpha = 0.9
  ) +
  facet_grid(rows = vars(Trait), cols = vars(Pair), scales = "free_y", switch = "y") +
  scale_fill_manual(values = c("HaCWINV2+" = "grey30", "HaCWINV2-" = "grey70"), guide = "none") +
  scale_shape_manual(values = c(16, 17, 15), name = "Trial") +
  scale_x_discrete(
    breaks = c("HaCWINV2+", "HaCWINV2-"),
    labels = c(
      expression(italic(HaCWINV2)~"+"),
      expression(italic(HaCWINV2)~"-")
    )
  ) +
  labs(x = NULL, y = NULL) +
  theme_current +
  theme(
    axis.text.x        = element_text(size = 30, face = "italic"),
    strip.text.y       = element_text(size = 27, face = "plain"),
    strip.background.y = element_blank(),
    strip.background.x = element_rect(color = "black", fill = "grey90"),
    strip.placement    = "outside"
  )


# --- Florets: plant-level means ---
# Florets without length, width, allele or pair are dropped; measurements
# averaged per plant (n_florets = florets measured); plants per pair and allele.
floret_plants <- florets %>%
  mutate(Length = as.numeric(Length), Width = as.numeric(Width)) %>%
  filter(!is.na(Length), !is.na(Width), Allele_HaCWINV2 != "", Pair != "") %>%
  group_by(Sample, Allele_HaCWINV2, Pair) %>%
  summarise(
    n_florets = n(),
    Length    = mean(Length),
    Width     = mean(Width),
    .groups = "drop"
  ) %>%
  mutate(Allele_HaCWINV2 = factor(Allele_HaCWINV2), Pair = factor(Pair))

count(floret_plants, Pair, Allele_HaCWINV2, name = "n_plants")
range(floret_plants$n_florets)


# --- Florets: Welch t-tests ---
# Two-sided Welch t-tests on plant means, length then width, within each pair.
t.test(Length ~ Allele_HaCWINV2, data = filter(floret_plants, Pair == "Pair1"))
t.test(Width ~ Allele_HaCWINV2, data = filter(floret_plants, Pair == "Pair1"))
t.test(Length ~ Allele_HaCWINV2, data = filter(floret_plants, Pair == "Pair2"))
t.test(Width ~ Allele_HaCWINV2, data = filter(floret_plants, Pair == "Pair2"))


# --- Figure S2C ---
# Plant means per pair and measure; blank points add headroom above the data.
floret_long <- floret_plants %>%
  mutate(Allele_HaCWINV2 = factor(Allele_HaCWINV2, levels = c("HaCWINV2+", "HaCWINV2-"))) %>%
  pivot_longer(c(Length, Width), names_to = "Measure", values_to = "Value") %>%
  mutate(Measure = factor(Measure, levels = c("Length", "Width"))) %>%
  group_by(Measure, Pair) %>%
  mutate(ymax_panel = max(Value) * 1.12) %>%
  ungroup()

set.seed(1)
ggplot(floret_long, aes(x = Allele_HaCWINV2, y = Value)) +
  geom_boxplot(
    aes(fill = Allele_HaCWINV2),
    width = 0.6, linewidth = 0.6, color = "black",
    outlier.shape = NA, alpha = 0.7
  ) +
  geom_jitter(color = "black", width = 0.15, size = 2.8, alpha = 0.9) +
  facet_grid(Measure ~ Pair, scales = "free_y") +
  geom_blank(aes(y = ymax_panel)) +
  scale_fill_manual(values = c("HaCWINV2+" = "grey30", "HaCWINV2-" = "grey70"), guide = "none") +
  scale_x_discrete(
    breaks = c("HaCWINV2+", "HaCWINV2-"),
    labels = c(
      expression(italic(HaCWINV2)~"+"),
      expression(italic(HaCWINV2)~"-")
    )
  ) +
  labs(x = NULL, y = "Floret size (mm)") +
  theme_current


# --- Pollen: Welch t-tests ---
# Dry pollen mass per head (one head per plant; plants without a mass are
# dropped). Plants, mean mass and Shapiro-Wilk P per pair and allele; Levene
# test and two-sided Welch t-test within each pair.
pollen <- pollen %>%
  mutate(
    Pollen_mass_g   = Poids_Pollen_g,
    Allele_HaCWINV2 = factor(Allele_HaCWINV2, levels = c("HaCWINV2+", "HaCWINV2-"))
  ) %>%
  filter(!is.na(Pollen_mass_g))

pollen %>%
  group_by(Pair, Allele_HaCWINV2) %>%
  summarise(
    n_plants  = n(),
    mean_g    = mean(Pollen_mass_g),
    shapiro_p = shapiro.test(Pollen_mass_g)$p.value,
    .groups = "drop"
  )

car::leveneTest(Pollen_mass_g ~ Allele_HaCWINV2, data = filter(pollen, Pair == "Pair1"))
t.test(Pollen_mass_g ~ Allele_HaCWINV2, data = filter(pollen, Pair == "Pair1"))

car::leveneTest(Pollen_mass_g ~ Allele_HaCWINV2, data = filter(pollen, Pair == "Pair2"))
t.test(Pollen_mass_g ~ Allele_HaCWINV2, data = filter(pollen, Pair == "Pair2"))


# --- Figure S2D ---
# Pollen mass per head; one point per plant.
set.seed(1)
ggplot(pollen, aes(x = Allele_HaCWINV2, y = Pollen_mass_g)) +
  geom_boxplot(
    aes(fill = Allele_HaCWINV2),
    width = 0.6, linewidth = 0.6, color = "black",
    outlier.shape = NA, alpha = 0.7
  ) +
  geom_jitter(aes(shape = Allele_HaCWINV2), color = "black", width = 0.15, size = 2.8, alpha = 0.9) +
  facet_wrap(~ Pair) +
  scale_fill_manual(values = c("HaCWINV2+" = "grey30", "HaCWINV2-" = "grey70"), guide = "none") +
  scale_shape_manual(values = c("HaCWINV2+" = 16, "HaCWINV2-" = 17), guide = "none") +
  scale_x_discrete(
    labels = c(
      expression(italic(HaCWINV2)~"+"),
      expression(italic(HaCWINV2)~"-")
    )
  ) +
  labs(x = NULL, y = "Dry pollen mass per head (g)") +
  coord_cartesian(ylim = c(0, 0.5)) +
  theme_current