# =============================================================================
# nectar_composition.R
#
# Nectar sugar composition: relative proportions of sucrose and hexoses
# (glucose + fructose) per plant, in the inbred lines XRQ, CI and IR
# (Kruskal-Wallis test on hexose proportions) and in the two near-isogenic
# line (NIL) pairs (Welch t-tests between HaCWINV2+ and HaCWINV2- within each
# pair).
#
# Produces:
#   Figure 1A, Figure 3A
#   Mean +/- SE percentages of hexoses and sucrose, technical replicates per
#   plant, mean sucrose percentages of the NILs and Welch t-test P values
#
# Input:
#   data/nectar/Data_Comp_CI_IR_XRQ.xlsx (inbred lines)
#   data/nectar/Data_Comp_HACWINV.xlsx (NILs)
#     one row per technical replicate (enzymatic assay, Megazyme K-SUFRG)
#     Sample            plant identifier
#     Genotype          IR, XRQ or CI (inbred lines; other values ignored)
#     Pair              Pair1 or Pair2 (NILs)
#     Allele_HaCWINV2   HaCWINV2+ or HaCWINV2- (NILs; controls "Tem" ignored)
#     Sucrose, Glucose, Fructose   sugar concentrations
#
# =============================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)

theme_current <- theme_bw(base_size = 35) +
  theme(
    axis.title   = element_text(size = 36),
    axis.text.x  = element_text(size = 34),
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
sugars_lines <- read_xlsx("data/nectar/Data_Comp_CI_IR_XRQ.xlsx")
sugars_nil   <- read_xlsx("data/nectar/Data_Comp_HACWINV.xlsx")


# --- Functions ---
# plant_proportions(): negative concentrations set to 0, replicates without
# sugar dropped, proportions computed per replicate and averaged per plant;
# Hexose = glucose + fructose. to_long(): sucrose and hexose in long format (%).
plant_proportions <- function(sugars, ...) {
  sugars %>%
    mutate(
      Sucrose  = pmax(Sucrose, 0),
      Fructose = pmax(Fructose, 0),
      Glucose  = pmax(Glucose, 0),
      Total    = Sucrose + Fructose + Glucose
    ) %>%
    filter(Total > 0) %>%
    group_by(Sample, ...) %>%
    summarise(
      n_replicates = n(),
      Sucrose      = mean(Sucrose / Total),
      Fructose     = mean(Fructose / Total),
      Glucose      = mean(Glucose / Total),
      .groups = "drop"
    ) %>%
    mutate(Hexose = Glucose + Fructose)
}

to_long <- function(props) {
  props %>%
    pivot_longer(c(Sucrose, Hexose), names_to = "Sugar", values_to = "Prop") %>%
    mutate(
      Sugar    = factor(Sugar, levels = c("Sucrose", "Hexose")),
      Prop_pct = 100 * Prop
    )
}


# --- Inbred lines: plant-level proportions ---
# Number of technical replicates per plant, then mean, SD and SE (%) of
# sucrose and hexose proportions per genotype (n = number of plants).
props_lines <- plant_proportions(sugars_lines, Genotype) %>%
  filter(Genotype %in% c("IR", "XRQ", "CI"))

range(props_lines$n_replicates)

props_lines_long <- to_long(props_lines)

summary_lines <- props_lines_long %>%
  group_by(Genotype, Sugar) %>%
  summarise(
    mean_pct = 100 * mean(Prop),
    sd_pct   = 100 * sd(Prop),
    n        = n(),
    se_pct   = sd_pct / sqrt(n),
    .groups  = "drop"
  )

summary_lines


# --- Inbred lines: Kruskal-Wallis test ---
# Plant-level hexose proportions compared among the three genotypes.
kruskal.test(Hexose ~ Genotype, data = props_lines)


# --- Figure 1A ---
# Bars: mean percentage per sugar class; white points: individual plants.
set.seed(1)
ggplot(summary_lines, aes(x = Genotype, y = mean_pct, fill = Sugar)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_point(
    data = props_lines_long,
    aes(x = Genotype, y = Prop_pct, group = Sugar),
    position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8),
    shape = 21,
    size = 4,
    fill = "white",
    colour = "black",
    inherit.aes = FALSE
  ) +
  scale_fill_grey(start = 0.2, end = 0.8) +
  labs(x = "Genotype", y = "Relative sugar proportion (%)", fill = "Sugar") +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.24))) +
  theme_current


# --- NILs: plant-level proportions ---
# Mean, SD and SE (%) of sucrose and hexose proportions per pair and allele
# (n = number of plants).
props_nil <- plant_proportions(sugars_nil, Pair, Allele_HaCWINV2) %>%
  filter(Allele_HaCWINV2 %in% c("HaCWINV2+", "HaCWINV2-")) %>%
  mutate(Allele_HaCWINV2 = factor(Allele_HaCWINV2, levels = c("HaCWINV2+", "HaCWINV2-")))

props_nil_long <- to_long(props_nil)

summary_nil <- props_nil_long %>%
  group_by(Pair, Allele_HaCWINV2, Sugar) %>%
  summarise(
    mean_pct = 100 * mean(Prop),
    sd_pct   = 100 * sd(Prop),
    n        = n(),
    se_pct   = sd_pct / sqrt(n),
    .groups  = "drop"
  )

summary_nil


# --- NILs: Welch t-tests ---
# Hexose proportion (= 1 - sucrose proportion), HaCWINV2+ vs HaCWINV2-,
# within each pair.
t.test(Hexose ~ Allele_HaCWINV2, data = filter(props_nil, Pair == "Pair1"))
t.test(Hexose ~ Allele_HaCWINV2, data = filter(props_nil, Pair == "Pair2"))


# --- Figure 3A ---
# Bars: mean percentage per sugar class; white points: individual plants.
set.seed(1)
ggplot(summary_nil, aes(x = Allele_HaCWINV2, y = mean_pct, fill = Sugar)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_point(
    data = props_nil_long,
    aes(x = Allele_HaCWINV2, y = Prop_pct, group = Sugar),
    position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8),
    shape = 21,
    size = 2.5,
    alpha = 1,
    fill = "white",
    colour = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(~ Pair) +
  scale_fill_grey(start = 0.2, end = 0.8) +
  labs(x = "Allele", y = "Relative sugar proportion (%)", fill = "Sugar") +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.24))) +
  theme_current +
  theme(axis.text.x = element_text(size = 34, face = "italic"))
