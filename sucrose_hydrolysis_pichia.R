# =============================================================================
# 01_sucrose_hydrolysis_pichia.R
#
# Sucrose hydrolysis by Komagataella phaffii clones secreting HaCWINV2-XRQ or
# HaCWINV2-XRQ R193C. Residual sucrose after 72 h is converted to % hydrolysis
# relative to the control cultures (Tem), averaged per clone, and the two
# constructs are compared with a two-sided Wilcoxon rank-sum test on clone
# means.
#
# Produces:
#   Figure 2B
#   Clones per construct and technical replicates per clone (Figure 2B legend)
#
# Input:
#   data/pichia/Sucrose_Assay.xlsx
#     one row per technical replicate
#     Souche        clone identifier
#     Modality      Tem (control), HaCWINV2-XRQ or HaCWINV2-XRQ_R193C
#     Sucrose_g/L   residual sucrose in the supernatant (g/L)
#
# Scripts to run before: none
# =============================================================================

library(readxl)
library(dplyr)
library(ggplot2)

theme_natcomm <- theme_bw(base_size = 35) +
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
assay <- read_excel("data/pichia/Sucrose_Assay.xlsx")


# --- Clones retained ---
# Clones S6.4 and S6.5 (HaCWINV2-XRQ R193C) carry multiple tandem transgene
# insertions and are excluded (STAR Methods).
assay <- assay %>%
  filter(!Souche %in% c("S6.4", "S6.5")) %>%
  rename(Sucrose_g.L = `Sucrose_g/L`)


# --- Hydrolysis per clone ---
# Hydrolysis (%) relative to the mean of the control cultures (Tem), truncated
# to [0, 100] per technical replicate, then averaged per clone.
tem_mean <- mean(assay$Sucrose_g.L[assay$Modality == "Tem"], na.rm = TRUE)

clone_hydrolysis <- assay %>%
  filter(Modality %in% c("HaCWINV2-XRQ", "HaCWINV2-XRQ_R193C")) %>%
  mutate(
    perc_hydro = pmax(0, pmin(100, 100 * (tem_mean - Sucrose_g.L) / tem_mean)),
    Modality   = factor(Modality, levels = c("HaCWINV2-XRQ", "HaCWINV2-XRQ_R193C"))
  ) %>%
  group_by(Modality, Souche) %>%
  summarise(
    perc_hydro_clone = mean(perc_hydro, na.rm = TRUE),
    n_rep            = sum(!is.na(perc_hydro)),
    .groups = "drop"
  )

clone_hydrolysis


# --- Wilcoxon rank-sum test ---
# Two-sided test on clone means (normal approximation).
wilcox.test(perc_hydro_clone ~ Modality, data = clone_hydrolysis, exact = FALSE)


# --- Figure 2B ---
# Boxplots of clone means; one point per clone.
set.seed(1)
ggplot(clone_hydrolysis, aes(x = Modality, y = perc_hydro_clone, fill = Modality)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.75) +
  geom_jitter(
    aes(shape = Modality),
    colour = "black",
    width  = 0.15,
    size   = 2.8,
    alpha  = 0.95
  ) +
  scale_fill_manual(
    values = c("HaCWINV2-XRQ" = "grey30", "HaCWINV2-XRQ_R193C" = "grey70"),
    guide  = "none"
  ) +
  scale_shape_manual(
    values = c("HaCWINV2-XRQ" = 16, "HaCWINV2-XRQ_R193C" = 17),
    guide  = "none"
  ) +
  scale_x_discrete(
    labels = c(
      "HaCWINV2-XRQ"       = expression(plain(HaCWINV2) * "-" * plain(XRQ)),
      "HaCWINV2-XRQ_R193C" = expression(plain(HaCWINV2) * "-" * plain(XRQ)[plain(R193C)])
    )
  ) +
  labs(x = NULL, y = "Sucrose hydrolysis (%)") +
  coord_cartesian(ylim = c(0, 114)) +
  theme_natcomm