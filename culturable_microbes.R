# =============================================================================
# culturable_microbes.R
#
# Culturable bacteria and fungi in nectar of netted plants (2024): colony
# counts per plate on bacteriological (TSA, R2A) and mycological (PDA, YM)
# media.
#
# Produces:
#   Table S3
#   Number of bacteriological plates, plates without growth (n and %) and mean
#   number of colonies per positive plate cited in Results ("The HaCWINV2
#   allele impacts nectar microbial diversity")
#
# Input:
#   data/isolates/ISOLATS_CWINV.xlsx
#     one row per plate
#     Media        TSA, R2A, PDA or YM
#     Nb_colonies  number of colonies after incubation
#
# =============================================================================

library(readxl)
library(dplyr)


# --- Import ---
plates <- read_xlsx("data/isolates/ISOLATS_CWINV.xlsx")


# --- Colony counts per medium type ---
# Bacteria: TSA and R2A; fungi: PDA and YM. Counts are summarised per plate.
plates %>%
  filter(Media %in% c("TSA", "R2A", "PDA", "YM")) %>%
  mutate(Target = if_else(Media %in% c("TSA", "R2A"), "Bacteria", "Fungi")) %>%
  group_by(Target) %>%
  summarise(
    n_plates      = n(),
    n_zero        = sum(Nb_colonies == 0),
    pct_zero      = 100 * n_zero / n_plates,
    n_positive    = sum(Nb_colonies > 0),
    mean_all      = mean(Nb_colonies),
    mean_positive = mean(Nb_colonies[Nb_colonies > 0])
  )