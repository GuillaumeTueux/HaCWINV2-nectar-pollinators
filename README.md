# Tueux 2026 - *HaCWINV2*

R code for the analyses in:

> Tueux G., Pouilly N., Bernigaud Samatan J., Blanchet N., Boniface M.-C., Catrice O., Carrère S., Gouzy J., Jacquemot M.-P., Lauber E., Legendre A., Moreau S., Moroldo M., Roldan A., Carlier A., Langlade N.B. (2026). A loss-of-function allele fixed during domestication reshapes nectar chemistry, microbial diversity, and pollinator visits. *Current Biology* 36, 1–11. https://doi.org/10.1016/j.cub.2026.08.022

A single substitution (R193C) in the sunflower cell-wall invertase gene *HaCWINV2* abolishes sucrose hydrolysis and shifts nectar from hexose- to sucrose-rich. In near-isogenic lines, flowers with the functional allele receive more bee visits, and sucrose-rich nectar harbours more diverse fungal communities. The loss-of-function allele is rare in wild sunflowers but common in cultivated lines.

This repository shows how the analyses were done. It is not intended to run as is on the deposited data files, whose names and formats may differ from those used here.

## Scripts

Each script is independent and can be run in any order, from the repository root (input paths are relative to it).

| Script | Produces |
|---|---|
| `scripts/sucrose_hydrolysis_pichia.R` | Figure 2B |
| `scripts/nectar_composition.R` | Figure 1A, Figure 3A |
| `scripts/nectar_production_floral_traits.R` | Figure 3B, Figure S2C, Figure S2D (SI Figure S3-2) |
| `scripts/pollinator_visits.R` | Figure 4, Table S1 (SI Table S3-2) |
| `scripts/culturable_microbes.R` | Colony counts on bacteriological plates reported in Results (data in Table S3, SI Table S3-4) |

Each script also prints the statistics, sample sizes and other values reported in the text and figure legends for these analyses. Figures are displayed, not saved.

### Not produced by this repository

- Figure 5, Figures S3–S5, Table S2: amplicon sequence processing and microbial diversity analyses, https://forge.inrae.fr/aurelien.carlier/attracthol
- Insect detection model (training and inference): https://forge.inrae.fr/astr/public/pollicrop
- Figure 1B (phylogeny and RNA-seq expression), Figure 1C and Figure S1 (protein alignments)
- Figure 2A (SDS-PAGE), Figure S2A–B (UV images, ImageJ)
- Allele frequencies in cultivated and wild panels, and marker similarity between NIL pairs
- Tables S4 and S5 (primers)

## Data

Data are not included in this repository.

- Phenotypic datasets (nectar traits, floret morphology, pollen production, aggregated pollinator visits and meteorological covariates), HaCWINV2 variant tables and OTU tables: Recherche Data Gouv, https://doi.org/10.57745/PRMSCV 
- Nectary RNA-seq: NCBI SRA BioProject PRJNA997576
- Recombinant *K. phaffii* genome sequencing: ENA ERS27228307–ERS27228318
- Nectar 16S rRNA and ITS amplicon sequencing: ENA PRJEB106052

Input files expected by the scripts:

```
data/
  pichia/
    Sucrose_Assay.xlsx              residual sucrose per technical replicate
  nectar/
    Data_Comp_CI_IR_XRQ.xlsx        sugar assays, inbred lines
    Data_Comp_HACWINV.xlsx          sugar assays, NILs
    Data_Nectar_HaCWINV2.xlsx       nectar volume and sugar mass per floret
  florets/
    24EV05_Floret_Size.csv          floret length and width
  pollen/
    Data_Pollen_HaCWINV2.xlsx       dry pollen mass per head
  pollinators/
    detections_2023.csv             insect detections per image (2023-2025)
    detections_2024.csv
    detections_2025.csv
    Metadata_2023.xlsx              plant allele and NIL pair (2023-2025)
    Metadata_2024.xlsx
    Metadata_2025.xlsx
    Meteo_2023.csv                  hourly weather records (2023-2025)
    Meteo_2024.csv
    Meteo_2025.csv
  isolates/
    ISOLATS_CWINV.xlsx              colony counts per plate
```

Expected columns are listed in the header of each script.

## Reproducibility

- Random seeds are set before each figure with jittered points and before the pollinator models (bootstrapped outlier tests). Jittered point positions may differ slightly from the published figures.
- Results were obtained with the R and package versions listed in the Key resources table of the paper.

## Software

R (v4.5.1) with readxl, dplyr, tidyr, lubridate, ggplot2, emmeans, car, glmmTMB, DHARMa and performance. Package versions are given in the Key resources table of the paper.

## Citation

If you use this code, please cite the paper above.
