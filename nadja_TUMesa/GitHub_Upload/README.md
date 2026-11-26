# Native grassland mixtures for urban infiltration swales under multifactorial stress – data and R code

Data and analysis script for:

Thiele MF, Berger NK, Teixeira LH, Bauer M, Kollmann J. Native grassland mixtures for urban infiltration swales under multifactorial stress. PLOS ONE (manuscript PONE-D-26-17502, under review).

The script reproduces all statistical analyses and all figures (Fig 1–7, S1–S3 Fig) and prints the values reported in Table 1 and S6–S8 Table.

## Files

| File | Content |
|---|---|
| `TUMmesa2_Analyses_V19.R` | Analysis script (R 4.5.1) |
| `TUMmesa2_DataCombined_BiomassLeafArea2.xlsx` | Aboveground biomass, functional-group biomass and leaf traits. The sheet `Meta` explains every column of every sheet. The script uses sheet 3 (`SLA`, leaf traits per pot and phytometer species), sheet 6 (`Group weight`, functional-group biomass per pot) and sheet 8 (`Treat mean`, means of the two replicate pots per seed mixture × treatment, n = 56). |
| `DataRoots/Raw/TUMmesa2_roots_scans_thiele_JG_LG.TXT` | WinRHIZO export of all root scans (400 dpi); one row per scanned image |
| `DataRoots/Raw/TUM_Mesa02_Roots_Weights.xlsx` | Root sample weights per pot (see below) |
| `DataRoots/Raw/TUM_Mesa02_Roots_Meta.xlsx` | Treatment and seed mixture per pot for the root data (see below) |

### Root weights (`TUM_Mesa02_Roots_Weights.xlsx`)

| Column | Meaning |
|---|---|
| `Plot ID` | Pot ID (1–112), identical to `PotID` in the main data file |
| `Who` | Initials of the person who washed the sample; used as processing batch (batch 1 = RH, batch 2 = JAS, batch 3 = LG; S7 Table) |
| `Date` | Date of washing |
| `Full Sample (g)` | Mass of the whole soil–root sample taken from the pot |
| `Subsample (g)` | Soil mass of the subsample that was washed |
| `Dried Subsample (g)` | Dry mass of the roots washed from this subsample |

Root mass is expressed per gram of soil (`Dried Subsample` / `Subsample` × 1000, mg g⁻¹). Specific root length is root length from the WinRHIZO scan divided by `Dried Subsample` (m g⁻¹). Mean root diameter is surface area / (π × length).

### Root metadata (`TUM_Mesa02_Roots_Meta.xlsx`)

The file keeps the column names of the first-year experiment (Berger et al. 2026). In the present (second-year) experiment the columns mean:

| Column | Meaning in this study |
|---|---|
| `plot_ID` | Pot ID (1–112) |
| `poll` | **Drought** (0/1) |
| `flood` | Flooding (0/1) |
| `heat` | **Microplastic pollution** (0/1) |
| `community` | Seed mixture 1–7 (proportion of mesic seeds 0.10, 0.25, 0.35, 0.50, 0.65, 0.75, 0.90) |

The script performs this recoding (section 8). The main data file stores the nominal mixture ratios 0.33 and 0.67; the proportions of seeds actually sown (0.35 and 0.65) are used in all analyses (recoded in the script).

## How to run

1. Keep the folder structure as in this repository and set the repository folder as working directory (or open it as an RStudio project).
2. Install the packages: `tidyverse`, `readxl`, `janitor`, `car`, `DHARMa`, `emmeans`, `multcomp`, `multcompView`, `lme4`, `patchwork`.
3. Start a clean R session and run the whole script with `source("TUMmesa2_Analyses_V19.R", echo = TRUE)` (RStudio: Source, Ctrl+Shift+S).

Results are printed in the console. Figures are written to `./PLOSOne` (TIFF, as submitted) and previews, session information and a text file with the root results to `./output`.

## Licence

Data and code are released under the Creative Commons Attribution 4.0 International licence (CC BY 4.0).

## Contact

Max F. Thiele, Restoration Ecology, TUM School of Life Sciences, Technical University of Munich (max.thiele@tum.de)
