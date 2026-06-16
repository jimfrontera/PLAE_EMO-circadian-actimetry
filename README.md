# Circadian Actimetry Analysis — PLAE Mouse Model

This repository contains the R code used to analyse home-cage locomotor activity and assess circadian rhythmicity in a mouse model of prenatal and lactational alcohol exposure (PLAE), as reported in [add manuscript citation upon acceptance].

## Overview

Spontaneous locomotor activity was recorded continuously for six consecutive days in water-exposed control and PLAE mice at two developmental timepoints (postnatal day 40 and postnatal day 70). Circadian rhythmicity was assessed by fitting cosinor models to the averaged 24-hour activity profile of each group using the [`kronos`](https://github.com/thomazbastiaanssen/kronos) R package (v1.0.0).

## Citation

If you use this code, please cite the analysis package:

> Bastiaanssen TFS, Leigh SJ, Tofani GSS, Gheorghe CE, Clarke G, Cryan JF (2023). Kronos: circadian rhythmicity analysis in microbiome and other 'omics datasets. *Neuroscience Applied*, 2, 102619. https://doi.org/10.1016/j.nsa.2023.102619

## Repository contents

| File | Description |
|---|---|
| `ActimetryKronos.Rmd` | Main analysis script: loads raw activity data, fits group-level cosinor models (pooling all animals within each group), generates plots, and exports statistical results |
| `per_animal_sensitivity_check.R` | Sensitivity analysis: fits a separate cosinor model per individual animal and compares groups using simple t-tests (n = number of animals), as a check on whether group differences from the pooled model are robust to animal-level replication |
| `per_animal_cosinor_PD40.csv` / `per_animal_cosinor_PD70.csv` | Output of the sensitivity analysis: mesor, amplitude, acrophase, and R² for each individual animal |
| `P40.xlsx` / `P70.xlsx` | Raw activity input data (animal ID, group, day, hourly timepoint, activity counts)* |

*Include the raw data files only if your data-sharing policy and ethics approval permit public release. Otherwise replace this row with "Data available upon reasonable request from the corresponding author."

## Input data structure

Whether or not the raw files above are included in this repository, the scripts expect input data in the following long-format structure (one row per animal, per day, per hourly timepoint):

| Column | Type | Description |
|---|---|---|
| `UniqueID` | character | Identifier combining animal and timepoint (e.g. `C1-1`); not used directly by the analysis |
| `Animal` | character | Unique animal identifier (e.g. `C1`, `PLAE3`) |
| `Group` | character | Treatment group: `Water` (control) or `PLAE` |
| `Day` | integer | Recording day, 1–6 |
| `Timepoint` | integer | Hour of the 24-h cycle, 1–24, corresponding to Zeitgeber Time (ZT); see Methods for ZT definition |
| `Activity` | numeric | Locomotor activity, recorded as infrared beam-break counts during that hour |

Each animal therefore contributes 6 days × 24 hourly timepoints = 144 rows. The analysis first averages `Activity` across the 6 days for each animal/timepoint combination before fitting cosinor models. A minimal example (first animal, first day only):

```
UniqueID,Animal,Group,Day,Timepoint,Activity
C1-1,C1,Water,1,1,878
C1-2,C1,Water,1,2,0
C1-3,C1,Water,1,3,241
...
```

## Requirements

- R (≥ 4.2)
- R packages: `kronos`, `readxl`, `dplyr`, `ggplot2`

Install with:

```r
install.packages(c("kronos", "readxl", "dplyr", "ggplot2"))
```

## Usage

1. Place the input Excel file (`P40.xlsx` or `P70.xlsx`) in the working directory.
2. Open `ActimetryKronos.Rmd` in RStudio and update the input file name in the data-loading step if analysing a different age group.
3. Knit or run the script. Outputs include:
   - `kronos_groupwise_stats.csv` — per-group rhythmicity statistics (R², p-value, mesor, acrophase, amplitude)
   - `kronos_pairwise_stats.csv` — between-group ANOVA comparison of cosinor parameters
   - `kronos_sinusoid_curve.csv` — reconstructed fitted curves for plotting
   - `kronos_sinusoid.png`, `kronos_sinusoid_clean.png`, `kronos_circle.png` — figures

## Notes on statistical approach

Cosinor models in the main analysis were fit by pooling all animals' hourly activity averages within each group (Water vs. PLAE) and comparing groups using the built-in pairwise ANOVA framework of `kronos()`. Animal identity was not included as a random or fixed effect in this model; residual degrees of freedom therefore reflect the number of animal–timepoint observations rather than the number of animals.

`per_animal_sensitivity_check.R` addresses this directly by fitting cosinor models per individual animal and comparing groups with animal as the unit of replication (n = 4–5 per group). The direction and approximate magnitude of group differences in mesor, amplitude, and acrophase are consistent between the two approaches, but statistical significance is reduced under the per-animal test given the small sample size — see `per_animal_cosinor_PD40.csv` / `per_animal_cosinor_PD70.csv` for full per-animal values.

## License

MIT License — see `LICENSE`.

## Contact

For questions about this analysis, contact [corresponding author email].
