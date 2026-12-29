# Trivariate-Dependence: Modeling Compound Flooding Risks

[![Paper](https://img.shields.io/badge/Paper-J.%20Mar.%20Sci.%20Eng.%202026-blue)](https://doi.org/10.3390/jmse14212056)

This repository contains the R code and datasets used to investigate compound flooding risks in **Bridgeport, Connecticut** by using trivariate copula models, incorporating non-tidal residual sea level, precipitation, and directional wind components (u_t, v_t) to improve flood risk assessment and understand the causes and relationships between variables responsible for compound flood risks. The analysis uses 51 years of NOAA data (1973–2023).

![Sea level residual against precipitation and westward wind](figures/rain_vs_wind.png)

*Daily maximum sea level residual against (a) daily precipitation and (b) westward wind. Rainfall shows no clear link to extreme sea levels, while westward wind shows a clear positive one. Figure from Chandak et al. (2026), CC BY 4.0.*

## Key findings

* Westward winds strengthen the joint extremes of rainfall and sea level, so wind direction matters for compound flood risk.
* The westward-wind triad is best fit by the Gumbel copula (upper-tail dependence); the other two triads by the t-copula, so a single model does not fit all wind regimes.
* Analyses that look at one or two variables at a time can miss this wind-driven dependence.

## Data

Daily maxima of sea level residual, precipitation and the two wind components, 1973–2023 (18,615 days).

![Daily time series, 1973-2023](figures/data_time_series.png)

## Model selection

Mean BIC over 50 jittered imputations (lower is better; best per triad in bold). Full estimates and standard errors are in Table 1 of the paper.

| Copula | Triad 1: (D, P, −u) | Triad 2: (−D, P, u) | Triad 3: (D, P, v) |
|---|---|---|---|
| Flipped Clayton | −5638.85 | −70.57 | −1599.63 |
| Gumbel | **−5784.31** | 5.05 | −1200.98 |
| Frank | −4236.93 | 9.17 | −590.62 |
| Gaussian | −4884.32 | −3262.06 | −2216.29 |
| t | −5079.96 | **−3472.81** | **−2480.79** |

## Methods at a glance

* Five copula families fitted to each triad, compared by BIC with Rosenblatt goodness-of-fit diagnostics.
* Dry days (zero precipitation) handled by jittering with multiple imputation over 50 datasets, pooled by Rubin's rules.
* Missing sea-level and wind records imputed before fitting.

<details>
<summary>Goodness-of-fit diagnostics (Rosenblatt QQ plots)</summary>

![Rosenblatt QQ plots for five copula families and three triads](figures/copula_adequacy.png)

Points on the 45° line (red) indicate an adequate fit.
</details>

## Structure

* **code**: Contains R scripts and analysis files.
    * `data_processing.R`: Pre-processing of datasets and plots.
    * `Rubins.R`: Fits five copula families to each triad, with dry-day precipitation zeros jittered 50 times and results pooled by Rubin's rules.
* **additional_analysis**: Adequacy QQ plots, declustering, and missing-data imputation checks.
* **data**: Source datasets including wind speed, direction, precipitation, and sea levels.
* **figures**: Figures shown in this README (from the paper).

## Requirements

The analysis is performed using **R (version 4.0+)**. To run the scripts, install the following dependencies:

```r
install.packages(c("copula", "evd", "MASS", "tidyverse", "dplyr"))
```

## Citation

Chandak, K., Ren, Z., de Vos, M., Ravishanker, N., & O'Donnell, J. (2026). Co-Occurrence of Extreme Precipitation, Sea Level and Wind: Statistical Perspective. *Journal of Marine Science and Engineering*, 14, 2056. https://doi.org/10.3390/jmse14212056

```bibtex
@article{chandak2026cooccurrence,
  title   = {Co-Occurrence of Extreme Precipitation, Sea Level and Wind: Statistical Perspective},
  author  = {Chandak, K. and Ren, Z. and de Vos, M. and Ravishanker, N. and O'Donnell, J.},
  journal = {Journal of Marine Science and Engineering},
  volume  = {14},
  pages   = {2056},
  year    = {2026},
  doi     = {10.3390/jmse14212056}
}
```
