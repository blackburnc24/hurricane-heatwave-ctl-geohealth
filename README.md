# Code: Sequential hurricane-heatwave exposure and crisis help-seeking (GeoHealth)

`analysis.R` runs the full analysis from top to bottom.

| Step | Purpose |
|---|---|
| 1 | Build the county-day panel and define hurricane and heatwave exposure |
| 2 | Stack the storm and heatwave cohorts |
| 3 | Fit the stacked difference-in-differences models (Poisson, log-population offset, county, year, day-of-year and cohort fixed effects, county-clustered SEs) |
| 4 | Test parallel trends with event studies and joint Wald tests |
| 5 | Repeat the models with coarsened exact matching weights |

| Manuscript | Code |
|---|---|
| Hurricane effect | Model 1 |
| Heatwave effect | Model 2 |
| Compound effect | Model 3 |
| Supplement S1: combined vs unexposed | Model 4 |
| Supplement S2: compound vs hurricane-only | Model 5 |

## Inputs

Place these in the project folder (or set `GEOHEALTH_PROJECT_DIR`).

- `ctl_county_day_counts.csv`: Crisis Text Line (CTL) county-day counts with the NHC HURDAT2 storm and NOAA nClimGrid heatwave indicators. One row per county and day, no missing days.
- `county_population_ACS2023_5yr_OK_WV_MD_DE_DC.csv`: ACS 2023 5-year county population.

The CTL data are restricted by a data use agreement and are not included. To request access, contact Crisis Text Line's Research team at research@crisistextline.org (https://www.crisistextline.org/research-hub/#partner-with-us).

## Running

Install `tidyverse`, `lubridate`, `slider`, `fixest`, `MatchIt` and `cobalt`, then run `analysis.R`. Set `STORM_TYPE <- "tc"` at the top to use all tropical cyclones instead of hurricanes. Results are saved to `output_hurricane/` (or `output_tc/`).
