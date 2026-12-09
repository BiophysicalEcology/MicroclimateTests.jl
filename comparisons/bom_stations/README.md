# BoM frost validation

This folder tests how well Microclimate.jl predicts frost at 107 BoM stations over 1990–2009, using hourly BARRA-R2 forcing. It rebuilds the 2012 NicheMapR frost study (`Frost_loop8.R`) and fixes problems with its scoring.

## Data

**Observations:** `Dropbox/Datasets/bom_frost`. Its README covers the BoM definitions and the caveats.

**Model output from 2012:** `nichemapr_2012/`, holding the confusion and annual results from the NicheMapR AWAP run.

**Caches (not in git):**
- `data/silo`: SILO patched point data for each station. Needs `SILO_EMAIL`.
- `data/barra`: BARRA-R2 point series from NCI THREDDS, cached per variable and month so an interrupted fetch can resume.

## Scripts

Run from the repository root with `julia --project=c:/git/BiophysicalEcologyEnv comparisons/bom_stations/<script>.jl`.

- `rescore_nichemapr_2012.jl` reproduces the 2012 confusion counts at all 107 stations, then scores them again under the fixed logic.
- `fetch_forcing.jl [stations...]` downloads SILO and BARRA for the given stations.
- `comparison.jl [stations... | all]` runs every station two ways (bare ground and a 4 cm grass canopy) under two forcings (raw BARRA, and BARRA tied to the station's daily Tmin and Tmax). It writes:
  - `outputs/daily/daily_<station>.csv`
  - `outputs/scores_by_station.csv`
  - `outputs/minimum_temperature_errors.csv`

## Method

**Forcing.**
- BARRA 2 m temperature and humidity, 10 m wind, and downwelling shortwave and longwave, put on local solar hours (Microclimate.jl's clock).
- Temperature lapse-corrected from the BARRA grid-cell elevation to the station.
- Pressure from the station elevation.
- SILO station daily rain, spread over the hours by BARRA's own hourly rain.

**Observation window.** 18:00 the previous day to 09:00 local clock time, with daylight saving applied. This matches the terrestrial minimum and the frost report at 09:00.

**Predictors.**
- Peak standing frost in the window above 0.01 kg/m². This is on the ground for bare ground, and on top-layer leaves (per m² of leaf) for grass.
- Any frost formed in the window.
- The modelled terrestrial thermometer (a glass cylinder over the grass tips or the ground) at or below −1 °C.
- Modelled screen minimum at or below 2 °C.

**References.**
- The observer's frost report.
- Terrestrial minimum at or below −1 °C, where it was measured.

Station-years with reporting lapses are excluded.

**Scores.** Confusion counts, Peirce skill score, frequency bias, CSI/ETS and ROC AUC, for the whole year, the frost season (April–November) and each month.
