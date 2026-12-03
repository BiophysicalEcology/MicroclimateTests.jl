# ozflux

Runs Microclimate.jl at the TERN OzFlux flux towers ([ozflux.org.au](https://ozflux.org.au/)) and scores it against their observations.

## Setup

- `./download_ozflux.sh` downloads every site's OzFlux L3 file into `data/`.
- BARRA-R2, MODIS leaf area and SRTM elevation download on first use, into `data/`.
- SLGA soil needs a TERN API key in `RASTERDATASOURCES_SLGA_TERN_API_KEY`.

## Run

```
julia --project -t auto comparison.jl   # every site, stats and plots into the outputs folder
julia --project single_site.jl          # one site, for debugging
julia --project site_plots.jl           # cross-site plots from comparison.jl's all_stats.csv
julia --project compare_runs.jl <old> <new>   # per variable, sites better, the same or worse between two runs
```

## micropoint

With `OZFLUX_MICROPOINT=true`, `comparison.jl` also runs [micropoint](https://github.com/ilyamaclean/micropoint)'s vegetated `RunModelFull` at every site, on the same tower forcing, canopy and soil, with no litter in either, through `run_micropoint.R` (install it with `../../micropoint/install_micropoint.R`). micropoint is scored against the same observations with the same variable names, into `micropoint_stats.csv`, and the summary compares the two models over the sites and variables both have, the air at every sensor height included (micropoint's air above the canopy is its `*_above` output). micropoint's vegetated run returns no surface fluxes; a build of its `flux-outputs` branch (H, L and G, the bare-ground run's outputs, from the vegetated run) scores them too. Speed is measured at one site (`benchmark_site` in `config.jl`), after the others finish: Microclimate.jl's compiled solve, then micropoint's run, each alone on the machine.

## Forcing gaps

Tower forcing gaps longer than `OZFLUX_MAX_INTERPOLATED_GAP` hours come from BARRA-R2, fitted to the tower where both report; shorter ones are interpolated. Missing rain comes from SILO's daily totals (needs `SILO_EMAIL`), spread over the hours as BARRA-R2's rain, which is about 30% too high. Quantities the tower lacks come from BARRA-R2 throughout.

## Snow

Sites with `snow = true` in `settings/sites.toml` (SnowGum, Tumbarumba) run `config.jl`'s `snow_model_choice`. micropoint has no snow.

## Profiles

The whole-record L3 files keep one composite air temperature, wind speed and humidity per height. Where `data/` also has the older per-year files (`<name>_<year>_L3.nc`, `profile_files` in `settings/sites.toml` when the name differs) for the run year, their individual sensors are added: AliceSpringsMulga (1.5-11.5 m), Whroo (1-32 m, run in 2015), WallabyCreek (2-45 m), CalperumChowilla (2-20 m). Each height is scored as `profile_<quantity>`, and each height less the lowest as `profile_difference_<quantity>`, the profile's shape without its level. `profiles_vertical/` has the profiles every 3 hours on a cool, a middling and a warm day with every sensor reporting, micropoint beside the model when it ran.

## Folders

- `settings/` — site settings, data corrections, OzFlux naming conventions, land-cover classes, soil textures
- `data/` — downloaded inputs (not tracked)
- `outputs/<run>/` — results (not tracked)

## Environment variables

| Variable | Default | Choice |
|---|---|---|
| `OZFLUX_OUTPUTS_DIR` | `outputs/default` | output folder |
| `OZFLUX_AIR_PROFILE` | `exact` | in-canopy air profile: `exact` or `bulk` Raupach, `ktheory` |
| `OZFLUX_CANOPY_TOP_ENHANCEMENT` | `6.0` | canopy-top mixing enhancement |
| `OZFLUX_GROUND_STABILITY` | `louis` | ground stability: `louis`, `richardson`, `obukhov` |
| `OZFLUX_UNSTABLE_STABILITY` | `paulson_dyer` | unstable boundary-layer corrections: `paulson_dyer` or `nichemapr` |
| `OZFLUX_STABLE_STABILITY` | `cheng_brutsaert` | stable boundary-layer corrections: `cheng_brutsaert`, `beljaars_holtslag`, `businger_linear`, `nichemapr` |
| `OZFLUX_FREE_CONVECTION` | `0.04` | free-convection velocity floor, m/s |
| `OZFLUX_GROUND_TEMPERATURE` | `soil` | ground temperature in the canopy solve: `soil` or `hour_start` |
| `OZFLUX_GROUND_ROUGHNESS` | from `settings/sites.toml` | ground roughness length for every site, m |
| `OZFLUX_EXTRA_SOIL_DEPTHS` | none | extra soil nodes, m, comma separated |
| `OZFLUX_LONGWAVE` | `radiosity` | longwave: `radiosity`, `layered`, `black_body` |
| `OZFLUX_LITTER` | `site` | litter: `site` or `none`; `none` with `OZFLUX_MICROPOINT=true` unless set |
| `OZFLUX_LITTER_MOISTURE` | `wet` | litter moisture: `dry` or `wet` |
| `OZFLUX_MICROPOINT` | `false` | also run micropoint at every site: `true` or `false` |
| `OZFLUX_MICROPOINT_FROM` | none | an earlier run's outputs folder to read micropoint's results from instead of running R |
| `OZFLUX_MAX_INTERPOLATED_GAP` | `2` | longest forcing gap, hours, interpolated rather than filled from BARRA-R2 |
| `MICROCLIMATETESTS_RESCORE` | `false` | rescore saved results without solving |
