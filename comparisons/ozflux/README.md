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

With `OZFLUX_MICROPOINT=true`, `comparison.jl` also runs [micropoint](https://github.com/ilyamaclean/micropoint)'s vegetated `RunModelFull` at every site, on the same tower forcing, canopy and soil, with no litter in either, through `run_micropoint.R` (install it with `../../micropoint/install_micropoint.R`). micropoint is scored against the same observations with the same variable names, into `micropoint_stats.csv`, and the summary compares the two models over the sites and variables both have. micropoint's output stops at the canopy top, so heights above it and the surface fluxes are Microclimate.jl only. Speed is measured at one site (`benchmark_site` in `config.jl`), after the others finish: Microclimate.jl's compiled solve, then micropoint's run, each alone on the machine.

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
| `OZFLUX_LITTER` | `site` | litter: `site` or `none`; always `none` with `OZFLUX_MICROPOINT=true` |
| `OZFLUX_LITTER_MOISTURE` | `dry` | litter moisture: `dry` or `wet` |
| `OZFLUX_MICROPOINT` | `false` | also run micropoint at every site: `true` or `false` |
| `MICROCLIMATETESTS_RESCORE` | `false` | rescore saved results without solving |
