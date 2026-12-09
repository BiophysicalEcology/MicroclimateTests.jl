# Runs Microclimate.jl at BoM frost stations and scores frost predictions
#   julia --project=c:/git/BiophysicalEcologyEnv -t auto comparisons/bom_stations/comparison.jl [station numbers...]
# Stations, and each station's four runs, go on threads
# No arguments: the pilot stations. "all": every station.

include("config.jl")
include("observations.jl")
include("forcing.jl")
include("frost_metrics.jl")
include("thermometer.jl")
include("model.jl")
include("bom_database.jl")

const SURFACE_CONFIGURATIONS = (:bare_ground, :grass_canopy)
# Temperature calibration, and whether the wind is mapped to the station's
const FORCINGS = (barra_raw = (calibration = :none, map_wind = false),
                  barra_calibrated = (calibration = :daily_anchored, map_wind = false),
                  barra_calibrated_wind = (calibration = :daily_anchored, map_wind = true))

negate(x) = ismissing(x) ? missing : -x
at_or_below(x, threshold) = ismissing(x) ? missing : x <= threshold

# Daily model predictions joined to the observations
function station_daily_table(station, observations, forcing, surface_configuration, forcing_name, soil_profile)
    hourly = add_thermometer_temperature!(run_station(station, forcing, surface_configuration; forcing_name, soil_profile))
    grass = surface_configuration === :grass_canopy
    daily = grass ? daily_frost_predictions(hourly, station; frost_column = :leaf_frost, standing_frost_column = :leaf_standing_frost) :
                    daily_frost_predictions(hourly, station)
    joined = innerjoin(observations, daily; on = :date)
    joined.surface_configuration .= surface_configuration
    joined.forcing .= forcing_name
    return joined
end

# Confusion rows for each predictor against each reference, whole year, frost season and month
function score_rows(station, table, method_predictors)
    valid = table[table.reporting_valid, :]
    references = (reported_frost = valid.frost_observed, terrestrial_frost = valid.terrestrial_frost_observed)
    periods = vcat([("year", trues(nrow(valid))), ("frost_season", month.(valid.date) .∈ Ref(FROST_SEASON_MONTHS))],
                   [(monthname(m), month.(valid.date) .== m) for m in 1:12])
    rows = NamedTuple[]
    for (method, (predicted, score)) in pairs(method_predictors(valid)), (reference, observed) in pairs(references), (period, in_period) in periods
        observed_in = observed[in_period]
        count(!ismissing, observed_in) == 0 && continue
        c = confusion_matrix(predicted[in_period], observed_in)
        push!(rows, (; station.station_number, station.station_name, station.latitude, station.longitude,
                       method, reference, period, c..., area_under_curve = area_under_curve(score[in_period], observed_in)))
    end
    return rows
end

model_predictors(valid) = (
    standing_frost = (valid.frost_predicted, valid.peak_standing_frost),
    frost_formed = ([x > 0 for x in valid.frost_formed], valid.frost_formed),
    thermometer_minimum = (at_or_below.(valid.minimum_thermometer_temperature, TERRESTRIAL_FROST_THRESHOLD),
                           negate.(valid.minimum_thermometer_temperature)),
    model_screen_2C = (at_or_below.(valid.minimum_screen_air_temperature, SCREEN_FROST_THRESHOLD),
                       negate.(valid.minimum_screen_air_temperature)),
)

baseline_predictors(valid) = (
    nichemapr_2012 = (valid.nichemapr_frost_predicted, negate.(valid.nichemapr_minimum_surface_temperature)),
    station_screen_2C = (at_or_below.(valid.silo_minimum_temperature, SCREEN_FROST_THRESHOLD), negate.(valid.silo_minimum_temperature)),
    barra_screen_2C = (at_or_below.(valid.barra_minimum_temperature, SCREEN_FROST_THRESHOLD), negate.(valid.barra_minimum_temperature)),
)

function run_comparison_station(station_row, bom)
    station = station_with_elevation(station_row)
    observations = load_station_observations(station.station_number)
    silo = silo_station_data(station.station_number)
    barra = barra_surface_forcing(station)
    extremes = barra_daily_extremes(barra, station, observations.date)
    observations = leftjoin(observations, extremes; on = :date)
    observations = leftjoin(observations, DataFrame(date = silo.date, silo_minimum_temperature = observed_minimum(silo)); on = :date)
    sort!(observations, :date)

    scores = score_rows(station, observations, baseline_predictors)
    for (column, method) in ((:barra_minimum_temperature, :barra), (:nichemapr_minimum_air_temperature, :nichemapr_2012))
        for r in lag_correlation(observations.date, observations[!, column], observations.screen_minimum_temperature)
            push!(scores, (; station.station_number, method, check = "lag_$(r.lag)", r.correlation, r.n))
        end
    end
    error_rows = NamedTuple[(; station.station_number, method = :barra_raw, quantity = :screen_minimum,
                     minimum_temperature_errors(observations.barra_minimum_temperature, observations.silo_minimum_temperature)...)]

    # Each forcing × surface run on its own thread
    soil_profile = station_soil_profile(station)
    observed = bom[bom.station_number .== station.station_number, :]
    forcings = Dict(name => station_forcing(station, barra, silo; f.calibration, observed = f.map_wind ? observed : nothing)
                    for (name, f) in pairs(FORCINGS))
    filter!(p -> p.second !== nothing, forcings)  # no wind-mapped run without wind observations
    runs = [(forcing_name, surface_configuration) for forcing_name in keys(FORCINGS) if haskey(forcings, forcing_name)
            for surface_configuration in SURFACE_CONFIGURATIONS]
    tasks = [Threads.@spawn station_daily_table(station, observations, forcings[name], surface_configuration, name, soil_profile)
             for (name, surface_configuration) in runs]
    daily_tables = fetch.(tasks)
    for ((forcing_name, surface_configuration), table) in zip(runs, daily_tables)
        method = Symbol(forcing_name, :_, surface_configuration)
        append!(scores, [merge(r, (; surface_configuration, forcing = forcing_name)) for r in score_rows(station, table, model_predictors)])
        push!(error_rows, (; station.station_number, method, quantity = :grass_minimum,
                             minimum_temperature_errors(table.minimum_thermometer_temperature, table.grass_minimum_temperature)...))
        push!(error_rows, (; station.station_number, method, quantity = :screen_minimum,
                             minimum_temperature_errors(table.minimum_screen_air_temperature, table.silo_minimum_temperature)...))
    end
    daily = reduce(vcat, daily_tables; cols = :union)
    CSV.write(joinpath(OUTPUT_DIRECTORY, "daily", "daily_$(station.station_number).csv"), daily)
    return scores, error_rows
end

function main(arguments)
    stations = load_frost_stations()
    wanted = isempty(arguments) ? PILOT_STATIONS : arguments == ["all"] ? stations.station_number : parse.(Int, arguments)
    mkpath(joinpath(OUTPUT_DIRECTORY, "daily"))
    bom = load_bom_three_hourly()
    selected = collect(eachrow(filter(r -> r.station_number in wanted, stations)))
    results = Vector{Any}(nothing, length(selected))
    Threads.@threads :dynamic for i in eachindex(selected)
        row = selected[i]
        println("Station $(row.station_number) $(row.station_name)")
        try
            results[i] = run_comparison_station(row, bom)
        catch err
            @warn "station $(row.station_number) failed" exception = (err, catch_backtrace())
        end
    end
    all_scores, all_errors = NamedTuple[], NamedTuple[]
    for r in results
        isnothing(r) && continue
        append!(all_scores, r[1]); append!(all_errors, r[2])
    end
    scores = reduce(vcat, [DataFrame([r]) for r in all_scores]; cols = :union)
    CSV.write(joinpath(OUTPUT_DIRECTORY, "scores_by_station.csv"), scores)
    CSV.write(joinpath(OUTPUT_DIRECTORY, "minimum_temperature_errors.csv"), DataFrame(all_errors))
    return scores
end

scores = main(ARGS)
