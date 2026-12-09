# BARRA-R2 (raw and calibrated) and SILO against BoM station observations, by synoptic hour
#   julia --project=c:/git/BiophysicalEcologyEnv -t auto comparisons/bom_stations/forcing_evaluation.jl [station numbers...]
# Needs data/bom_database/bom_three_hourly.csv (fetch_bom_database.R)

include("config.jl")
include("observations.jl")
include("forcing.jl")
include("bom_database.jl")

const STEFAN_BOLTZMANN = 5.670374419e-8

dew_point(vapour_pressure_Pa) = (l = log(vapour_pressure_Pa / 610.94); 243.04 * l / (17.625 - l))  # Magnus, °C
sky_emissivity(longwave, temperature_C) = longwave / (STEFAN_BOLTZMANN * (temperature_C + 273.15)^4)

function error_row(station_number, source, variable, hour, model, observed)
    keep = .!ismissing.(model) .& .!ismissing.(observed)
    x, y = Float64.(observed[keep]), Float64.(model[keep])
    n = length(x)
    n < 30 && return nothing
    return (; station_number, source, variable, hour, n, observed_mean = mean(x), model_mean = mean(y),
              bias = mean(y .- x), rmse = sqrt(mean((y .- x) .^ 2)), correlation = cor(x, y))
end

# Hourly series interpolated to each BoM synoptic observation (local standard time)
function at_synoptic_times(forcing, station, observation_times)
    solar = [t - station.utc_offset + solar_offset(station.longitude) for t in observation_times]
    at(column) = [interpolate_series(forcing.datetime, forcing[!, column], τ) for τ in solar]
    temperature = at(:air_temperature)
    vapour = vapour_pressure.(at(:relative_humidity), temperature)
    return (; temperature, dew_point = dew_point.(vapour), wind_speed = at(:wind_speed),
              sky_emissivity = sky_emissivity.(at(:downwelling_longwave), temperature))
end

function evaluate_station(station_row, bom)
    station = station_with_elevation(station_row)
    observed = bom[bom.station_number .== station.station_number, :]
    nrow(observed) == 0 && return NamedTuple[]
    silo = silo_station_data(station.station_number)
    barra = barra_surface_forcing(station)
    calibrated = calibrate_barra_temperature(barra, silo, station)
    wind_mapped = station_forcing(station, barra, silo; calibration = :daily_anchored, observed)
    rows = NamedTuple[]
    keep!(r) = r === nothing || push!(rows, r)
    for hour in SYNOPTIC_HOURS
        o = synoptic_observations(observed, hour)
        o = o[first(barra.datetime) + Day(1) .<= o.time .<= last(barra.datetime) - Day(1), :]
        nrow(o) == 0 && continue
        for (source, forcing) in (("barra_raw", barra), ("barra_calibrated", calibrated))
            m = at_synoptic_times(forcing, station, o.time)
            keep!(error_row(station.station_number, source, "air_temperature", hour, m.temperature, o.air_temperature))
            keep!(error_row(station.station_number, source, "dew_point", hour, m.dew_point, o.dew_point))
            source == "barra_raw" || continue
            keep!(error_row(station.station_number, source, "wind_speed_10m", hour, m.wind_speed, o.wind_speed))
            # Cloud: BARRA's sky emissivity against observed oktas
            keep!(error_row(station.station_number, source, "sky_emissivity_vs_cloud_oktas", hour, m.sky_emissivity, o.cloud_oktas))
        end
        if wind_mapped !== nothing
            m = at_synoptic_times(wind_mapped, station, o.time)
            keep!(error_row(station.station_number, "barra_wind_mapped", "wind_speed_10m", hour,
                            m.wind_speed ./ (BARRA_WIND_HEIGHT / BOM_WIND_HEIGHT)^0.15, o.wind_speed))
        end
    end
    # SILO daily against the station's own daily records
    days = innerjoin(select(observed, :date, :minimum_temperature, :maximum_temperature, :vapour_pressure_0900),
                     select(silo, :date, :min_temp, :max_temp, :vp, :min_temp_source, :max_temp_source); on = :date)
    keep!(error_row(station.station_number, "silo", "minimum_temperature", -1, days.min_temp, days.minimum_temperature))
    keep!(error_row(station.station_number, "silo", "maximum_temperature", -1, days.max_temp, days.maximum_temperature))
    keep!(error_row(station.station_number, "silo", "vapour_pressure_0900_hPa", 9, days.vp, days.vapour_pressure_0900))
    infilled = days.min_temp_source .!= 0
    keep!(error_row(station.station_number, "silo_infilled_only", "minimum_temperature", -1, days.min_temp[infilled], days.minimum_temperature[infilled]))
    return rows
end

function main(arguments)
    stations = load_frost_stations()
    isempty(arguments) || (stations = stations[stations.station_number .∈ Ref(parse.(Int, arguments)), :])
    bom = load_bom_three_hourly()
    results = Vector{Vector{NamedTuple}}(undef, nrow(stations))
    Threads.@threads for i in 1:nrow(stations)
        results[i] = try
            evaluate_station(stations[i, :], bom)
        catch e
            @warn "station $(stations.station_number[i]) failed" exception = e
            NamedTuple[]
        end
    end
    table = DataFrame(reduce(vcat, results))
    CSV.write(joinpath(OUTPUT_DIRECTORY, "forcing_evaluation.csv"), table)
    summary = combine(groupby(table, [:source, :variable, :hour]), nrow => :stations,
        [c => median => c for c in (:observed_mean, :model_mean, :bias, :rmse, :correlation)]...)
    show(sort(summary, [:variable, :source, :hour]); allrows = true, allcols = true)
    println()
end

main(ARGS)
