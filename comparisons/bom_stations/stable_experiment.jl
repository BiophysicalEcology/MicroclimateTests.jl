# Variants of the surface-layer treatment at one station, first chunk years; minima vs observed terrestrial minimum
for f in ("config", "observations", "forcing", "frost_metrics", "thermometer", "model")
    include(raw"c:/git/MicroclimateTests.jl/comparisons/bom_stations/" * f * ".jl")
end
using Statistics, Printf
n = parse(Int, get(ARGS, 1, "89085")); years = 1990:1994
station = station_with_elevation(first(eachrow(filter(r -> r.station_number == n, load_frost_stations()))))
silo = silo_station_data(n)
forcing = station_forcing(station, barra_surface_forcing(station), silo; calibration = :daily_anchored)
observations = load_station_observations(n)
soil_profile = station_soil_profile(station)
deep_soil = deep_soil_temperature_series(forcing)
variants = [
    "default (neutral when stable, u* ≥ 0.1)" => MoninObukhov(),
    "iterated stability, u* ≥ 0.1" => MoninObukhov(; surface_stability = IteratedSurfaceStability()),
    "iterated stability, u* ≥ 0.01" => MoninObukhov(; surface_stability = IteratedSurfaceStability(), min_friction_velocity = 0.01u"m/s"),
    "default, u* ≥ 0.01" => MoninObukhov(; min_friction_velocity = 0.01u"m/s"),
]
configurations = split(get(ARGS, 2, "bare_ground,grass_canopy"), ",") .|> Symbol
results = Dict()
tasks = []
for (name, blm) in variants, configuration in configurations
    push!(tasks, (name, configuration) => Threads.@spawn begin
        model = build_frost_model(station, soil_profile, configuration; boundary_layer_model = blm)
        saturation = 1 .- soil_profile.bulk_density ./ soil_profile.mineral_density
        state = (temperature = fill(u"K"(deep_soil.deep_soil_temperature[1] * u"°C"), length(SOIL_DEPTHS)), moisture = min.(0.2, saturation))
        _, state = solve_chunk(model, forcing[year.(forcing.datetime) .== 1990, :], deep_soil, state)
        rows = findall(t -> year(t) in years, forcing.datetime)
        t = @elapsed output, _ = solve_chunk(model, forcing[rows, :], deep_soil, state)
        hourly = add_thermometer_temperature!(hourly_frost_table(output, forcing[rows, :], configuration))
        daily = configuration === :grass_canopy ? daily_frost_predictions(hourly, station; frost_column = :leaf_frost, standing_frost_column = :leaf_standing_frost) :
                daily_frost_predictions(hourly, station)
        (innerjoin(observations, daily; on = :date), t)
    end)
end
println("station $n $(station.station_name), $(first(years))–$(last(years)), calibrated BARRA")
for ((name, configuration), task) in tasks
    joined, t = fetch(task)
    v = joined[joined.reporting_valid .& .!ismissing.(joined.grass_minimum_temperature), :]
    err = v.minimum_thermometer_temperature .- v.grass_minimum_temperature
    cold = v.grass_minimum_temperature .< -1
    mild = v.grass_minimum_temperature .> 10
    obs = coalesce.(v.frost_observed, false); pred = v.minimum_thermometer_temperature .<= -1
    H = count(pred .& obs) / count(obs); F = count(pred .& .!obs) / count(.!obs)
    standing = coalesce.(v.peak_standing_frost, 0.0) .>= VISIBLE_FROST_THRESHOLD
    Hs = count(standing .& obs) / count(obs); Fs = count(standing .& .!obs) / count(.!obs)
    @printf("%-13s %-42s %4.1f min | bias %+.2f, obs<-1 %+.2f, obs>10 %+.2f, RMSE %.2f, slope %.2f | thermometer PSS %.2f bias %.2f | standing frost PSS %.2f bias %.2f\n",
        configuration, name, t / 60, mean(err), mean(err[cold]), mean(err[mild]), sqrt(mean(err .^ 2)),
        cov(v.grass_minimum_temperature, v.minimum_thermometer_temperature) / var(v.grass_minimum_temperature),
        H - F, count(pred) / count(obs), Hs - Fs, count(standing) / count(obs))
end
