# Frost skill at cold sites (high elevation or high latitude) and by 06:00 cloud cover
# julia --project=<env with CSV, DataFrames> cold_sites.jl

using CSV, DataFrames, Statistics, Printf

const BOM_FROST_DIRECTORY = @__DIR__
const OUTPUT_DIRECTORY = joinpath(BOM_FROST_DIRECTORY, "outputs")
const COLD_ELEVATION = 600.0   # m
const COLD_LATITUDE = -40.0    # Tasmania
const FROST_SEASON_MONTHS = 4:11

const METHODS = [
    ("grass", "barra_calibrated", "grass_canopy", "thermometer_minimum"),
    ("bare ground", "barra_calibrated", "bare_ground", "thermometer_minimum"),
    ("NicheMapR 2012", missing, missing, "nichemapr_2012"),
    ("2 °C rule", missing, missing, "station_screen_2C"),
]

station_elevation(n) = first(CSV.read(joinpath(BOM_FROST_DIRECTORY, "data", "silo", "silo_station_$(n).csv"), DataFrame; select = [:elevation]).elevation)

function station_table()
    scores = CSV.read(joinpath(OUTPUT_DIRECTORY, "scores_by_station.csv"), DataFrame)
    scores = filter(r -> isequal(r.reference, "reported_frost") && isequal(r.period, "frost_season"), scores)
    stations = unique(scores[:, [:station_number, :station_name, :latitude]])
    stations.elevation = station_elevation.(stations.station_number)
    stations.cold = (stations.elevation .>= COLD_ELEVATION) .| (stations.latitude .<= COLD_LATITUDE)
    for (name, forcing, surface, method) in METHODS
        pss = Float64[]
        for n in stations.station_number
            r = filter(r -> r.station_number == n && isequal(r.method, method) && isequal(r.forcing, forcing) && isequal(r.surface_configuration, surface), scores)
            push!(pss, nrow(r) == 1 ? r.peirce_skill_score[1] : NaN)
        end
        stations[!, name] = pss
    end
    return stations
end

# Valid frost-season days with each method's prediction and 06:00 cloud
function station_days(n)
    daily = CSV.read(joinpath(OUTPUT_DIRECTORY, "daily", "daily_$(n).csv"), DataFrame)
    run(surface) = daily[(daily.surface_configuration .== surface) .& (daily.forcing .== "barra_calibrated"), :]
    grass, bare = run("grass_canopy"), run("bare_ground")
    days = DataFrame(date = grass.date, valid = grass.reporting_valid, observed = grass.frost_observed, cloud = grass.cloud_cover_0600,
        silo_minimum = grass.silo_minimum_temperature)
    days[!, "grass"] = grass.minimum_thermometer_temperature .<= -1.0
    days[!, "bare ground"] = innerjoin(select(grass, :date), select(bare, :date, :minimum_thermometer_temperature); on = :date).minimum_thermometer_temperature .<= -1.0
    days[!, "NicheMapR 2012"] = grass.nichemapr_frost_predicted
    days[!, "2 °C rule"] = [ismissing(t) ? missing : t <= 2.0 for t in grass.silo_minimum_temperature]
    days = days[days.valid .& (month.(days.date) .∈ Ref(FROST_SEASON_MONTHS)) .& .!ismissing.(days.cloud), :]
    days.station_number .= n
    return days
end

using Dates
cloud_class(oktas) = oktas <= 2 ? "clear (0–2 oktas)" : oktas <= 5 ? "partly (3–5)" : "overcast (6–8)"

function contingency(predicted, observed)
    keep = .!ismissing.(predicted) .& .!ismissing.(observed)
    p, o = Bool.(predicted[keep]), Bool.(observed[keep])
    hits, misses = count(p .& o), count(.!p .& o)
    false_alarms, correct_negatives = count(p .& .!o), count(.!p .& .!o)
    hit_rate = hits / max(hits + misses, 1)
    false_alarm_rate = false_alarms / max(false_alarms + correct_negatives, 1)
    return (; hit_rate, false_alarm_rate, pss = hit_rate - false_alarm_rate, bias = (hits + false_alarms) / max(hits + misses, 1))
end

function main()
    stations = station_table()
    CSV.write(joinpath(OUTPUT_DIRECTORY, "station_skill_elevation_latitude.csv"), stations)
    cold = sort(stations[stations.cold, :], :elevation, rev = true)
    println("Cold sites (elevation ≥ $(Int(COLD_ELEVATION)) m or latitude ≤ $(COLD_LATITUDE)°): $(nrow(cold)) of $(nrow(stations))")
    @printf("%-7s %-30s %6s %6s %6s %6s %8s %6s\n", "station", "name", "lat", "elev", "grass", "bare", "NMR2012", "2C")
    for r in eachrow(cold)
        @printf("%-7d %-30s %6.1f %6.0f %6.2f %6.2f %8.2f %6.2f\n", r.station_number, first(strip(r.station_name), 30), r.latitude, r.elevation,
                r.grass, r[Symbol("bare ground")], r[Symbol("NicheMapR 2012")], r[Symbol("2 °C rule")])
    end
    println("\nMedian Peirce skill, cold vs other sites")
    for (name, _, _, _) in METHODS
        @printf("  %-16s cold %.2f   other %.2f\n", name, median(filter(!isnan, cold[!, name])), median(filter(!isnan, stations[.!stations.cold, name])))
    end
    days = reduce(vcat, [station_days(n) for n in stations.station_number])
    days.cold = in.(days.station_number, Ref(Set(cold.station_number)))
    days.cloud_class = cloud_class.(days.cloud)
    println("\nPooled frost-season days by 06:00 cloud (hit rate / false alarm rate / PSS / frequency bias)")
    for group in (true, false), class in ("clear (0–2 oktas)", "partly (3–5)", "overcast (6–8)")
        d = days[(days.cold .== group) .& (days.cloud_class .== class), :]
        @printf("\n%-6s %-18s days %6d  observed frost rate %.3f\n", group ? "cold" : "other", class, nrow(d), mean(d.observed))
        for (name, _, _, _) in METHODS
            c = contingency(d[!, name], d.observed)
            @printf("    %-16s H %.2f  F %.3f  PSS %.2f  bias %.2f\n", name, c.hit_rate, c.false_alarm_rate, c.pss, c.bias)
        end
    end
end

main()
