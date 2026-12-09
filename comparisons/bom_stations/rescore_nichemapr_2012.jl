# Step 1: reproduce the 2012 confusion counts from the cached files, then rescore under the fixed logic
#   julia --project=c:/git/BiophysicalEcologyEnv comparisons/bom_stations/rescore_nichemapr_2012.jl

include("config.jl")
include("observations.jl")
include("frost_metrics.jl")

stations = load_frost_stations()
println("$(nrow(stations)) stations with cached observations")

# 2012 file: columns [5:8] are TN, FP, FN, TP (the 2012 labels 'mod_true-','mod_false-','mod_true+','mod_false+' are misleading)
confusion_2012 = CSV.read(NICHEMAPR_CONFUSION_FILE, DataFrame)
confusion_2012.station_name = strip.(string.(confusion_2012.station_nam))
count_value(x) = ismissing(x) || string(x) == "NA" ? 0 : parse(Int, string(x))  # NA: class absent
counts_2012 = Dict(r.station_name => Tuple(count_value(r[k]) for k in 6:13) for r in eachrow(confusion_2012))

negate(x) = ismissing(x) ? missing : -x

reproduced = 0; compared = 0
rows = NamedTuple[]
for station in eachrow(stations)
    observations = load_station_observations(station.station_number)

    # 2012 logic: every row, reported frost, NicheMapR flag and AWAP-tmin 2 °C rule
    old_model = confusion_matrix(observations.nichemapr_frost_predicted, observations.frost_observed)
    old_screen = confusion_matrix([ismissing(t) ? missing : t <= SCREEN_FROST_THRESHOLD for t in observations.awap_minimum_temperature],
                                  observations.frost_observed)
    if haskey(counts_2012, station.station_name)
        global compared += 1
        mine = (old_model.true_negative, old_model.false_positive, old_model.false_negative, old_model.true_positive,
                old_screen.true_negative, old_screen.false_positive, old_screen.false_negative, old_screen.true_positive)
        # R's confusion() shifts cells when a class is absent: compare totals then
        one_class_absent = (old_model.true_positive + old_model.false_positive == 0) ||
                           (old_screen.true_positive + old_screen.false_positive == 0)
        matches = mine == counts_2012[station.station_name] ||
                  (one_class_absent && sum(mine) == sum(counts_2012[station.station_name]) && mine[1] == counts_2012[station.station_name][1])
        matches ? (global reproduced += 1) :
            println("  $(station.station_name): 2012 $(counts_2012[station.station_name]) vs here $mine")
    end
    for (method, c) in ((:nichemapr_2012, old_model), (:screen_rule_awap_tmin, old_screen))
        push!(rows, (; station.station_number, station.station_name, station.latitude, station.longitude,
                       method, reference = :reported_frost, period = "year_2012_logic", c...,
                       area_under_curve = missing, excluded_days = 0))
    end

    # Fixed logic: valid reporting years, two references, frost season and whole year
    valid = observations[observations.reporting_valid, :]
    predictors = (
        nichemapr_2012 = valid.nichemapr_frost_predicted,
        screen_rule_bom_tmin = [ismissing(t) ? missing : t <= SCREEN_FROST_THRESHOLD for t in valid.screen_minimum_temperature],
        screen_rule_awap_tmin = [ismissing(t) ? missing : t <= SCREEN_FROST_THRESHOLD for t in valid.awap_minimum_temperature],
    )
    scores = (
        nichemapr_2012 = negate.(valid.nichemapr_minimum_surface_temperature),
        screen_rule_bom_tmin = negate.(valid.screen_minimum_temperature),
        screen_rule_awap_tmin = negate.(valid.awap_minimum_temperature),
    )
    references = (reported_frost = valid.frost_observed, terrestrial_frost = valid.terrestrial_frost_observed)
    for (period, in_period) in (("year", trues(nrow(valid))), ("frost_season", month.(valid.date) .∈ Ref(FROST_SEASON_MONTHS)))
        for (reference, observed) in pairs(references), (method, predicted) in pairs(predictors)
            observed_in_period = observed[in_period]
            count(!ismissing, observed_in_period) == 0 && continue
            c = confusion_matrix(predicted[in_period], observed_in_period)
            push!(rows, (; station.station_number, station.station_name, station.latitude, station.longitude,
                           method, reference, period, c...,
                           area_under_curve = area_under_curve(scores[method][in_period], observed_in_period),
                           excluded_days = nrow(observations) - nrow(valid)))
        end
    end
end
println("2012 confusion counts reproduced for $reproduced of $compared stations")

rescored = DataFrame(rows)
mkpath(OUTPUT_DIRECTORY)
CSV.write(joinpath(OUTPUT_DIRECTORY, "nichemapr_2012_rescored.csv"), rescored)

summary = combine(groupby(rescored, [:reference, :period, :method]),
    nrow => :stations,
    :error_rate => median, :peirce_skill_score => median, :frequency_bias => median,
    :equitable_threat_score => median, :area_under_curve => (x -> (v = collect(skipmissing(x)); isempty(v) ? missing : median(v))) => :area_under_curve_median)
show(summary; allrows = true, allcols = true)
println()
