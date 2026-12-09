# Per-station plots of observed vs predicted frost days, from comparison.jl's daily tables
# julia --project=<env with CairoMakie, CSV, DataFrames> station_plots.jl [station numbers...]

using CSV, DataFrames, Dates, Statistics, CairoMakie

const OUTPUT_DIRECTORY = joinpath(@__DIR__, "outputs")
const PLOT_DIRECTORY = joinpath(OUTPUT_DIRECTORY, "station_plots")
const FROST_SEASON_MONTHS = 4:11
const PLOT_MONTHS = 3:11
const TERRESTRIAL_FROST_THRESHOLD = -1.0  # °C
const SCREEN_FROST_THRESHOLD = 2.0        # °C

const TEXT_PRIMARY = colorant"#1f1f1f"
const TEXT_SECONDARY = colorant"#6b6b6b"
const GRID = colorant"#e6e6e6"

# Observed in text ink; predictions in fixed categorical order
const SERIES = [
    (key = :observed_reported, label = "Observed: frost reported", color = TEXT_PRIMARY, linestyle = :solid, marker = :circle),
    (key = :observed_terrestrial, label = "Observed: terrestrial min ≤ −1 °C", color = TEXT_PRIMARY, linestyle = :dash, marker = :utriangle),
    (key = :grass_canopy, label = "Microclimate.jl grass, thermometer ≤ −1 °C", color = colorant"#257de0", linestyle = :solid, marker = :rect),
    (key = :bare_ground, label = "Microclimate.jl bare ground, thermometer ≤ −1 °C", color = colorant"#f47230", linestyle = :solid, marker = :diamond),
    (key = :nichemapr_2012, label = "NicheMapR 2012", color = colorant"#00b894", linestyle = :solid, marker = :xcross),
    (key = :station_screen_2C, label = "Station screen Tmin ≤ 2 °C", color = colorant"#f2a600", linestyle = :solid, marker = :cross),
]

at_or_below(x, threshold) = ismissing(x) ? missing : x <= threshold

# One row per valid day: observed and predicted frost flags (calibrated BARRA for the model)
function station_frost_days(daily)
    run(configuration) = daily[(daily.surface_configuration .== configuration) .& (daily.forcing .== "barra_calibrated"), :]
    grass, bare = run("grass_canopy"), run("bare_ground")
    days = select(grass, :date, :reporting_valid, :frost_observed => :observed_reported,
        :terrestrial_frost_observed => :observed_terrestrial, :nichemapr_frost_predicted => :nichemapr_2012,
        :silo_minimum_temperature => ByRow(t -> at_or_below(t, SCREEN_FROST_THRESHOLD)) => :station_screen_2C,
        :minimum_thermometer_temperature => ByRow(t -> at_or_below(t, TERRESTRIAL_FROST_THRESHOLD)) => :grass_canopy,
        :grass_minimum_temperature, :minimum_thermometer_temperature => :grass_thermometer_minimum)
    bare_flags = select(bare, :date, :minimum_thermometer_temperature => ByRow(t -> at_or_below(t, TERRESTRIAL_FROST_THRESHOLD)) => :bare_ground)
    days = innerjoin(days, bare_flags; on = :date)
    days = days[days.reporting_valid, :]
    days.year = year.(days.date)
    days.month = month.(days.date)
    return days
end

count_true(x) = (y = collect(skipmissing(x)); isempty(y) ? missing : count(y))

function frost_season_counts(days)
    season = days[days.month .∈ Ref(FROST_SEASON_MONTHS), :]
    counts = combine(groupby(season, :year), [s.key => count_true => s.key for s in SERIES]...)
    all_years = DataFrame(year = minimum(counts.year):maximum(counts.year))
    return sort!(leftjoin(all_years, counts; on = :year), :year)  # missing years break the lines
end

# Mean frost days per month across the years with valid reporting in that month
function monthly_means(days)
    per_year = combine(groupby(days, [:year, :month]), [s.key => count_true => s.key for s in SERIES]...)
    mean_skip(x) = (y = collect(skipmissing(x)); isempty(y) ? missing : mean(y))
    means = combine(groupby(per_year, :month), [s.key => mean_skip => s.key for s in SERIES]...)
    return sort!(filter(r -> r.month in PLOT_MONTHS, means), :month)
end

has_values(x) = any(!ismissing, x)

function plot_series!(axis, x, table)
    for s in SERIES
        has_values(table[!, s.key]) || continue
        y = [ismissing(v) ? NaN : Float64(v) for v in table[!, s.key]]
        lines!(axis, x, y; color = s.color, linestyle = s.linestyle, linewidth = 2, label = s.label)
        scatter!(axis, x, y; color = s.color, marker = s.marker, markersize = 9, strokecolor = :white, strokewidth = 1, label = s.label)
    end
end

function style_axis!(axis)
    axis.xgridcolor = GRID; axis.ygridcolor = GRID
    axis.leftspinecolor = GRID; axis.bottomspinecolor = GRID
    axis.topspinevisible = false; axis.rightspinevisible = false
    axis.xtickcolor = GRID; axis.ytickcolor = GRID
    axis.xticklabelcolor = TEXT_SECONDARY; axis.yticklabelcolor = TEXT_SECONDARY
    axis.xlabelcolor = TEXT_SECONDARY; axis.ylabelcolor = TEXT_SECONDARY
    axis.titlecolor = TEXT_PRIMARY; axis.titlealign = :left; axis.titlefont = :regular
end

function skill_line(scores, station_number)
    rows = filter(r -> isequal(r.station_number, station_number) && isequal(r.reference, "reported_frost") && isequal(r.period, "frost_season"), scores)
    label(r) = ismissing(r.surface_configuration) ? string(r.method) : string(r.forcing, "/", r.surface_configuration, "/", r.method)
    pick = Dict("barra_calibrated/grass_canopy/thermometer_minimum" => "grass", "barra_calibrated/bare_ground/thermometer_minimum" => "bare ground",
                "nichemapr_2012" => "NicheMapR 2012", "station_screen_2C" => "2 °C rule")
    parts = String[]
    for key in ("barra_calibrated/grass_canopy/thermometer_minimum", "barra_calibrated/bare_ground/thermometer_minimum", "nichemapr_2012", "station_screen_2C")
        r = filter(r -> label(r) == key, rows)
        nrow(r) == 1 || continue
        push!(parts, string(pick[key], " ", round(r.peirce_skill_score[1]; digits = 2)))
    end
    return "Peirce skill vs reported frost, Apr–Nov:  " * join(parts, "   ")
end

function plot_station(station_number, scores)
    daily = CSV.read(joinpath(OUTPUT_DIRECTORY, "daily", "daily_$(station_number).csv"), DataFrame)
    days = station_frost_days(daily)
    nrow(days) == 0 && return nothing
    station_name = let r = filter(r -> r.station_number == station_number, scores); nrow(r) > 0 ? titlecase(string(r.station_name[1])) : "" end

    figure = Figure(size = (1400, 950), backgroundcolor = :white, fontsize = 15)
    Label(figure[1, 1:2], "$(station_number) $(station_name): observed vs predicted frost days"; halign = :left, fontsize = 20, color = TEXT_PRIMARY)
    Label(figure[2, 1:2], skill_line(scores, station_number) * "    (model: calibrated BARRA-R2; valid reporting days only)";
          halign = :left, fontsize = 14, color = TEXT_SECONDARY)

    annual = frost_season_counts(days)
    annual_axis = Axis(figure[3, 1:2]; title = "Frost days per year, April–November", ylabel = "frost days", xticks = 1990:2:2010)
    style_axis!(annual_axis)
    plot_series!(annual_axis, annual.year, annual)
    ylims!(annual_axis, 0, nothing)

    monthly = monthly_means(days)
    monthly_axis = Axis(figure[4, 1]; title = "Mean frost days per month", ylabel = "frost days",
        xticks = (collect(PLOT_MONTHS), [monthabbr(m) for m in PLOT_MONTHS]))
    style_axis!(monthly_axis)
    plot_series!(monthly_axis, monthly.month, monthly)
    ylims!(monthly_axis, 0, nothing)

    minimum_axis = Axis(figure[4, 2]; title = "Daily minimum: grass thermometer vs observed terrestrial (°C)",
        xlabel = "observed terrestrial minimum", ylabel = "Microclimate.jl grass thermometer", aspect = DataAspect())
    style_axis!(minimum_axis)
    paired = dropmissing(days[:, [:grass_minimum_temperature, :grass_thermometer_minimum]])
    if nrow(paired) > 0
        x, y = paired.grass_minimum_temperature, paired.grass_thermometer_minimum
        low, high = floor(min(minimum(x), minimum(y))), ceil(max(maximum(x), maximum(y)))
        lines!(minimum_axis, [low, high], [low, high]; color = TEXT_SECONDARY, linewidth = 1)
        hlines!(minimum_axis, TERRESTRIAL_FROST_THRESHOLD; color = GRID, linewidth = 1.5)
        vlines!(minimum_axis, TERRESTRIAL_FROST_THRESHOLD; color = GRID, linewidth = 1.5)
        scatter!(minimum_axis, x, y; color = (colorant"#257de0", 0.25), markersize = 4)
        bias = round(mean(y .- x); digits = 2); rmse = round(sqrt(mean((y .- x) .^ 2)); digits = 2); r = round(cor(x, y); digits = 2)
        text!(minimum_axis, 0.03, 0.97; text = "n = $(length(x))\nbias $(bias) °C\nRMSE $(rmse) °C\nr = $(r)", space = :relative,
              align = (:left, :top), color = TEXT_PRIMARY, fontsize = 13)
        limits!(minimum_axis, low, high, low, high)
    else
        hidedecorations!(minimum_axis); hidespines!(minimum_axis)
        text!(minimum_axis, 0.5, 0.5; text = "No terrestrial minimum at this station", space = :relative, align = (:center, :center), color = TEXT_SECONDARY)
    end

    present = [s for s in SERIES if has_values(days[!, s.key])]
    elements = [[LineElement(color = s.color, linestyle = s.linestyle, linewidth = 2),
                 MarkerElement(color = s.color, marker = s.marker, markersize = 9, strokecolor = :white, strokewidth = 1)] for s in present]
    Legend(figure[5, 1:2], elements, [s.label for s in present]; orientation = :horizontal, nbanks = 2, framevisible = false,
           labelcolor = TEXT_PRIMARY, tellheight = true)
    rowsize!(figure.layout, 3, Relative(0.36))
    mkpath(PLOT_DIRECTORY)
    path = joinpath(PLOT_DIRECTORY, "station_$(station_number).png")
    save(path, figure; px_per_unit = 1.5)
    return path
end

function main(arguments)
    scores = CSV.read(joinpath(OUTPUT_DIRECTORY, "scores_by_station.csv"), DataFrame)
    stations = isempty(arguments) ?
        sort([parse(Int, match(r"daily_(\d+)\.csv", f).captures[1]) for f in readdir(joinpath(OUTPUT_DIRECTORY, "daily")) if occursin(r"^daily_\d+\.csv$", f)]) :
        parse.(Int, arguments)
    for station_number in stations
        path = plot_station(station_number, scores)
        println(station_number, ": ", something(path, "no valid days"))
    end
end

main(ARGS)
