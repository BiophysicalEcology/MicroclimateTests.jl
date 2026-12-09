# Histograms of per-station Peirce skill (reported frost, Apr–Nov), cold sites stacked
# Run cold_sites.jl first; julia --project=<env with CairoMakie, CSV, DataFrames> skill_histograms.jl

using CSV, DataFrames, Statistics, CairoMakie

const OUTPUT_DIRECTORY = joinpath(@__DIR__, "outputs")
const METHODS = ["grass" => "Microclimate.jl grass, thermometer ≤ −1 °C", "bare ground" => "Microclimate.jl bare ground, thermometer ≤ −1 °C",
                 "NicheMapR 2012" => "NicheMapR 2012", "2 °C rule" => "Station screen Tmin ≤ 2 °C"]
const BIN_EDGES = -0.1:0.05:0.9
const OTHER_COLOR = colorant"#257de0"
const COLD_COLOR = colorant"#f47230"
const TEXT_PRIMARY = colorant"#1f1f1f"
const TEXT_SECONDARY = colorant"#6b6b6b"
const GRID = colorant"#e6e6e6"

bin_counts(x) = [count(v -> lo <= v < hi, x) for (lo, hi) in zip(BIN_EDGES[1:end-1], BIN_EDGES[2:end])]

stations = CSV.read(joinpath(OUTPUT_DIRECTORY, "station_skill_elevation_latitude.csv"), DataFrame)
centres = collect(BIN_EDGES[1:end-1] .+ step(BIN_EDGES) / 2)
figure = Figure(size = (1000, 1050), backgroundcolor = :white, fontsize = 15)
Label(figure[1, 1], "Peirce skill score per station, reported frost, April–November ($(nrow(stations)) stations)";
      halign = :left, fontsize = 19, color = TEXT_PRIMARY)
Label(figure[2, 1], "Cold sites: elevation ≥ 600 m or latitude ≤ 40° S ($(count(stations.cold))). Vertical line: median of all stations.";
      halign = :left, fontsize = 14, color = TEXT_SECONDARY)
ymax = maximum(maximum(bin_counts(filter(!isnan, stations[!, k]))) for (k, _) in METHODS) + 2
axes = Axis[]
for (row, (key, title)) in enumerate(METHODS)
    values = stations[!, key]
    other = bin_counts(filter(!isnan, values[.!stations.cold]))
    cold = bin_counts(filter(!isnan, values[stations.cold]))
    axis = Axis(figure[row + 2, 1]; title, titlealign = :left, titlefont = :regular, titlecolor = TEXT_PRIMARY,
        ylabel = "stations", xticks = -0.1:0.1:0.9, xgridvisible = false, ygridcolor = GRID,
        topspinevisible = false, rightspinevisible = false, leftspinecolor = GRID, bottomspinecolor = GRID,
        xtickcolor = GRID, ytickcolor = GRID, xticklabelcolor = TEXT_SECONDARY, yticklabelcolor = TEXT_SECONDARY,
        ylabelcolor = TEXT_SECONDARY, xlabelcolor = TEXT_SECONDARY)
    barplot!(axis, centres, other; color = OTHER_COLOR, gap = 0.08, strokecolor = :white, strokewidth = 1)
    barplot!(axis, centres, cold; offset = other, color = COLD_COLOR, gap = 0.08, strokecolor = :white, strokewidth = 1)
    m = median(filter(!isnan, values))
    vlines!(axis, m; color = TEXT_PRIMARY, linewidth = 1.5)
    text!(axis, m, ymax; text = "  median $(round(m; digits = 2))", align = (:left, :top), color = TEXT_PRIMARY, fontsize = 13)
    ylims!(axis, 0, ymax); xlims!(axis, first(BIN_EDGES), last(BIN_EDGES))
    row == length(METHODS) ? (axis.xlabel = "Peirce skill score (hit rate − false alarm rate)") : hidexdecorations!(axis; grid = false, ticks = false)
    push!(axes, axis)
end
linkxaxes!(axes...)
Legend(figure[length(METHODS) + 3, 1], [PolyElement(color = OTHER_COLOR), PolyElement(color = COLD_COLOR)],
       ["Other sites", "Cold sites"]; orientation = :horizontal, framevisible = false, labelcolor = TEXT_PRIMARY)
path = joinpath(OUTPUT_DIRECTORY, "skill_histograms.png")
save(path, figure; px_per_unit = 1.5)
println(path)
