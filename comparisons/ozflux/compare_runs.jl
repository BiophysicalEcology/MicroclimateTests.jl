# Per variable, how many sites got better, stayed the same or got worse between two runs (1% relative RMSE):
# julia --project compare_runs.jl <old run> <new run>, run names as in outputs/
using CSV, DataFrames, Statistics
dir = joinpath(@__DIR__, "outputs")
old = CSV.read(joinpath(dir, ARGS[1], "all_stats.csv"), DataFrame)
new = CSV.read(joinpath(dir, ARGS[2], "all_stats.csv"), DataFrame)
keys = [:site, :years, :source, :variable]
joined = innerjoin(old[:, [keys; :rmse; :bias]], new[:, [keys; :rmse; :bias]]; on=keys, makeunique=true)
joined.base = first.(split.(joined.variable, " "))
for group in groupby(joined, :base)
    change = group.rmse_1 .- group.rmse
    relative = change ./ group.rmse
    better = count(<(-0.01), relative)
    worse = count(>(0.01), relative)
    println(rpad(group.base[1], 22), " better ", better, " same ", nrow(group) - better - worse, " worse ", worse,
        "  mean rmse ", round(mean(group.rmse); sigdigits=3), " -> ", round(mean(group.rmse_1); sigdigits=3),
        "  mean bias ", round(mean(group.bias); sigdigits=3), " -> ", round(mean(group.bias_1); sigdigits=3))
end
