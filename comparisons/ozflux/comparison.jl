# Entry point: runs every site on tower forcing over its run years, writes all_stats.csv and prints a cross-site summary;
# with OZFLUX_MICROPOINT=true also runs micropoint at every site, writes micropoint_stats.csv and compares the two

using Microclimate, Unitful, FluidProperties, SolarRadiation, OrdinaryDiffEqSDIRK
using CSV, DataFrames, Dates, Statistics, Printf, Plots
using Rasters, ArchGDAL, NCDatasets, RasterDataSources
using Serialization, Measures

# ENV["OZFLUX_MICROPOINT"] = "true"
# ENV["OZFLUX_SOIL_BOTTOM"] = "damping"
# ENV["OZFLUX_OUTPUTS_DIR"] = "C:/git/MicroclimateTests.jl/comparisons/ozflux/outputs/bottom_damping3"
# ENV["OZFLUX_LONGWAVE"] = "black_body"        # config.jl says this is micropoint's scheme
# ENV["OZFLUX_GROUND_STABILITY"] = "obukhov"   # CanopyObukhovLength, documented as micropoint's approach
# ENV["OZFLUX_AIR_PROFILE"] = "bulk"           # bulk Raupach, which your module_comparison.jl used to match micropoint
# ENV["RASTERDATASOURCES_PATH"] = "c:/Spatial_Data/"

# ENV["OZFLUX_MICROPOINT"] = "true"     # micropoint lines in the plots and stats...
#ENV["OZFLUX_MICROPOINT_FROM"] = "C:/git/MicroclimateTests.jl/comparisons/ozflux/outputs/bottom_damping3"  # ...read from the matched run, not rerun
# ENV["OZFLUX_LITTER"] = "site"
# ENV["OZFLUX_SOIL_BOTTOM"] = "damping"
# ENV["OZFLUX_OUTPUTS_DIR"] = "C:/git/MicroclimateTests.jl/comparisons/ozflux/outputs/gapfill_snow"
# ENV["RASTERDATASOURCES_PATH"] = "c:/Spatial_Data/"
# ENV["OZFLUX_GROUND_STABILITY"] = "obukhov"   # CanopyObukhovLength, documented as micropoint's approach

# ENV["OZFLUX_MICROPOINT"] = "true"
# ENV["OZFLUX_MICROPOINT_FROM"] = "C:/git/MicroclimateTests.jl/comparisons/ozflux/outputs/bottom_damping3"
# ENV["OZFLUX_LITTER"] = "site"
# ENV["OZFLUX_SOIL_BOTTOM"] = "damping"
# ENV["OZFLUX_OUTPUTS_DIR"] = "C:/git/MicroclimateTests.jl/comparisons/ozflux/outputs/litter_damping3"
# ENV["OZFLUX_LONGWAVE"] = "black_body"
# ENV["OZFLUX_GROUND_STABILITY"] = "obukhov"
# ENV["OZFLUX_AIR_PROFILE"] = "bulk"
# ENV["RASTERDATASOURCES_PATH"] = "c:/Spatial_Data/"

include("ozflux.jl")

sites = filter(!excluded, sort(collect(keys(discover_site_years(OZFLUX_DATA_DIR)))))
# Per-site plots, slow over every site
make_plots = true
plot_forcing = false
plot_variable = nothing
# Report on the saved results (save_site_result) instead of solving
rescore = get(ENV, "MICROCLIMATETESTS_RESCORE", "false") == "true"

all_stats = DataFrame()
failures = Tuple{String,String}[]
function fail!(site_name, err)
    push!(failures, (site_name, sprint(showerror, err)))
    @warn "Site $site_name failed" exception=err
end

# Prepare serially (NetCDF and the caches aren't thread-safe), solve on every thread, report serially
prepared = []
for site_name in sites
    try
        push!(prepared, rescore ? prepare_saved_site(site_name, run_years(site_name), "tower") :
            announce_and_prepare_site(site_name, run_years(site_name)))
    catch err
        fail!(site_name, err)
    end
end
results = Vector{Any}(undef, length(prepared))
micropoint_results = Vector{Any}(nothing, length(prepared))
if rescore
    results .= prepared
    # micropoint's saved outputs, without running R
    compare_micropoint && (micropoint_results .= [try load_micropoint(r) catch err; err end for r in prepared])
else
    println("\nSolving $(length(prepared)) sites on $(Threads.nthreads()) threads...")
    Threads.@threads :dynamic for i in eachindex(prepared)
        results[i] = try
            solve_site(prepared[i])
        catch err
            err
        end
        compare_micropoint && !(results[i] isa Exception) || continue
        micropoint_results[i] = try
            isempty(micropoint_from) ? run_micropoint(results[i]) : load_micropoint(results[i])
        catch err
            err
        end
    end
end

# Speed: one site's compiled Microclimate.jl solve and its micropoint run, each alone on the machine
benchmark = compare_micropoint && !rescore && isempty(micropoint_from) ? findfirst(r -> !(r isa Exception) && r.site_name == benchmark_site, results) : nothing
if benchmark !== nothing
    julia_time = @elapsed Microclimate.solve(results[benchmark].problem)
    micropoint_time = run_micropoint(results[benchmark]).solve_time
end
micropoint_stats = DataFrame()
for (prep, result, micropoint) in zip(prepared, results, micropoint_results)
    if result isa Exception
        fail!(prep.site_name, result)
        continue
    end
    rescore || save_site_result(result, "tower")
    # micropoint's series drawn beside the model, when it ran
    series = micropoint === nothing || micropoint isa Exception ? nothing :
        try micropoint_series(result, micropoint) catch; nothing end
    try
        stats = report_site_results(result, result.output; make_plots, display_plots=false, plot_forcing, plot_variable,
            micropoint=series)
        stats.solve_time .= result.solve_time
        append!(all_stats, stats; cols=:union)
        # Vertical profiles on a cool, a middling and a warm day, where two or more heights are measured
        make_plots && plot_profile_days(result, result.output;
            micropoint=(micropoint === nothing || micropoint isa Exception) ? nothing : micropoint)
    catch err
        fail!(prep.site_name, err)
    end
    micropoint === nothing && continue
    try
        micropoint isa Exception && throw(micropoint)
        append!(micropoint_stats, report_micropoint_results(result, micropoint); cols=:union)
    catch err
        fail!("$(prep.site_name) micropoint", err)
    end
end
mkpath(outputs_dir)
CSV.write(joinpath(outputs_dir, "all_stats.csv"), all_stats)
nrow(micropoint_stats) > 0 && CSV.write(joinpath(outputs_dir, "micropoint_stats.csv"), micropoint_stats)

# ── Cross-site summary: mean bias and RMSE of each variable over the sites measuring it ──
if nrow(all_stats) > 0
    println("\n" * "="^72)
    println("SUMMARY — $(length(unique(all_stats.site))) site(s) run, $(length(failures)) failed")
    println("="^72)
    sub = filter(r -> isfinite(r.rmse), all_stats)
    println(rpad("Variable", 34) * "  sites   bias / RMSE    units")
    for v in unique(sub.variable)
        rows = filter(r -> r.variable == v, sub)
        @printf("  %-32s  %5d   %+8.3f / %7.3f  %s\n", v, nrow(rows), mean(rows.bias), mean(rows.rmse), only(unique(rows.units)))
    end
    # Microclimate.jl and micropoint over the sites and variables both have
    if nrow(micropoint_stats) > 0
        both = innerjoin(select(all_stats, :site, :variable, :units, :rmse, :bias),
            select(micropoint_stats, :site, :variable, :rmse, :bias); on=[:site, :variable], renamecols="" => "_micropoint")
        filter!(r -> isfinite(r.rmse) && isfinite(r.rmse_micropoint), both)
        println("\n" * "="^72)
        println("Microclimate.jl vs micropoint — $(length(unique(both.site))) site(s)")
        println("="^72)
        println(rpad("Variable", 34) * "  sites   RMSE Microclimate.jl / micropoint   bias Microclimate.jl / micropoint   units")
        for rows in groupby(both, :variable; sort=false)
            @printf("  %-32s  %5d   %10.3f / %-10.3f              %+8.3f / %-+8.3f              %s\n", rows.variable[1], nrow(rows),
                mean(rows.rmse), mean(rows.rmse_micropoint), mean(rows.bias), mean(rows.bias_micropoint), rows.units[1])
        end
    end
    benchmark === nothing || @printf("\n%s solve time, each model alone: Microclimate.jl %.1f s, micropoint %.1f s\n",
        benchmark_site, julia_time, micropoint_time)
    isempty(failures) || println("\nFailed:")
    for (s, e) in failures
        println("  $s: ", first(split(e, '\n')))
    end
end


# benchmark_site = "AliceSpringsMulga"   # any site in results/ that solved
# benchmark = findfirst(r -> !(r isa Exception) && r.site_name == benchmark_site, results)
# julia_time = @elapsed Microclimate.solve(results[benchmark].problem)
# micropoint_time = run_micropoint(results[benchmark]).solve_time
# @printf("%s: Microclimate.jl %.1f s, micropoint %.1f s\n", benchmark_site, julia_time, micropoint_time)

# PS C:\git> cd c:/git/BiophysicalEcologyEnv                                                                                   
# PS C:\git\BiophysicalEcologyEnv> $env:GKSwstype = "100"; julia --project=. -t auto C:/git/MicroclimateTests.jl/comparisons/ozflux/benchmark_full.jl