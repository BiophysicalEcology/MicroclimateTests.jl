# Microclimate.jl and micropoint over every site, timed end to end from a fresh Julia process, so package
# loading and compilation count. Run from the command line, not a warm REPL:
#
#   cd c:/git/BiophysicalEcologyEnv
#   $env:GKSwstype = "100"; julia --project=. -t auto C:/git/MicroclimateTests.jl/comparisons/ozflux/benchmark_full.jl
#
# Settings are those of the matched comparison (no litter, damping-depth bottom, micropoint's longwave, ground
# stability and air profile) unless set in ENV. Writes benchmark_full_sites.csv and benchmark_full_summary.csv
# to OZFLUX_OUTPUTS_DIR (outputs/benchmark_full).

const SCRIPT_START = time()

for (k, v) in ("OZFLUX_MICROPOINT" => "true", "OZFLUX_SOIL_BOTTOM" => "damping", "OZFLUX_LONGWAVE" => "black_body",
        "OZFLUX_GROUND_STABILITY" => "obukhov", "OZFLUX_AIR_PROFILE" => "bulk",
        "OZFLUX_OUTPUTS_DIR" => joinpath(@__DIR__, "outputs", "benchmark_full"), "RASTERDATASOURCES_PATH" => "c:/Spatial_Data/")
    get!(ENV, k, v)
end
ENV["OZFLUX_MICROPOINT_FROM"] = ""  # always run R

using Microclimate, Unitful, FluidProperties, SolarRadiation, OrdinaryDiffEqSDIRK
using CSV, DataFrames, Dates, Statistics, Printf, Plots
using Rasters, ArchGDAL, NCDatasets, RasterDataSources
using Serialization, Measures
include(joinpath(@__DIR__, "ozflux.jl"))
const LOAD_S = time() - SCRIPT_START

const MICROPOINT_BATCH_SCRIPT = joinpath(@__DIR__, "run_micropoint_batch.R")
bench_dir = joinpath(outputs_dir, "micropoint")
phase(name) = println("\n", "="^72, "\n", name, "\n", "="^72)

# ── Shared: forcing, soil and canopy for each site, which micropoint also takes from here ──
phase("Preparing sites")
sites = filter(!excluded, sort(collect(keys(discover_site_years(OZFLUX_DATA_DIR)))))
prepare_failures = String[]
prepare_start = time()
prepared = filter(!isnothing, map(sites) do site_name
    try
        announce_and_prepare_site(site_name, run_years(site_name))
    catch err
        @warn "$site_name not prepared" exception=err
        push!(prepare_failures, site_name)
        nothing
    end
end)
prepare_s = time() - prepare_start

# ── Microclimate.jl, one site at a time; the first solve compiles ──
phase("Microclimate.jl, serial")
results = Vector{Any}(undef, length(prepared))
julia_serial_s = @elapsed for (i, prep) in enumerate(prepared)
    results[i] = try solve_site(prep) catch err; err end
end
solved = findall(r -> !(r isa Exception), results)

# ── Microclimate.jl on every thread, compiled ──
phase("Microclimate.jl, $(Threads.nthreads()) threads")
julia_threaded_s = @elapsed Threads.@threads :dynamic for i in solved
    Microclimate.solve(prepared[i].problem)
end

# ── micropoint's inputs from the solved sites ──
phase("micropoint inputs")
site_dirs = [joinpath(bench_dir, "$(results[i].site_name)_$(join(results[i].years, '-'))") for i in solved]
write_inputs_s = @elapsed for (i, dir) in zip(solved, site_dirs)
    write_micropoint_inputs(results[i], dir)
end

# R and micropoint loading alone
r_load_s = @elapsed run(`Rscript -e "suppressMessages(library(micropoint))"`)

# Rscript processes over the sites, each taking every nth; their wall time
function run_micropoint_processes(n, log_name)
    @elapsed @sync for k in 1:n
        dirs = site_dirs[k:n:end]
        isempty(dirs) && continue
        @async open(joinpath(outputs_dir, "$(log_name)_$k.log"), "w") do log
            run(pipeline(`Rscript $MICROPOINT_BATCH_SCRIPT $dirs`; stdout=log, stderr=log))
        end
    end
end

phase("micropoint, $(length(site_dirs)) sites in one R process")
micropoint_serial_s = run_micropoint_processes(1, "micropoint_serial")
read_timing(dir) = try CSV.read(joinpath(dir, "veg_timing.csv"), DataFrame).elapsed_s[1] catch; NaN end
micropoint_site_s = read_timing.(site_dirs)

phase("micropoint, $(Threads.nthreads()) R processes")
micropoint_parallel_s = run_micropoint_processes(Threads.nthreads(), "micropoint_parallel")

# ── Both models scored against the observations (not timed into the totals) ──
phase("Scoring")
all_stats, micropoint_stats = DataFrame(), DataFrame()
score_s = @elapsed for i in solved
    result = results[i]
    try
        append!(all_stats, report_site_results(result, result.output; make_plots=false, display_plots=false, plot_forcing=false); cols=:union)
        append!(micropoint_stats, report_micropoint_results(result, load_micropoint(result)); cols=:union)
    catch err
        @warn "$(result.site_name) not scored" exception=err
    end
end
CSV.write(joinpath(outputs_dir, "all_stats.csv"), all_stats)
CSV.write(joinpath(outputs_dir, "micropoint_stats.csv"), micropoint_stats)

# ── Report ──
sites_table = DataFrame(site=[results[i].site_name for i in solved], years=[join(results[i].years, '-') for i in solved],
    hours=[results[i].n for i in solved], julia_s=[results[i].solve_time for i in solved], micropoint_s=micropoint_site_s)
sites_table.micropoint_over_julia = sites_table.micropoint_s ./ sites_table.julia_s
CSV.write(joinpath(outputs_dir, "benchmark_full_sites.csv"), sites_table)

ok = filter(r -> isfinite(r.micropoint_s), sites_table)
compiled = ok[2:end, :]  # the first Julia solve compiles
per_1000h(t, h) = median(1000 .* t ./ h)
total_hours = sum(sites_table.hours)
speed = DataFrame(measure=String[], microclimate_jl_s=Float64[], micropoint_s=Float64[], note=String[])
push!(speed, ("Load (Julia packages / R and micropoint)", LOAD_S, r_load_s, "Julia's includes Plots and the data packages"))
push!(speed, ("Prepare sites (shared)", prepare_s, prepare_s, "forcing, soil and canopy; micropoint's inputs come from it"))
push!(speed, ("Write micropoint inputs", 0.0, write_inputs_s, "CSVs from the prepared and solved sites"))
push!(speed, ("All sites, serial, compilation and R start-up included", julia_serial_s, micropoint_serial_s, "one Julia thread / one R process"))
push!(speed, ("Everything, serial", LOAD_S + prepare_s + julia_serial_s, r_load_s + prepare_s + write_inputs_s + micropoint_serial_s,
    "load + prepare + all sites (+ inputs for micropoint)"))
push!(speed, ("All sites, parallel, compiled", julia_threaded_s, micropoint_parallel_s,
    "$(Threads.nthreads()) threads / $(Threads.nthreads()) R processes"))
push!(speed, ("First site (compiles Julia)", ok.julia_s[1], ok.micropoint_s[1], ok.site[1]))
push!(speed, ("Median site, compiled", median(compiled.julia_s), median(compiled.micropoint_s), "solve / RunModelFull alone"))
push!(speed, ("Median per 1000 hours, compiled", per_1000h(compiled.julia_s, compiled.hours), per_1000h(compiled.micropoint_s, compiled.hours), ""))
CSV.write(joinpath(outputs_dir, "benchmark_full_summary.csv"), speed)

# Accuracy over the site-variables both models have
both = innerjoin(select(all_stats, :site, :variable, :kind, :rmse), select(micropoint_stats, :site, :variable, :rmse);
    on=[:site, :variable], renamecols="" => "_micropoint")
filter!(r -> isfinite(r.rmse) && isfinite(r.rmse_micropoint), both)
phase("Accuracy — mean RMSE over the site-variables both models have")
for g in groupby(both, :kind; sort=true)
    @printf("  %-28s %4d   Microclimate.jl %8.3f   micropoint %8.3f   Microclimate.jl better at %d\n", g.kind[1], nrow(g),
        mean(g.rmse), mean(g.rmse_micropoint), count(g.rmse .< g.rmse_micropoint))
end

phase("Speed — $(nrow(sites_table)) sites, $(total_hours) hours, $(Threads.nthreads()) threads")
@printf("  %-58s %14s %12s\n", "", "Microclimate.jl", "micropoint")
for r in eachrow(speed)
    @printf("  %-58s %12.1f s %10.1f s   %s\n", r.measure, r.microclimate_jl_s, r.micropoint_s, r.note)
end
@printf("\n  Microclimate.jl faster at %d of %d sites (compiled)\n", count(compiled.micropoint_s .> compiled.julia_s), nrow(compiled))
isempty(prepare_failures) || println("  Not prepared: ", join(prepare_failures, ", "))
unsolved = [prepared[i].site_name for i in eachindex(results) if results[i] isa Exception]
isempty(unsolved) || println("  Microclimate.jl failed: ", join(unsolved, ", "))
missing_mp = filter(r -> !isfinite(r.micropoint_s), sites_table).site
isempty(missing_mp) || println("  micropoint failed: ", join(missing_mp, ", "))
@printf("  Whole script: %.1f min\n", (time() - SCRIPT_START) / 60)
