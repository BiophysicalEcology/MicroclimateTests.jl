# Solve time of both models at every site, one site and one model at a time, written to <outputs_dir>/benchmark.csv.
# Run after comparison.jl in the same session, using its `results`; with MICROCLIMATETESTS_RESCORE=true
# comparison.jl rebuilds them from the saved results without solving.
#
# Microclimate.jl: the whole solve, compiled, best of `repeats`.
# micropoint: RunModelFull alone (micropoint_s) and with R's start-up and CSV input/output (micropoint_wall_s),
# from inputs written to <outputs_dir>/benchmark/micropoint, leaving the run's own micropoint outputs alone.

using Logging

@isdefined(results) || error("run comparison.jl first: benchmark.jl times its `results`")

function benchmark_sites(results; repeats=1, dir=joinpath(outputs_dir, "benchmark"))
    solved = filter(r -> !(r isa Exception), results)
    isempty(solved) && error("no solved sites to benchmark")
    # Compile before timing
    with_logger(NullLogger()) do
        Microclimate.solve(first(solved).problem)
    end
    rows = NamedTuple[]
    for r in solved
        GC.gc()
        julia_s = minimum(1:repeats) do _
            with_logger(NullLogger()) do
                @elapsed Microclimate.solve(r.problem)
            end
        end
        site_dir = joinpath(dir, "micropoint", "$(r.site_name)_$(join(r.years, '-'))")
        micropoint_s, micropoint_wall_s = try
            write_micropoint_inputs(r, site_dir)
            wall = @elapsed open(joinpath(site_dir, "micropoint.log"), "w") do log
                run(pipeline(`Rscript $MICROPOINT_SCRIPT $site_dir`; stdout=log, stderr=log))
            end
            CSV.read(joinpath(site_dir, "veg_timing.csv"), DataFrame).elapsed_s[1], wall
        catch err
            @warn "micropoint failed at $(r.site_name)" exception=err
            NaN, NaN
        end
        push!(rows, (; site=r.site_name, years=join(r.years, '-'), hours=r.n, julia_s, micropoint_s, micropoint_wall_s,
            micropoint_over_julia=micropoint_s / julia_s))
        @printf("  %-34s %6d h   Microclimate.jl %6.1f s   micropoint %6.1f s (%.1f s with R)\n",
            r.site_name, r.n, julia_s, micropoint_s, micropoint_wall_s)
    end
    table = DataFrame(rows)
    mkpath(dir)
    CSV.write(joinpath(outputs_dir, "benchmark.csv"), table)
    ok = filter(r -> isfinite(r.micropoint_s), table)
    per_1000h(t) = 1000 .* t ./ ok.hours
    @printf("\n%d sites: median Microclimate.jl %.1f s (%.2f s per 1000 h), micropoint %.1f s (%.2f s per 1000 h); Microclimate.jl faster at %d\n",
        nrow(ok), median(ok.julia_s), median(per_1000h(ok.julia_s)), median(ok.micropoint_s), median(per_1000h(ok.micropoint_s)),
        count(ok.micropoint_s .> ok.julia_s))
    return table
end

benchmark_table = benchmark_sites(results)
