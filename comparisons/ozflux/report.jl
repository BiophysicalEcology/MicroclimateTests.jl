# report.jl — stats + plots for every comparison target, given a solved
# `run_site` result. Requires config.jl/utils.jl/pipeline.jl already included.

# Obs column `name` on `t_model`'s hours, missing where the file has none
function _col(hourly, t_model, name)
    name in names(hourly) || return nothing
    col = hourly[!, name]
    hourly.DateTime === t_model && return col
    idx = Dict(t => i for (i, t) in enumerate(hourly.DateTime))
    return [haskey(idx, t) ? col[idx[t]] : missing for t in t_model]
end

# Rescales an obs column by a constant factor, `missing` untouched -- used to
# test whether a site's Sws sensor is reporting degree-of-saturation
# (fraction of pore space) rather than the volumetric water content its own
# metadata claims (see Longreach: obs peaks ~0.77, above plausible porosity).
_scale_obs(obs_vec::Nothing, scale) = nothing
_scale_obs(obs_vec, scale) = scale == 1.0 ? obs_vec : [ismissing(v) ? v : v * scale for v in obs_vec]

# RH (0-1) + air temperature -> absolute humidity (g/m^3) -- inverse of
# pipeline.jl's _rh_from_ah. Absolute humidity isolates moisture transport
# from the temperature profile's own shape (unlike RH = e/e_sat(T), which
# conflates the two), so it's the more diagnostic quantity for judging
# canopy air-profile physics rather than RH directly.
function _ah_from_rh(rh_frac, T, vapour_pressure_equation=GoffGratch())
    T_K = u"K"(T)
    p_v = rh_frac * FluidProperties.vapour_pressure(vapour_pressure_equation, T_K)
    return ustrip(u"g/m^3", p_v * _MW_WATER / (Unitful.R * T_K))
end

# output.canopy/output.profile as plain NamedTuples with an added
# absolute_humidity field (derived elementwise from relative_humidity +
# air_temperature) -- lets plot_canopy_profiles's existing field=Symbol
# machinery plot it without any changes there.
_as_namedtuple(x) = NamedTuple{fieldnames(typeof(x))}(getfield.(Ref(x), fieldnames(typeof(x))))
function _with_absolute_humidity(output)
    add_ah(sub) = merge(_as_namedtuple(sub),
        (; absolute_humidity = _ah_from_rh.(sub.relative_humidity, sub.air_temperature)))
    return merge(_as_namedtuple(output), (; canopy = add_ah(output.canopy), profile = add_ah(output.profile)))
end

# The model at height h_m (m) over every hour: inside a canopy, the canopy-resolved output
# (output.canopy.*) interpolated linearly between the two layers bracketing h_m; above it, or
# without a canopy, output.profile at its node (_build_heights puts every sensor height above
# the canopy on one).
#
# output.canopy's columns are top-to-bottom (canopy_layer_heights sorts
# descending, matching leaf_temperature's canopy-top-is-index-1 convention),
# while `heights`/below_idx are bottom-to-top (ascending) -- _canopy_col
# maps a position in the ascending below-canopy block to the matching
# (reversed) output.canopy column.
_canopy_col(j, n_canopy) = n_canopy - j + 1

function _profile_series(output, heights, canopy_height, h_m, field, canopy)
    if canopy isa NoCanopy || h_m * u"m" > canopy_height
        k = findfirst(h -> ustrip(u"m", h) == h_m, heights)
        k === nothing && error("No model height at $h_m m")
        return getproperty(output.profile, field)[:, k]
    end
    below_idx = findall(h -> h <= canopy_height, heights)
    n_canopy = length(below_idx)
    below_heights_m = ustrip.(u"m", heights[below_idx])
    mat = getproperty(output.canopy, field)
    j = searchsortedlast(below_heights_m, h_m)
    if j <= 0
        return mat[:, _canopy_col(1, n_canopy)]
    elseif j >= n_canopy
        return mat[:, _canopy_col(n_canopy, n_canopy)]
    else
        lo, hi = below_heights_m[j], below_heights_m[j + 1]
        t = (h_m - lo) / (hi - lo)
        return mat[:, _canopy_col(j, n_canopy)] .* (1 - t) .+ mat[:, _canopy_col(j + 1, n_canopy)] .* t
    end
end

# Each sensor height's difference from the lowest sensor of the same quantity: the profile's shape
# without its level. (label, model, obs) from (height_m, model, obs) of one quantity
function profile_differences(field, entries)
    length(entries) < 2 && return []
    sorted = sort(entries; by=first)
    h0, model0, obs0 = first(sorted)
    difference(a, b) = [ismissing(x) || ismissing(y) ? missing : x - y for (x, y) in zip(a, b)]
    return [("$field $(h) - $(h0) m", model .- model0, difference(obs, obs0)) for (h, model, obs) in sorted[2:end]]
end
# The height in a "<field> <height> m" label
height_of(label) = parse(Float64, split(label)[end-1])

# The model field a height series (discover_height_series) is compared with
function _height_field(name)
    codes = OZFLUX_QUANTITY_CODES
    measures(name, codes.air_temperature) && return :air_temperature
    measures(name, codes.wind_speed) && return :wind_speed
    measures(name, codes.absolute_humidity) && return :absolute_humidity
    error("$name is not an air temperature, wind speed or absolute humidity")
end

# Model value at every height, for one hour (`i` into t_model) -- the
# vertical counterpart of _profile_series (which slices one height across
# every hour), from output.profile without a canopy. See
# _canopy_col for why below-canopy heights need a reversed column index.
function _vertical_profile(output, heights, canopy_height, i, field, canopy, convert)
    n_canopy = count(h -> h <= canopy_height, heights)
    vals = Vector{Union{Float64,Missing}}(missing, length(heights))
    for k in eachindex(heights)
        if heights[k] <= canopy_height && !(canopy isa NoCanopy)
            vals[k] = convert(getproperty(output.canopy, field)[i, _canopy_col(k, n_canopy)])
        else
            vals[k] = convert(getproperty(output.profile, field)[i, k])
        end
    end
    return vals
end

# One vertical profile (value vs height) at a single hour: the model's full
# height-grid profile (canopy-resolved below canopy_height, free-atmosphere
# MOST above -- see _profile_series) as a line, tower obs at each configured
# sensor height (discover_height_series) as points. The sharpest available test
# of whether the *shape* of the profile is right, not just an aggregate flux.
# micropoint's (load_micropoint) heights and values of `field` at hour `i`
function _micropoint_profile(micropoint, field, i)
    values = field == :air_temperature ? micropoint.air_temperature[i, :] :
        field == :wind_speed ? micropoint.wind_speed[i, :] :
        _ah_from_rh.(micropoint.relative_humidity[i, :] ./ 100, micropoint.air_temperature[i, :] .* u"°C")
    return micropoint.heights_m, values
end

function _profile_panel(prep, output, dt; field, units, convert, xlims=:auto, micropoint=nothing)
    (; heights, resolved, hourly, height_series, t_model, depths) = prep
    canopy = prep.problem.model.canopy
    canopy_height = resolved.canopy_height
    title = Dates.format(dt, "yyyy-mm-dd HH:MM")
    i = findfirst(==(dt), t_model)
    if i === nothing
        range_str = "$(first(t_model)) to $(last(t_model))"
        return plot(; title="$title\noutside solved range\n($range_str)", titlefontsize=7, framestyle=:none)
    end

    model_vals = _vertical_profile(output, heights, canopy_height, i, field, canopy, convert)
    heights_m = ustrip.(u"m", heights)
    order = sortperm(heights_m)
    keep = [k for k in order if !ismissing(model_vals[k])]
    p = plot(model_vals[keep], heights_m[keep]; label="model", color=:black, lw=1.5,
        marker=:circle, ms=3, markerstrokewidth=0,
        xlabel=units, ylabel="height (m)", title, titlefontsize=8, legend=false, xlims)
    hline!(p, [ustrip(u"m", canopy_height)]; label=nothing, color=:green, ls=:dash, lw=1)
    if micropoint !== nothing
        micropoint_heights, micropoint_vals = _micropoint_profile(micropoint, field, i)
        plot!(p, micropoint_vals, micropoint_heights; label="micropoint", color=:dodgerblue, lw=1.5)
    end

    row = findfirst(==(dt), hourly.DateTime)
    if row !== nothing
        for (h, name) in height_series
            (_height_field(name) == field && name in names(hourly)) || continue
            v = hourly[row, name]
            ismissing(v) || scatter!(p, [Float64(v)], [h]; label=nothing, color=:red, ms=6,
                markerstrokewidth=1.5, markerstrokecolor=:white)
        end
    end

    # Predicted soil surface temperature (shallowest depth node) as a single
    # point at height 0 -- context for the air profile's ground boundary,
    # without the clutter of the full depth profile (see plot_soil_profiles).
    if field == :air_temperature
        surface_i = argmin(ustrip.(u"m", depths))
        surface_val = convert(output.soil_temperature[i, surface_i])
        scatter!(p, [surface_val], [0.0]; label=nothing, color=:black, ms=4, markerstrokewidth=0)
    end
    return p
end

# Common x-axis range across every panel in one plot_canopy_profiles grid
# (model line + any obs scatter) -- panels default to independent auto-ranges
# otherwise, making the shape across hours hard to compare by eye.
function _shared_profile_xlims(prep, output, profile_times; field, convert, micropoint=nothing)
    (; heights, resolved, hourly, height_series, t_model, depths) = prep
    canopy = prep.problem.model.canopy
    canopy_height = resolved.canopy_height
    vals = Float64[]
    for dt in profile_times
        i = findfirst(==(dt), t_model)
        i === nothing && continue
        append!(vals, Iterators.filter(isfinite, skipmissing(_vertical_profile(output, heights, canopy_height, i, field, canopy, convert))))
        micropoint === nothing || append!(vals, filter(isfinite, last(_micropoint_profile(micropoint, field, i))))
        if field == :air_temperature
            v = convert(output.soil_temperature[i, argmin(ustrip.(u"m", depths))])
            isfinite(v) && push!(vals, v)
        end
        row = findfirst(==(dt), hourly.DateTime)
        row === nothing && continue
        for (h, name) in height_series
            (_height_field(name) == field && name in names(hourly)) || continue
            v = hourly[row, name]
            (!ismissing(v) && isfinite(Float64(v))) && push!(vals, Float64(v))
        end
    end
    isempty(vals) && return :auto
    lo, hi = extrema(vals)
    pad = 0.05 * max(hi - lo, 1.0e-6)
    return (lo - pad, hi + pad)
end

# Grid of _profile_panel (as square a grid as fits, not one long column --
# stacking every hour into a single column makes an unreadably tall, squashed
# image), one panel per requested DateTime.
function plot_canopy_profiles(prep, output, profile_times; field, units, convert,
                               save_dir=nothing, tag="", display_plots=false, micropoint=nothing)
    xlims = _shared_profile_xlims(prep, output, profile_times; field, convert, micropoint)
    panels = [_profile_panel(prep, output, dt; field, units, convert, xlims, micropoint) for dt in profile_times]
    ncols = min(4, length(panels))
    nrows = cld(length(panels), ncols)
    colors = micropoint === nothing ? "model black, obs red" : "model black, micropoint blue, obs red"
    p = plot(panels...; layout=(nrows, ncols), size=(320 * ncols, 260 * nrows),
        plot_title="$field profile — $(prep.site_name) ($colors)")
    display_plots && display(p)
    if save_dir !== nothing
        mkpath(save_dir)
        savefig(p, joinpath(save_dir, "$(tag)_$(field)_profiles.$figure_format"))
    end
    return p
end

# Soil temperature vs depth at a single hour, plus a near-ground air
# temperature continuation (0 to 0.5 m, model + obs) -- same conventions as
# _profile_panel (model line+points, obs points), depth plotted as negative
# height so 0 is the surface. Kept as separate line segments either side of
# 0 (not one connected polyline) so any real soil/air discontinuity stays
# visible rather than being smoothed over. y-axis fixed to (-2, 0.5) m
# regardless of the model's own deepest node, so panels stay comparable
# across sites even when extra depth nodes are added for a deep observed
# sensor.
function _soil_profile_panel(prep, output, dt; xlims=:auto)
    (; hourly, t_model, depths, heights, resolved, height_series) = prep
    canopy = prep.problem.model.canopy
    canopy_height = resolved.canopy_height
    title = Dates.format(dt, "yyyy-mm-dd HH:MM")
    i = findfirst(==(dt), t_model)
    if i === nothing
        range_str = "$(first(t_model)) to $(last(t_model))"
        return plot(; title="$title\noutside solved range\n($range_str)", titlefontsize=7, framestyle=:none)
    end
    depths_m = -ustrip.(u"m", depths)
    soil_vals = ustrip.(u"°C", output.soil_temperature[i, :])
    order = sortperm(depths_m)
    p = plot(soil_vals[order], depths_m[order]; label=nothing, color=:black, lw=1.5,
        marker=:circle, ms=3, markerstrokewidth=0,
        xlabel="°C", ylabel="height (m)", title, titlefontsize=8, legend=false, xlims, ylims=(-2.0, 0.5))

    row = findfirst(==(dt), hourly.DateTime)
    if row !== nothing
        for r in _hourly_depth_series(hourly, "Ts")
            v = r.values[row]
            ismissing(v) || scatter!(p, [Float64(v)], [-(r.top_m + r.bottom_m) / 2]; label=nothing, color=:red, ms=6,
                markerstrokewidth=1.5, markerstrokecolor=:white)
        end
    end

    _plot_near_ground_air!(p, output, heights, canopy_height, i, canopy, :black)
    row !== nothing && _scatter_near_ground_obs!(p, hourly, row, height_series)
    return p
end

# Model air temperature at heights <= NEAR_GROUND_TOP_M, appended to an
# existing soil-profile panel `p`. Shared by the single- and 3-way variants.
const NEAR_GROUND_TOP_M = 0.5

# Indices of z_m at or below NEAR_GROUND_TOP_M, falling back to just the
# single closest-to-ground index when none qualify -- a coarse independent
# grid (e.g. micropoint's own evenly-spaced canopy_height/50, whose lowest
# point can sit just above NEAR_GROUND_TOP_M for a tall canopy) would
# otherwise show nothing at all near the ground.
function _near_ground_indices(z_m, top_m)
    keep = findall(<=(top_m), z_m)
    return isempty(keep) ? [argmin(z_m)] : keep
end
function _plot_near_ground_air!(p, output, heights, canopy_height, i, canopy, color)
    air_vals = _vertical_profile(output, heights, canopy_height, i, :air_temperature, canopy, t -> ustrip(u"°C", t))
    heights_m = ustrip.(u"m", heights)
    valid = [k for k in eachindex(heights_m) if !ismissing(air_vals[k])]
    isempty(valid) && return nothing
    near = filter(k -> heights_m[k] <= NEAR_GROUND_TOP_M, valid)
    keep = isempty(near) ? [valid[argmin(heights_m[valid])]] : near
    ka = keep[sortperm(heights_m[keep])]
    plot!(p, air_vals[ka], heights_m[ka]; label=nothing, color, lw=1.5,
        marker=:circle, ms=3, markerstrokewidth=0)
    return nothing
end

# Observed air temperature at height_series sensors <= NEAR_GROUND_TOP_M.
function _scatter_near_ground_obs!(p, hourly, row, height_series)
    for (h, name) in height_series
        (h <= NEAR_GROUND_TOP_M && _height_field(name) == :air_temperature && name in names(hourly)) || continue
        v = hourly[row, name]
        ismissing(v) || scatter!(p, [Float64(v)], [h]; label=nothing, color=:red, ms=6,
            markerstrokewidth=1.5, markerstrokecolor=:white)
    end
    return nothing
end

# Shared x-axis range for a plot_soil_profiles grid, mirroring
# _shared_profile_xlims.
function _shared_soil_profile_xlims(prep, output, profile_times)
    (; hourly, t_model, heights, resolved, height_series) = prep
    canopy = prep.problem.model.canopy
    canopy_height = resolved.canopy_height
    vals = Float64[]
    for dt in profile_times
        i = findfirst(==(dt), t_model)
        i === nothing && continue
        append!(vals, Iterators.filter(isfinite, ustrip.(u"°C", output.soil_temperature[i, :])))
        air_vals = _vertical_profile(output, heights, canopy_height, i, :air_temperature, canopy, t -> ustrip(u"°C", t))
        heights_m = ustrip.(u"m", heights)
        for k in eachindex(heights_m)
            (heights_m[k] <= NEAR_GROUND_TOP_M && !ismissing(air_vals[k]) && isfinite(air_vals[k])) && push!(vals, air_vals[k])
        end
        row = findfirst(==(dt), hourly.DateTime)
        row === nothing && continue
        for r in _hourly_depth_series(hourly, "Ts")
            v = r.values[row]
            (!ismissing(v) && isfinite(Float64(v))) && push!(vals, Float64(v))
        end
        for (h, name) in height_series
            (h <= NEAR_GROUND_TOP_M && _height_field(name) == :air_temperature && name in names(hourly)) || continue
            v = hourly[row, name]
            (!ismissing(v) && isfinite(Float64(v))) && push!(vals, Float64(v))
        end
    end
    isempty(vals) && return :auto
    lo, hi = extrema(vals)
    pad = 0.05 * max(hi - lo, 1.0e-6)
    return (lo - pad, hi + pad)
end

# Grid of _soil_profile_panel, one panel per profile_times entry.
function plot_soil_profiles(prep, output, profile_times; save_dir=nothing, tag="", display_plots=false)
    xlims = _shared_soil_profile_xlims(prep, output, profile_times)
    panels = [_soil_profile_panel(prep, output, dt; xlims) for dt in profile_times]
    ncols = min(4, length(panels))
    nrows = cld(length(panels), ncols)
    p = plot(panels...; layout=(nrows, ncols), size=(320 * ncols, 260 * nrows),
        plot_title="soil_temperature profile — $(prep.site_name)")
    display_plots && display(p)
    if save_dir !== nothing
        mkpath(save_dir)
        savefig(p, joinpath(save_dir, "$(tag)_soil_temperature_profiles.$figure_format"))
    end
    return p
end

# Per-layer plant area index vs height -- the canopy structure the solve
# actually used, not time-varying (unlike the other profile plots), so a
# single panel rather than a profile_times grid. NoCanopy has no
# per-layer PAI -- skipped.
function plot_plant_area_index(prep; save_dir=nothing, tag="", display_plots=false)
    canopy = prep.problem.model.canopy
    canopy isa NoCanopy && return nothing
    pai = canopy.plant_area_index
    layer_heights = Microclimate.canopy_layer_heights(prep.heights, canopy.canopy_height, length(pai)).layer_heights
    heights_m = ustrip.(u"m", layer_heights)
    order = sortperm(heights_m)
    p = plot(pai[order], heights_m[order]; label=nothing, color=:black, lw=1.5,
        marker=:circle, ms=4, markerstrokewidth=0,
        xlabel="plant area index (m²/m²)", ylabel="height (m)", title="Plant area index — $(prep.site_name)")
    display_plots && display(p)
    if save_dir !== nothing
        mkpath(save_dir)
        savefig(p, joinpath(save_dir, "$(tag)_plant_area_index.$figure_format"))
    end
    return p
end

# Air temperature, wind speed and absolute humidity profile grids for every hour in
# `profile_times`, with the sensors (discover_height_series) as points -- call this
# directly from single_site.jl.
function plot_canopy_profiles_all(prep, output, profile_times; save_to_disk=save_outputs, display_plots=true)
    tag = "$(prep.site_name)_$(join(prep.years, '-'))"
    save_dir = save_to_disk ? joinpath(outputs_dir, "profiles_vertical") : nothing
    plot_canopy_profiles(prep, output, profile_times; field=:air_temperature, units="°C",
        convert=t -> ustrip(u"°C", t), save_dir, tag, display_plots)
    plot_soil_profiles(prep, output, profile_times; save_dir, tag, display_plots)
    plot_plant_area_index(prep; save_dir, tag, display_plots)
    plot_canopy_profiles(prep, output, profile_times; field=:wind_speed, units="m/s",
        convert=w -> ustrip(u"m/s", w), save_dir, tag, display_plots)
    output_ah = _with_absolute_humidity(output)
    plot_canopy_profiles(prep, output_ah, profile_times; field=:absolute_humidity, units="g/m^3",
        convert=identity, save_dir, tag, display_plots)
    return nothing
end

# Up to `n` days with every profile sensor of one quantity (air temperature first) reporting all
# 24 hours, spread from the coolest to the warmest by the lowest sensor's daily mean
function profile_days(prep; n=3)
    (; hourly, height_series) = prep
    sensors(field) = [name for (_, name) in height_series if name in names(hourly) && _height_field(name) == field]
    candidates = filter(c -> length(c) >= 2, collect(sensors.((:air_temperature, :wind_speed, :absolute_humidity))))
    isempty(candidates) && return Date[]
    columns = first(candidates)
    day_of = Date.(hourly.DateTime)
    rows_of = Dict(d => findall(==(d), day_of) for d in unique(day_of))
    complete = sort([d for (d, rows) in rows_of if length(rows) == 24 && all(c -> !any(ismissing, hourly[rows, c]), columns)];
        by=d -> mean(hourly[rows_of[d], first(columns)]))
    isempty(complete) && return Date[]
    return unique(complete[round.(Int, range(1, length(complete); length=min(n, length(complete))))])
end

# Vertical profiles of air temperature, wind speed and absolute humidity every 3 hours on each
# profile_days day, for each quantity measured at two or more heights; micropoint (load_micropoint)
# beside the model when given
function plot_profile_days(prep, output; micropoint=nothing, hours=0:3:21, n_days=3,
                           save_dir=joinpath(outputs_dir, "profiles_vertical"), display_plots=false)
    (; hourly, height_series) = prep
    output_ah = _with_absolute_humidity(output)
    measured(field) = count(((_, name),) -> name in names(hourly) && _height_field(name) == field, height_series)
    for day in profile_days(prep; n=n_days)
        times = [DateTime(day) + Hour(h) for h in hours]
        tag = "$(prep.site_name)_$(day)"
        for (field, units, convert, out) in ((:air_temperature, "°C", t -> ustrip(u"°C", t), output),
                (:wind_speed, "m/s", w -> ustrip(u"m/s", w), output), (:absolute_humidity, "g/m^3", identity, output_ah))
            measured(field) >= 2 || continue
            plot_canopy_profiles(prep, out, times; field, units, convert, save_dir, tag, display_plots, micropoint)
        end
    end
    return nothing
end

# Top-of-canopy leaf temperature vs the local (same-layer) air temperature --
# direct diagnostic for how far leaves run from air, independent of any tower
# obs. Useful when tuning canopy_convergence_model_choice:
# a converged equilibrium that's still far from air temperature is a real
# physics/parameter issue, not a convergence one. NoCanopy has no leaf
# temperature at all -- skipped there.
function _plot_leaf_vs_air(heights, canopy_height, canopy, t_model, output;
                            plot_start=nothing, plot_end=nothing, save_dir=nothing, tag="", display_plots=false)
    canopy isa NoCanopy && return nothing
    count(h -> h <= canopy_height, heights) == 0 && return nothing
    # output.canopy's columns are top-to-bottom -- column 1 is canopy top.
    leaf_c = ustrip.(u"°C", u"°C".(output.canopy.leaf_temperature[:, 1]))
    air_c  = ustrip.(u"°C", u"°C".(output.canopy.air_temperature[:, 1]))

    ps = isnothing(plot_start) ? t_model[1] : plot_start
    pe = isnothing(plot_end) ? t_model[end] : plot_end
    m = findall(t -> ps <= t <= pe, t_model)
    p = plot(t_model[m], leaf_c[m]; label="leaf (top of canopy)", color=:darkorange, lw=1.2,
        title="Leaf vs air temperature — top of canopy", ylabel="°C")
    plot!(p, t_model[m], air_c[m]; label="air (same layer)", color=:black, lw=1)
    display_plots && display(p)
    if save_dir !== nothing
        mkpath(save_dir)
        savefig(p, joinpath(save_dir, "$(tag).$figure_format"))
    end
    return nothing
end

# Obs-vs-model timeseries, one panel. `legend`/`title` exposed so grid
# callers (_panel_grids!) can drop the per-panel legend (redundant across a
# grid) and use a short per-panel label instead of a full one.
function _timeseries_panel(t_model, model_vec, obs_vec; title, units, plot_start, plot_end, ylims=nothing, legend=:topleft,
    micropoint_vec=nothing)
    ps = isnothing(plot_start) ? t_model[1] : plot_start
    pe = isnothing(plot_end) ? t_model[end] : plot_end
    m = findall(t -> ps <= t <= pe, t_model)
    obs_f = Float64[ismissing(v) ? NaN : Float64(v) for v in obs_vec]
    p = plot(t_model[m], Float64.(model_vec[m]); label="model", color=:black, lw=1.2, title, ylabel=units, legend)
    micropoint_vec === nothing || plot!(p, t_model[m], Float64.(micropoint_vec[m]); label="micropoint", color=:dodgerblue, lw=1, alpha=0.8)
    plot!(p, t_model[m], obs_f[m]; label="obs", color=:red, lw=1, alpha=0.8)
    ylims === nothing || ylims!(p, ylims)
    return p
end

# Obs-vs-model 1:1 scatter with stats `s` (compute_stats) in the title, one panel.
# `title_prefix` lets grid callers prepend a per-panel label (depth, height).
function _scatter_panel(model_vec, obs_vec, s; units, ylims=nothing, title_prefix="",
    micropoint_vec=nothing, micropoint_stats=nothing)
    valid_pairs(vec) = [(Float64(o), Float64(mv)) for (o, mv) in zip(obs_vec, vec)
             if !ismissing(o) && isfinite(Float64(o)) && isfinite(Float64(mv))]
    pairs = valid_pairs(model_vec)
    isempty(pairs) && return plot(; title="$(title_prefix)(no valid pairs)", titlefontsize=9, framestyle=:none)
    o = first.(pairs); mv = last.(pairs)
    micropoint_pairs = micropoint_vec === nothing ? Tuple{Float64,Float64}[] : valid_pairs(micropoint_vec)
    lo, hi = ylims === nothing ? extrema(vcat(o, mv, last.(micropoint_pairs))) : ylims
    title = title_prefix * @sprintf("pearson correlation=%.3f  RMSE=%.3g\nbias=%+.3g  n=%d", s.pearson_correlation, s.rmse, s.bias, s.n)
    micropoint_stats === nothing || (title *= @sprintf("\nmicropoint: r=%.3f  RMSE=%.3g  bias=%+.3g",
        micropoint_stats.pearson_correlation, micropoint_stats.rmse, micropoint_stats.bias))
    p = scatter(o, mv; label=nothing, xlabel="obs ($units)", ylabel="model ($units)",
        title, titlefontsize=9, ms=2, alpha=0.35, color=:black, xlims=(lo, hi), ylims=(lo, hi))
    isempty(micropoint_pairs) || scatter!(p, first.(micropoint_pairs), last.(micropoint_pairs); label=nothing,
        ms=2, alpha=0.35, color=:dodgerblue, markerstrokewidth=0)
    plot!(p, [lo, hi], [lo, hi]; label="1:1", color=:red, lw=1)
    return p
end

function report_site_results(prep, output; plot_start=nothing, plot_end=nothing,
                              make_plots=save_outputs, display_plots=false, source="tower", plot_forcing=true,
                              plot_variable=nothing, micropoint=nothing)
    (; site_name, years, hourly, t_model, heights, depths, height_series, resolved) = prep
    canopy = prep.problem.model.canopy
    canopy_height = resolved.canopy_height
    tag = "$(site_name)_$(join(years, '-'))_$(source)"
    site_dir(sub) = joinpath(outputs_dir, sub)

    println("\n" * "="^72)
    println("Site $site_name  years=$years  forcing=$source — model vs observations")
    println("="^72)

    site_rows = NamedTuple[]
    record!(label, kind, units, s) = push!(site_rows,
        (site=site_name, years=join(years, '-'), source, variable=label, kind, units, pearson_correlation=s.pearson_correlation, rmse=s.rmse, normalized_rmse=s.normalized_rmse, bias=s.bias, normalized_bias=s.normalized_bias, std_ratio=s.std_ratio, daily_range_ratio=s.daily_range_ratio, daily_phase_shift=s.daily_phase_shift, annual_phase_shift=s.annual_phase_shift, wetting_ratio=s.wetting_ratio, drying_ratio=s.drying_ratio, n=s.n))
    # `plot_variable`: nothing plots every variable (default); a String
    # restricts plotting to the one variable matching that short key (Fsu,
    # Flu, Fn, Fh, Fe, Fg, Ts, Sws, or a height-series name like
    # "Ta_HMP_2m") -- stats are still computed/printed/recorded for all of
    # them regardless, only plot generation is restricted.
    # `micropoint`: micropoint_series's Dict, label => series, drawn in blue beside the model

    # A group of same-`kind` variables as two panel grids -- one timeseries
    # grid, one scatter grid -- instead of one combined figure per variable
    # (mirrors plot_canopy_profiles's one-grid-per-variable style). Size
    # floors keep a single-panel grid from becoming a tiny image. Stats are
    # always computed/printed/recorded; plot_variable only gates which
    # panels enter the grid.
    function _panel_grids!(kind, vars; ylims=nothing)
        ts_panels = []
        sc_panels = []
        for (label, model_vec, obs_vec, units, key, panel_title) in vars
            obs_vec === nothing && continue
            s = compute_stats(obs_vec, model_vec, t_model, kind)
            println(rpad(label, 32) * fmt_stat(s))
            record!(label, kind, units, s)
            make_plots && (plot_variable === nothing || plot_variable == key) || continue
            micropoint_vec = micropoint === nothing ? nothing : get(micropoint, label, nothing)
            micropoint_stats = micropoint_vec === nothing ? nothing : compute_stats(obs_vec, micropoint_vec, t_model, kind)
            push!(ts_panels, _timeseries_panel(t_model, model_vec, obs_vec; title=panel_title, units,
                plot_start, plot_end, ylims, legend=false, micropoint_vec))
            push!(sc_panels, _scatter_panel(model_vec, obs_vec, s; units, ylims, title_prefix="$panel_title\n",
                micropoint_vec, micropoint_stats))
        end
        colors = micropoint === nothing ? "model black, obs red" : "model black, micropoint blue, obs red"
        isempty(ts_panels) && return nothing
        ncols = min(4, length(ts_panels))
        nrows = cld(length(ts_panels), ncols)
        # Minimum sizes prevent a single-panel figure becoming only 320 × 240 px.
        ts_size = (max(900, 420 * ncols), max(500, 300 * nrows),)
        scatter_size = (max(700, 360 * ncols), max(600, 360 * nrows),)
        common_kwargs = (; layout=(nrows, ncols), dpi=150, margin=4mm, left_margin=7mm,
                            right_margin=4mm, top_margin=8mm, bottom_margin=10mm,
                            plot_titlefontsize=14,tickfontsize=8, guidefontsize=10, titlefontsize=10,
                         )
        p_ts = plot(ts_panels...; common_kwargs..., size=ts_size, plot_title="$kind timeseries ($colors)", xrotation=30,)
        p_sc = plot(sc_panels...; common_kwargs..., size=scatter_size, plot_title="$kind scatter ($colors)")
        display_plots && (display(p_ts); display(p_sc))
        if save_outputs
            mkpath(site_dir(kind))
            savefig(p_ts, joinpath(site_dir(kind), "$(tag)_timeseries_panels.$figure_format"))
            savefig(p_sc, joinpath(site_dir(kind), "$(tag)_scatter_panels.$figure_format"))
        end
        return nothing
    end
    _depth_panels!(prefix, kind, model_mat, units, convert, ylims; obs_scale=1.0) = _panel_grids!(kind,
        [("$kind $(depth_label(r))", convert(depth_range_mean(model_mat, depths, r)),
          _scale_obs(_col(hourly, t_model, r.column), obs_scale), units, prefix, depth_label(r))
         for r in _hourly_depth_series(hourly, prefix)];
        ylims)

    # Forcing that drove the model: observed hours black, filled hours orange
    (; forcing_used, filled_mask) = prep
    for (name, units) in (("Ta","°C"), ("RH","%"), ("Ws","m/s"), ("Fsd","W/m^2"), ("Fld","W/m^2"), ("Precip","mm"))
        make_plots && plot_forcing && (plot_variable === nothing || plot_variable == name) || continue
        p = nothing
        ps = isnothing(plot_start) ? t_model[1] : plot_start
        pe = isnothing(plot_end) ? t_model[end] : plot_end
        m = findall(t -> ps <= t <= pe, t_model)
        if haskey(forcing_used, Symbol(name))
            used = getproperty(forcing_used, Symbol(name))
            filled = getproperty(filled_mask, Symbol(name))
            obs_only = [f ? NaN : v for (v, f) in zip(used, filled)]
            filled_only = [f ? v : NaN for (v, f) in zip(used, filled)]
            p = plot(t_model[m], obs_only[m]; label="obs", color=:black, lw=1, title="$name ($site_name)", ylabel=units)
            plot!(p, t_model[m], filled_only[m]; label="filled", color=:orange, lw=1)
        else
            vals = _col(hourly, t_model, name)
            vals === nothing && continue
            p = plot(t_model[m], Float64.(coalesce.(vals[m], NaN)); label=nothing, title="$name ($site_name)", ylabel=units, color=:black, lw=1)
        end
        display_plots && display(p)
        if save_outputs
            mkpath(site_dir("forcing"))
            savefig(p, joinpath(site_dir("forcing"), "$(tag)_$(name).$figure_format"))
        end
    end

    # ── Fsu, Flu, Fn at the top of the surface (canopy top, or the ground without one); the
    # downward longwave is the sky's, σ T_sky⁴ ──────────────────────────────────────────────
    # Stack MicroResult has no upward_shortwave/upward_longwave: under a canopy, take the
    # canopy-top boundary fluxes (column 1, canopy top -> ground)
    upward_sw = hasproperty(output, :upward_shortwave) ? output.upward_shortwave : output.canopy.boundary_upward_shortwave[:, 1]
    upward_lw = hasproperty(output, :upward_longwave) ? output.upward_longwave : output.canopy.boundary_upward_longwave[:, 1]
    fsu = ustrip.(u"W/m^2", upward_sw)
    flu = ustrip.(u"W/m^2", upward_lw)
    fn = ustrip.(u"W/m^2", output.global_radiation .- upward_sw .+
        Microclimate.σ .* output.sky_temperature .^ 4 .- upward_lw)
    _panel_grids!("radiation", [
        (label, model_vec, _col(hourly, t_model, obscol), "W/m^2", obscol, obscol)
        for (label, model_vec, obscol) in
            (("upward_shortwave", fsu, "Fsu"), ("upward_longwave", flu, "Flu"), ("net_radiation", fn, "Fn"))
    ])

    make_plots && _plot_leaf_vs_air(heights, canopy_height, canopy, t_model, output; plot_start, plot_end,
        save_dir=(save_outputs ? site_dir("leaf_temperature") : nothing), tag, display_plots)

    # Fh, Fe up, Fg down, as the tower; under a canopy, leaves plus ground
    fh = canopy isa NoCanopy ?
        -ustrip.(u"W/m^2", output.profile.convective_heat_flux) :
        ustrip.(u"W/m^2", output.canopy.canopy_sensible_heat_flux .+ output.canopy.ground_sensible_heat_flux)
    fe = ustrip.(u"W/m^2", output.canopy.canopy_latent_heat_flux .+ output.canopy.ground_latent_heat_flux)
    fg = ustrip.(u"W/m^2", output.ground_heat_flux)
    flux_vars = canopy isa NoCanopy ?
        (("sensible_heat_flux", fh, "Fh"), ("ground_heat_flux", fg, "Fg")) :
        (("sensible_heat_flux", fh, "Fh"), ("latent_heat_flux", fe, "Fe"), ("ground_heat_flux", fg, "Fg"))
    _panel_grids!("flux", [
        (label, model_vec, _col(hourly, t_model, obscol), "W/m^2", obscol, obscol)
        for (label, model_vec, obscol) in flux_vars
    ])

    # ── Soil temperature / moisture at every observed depth. Soil moisture
    # y-axis fixed (0-0.6 frac) across every depth/site so plots are directly
    # comparable, rather than each auto-scaling to its own range. Soil
    # temperature range varies too much by site/climate for a single
    # constant, so it's fixed to the shallowest depth's own range instead
    # (widest diurnal swing) -- deeper depths then visibly damp toward the
    # middle of that range rather than each auto-scaling to its own
    # (narrower) extent. ──────────────────────────────────────────────────
    ts_series = _hourly_depth_series(hourly, "Ts")
    ts_ylims = if isempty(ts_series)
        nothing
    else
        shallow = first(ts_series)
        vals = collect(skipmissing(ustrip.(u"°C", depth_range_mean(output.soil_temperature, depths, shallow))))
        obs_vec = _col(hourly, t_model, shallow.column)
        obs_vec === nothing || append!(vals, collect(skipmissing(obs_vec)))
        if isempty(vals)
            nothing
        else
            lo, hi = extrema(vals)
            pad = 0.05 * max(hi - lo, 1.0e-6)
            (lo - pad, hi + pad)
        end
    end
    # sws_obs_scale (utils.jl): Longreach's Sws sensor appears to report
    # degree-of-saturation rather than true volumetric water content --
    # rescaled by the site's own void fraction, a no-op elsewhere. Also
    # applied to the initial-condition read (pipeline.jl), same raw column.
    for (prefix, kind, model_mat, units, convert, ylims, obs_scale) in (
        ("Ts", "soil_temperature", output.soil_temperature, "°C", d -> ustrip.(u"°C", d), ts_ylims, 1.0),
        ("Sws", "soil_moisture", output.soil_moisture, "m^3/m^3", identity, (0.0, 0.6), sws_obs_scale(site_name, prep.problem.model.soil.profile)),
    )
        _depth_panels!(prefix, kind, model_mat, units, convert, ylims; obs_scale)
    end

    # ── Air temperature, wind speed and absolute humidity at every sensor height
    # (discover_height_series), one panel grid per quantity. ─────────────────
    output_ah = _with_absolute_humidity(output)
    profile_vars = (air_temperature=[], wind_speed=[], absolute_humidity=[])
    for (height_m, name) in height_series
        field = _height_field(name)
        obs_vec = _col(hourly, t_model, name)
        obs_vec === nothing && continue
        raw = _profile_series(output_ah, heights, canopy_height, height_m, field, canopy)
        model_vec, units = field == :air_temperature ? (ustrip.(u"°C", u"°C".(raw)), "°C") :
            field == :wind_speed ? (ustrip.(u"m/s", raw), "m/s") : (raw, "g/m^3")
        label = "$field $(height_m) m"
        push!(profile_vars[field], (label, model_vec, obs_vec, units, name, label))
    end
    for (field, vars) in pairs(profile_vars)
        _panel_grids!("profile_$field", vars)
        # The profile's shape: each height less the lowest
        units = isempty(vars) ? "" : vars[1][4]
        differences = profile_differences(field, [(height_of(label), model_vec, obs_vec) for (label, model_vec, obs_vec) in vars])
        _panel_grids!("profile_difference_$field", [(label, model_vec, obs_vec, units, label, label)
            for (label, model_vec, obs_vec) in differences])
    end

    stats_df = DataFrame(site_rows)
    if save_outputs
        mkpath(site_dir("stats"))
        CSV.write(joinpath(site_dir("stats"), "$(tag).csv"), stats_df)
    end
    return stats_df
end
