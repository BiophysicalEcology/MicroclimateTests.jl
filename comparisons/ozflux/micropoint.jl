# micropoint (Maclean's R model, RunModelFull) on a solved site's forcing, canopy and soil,
# scored against the same observations as Microclimate.jl

const MICROPOINT_SCRIPT = joinpath(@__DIR__, "run_micropoint.R")

# micropoint needs an evenly-spaced 0..canopy_height layer grid -- this
# evaluates the same density shape function pipeline.jl uses (PAI_SHAPES/
# pai_shape) on that even grid instead, so both models start from the
# same PAI *shape*, not just the same total. z_m/paii are bottom(1)-to-
# top(n), micropoint's own convention. n defaults to N_CANOPY_LAYERS (utils.jl)
# -- the same layer count Julia's own _build_heights uses -- not duplicated
# separately, so the two can't silently drift apart.
function micropoint_canopy_layers(site_name, canopy_height, target_pai; n=N_CANOPY_LAYERS)
    shape = PAI_SHAPES[pai_shape(site_name)]
    layer_thickness = canopy_height / n
    z_m = _floor_ascending!([(i / n) * canopy_height for i in 1:n], NEAR_ZERO_FLOOR_M * u"m")
    density = shape(z_m, canopy_height)
    raw = density .* layer_thickness
    paii = raw .* (target_pai / sum(raw))
    return ustrip.(u"m", z_m), ustrip.(paii)
end

# The CSVs run_micropoint.R reads, in `outdir`
function write_micropoint_inputs(result, outdir)
    mkpath(outdir)
    (; output, t_model, resolved, forcing_used) = result
    n = length(t_model)

    utc_offset = site_utc_offset(resolved.site_name)
    obs_time_str = Dates.format.(t_model .- utc_offset, dateformat"yyyy-mm-dd HH:MM:SS")

    # difrad reuses output.diffuse_fraction (not an independent recomputation
    # from real Fsd) so both models see the same direct/diffuse split
    # Microclimate.jl's own canopy solve actually used internally
    #
    # windspeed is forcing_used.Ws (gap-filled tower+BARRA-R2 reference wind), not
    # output.canopy.wind_speed[:,1] -- that's Julia's own canopy-resolved
    # wind, which shifts with canopy/convergence settings and would make
    # micropoint's input (and so its output) implicitly track Julia's own
    # parameter choices instead of being an independent comparison baseline.
    # Floor guards the same near-zero-wind crash the old value happened to
    # avoid by construction.
    windspeed = forcing_used.Ws
    # zenith_deg: Julia's own solar geometry, not micropoint's -- its
    # solarposition() was dropped entirely in a recent micropoint update (no
    # longer in NAMESPACE or anywhere in source), and reusing ours keeps both
    # models on identical solar geometry anyway (see windspeed's own note on
    # avoiding one model's internals leaking into the other's input, though
    # here the alternative simply no longer exists).
    zenith_deg = ustrip.(u"°", output.solar_radiation.zenith_angle[1:n])
    climdata = DataFrame(
        obs_time  = obs_time_str,
        temp      = forcing_used.Ta,
        relhum    = forcing_used.RH,
        pres      = ustrip.(u"kPa", output.pressure[1:n]),
        swdown    = forcing_used.Fsd,
        difrad    = forcing_used.Fsd .* output.diffuse_fraction[1:n],
        lwdown    = forcing_used.Fld,
        windspeed = max.(windspeed, 0.1),
        winddir   = zeros(n),
        precip    = forcing_used.Precip,
        zenith_deg = zenith_deg,
    )
    CSV.write(joinpath(outdir, "climdata.csv"), climdata)

    # Real per-depth Campbell soil parameters, one row per Julia depth node
    # up to totaldepth=2m -- R interpolates onto its own layer depths
    # (geometricCpp). Flat soil_source (:slga_uniform/texture class) just
    # produces identical rows, so the interpolation is a no-op there.
    soil_profile = result.problem.model.soil.profile
    depths_m = ustrip.(u"m", result.depths)
    totaldepth = last(depths_m)  # micropoint's bottom at Microclimate.jl's deepest node
    nodes = findall(<=(totaldepth), depths_m)
    smax_profile = 1.0 .- ustrip.(u"Mg/m^3", soil_profile.bulk_density[nodes]) ./ ustrip.(u"Mg/m^3", soil_profile.mineral_density[nodes])
    b_profile = soil_profile.hydraulics.campbell_b_parameter[nodes]
    psi_e_profile = abs.(ustrip.(u"J/kg", soil_profile.hydraulics.air_entry_water_potential[nodes]))  # micropoint 0.2 takes J/kg
    ksat_profile = ustrip.(soil_profile.hydraulics.saturated_hydraulic_conductivity[nodes])
    rho_profile = ustrip.(u"kg/m^3", soil_profile.bulk_density[nodes])
    root_profile = ustrip.(u"m/m^3", soil_profile.hydraulics.root_density[nodes])
    per_node(x) = x isa AbstractVector ? x[nodes] : fill(x, length(nodes))
    CSV.write(joinpath(outdir, "soil_profile.csv"), DataFrame(
        depth_m = depths_m[nodes], smax = smax_profile, b = b_profile,
        psi_e = psi_e_profile, ksat = ksat_profile, rho_kgm3 = rho_profile, root_density = root_profile,
        # Solid thermal properties, which R turns into micropoint's quartz/mineral/organic fractions
        mineral_conductivity = ustrip.(u"W/m/K", per_node(soil_profile.mineral_conductivity)),
        de_vries_shape_factor = per_node(soil_profile.de_vries_shape_factor),
    ))

    # Julia's own initial soil state -- R interpolates this onto r_depth_m
    # for SoilTempIni/ThetaIni at the start of the run, instead of RunModelFull's
    # generic auto-generated guess (a fixed depth-based formula unrelated to
    # the real observed initial conditions).
    initial_temp_C = ustrip.(u"°C", result.problem.inputs.initial_soil_temperature[nodes])
    initial_moisture = result.problem.inputs.initial_soil_moisture[nodes]
    CSV.write(joinpath(outdir, "initial_soil_state.csv"), DataFrame(
        depth_m = depths_m[nodes], temp_C = initial_temp_C, moisture_frac = initial_moisture,
    ))

    # A profile source (:slga, :slga_uniform, :horizons, :peat): createsoilc(soiltype="Clay loam") is
    # only a structural placeholder (Vq/Vm/Vo/Smin/n), overridden in R with
    # the real profile above. soil_source==texture class:
    # `soiltype` names the real texture and `soil_override=false` tells R to
    # trust createsoilc(soiltype=<that texture>)'s own self-consistent table
    # verbatim instead (mixing a placeholder's structure with a different
    # texture's Smax/b/psi_e/Ksat causes a NaN cascade).
    source = soil_source(resolved.site_name)
    is_profile = !haskey(CAMPBELL_NORMAN_MICROPOINT_NAME, source)
    soiltype = is_profile ? "Clay loam" : CAMPBELL_NORMAN_MICROPOINT_NAME[source]
    soil_override = is_profile

    canopy_model = result.problem.model.canopy
    (; leaf_parameters, shortwave_model, interception_model) = canopy_model
    canopy_height_m = ustrip(u"m", canopy_model.canopy_height)
    pai = sum(canopy_model.plant_area_index)

    params = DataFrame(
        lat = [ustrip(u"°", resolved.latitude)], lon = [ustrip(u"°", resolved.longitude)],
        elev_m = [ustrip(u"m", result.problem.model.site.elevation)],
        zref = [ustrip(u"m", resolved.reference_height)],
        gref = [site_albedo(resolved.site_name)], groundem = [emissivity],
        zm = [ustrip(u"m", first(result.problem.inputs.environment_daily.ground_roughness_length))],
        # Moisture at which water recirculation sets in; R sets micropoint's clay fraction from it
        return_flow_threshold = [soil_properties_model_choice.return_flow_threshold],
        nlayers = [15], totaldepth = [totaldepth],  # nlayers: package default/vignette value; higher nlayers NaN-cascaded (unfloored internal geometricCpp)
        organic_cap = [false],
        soiltype = [soiltype], soil_override = [soil_override],
    )
    CSV.write(joinpath(outdir, "params.csv"), params)
    canopy_params = DataFrame(
        canopy_height_m = [canopy_height_m], pai = [pai],
        leaf_length_m = [ustrip(u"m", leaf_parameters.leaf_length)],
        leaf_width_m = [ustrip(u"m", leaf_parameters.leaf_width)],
        leaf_emissivity = [leaf_parameters.leaf_emissivity],
        leaf_reflectance = [shortwave_model.leaf_reflectance],
        leaf_transmittance = [shortwave_model.leaf_transmittance],
        leaf_angle_x = [leaf_parameters.canopy_projection_ratio],
        # NoInterception holds no water
        leaf_water_storage_mm = [hasproperty(interception_model, :leaf_water_storage_capacity) ?
            ustrip(u"kg/m^2", interception_model.leaf_water_storage_capacity) : 0.0],
    )
    CSV.write(joinpath(outdir, "canopy_params.csv"), canopy_params)

    z_m, paii = micropoint_canopy_layers(resolved.site_name, canopy_model.canopy_height, pai)
    CSV.write(joinpath(outdir, "canopy_layers.csv"), DataFrame(z_m = z_m, paii = paii))

    return outdir
end

# Runs micropoint on a solved site (solve_site): its hours × layers outputs, NaN where it failed,
# its layer heights and soil depths, and the time RunModelFull took
function run_micropoint(result)
    dir = micropoint_dir(result)
    write_micropoint_inputs(result, dir)
    open(joinpath(dir, "micropoint.log"), "w") do log
        run(pipeline(`Rscript $MICROPOINT_SCRIPT $dir`; stdout=log, stderr=log))
    end
    micropoint = load_micropoint(result)
    println("  $(result.site_name): micropoint solved in $(round(micropoint.solve_time, digits=1)) s")
    return micropoint
end

micropoint_dir(result) = joinpath(isempty(micropoint_from) ? outputs_dir : micropoint_from, "micropoint",
    "$(result.site_name)_$(join(result.years, '-'))")

# A site's micropoint outputs as run_micropoint returns them, read from an earlier run's files without running R
function load_micropoint(result)
    dir = micropoint_dir(result)
    read_output(name) = Matrix{Float64}(coalesce.(Matrix(CSV.read(joinpath(dir, "veg_$name.csv"), DataFrame; missingstring="NA")), NaN))
    read_vector(name) = Float64.(CSV.read(joinpath(dir, "veg_$name.csv"), DataFrame)[:, 1])
    solve_time = CSV.read(joinpath(dir, "veg_timing.csv"), DataFrame).elapsed_s[1]
    # The air inside the canopy at its layer middles (z), then above it to the forcing height (za)
    above = isfile(joinpath(dir, "veg_za.csv"))
    air(inside, outside) = above ? hcat(read_output(inside), read_output(outside)) : read_output(inside)
    heights_m = above ? vcat(read_vector("z"), read_vector("za")) : CSV.read(joinpath(dir, "canopy_layers.csv"), DataFrame).z_m
    # Surface fluxes, from a micropoint that returns them (H, L and G in W/m^2); nothing otherwise
    flux(name) = isfile(joinpath(dir, "veg_$name.csv")) ? read_vector(name) : nothing
    return (;
        sensible_heat_flux = flux("H"), latent_heat_flux = flux("L"), ground_heat_flux = flux("G"),
        air_temperature = air("tair", "tair_above"), relative_humidity = air("relhum", "relhum_above"),
        wind_speed = air("windspeed", "windspeed_above"),
        direct_down = read_output("Rdirdown"), diffuse_down = read_output("Rdifdown"), shortwave_up = read_output("Rswup"),
        longwave_down = read_output("Rlwdown"), longwave_up = read_output("Rlwup"),
        soil_temperature = read_output("tsoil"), soil_moisture = read_output("theta"),
        heights_m, depths_m = CSV.read(joinpath(dir, "soil_depths.csv"), DataFrame).depth_m,
        solve_time,
    )
end

# Columns of `matrix` on `grid_m` (ascending), linear between them and the end column beyond them, at `target_m`
function _column_at(matrix, grid_m, target_m)
    j = searchsortedlast(grid_m, target_m)
    j <= 0 && return matrix[:, 1]
    j >= length(grid_m) && return matrix[:, end]
    t = (target_m - grid_m[j]) / (grid_m[j + 1] - grid_m[j])
    return matrix[:, j] .* (1 - t) .+ matrix[:, j + 1] .* t
end

# micropoint's stats against the observations report_site_results scores Microclimate.jl
# against, with the same variable names: radiation at the canopy top, soil temperature and
# moisture over each observed depth range, and the air at each sensor height inside the canopy
# (micropoint's output stops at the canopy top)
function report_micropoint_results(result, micropoint)
    (; site_name, years, t_model) = result
    println("\n" * "="^72)
    println("Site $site_name  years=$years — micropoint vs observations")
    println("="^72)
    rows = NamedTuple[]
    for (label, kind, units, model_vec, obs_vec) in micropoint_variables(result, micropoint)
        s = compute_stats(obs_vec, model_vec, t_model, kind)
        println(rpad(label, 32) * fmt_stat(s))
        push!(rows, (site=site_name, years=join(years, '-'), source="tower", variable=label, kind, units,
            pearson_correlation=s.pearson_correlation, rmse=s.rmse, normalized_rmse=s.normalized_rmse, bias=s.bias,
            normalized_bias=s.normalized_bias, std_ratio=s.std_ratio, daily_range_ratio=s.daily_range_ratio,
            daily_phase_shift=s.daily_phase_shift, annual_phase_shift=s.annual_phase_shift,
            wetting_ratio=s.wetting_ratio, drying_ratio=s.drying_ratio, n=s.n))
    end
    return DataFrame(rows)
end

# micropoint's series by variable label, for report_site_results to plot beside Microclimate.jl's
micropoint_series(result, micropoint) =
    Dict(label => model_vec for (label, _, _, model_vec, _) in micropoint_variables(result, micropoint))

# (label, kind, units, micropoint series, observations) for every observed variable micropoint has
function micropoint_variables(result, micropoint)
    (; site_name, hourly, t_model, depths, height_series, resolved) = result
    vars = []
    function score!(label, kind, units, model_vec, obs_vec)
        obs_vec === nothing || push!(vars, (label, kind, units, model_vec, obs_vec))
        return nothing
    end

    top(matrix) = matrix[:, end]
    shortwave_up = top(micropoint.shortwave_up)
    longwave_up = top(micropoint.longwave_up)
    net = top(micropoint.direct_down) .+ top(micropoint.diffuse_down) .- shortwave_up .+ top(micropoint.longwave_down) .- longwave_up
    for (label, model_vec, column) in (("upward_shortwave", shortwave_up, "Fsu"), ("upward_longwave", longwave_up, "Flu"), ("net_radiation", net, "Fn"))
        score!(label, "radiation", "W/m^2", model_vec, _col(hourly, t_model, column))
    end
    for (label, column) in (("sensible_heat_flux", "Fh"), ("latent_heat_flux", "Fe"), ("ground_heat_flux", "Fg"))
        model_vec = getproperty(micropoint, Symbol(label))
        model_vec === nothing || score!(label, "flux", "W/m^2", model_vec, _col(hourly, t_model, column))
    end

    depths_m = ustrip.(u"m", depths)
    moisture_scale = sws_obs_scale(site_name, result.problem.model.soil.profile)
    for (prefix, kind, matrix, units, obs_scale) in (("Ts", "soil_temperature", micropoint.soil_temperature, "°C", 1.0),
            ("Sws", "soil_moisture", micropoint.soil_moisture, "m^3/m^3", moisture_scale))
        # On the model's depth nodes, so depth_range_mean averages each range as for Microclimate.jl
        on_depths = reduce(hcat, [_column_at(matrix, micropoint.depths_m, d) for d in depths_m])
        for r in _hourly_depth_series(hourly, prefix)
            score!("$kind $(depth_label(r))", kind, units, depth_range_mean(on_depths, depths, r),
                _scale_obs(_col(hourly, t_model, r.column), obs_scale))
        end
    end

    # The air at each sensor height, inside the canopy and above it, and each height less the lowest
    absolute_humidity = _ah_from_rh.(micropoint.relative_humidity ./ 100, micropoint.air_temperature .* u"°C")
    profiles = Dict(field => [] for field in (:air_temperature, :wind_speed, :absolute_humidity))
    units_of = Dict(:air_temperature => "°C", :wind_speed => "m/s", :absolute_humidity => "g/m^3")
    for (height_m, name) in height_series
        field = _height_field(name)
        obs_vec = _col(hourly, t_model, name)
        obs_vec === nothing && continue
        matrix = field == :air_temperature ? micropoint.air_temperature :
            field == :wind_speed ? micropoint.wind_speed : absolute_humidity
        model_vec = _column_at(matrix, micropoint.heights_m, height_m)
        score!("$field $(height_m) m", "profile_$field", units_of[field], model_vec, obs_vec)
        push!(profiles[field], (height_m, model_vec, obs_vec))
    end
    for (field, entries) in profiles, (label, model_vec, obs_vec) in profile_differences(field, entries)
        score!(label, "profile_difference_$field", units_of[field], model_vec, obs_vec)
    end
    return vars
end
