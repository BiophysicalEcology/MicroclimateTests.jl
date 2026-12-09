# Microclimate.jl at a station: bare ground or a short grass canopy, forced by hourly BARRA

using Microclimate, MicroclimateMapper, RasterDataSources, Unitful, Dates, DataFrames, CSV, Serialization, OrdinaryDiffEqSDIRK
using Microclimate: example_soil_hydraulic_model, example_soil_properties_model

# NicheMapR's 19 nodes to 2 m; the deepest holds the running annual mean air temperature
const SOIL_DEPTHS = [0.0, 1.25, 2.5, 3.75, 5.0, 7.5, 10.0, 12.5, 15.0, 17.5, 20.0, 25.0, 30.0, 40.0,
                     50.0, 75.0, 100.0, 150.0, 200.0] .* u"cm"
const GRASS_LAYERS = 10  # canopy layers (wind attenuation needs ≥ 10)

grass_layer_heights() = collect(range(GRASS_HEIGHT / GRASS_LAYERS, GRASS_HEIGHT; length = GRASS_LAYERS))

# Air heights (m): canopy layers when there is grass, then local, thermometer, screen and reference
function air_heights(surface_configuration)
    above = [LOCAL_AIR_HEIGHT, THERMOMETER_HEIGHT, 0.1, 0.3, SCREEN_HEIGHT, REFERENCE_HEIGHT]
    heights = surface_configuration === :grass_canopy ? vcat(grass_layer_heights(), filter(>(GRASS_HEIGHT), above)) : above
    return sort(unique(heights)) .* u"m"
end

# SLGA texture, Cosby pedotransfer, NicheMapR minerals
function station_soil_profile(station)
    soil = build_soil_profile(SLGA, (station.longitude, station.latitude); depths = SOIL_DEPTHS,
        pedotransfer_model = CosbyMultivariate(), mineral_density = 2.56u"Mg/m^3",
        mineral_conductivity = 2.5u"W/m/K", mineral_heat_capacity = 870.0u"J/kg/K")
    return soil.soil_profile
end

# Solver settings as the OzFlux comparison: one pass a day, adaptive implicit Euler soil heat up to an hour
const SOIL_ENERGY_MODEL = SoilHeatTransport1D(; ode_solver = ImplicitEuler(),
    ode_kwargs = (; dt = 60.0u"minute", dtmax = 60.0u"minute", abstol = 0.05u"K", reltol = 0.0))
const SOIL_ITERATIONS = 1
const SOLVER_TAG = "ozflux_solver_smooth"  # in chunk file names; change with the solver settings or Microclimate.jl fixes

const GROUND_TURBULENCE = GroundTurbulence(; stability = LouisGroundRichardson(), free_convection_velocity = 0.04u"m/s")

function grass_canopy()
    MultilayerCanopy(;
        wind_model = ExponentialCanopyWindAttenuation(; thermal_roughness_model = ScalarRoughnessRatio(; ratio = 0.5)),
        air_profile_model = RaupachLTheoryAirProfile(; formulation = ExactRaupachFormulation(), ground_turbulence_model = GROUND_TURBULENCE),
        roughness_sublayer = Microclimate.CanopyTopMixingEnhancement(; max_enhancement = 6.0),
        longwave_model = LayeredRadiosityExchange(),
        leaf_convection_model = ElaborateLeafConvection(),
        convergence_model = AndersonCanopyConvergence(; leaf_balance_tolerance = 1.5u"W/m^2",
            air_temperature_tolerance = 0.1u"K", vapor_density_tolerance = 0.07u"g/m^3",
            inverse_obukhov_length_tolerance = 1e-2u"m^-1", on_failure = SmallestResidual(),
            ground_temperature_model = IntegratedGroundTemperature()),
        canopy_height = GRASS_HEIGHT * u"m",
        plant_area_index = fill(GRASS_LEAF_AREA_INDEX / GRASS_LAYERS, GRASS_LAYERS),
        shortwave_model = TwoStreamRadiation(; leaf_reflectance = 0.25, leaf_transmittance = 0.25),
        interception_model = LayeredRainInterception(; leaf_water_storage_capacity = 0.1u"kg/m^2"),
        condensation_model = MonteithLeafCondensation(),
        leaf_parameters = LeafParameters(; leaf_length = 0.1u"m", leaf_width = 0.005u"m", leaf_emissivity = 0.97),
        stomatal_model = MoistureResponsiveStomatalConductance())
end

function build_frost_model(station, soil_profile, surface_configuration; boundary_layer_model = MoninObukhov())
    site = Site(; latitude = station.latitude * u"°", longitude = station.longitude * u"°", elevation = station.elevation * u"m",
        slope = 0.0u"°", aspect = 0.0u"°", horizon_angles = fill(0.0u"°", 24), sky_view_fraction = 1.0)
    soil = SoilModel(; depths = SOIL_DEPTHS, profile = soil_profile,
        properties_model = example_soil_properties_model(),
        hydraulic_model = example_soil_hydraulic_model(; stomatal_closure_potential = -2500.0u"J/kg",
            infiltration_algorithm = MatricPotentialAlgorithm(), rainfall_entry_mode = RateLimitedFrontRainfall()),
        moisture_strategy = DynamicSoilMoisture(), energy_model = SOIL_ENERGY_MODEL)
    canopy = surface_configuration === :grass_canopy ? grass_canopy() : NoCanopy()
    MicroModel(; site, soil,
        surface = SurfaceModel(; condensation_model = GarrattSegalCondensation()),
        atmosphere = AtmosphereModel(; heights = air_heights(surface_configuration), boundary_layer_model),
        canopy, snow = NoSnow(),
        config = MicroConfig(; convergence = FixedIterationConvergence(SOIL_ITERATIONS), rainfall_schedule = HourlyRainfall()))
end

# 10 m wind to 2 m (power law, as MicroclimateMapper), with a floor
wind_at_reference(wind_10m) = max(wind_10m * (REFERENCE_HEIGHT / BARRA_WIND_HEIGHT)^0.15, MINIMUM_WIND_SPEED)

function station_problem(model, forcing, deep_soil, initial_soil_temperature, initial_soil_moisture)
    n = nrow(forcing)
    n % 24 == 0 && hour(first(forcing.datetime)) == 0 || error("forcing must be whole days from 00:00")
    dates = Date.(forcing.datetime[1:24:end])
    environment_hourly = HourlyTimeseries(;
        pressure = forcing.pressure .* u"Pa",
        reference_temperature = forcing.air_temperature .* u"°C",
        reference_humidity = forcing.relative_humidity,
        reference_wind_speed = wind_at_reference.(forcing.wind_speed) .* u"m/s",
        global_radiation = forcing.downwelling_shortwave .* u"W/m^2",
        longwave_radiation = forcing.downwelling_longwave .* u"W/m^2",
        cloud_cover = fill(0.0, n),  # unused with both radiation fluxes given
        rainfall = forcing.rainfall .* u"kg/m^2",
        zenith_angle = nothing)
    deep = Dict(zip(deep_soil.date, deep_soil.deep_soil_temperature))
    ndays = length(dates)
    environment_daily = DailyTimeseries(;
        shade = fill(0.0, ndays), soil_wetness = fill(0.0, ndays),
        surface_emissivity = fill(0.97, ndays), cloud_emissivity = fill(0.97, ndays),
        rainfall = [sum(forcing.rainfall[(d - 1) * 24 + 1:d * 24]) for d in 1:ndays] .* u"kg/m^2",
        deep_soil_temperature = [deep[d] for d in dates] .* u"°C",
        leaf_area_index = fill(0.1, ndays),
        albedo = fill(SURFACE_ALBEDO, ndays),
        ground_roughness_length = fill(ROUGHNESS_HEIGHT * u"m", ndays))
    inputs = MicroInputs(; environment_minmax = nothing, environment_daily, environment_hourly,
        initial_soil_temperature, initial_soil_moisture)
    return MicroProblem(model, inputs; days = dayofyear.(dates), time_mode = ConsecutiveDayMode(; spinup_first_day = false))
end

# Hourly frost-relevant output; temperatures °C, frost and dew kg/m²
function hourly_frost_table(output, forcing, surface_configuration)
    heights_m = ustrip.(u"m", air_heights(surface_configuration))
    column(h) = findfirst(≈(h), heights_m)
    profile_air(h) = ustrip.(u"°C", output.profile.air_temperature[:, column(h)])
    grass = surface_configuration === :grass_canopy
    canopy = output.canopy
    # In the grass: canopy air at the bottom layer and at the tips
    local_air = grass ? ustrip.(u"°C", canopy.air_temperature[:, end]) : profile_air(LOCAL_AIR_HEIGHT)
    thermometer_air = grass ? ustrip.(u"°C", canopy.air_temperature[:, top_canopy_layer(canopy)]) : profile_air(THERMOMETER_HEIGHT)
    thermometer_wind = grass ? ustrip.(u"m/s", canopy.wind_speed[:, top_canopy_layer(canopy)]) :
                               ustrip.(u"m/s", output.profile.wind_speed[:, column(THERMOMETER_HEIGHT)])
    table = DataFrame(
        datetime = forcing.datetime,
        surface_temperature = ustrip.(u"°C", output.soil_temperature[:, 1]),
        local_air_temperature = local_air,
        thermometer_height_air_temperature = thermometer_air,
        screen_air_temperature = profile_air(SCREEN_HEIGHT),
        reference_air_temperature = profile_air(REFERENCE_HEIGHT),
        thermometer_height_wind_speed = thermometer_wind,
        sky_temperature = ustrip.(u"°C", output.sky_temperature),
        reference_relative_humidity = output.reference_humidity,
        ground_heat_flux = ustrip.(u"W/m^2", output.ground_heat_flux),
        ground_frost = ustrip.(u"kg/m^2", output.ground_frost),
        ground_standing_frost = ustrip.(u"kg/m^2", output.ground_standing_frost),
        ground_dew = ustrip.(u"kg/m^2", output.ground_dew),
    )
    if grass
        top = top_canopy_layer(canopy)
        table.top_leaf_temperature = ustrip.(u"°C", canopy.leaf_temperature[:, top])
        layer_leaf_area = GRASS_LEAF_AREA_INDEX / GRASS_LAYERS  # per m² of leaf, like the ground's per m² of ground
        table.leaf_frost = ustrip.(u"kg/m^2", canopy.leaf_frost[:, top]) ./ layer_leaf_area
        table.leaf_standing_frost = ustrip.(u"kg/m^2", canopy.leaf_standing_frost[:, top]) ./ layer_leaf_area
        table.leaf_dew = ustrip.(u"kg/m^2", canopy.leaf_dew[:, top]) ./ layer_leaf_area
        table.canopy_leaf_frost = vec(sum(ustrip.(u"kg/m^2", canopy.leaf_frost); dims = 2))
        table.canopy_standing_frost = vec(sum(ustrip.(u"kg/m^2", canopy.leaf_standing_frost); dims = 2))
    end
    return table
end

top_canopy_layer(canopy) = 1  # layers are stored top to bottom

# ── Runs in year chunks, soil state carried across, resumable ────────────────

forcing_tag(forcing_name) = occursin("calibrated", string(forcing_name)) ? "$(forcing_name)_$(CALIBRATION_TAG)" : string(forcing_name)
chunk_file(station, surface_configuration, forcing_name, years) = joinpath(CHUNK_DIRECTORY,
    "$(station.station_number)_$(surface_configuration)_$(forcing_tag(forcing_name))_$(SOLVER_TAG)_$(first(years))-$(last(years)).jls")

function solve_chunk(model, forcing, deep_soil, soil_state)
    problem = station_problem(model, forcing, deep_soil, soil_state.temperature, soil_state.moisture)
    output = Microclimate.solve(problem)
    last_hour = size(output.soil_temperature, 1)
    return output, (temperature = output.soil_temperature[last_hour, :], moisture = output.soil_moisture[last_hour, :])
end

# Hourly table for every simulation year; one spin-up pass over the first year sets the starting soil state
function run_station(station, forcing, surface_configuration; forcing_name, soil_profile = station_soil_profile(station))
    mkpath(CHUNK_DIRECTORY)
    model = build_frost_model(station, soil_profile, surface_configuration)
    deep_soil = deep_soil_temperature_series(forcing)
    saturation = 1 .- soil_profile.bulk_density ./ soil_profile.mineral_density
    initial_moisture = min.(0.2, saturation)
    first_rows = findall(t -> year(t) == first(SIMULATION_YEARS), forcing.datetime)
    initial_temperature = fill(u"K"(deep_soil.deep_soil_temperature[1] * u"°C"), length(SOIL_DEPTHS))
    _, soil_state = solve_chunk(model, forcing[first_rows, :], deep_soil, (temperature = initial_temperature, moisture = initial_moisture))

    tables = DataFrame[]
    for chunk_start in first(SIMULATION_YEARS):CHUNK_YEARS:last(SIMULATION_YEARS)
        years = chunk_start:min(chunk_start + CHUNK_YEARS - 1, last(SIMULATION_YEARS))
        path = chunk_file(station, surface_configuration, forcing_name, years)
        if isfile(path)
            saved = deserialize(path)
        else
            rows = findall(t -> year(t) in years, forcing.datetime)
            t = @elapsed (output, end_state) = solve_chunk(model, forcing[rows, :], deep_soil, soil_state)
            println("    $(station.station_number) $surface_configuration $forcing_name $years: $(round(t / 60; digits = 1)) min")
            saved = (table = hourly_frost_table(output, forcing[rows, :], surface_configuration), end_state)
            serialize(path * ".partial", saved)
            mv(path * ".partial", path; force = true)
        end
        soil_state = saved.end_state
        push!(tables, saved.table)
    end
    return reduce(vcat, tables)
end
