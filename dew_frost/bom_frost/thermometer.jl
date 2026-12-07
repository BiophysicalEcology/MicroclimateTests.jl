# Terrestrial minimum thermometer as a passive HeatExchange.jl body: a horizontal glass cylinder,
# half sky, half grass tips or ground below; no sun, dry, no metabolism

using HeatExchange, BiophysicalGeometry, Unitful

const THERMOMETER_DIAMETER = 0.01u"m"
const THERMOMETER_LENGTH = 0.2u"m"
const THERMOMETER_EMISSIVITY = 0.9
const GROUND_EMISSIVITY = 0.97
const GLASS_DENSITY = 2500.0u"kg/m^3"

const THERMOMETER = let
    mass = π * (THERMOMETER_DIAMETER / 2)^2 * THERMOMETER_LENGTH * GLASS_DENSITY
    shape = Cylinder(mass, GLASS_DENSITY, THERMOMETER_LENGTH / THERMOMETER_DIAMETER)
    traits = HeatExchangeTraits(
        shape,
        InsulationParameters(),
        ExternalConductionParameters(; conduction_fraction = 0.0),
        InternalConductionParameters(; flesh_conductivity = 1.0u"W/m/K"),  # glass
        RadiationParameters(; body_emissivity_dorsal = THERMOMETER_EMISSIVITY, body_emissivity_ventral = THERMOMETER_EMISSIVITY,
                              sky_view_factor = 0.5, ground_view_factor = 0.5),
        ConvectionParameters(; characteristic_dimension_formula = ScaledDimension(2.0, :radius_skin)),  # diameter
        AnimalEvaporationParameters(; skin_wetness = 0.0, eye_fraction = 0.0),  # dry glass
        HydraulicParameters(),
        RespirationParameters(),
        MetabolismParameters(; model = nothing),
        SolveMetabolicRateOptions(),
    )
    Organism(Body(shape, Naked()), traits)
end

const THERMOMETER_ENVIRONMENT_PARAMETERS = EnvironmentalPars(; ground_emissivity = GROUND_EMISSIVITY, sky_emissivity = 1.0)  # sky temperature is effective

# Thermometer temperature (°C) from °C inputs
function thermometer_temperature(air_temperature, wind_speed, sky_temperature, surface_temperature;
                                 atmospheric_pressure = 101325.0u"Pa")
    air = u"K"(air_temperature * u"°C")
    surface = u"K"(surface_temperature * u"°C")
    environment_vars = EnvironmentalVars(; air_temperature = air, sky_temperature = u"K"(sky_temperature * u"°C"),
        ground_temperature = surface, substrate_temperature = surface, relative_humidity = 0.5,
        wind_speed = max(wind_speed, 0.01) * u"m/s", atmospheric_pressure, zenith_angle = 90.0u"°",
        substrate_conductivity = 1.0u"W/m/K", global_radiation = 0.0u"W/m^2", diffuse_fraction = 0.0, shade = 0.0)
    environment = (; environment_pars = THERMOMETER_ENVIRONMENT_PARAMETERS, environment_vars)
    solution = solve_temperature(THERMOMETER, environment; temperature_bracket = (air - 30u"K", air + 30u"K"))
    return ustrip(u"°C", solution.surface_temperature)
end

# Adds `thermometer_temperature` to an hourly table (grass: over the top leaves; bare: over the ground)
function add_thermometer_temperature!(hourly)
    below = :top_leaf_temperature in propertynames(hourly) ? hourly.top_leaf_temperature : hourly.surface_temperature
    hourly.thermometer_temperature = thermometer_temperature.(hourly.thermometer_height_air_temperature,
        hourly.thermometer_height_wind_speed, hourly.sky_temperature, below)
    return hourly
end
