# A deeper soil bottom: nodes below the base grid down to a fixed depth or a multiple of the
# site's annual damping depth, as in ozflux. The bottom node holds the deep soil temperature

using ConstructionBase: getproperties, setproperties
using Statistics: mean

# Standard atmosphere pressure at `elevation`
standard_pressure(elevation) = 101325.0u"Pa" * (1 - 2.25577e-5 * ustrip(u"m", elevation))^5.25588

# Annual damping depth, √(2κ/ω) (Hillel 1998, Environmental Soil Physics): κ, the thermal
# diffusivity, averaged over the nodes from 0.5 m to above the bottom, at `soil_moisture` and `temperature`
function annual_damping_depth(properties_model, depths, soil_profile, soil_moisture, temperature, atmospheric_pressure)
    at(x, i) = x isa AbstractVector ? x[i] : x
    water_heat_capacity = 1000.0u"kg/m^3" * 4184.0u"J/kg/K"
    diffusivity = map(findall(d -> 0.5u"m" <= d < last(depths), depths)) do i
        θ = soil_moisture[i]
        conductivity = Microclimate.soil_properties(properties_model; atmospheric_pressure,
            soil_temperature=u"K"(temperature), soil_moisture=θ,
            bulk_density=at(soil_profile.bulk_density, i), mineral_density=at(soil_profile.mineral_density, i),
            mineral_conductivity=at(soil_profile.mineral_conductivity, i),
            mineral_heat_capacity=at(soil_profile.mineral_heat_capacity, i),
            de_vries_shape_factor=at(soil_profile.de_vries_shape_factor, i)).bulk_thermal_conductivity
        heat_capacity = at(soil_profile.bulk_density, i) * at(soil_profile.mineral_heat_capacity, i) + θ * water_heat_capacity
        uconvert(u"m^2/s", conductivity / heat_capacity)
    end
    return uconvert(u"m", sqrt(2 * mean(diffusivity) / (2π / 365.25u"d")))
end

# Nodes below `top` to `bottom`, each at most 1.5 times as deep as the one above
function deep_soil_nodes(top, bottom)
    nodes = typeof(top)[]
    d = top
    while d * 1.5 < bottom * 0.95
        d *= 1.5
        push!(nodes, d)
    end
    return push!(nodes, bottom)
end

# Each per-node vector in `x` extended by `n` copies of its last value
extend_nodes(x::AbstractVector, n) = vcat(x, fill(last(x), n))
extend_nodes(x::Union{Number,Nothing}, _) = x
extend_nodes(x, n) = setproperties(x, map(v -> extend_nodes(v, n), getproperties(x)))

# The base grid deepened to `choice` (a depth in m, or "damping" for `dampings` annual damping
# depths), never above its own bottom. New nodes copy the bottom node's soil and moisture and
# start at `deep_temperature`
function deepen_soil(choice, dampings; properties_model, depths, soil_profile,
        initial_temperature, initial_moisture, deep_temperature, atmospheric_pressure)
    bottom = if choice == "damping"
        damping_depth = annual_damping_depth(properties_model, depths, soil_profile, initial_moisture,
            deep_temperature, atmospheric_pressure)
        println("  annual damping depth $(round(u"m", damping_depth; digits=2))")
        round(u"m", dampings * damping_depth; digits=1)
    else
        parse(Float64, choice) * u"m"
    end
    bottom > last(depths) || return (; depths, soil_profile, initial_temperature, initial_moisture)
    nodes = deep_soil_nodes(last(depths), bottom)
    n = length(nodes)
    println("  deepest soil node $bottom ($n nodes added)")
    return (; depths = vcat(depths, nodes), soil_profile = extend_nodes(soil_profile, n),
        initial_temperature = vcat(initial_temperature, fill(deep_temperature, n)),
        initial_moisture = vcat(initial_moisture, fill(last(initial_moisture), n)))
end
