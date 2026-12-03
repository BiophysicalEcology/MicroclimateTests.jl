# module_comparison.jl — compares Microclimate.jl's low-level canopy
# sub-model functions against the real R functions the below-canopy
# vignette (github.com/ilyamaclean/microclimlearn) uses: twostream,
# longwavebelow, windprofile_below, SolveEnergyBalance, temp_below/
# relhum_below. Run run_micropoint.R first to produce outputs/.
#
# Run with:
#   cd c:/git/BiophysicalEcologyEnv
#   julia --project=. c:/git/MicroclimateTests.jl/micropoint/module_comparison/module_comparison.jl

using Microclimate, Unitful, Statistics, Printf, CSV, DataFrames, Plots, Roots

gr()
outdir = joinpath(@__DIR__, "outputs")
struct Stat; r::Float64; rmse::Float64; bias::Float64; end
function compute_stats(a, b)
    m = isfinite.(a) .& isfinite.(b)
    count(m) < 2 && return Stat(NaN, NaN, NaN)
    Stat(cor(a[m], b[m]), sqrt(mean((b[m] .- a[m]) .^ 2)), mean(b[m] .- a[m]))
end
fmt(s::Stat) = @sprintf("r=%+.4f  RMSE=%8.3f  bias=%+8.3f", s.r, s.rmse, s.bias)

# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  1: two-stream shortwave                                                 ║
# ╚══════════════════════════════════════════════════════════════════════════╝
println("="^72); println("1: two-stream shortwave"); println("="^72)

vegp = DataFrame(CSV.File(joinpath(outdir, "vegp.csv")))[1, :]
groundp = DataFrame(CSV.File(joinpath(outdir, "groundp.csv")))[1, :]
d1 = DataFrame(CSV.File(joinpath(outdir, "01_paii.csv")))
inp1 = DataFrame(CSV.File(joinpath(outdir, "01_inputs.csv")))[1, :]
r1 = DataFrame(CSV.File(joinpath(outdir, "01_twostream.csv")))

n1 = nrow(d1)
canopy_height1 = vegp.h * 1.0u"m"
plant_area_index1 = reverse(d1.paii)  # R bottom-to-top -> Julia top-to-bottom
zenith_angle1 = inp1.zen * 1.0u"°"
direct1 = (inp1.swdown - inp1.difrad) * 1.0u"W/m^2"
diffuse1 = inp1.difrad * 1.0u"W/m^2"

sw_model = TwoStreamRadiation(; leaf_reflectance=vegp.lref, leaf_transmittance=vegp.ltra)
sw_buf = Microclimate.allocate_shortwave(sw_model, canopy_height1, plant_area_index1, n1, vegp.x)
bare_ground(albedo; wetness=0.0) = Microclimate.Ground(; soil_albedo=albedo, soil_emissivity=0.97,
    soil_wetness=wetness, litter=NoLitter(), snow_covered=false)
Microclimate.canopy_shortwave!(sw_buf, sw_model, plant_area_index1;
    zenith_angle=zenith_angle1, direct_horizontal_irradiance=direct1, diffuse_horizontal_irradiance=diffuse1,
    ground=bare_ground(groundp.gref))

jl_Rdirdown = reverse(ustrip.(u"W/m^2", sw_buf.downward_direct_shortwave))  # -> bottom-to-top, matching R
jl_Rdifdown = reverse(ustrip.(u"W/m^2", sw_buf.downward_diffuse_shortwave))
jl_Rswup    = reverse(ustrip.(u"W/m^2", sw_buf.upward_diffuse_shortwave))
# R's Rleafabs is per unit LEAF area; absorbed_shortwave is per unit GROUND
# area (documented on the buffer) -- convert via the same leaf-area factor
# canopy_energy_balance! itself uses (2*(1-layer_transmission)).
layer_transmission1 = exp.(-plant_area_index1)
jl_Rleafabs = reverse(ustrip.(u"W/m^2", sw_buf.absorbed_shortwave) ./ (2.0 .* (1.0 .- layer_transmission1)))

for (label, jl, r) in [("Rdirdown", jl_Rdirdown, r1.Rdirdown), ("Rdifdown", jl_Rdifdown, r1.Rdifdown),
    ("Rswup", jl_Rswup, r1.Rswup), ("Rleafabs", jl_Rleafabs, r1.Rleafabs)]
    println("  " * rpad(label, 12) * fmt(compute_stats(r, jl)))
end

fig1 = plot(layout=(1, 4), size=(1400, 500), dpi=120, left_margin=6Plots.mm, bottom_margin=6Plots.mm)
for (i, (label, jl, r)) in enumerate([("Rdirdown", jl_Rdirdown, r1.Rdirdown), ("Rdifdown", jl_Rdifdown, r1.Rdifdown),
    ("Rswup", jl_Rswup, r1.Rswup), ("Rleafabs", jl_Rleafabs, r1.Rleafabs)])
    plot!(fig1[i], jl, d1.z; label="Julia", color=:tomato, title=label, xlabel="W/m²", ylabel=i == 1 ? "Height (m)" : "")
    plot!(fig1[i], r, d1.z; label="R", color=:steelblue)
end
display(fig1)
savefig(fig1, joinpath(outdir, "01_twostream_comparison.png"))

# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  2: below-canopy longwave                                                ║
# ╚══════════════════════════════════════════════════════════════════════════╝
println("\n" * "="^72); println("2: below-canopy longwave"); println("="^72)

d2 = DataFrame(CSV.File(joinpath(outdir, "02_longwavebelow.csv")))
n2 = nrow(d2)
canopy_height2 = 10.0u"m"
plant_area_index2 = reverse(d2.paii)
leaf_temperature2 = u"K".(reverse(d2.tleaf) .* u"°C")
ground_temperature2 = u"K"(15.0u"°C")

#lw_model = LayeredLongwaveExchange()
lw_model = BlackBodyLongwaveExchange() # micropoint version
#lw_model = LayeredRadiosityExchange()
lw_buf = Microclimate.allocate_longwave(lw_model, plant_area_index2, n2, sw_buf.canopy_projection_ratio)
# ground emits and reflects (1 - emissivity); micropoint's ground only emits
ground_surface2 = Microclimate.GroundSurface(; temperature=ground_temperature2, longwave_reflectance=1 - 0.97,
    emitted_longwave=0.97 * Microclimate.σ * ground_temperature2^4, reflectance=0.15, vapor_density=0.0u"kg/m^3")
Microclimate.canopy_longwave!(lw_buf, lw_model, 0.97;
    leaf_temperature=leaf_temperature2, ground=ground_surface2, incoming_longwave=300.0u"W/m^2")  # R lwdown = 300

jl_Rlwdown = reverse(ustrip.(u"W/m^2", lw_buf.boundary_downward_longwave[1:n2]))
jl_Rlwup   = reverse(ustrip.(u"W/m^2", lw_buf.boundary_upward_longwave[1:n2]))
# R's RlwLabs = 0.5*vegem*(Rlwdown+Rlwup) (micropoint's longwavemodelCpp), gross not net.
jl_RlwLabs = 0.5 .* 0.97 .* (jl_Rlwdown .+ jl_Rlwup)

for (label, jl, r) in [("Rlwdown", jl_Rlwdown, d2.Rlwdown), ("Rlwup", jl_Rlwup, d2.Rlwup), ("RlwLabs", jl_RlwLabs, d2.RlwLabs)]
    println("  " * rpad(label, 14) * fmt(compute_stats(r, jl)))
end

fig2 = plot(layout=(1, 3), size=(1100, 500), dpi=120, left_margin=6Plots.mm, bottom_margin=6Plots.mm)
for (i, (label, jl, r)) in enumerate([("Rlwdown", jl_Rlwdown, d2.Rlwdown), ("Rlwup", jl_Rlwup, d2.Rlwup), ("RlwLabs", jl_RlwLabs, d2.RlwLabs)])
    plot!(fig2[i], jl, d2.z; label="Julia", color=:tomato, title=label, xlabel="W/m²", ylabel=i == 1 ? "Height (m)" : "")
    plot!(fig2[i], r, d2.z; label="R", color=:steelblue)
end
display(fig2)
savefig(fig2, joinpath(outdir, "02_longwave_comparison.png"))

# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  3: below-canopy wind                                                    ║
# ╚══════════════════════════════════════════════════════════════════════════╝
println("\n" * "="^72); println("3: below-canopy wind"); println("="^72)

d3 = DataFrame(CSV.File(joinpath(outdir, "03_windprofile.csv")))
n3 = nrow(d3)
canopy_height3 = 25.0u"m"
karman_constant = MoninObukhov().karman_constant
uh3 = 3.0u"m/s"

pai_skew3 = reverse(d3.paii_skew)
pai_unif3 = reverse(d3.paii_unif)
jl_wind_skew = reverse(Microclimate.wind_attenuation_profile(pai_skew3, canopy_height3, sum(pai_skew3), karman_constant)) .* uh3
jl_wind_unif = reverse(Microclimate.wind_attenuation_profile(pai_unif3, canopy_height3, sum(pai_unif3), karman_constant)) .* uh3

for (label, jl, r) in [("wind (skewed PAI)", ustrip.(u"m/s", jl_wind_skew), d3.wind_skew), ("wind (uniform PAI)", ustrip.(u"m/s", jl_wind_unif), d3.wind_unif)]
    println("  " * rpad(label, 20) * fmt(compute_stats(r, jl)))
end

fig3 = plot(layout=(1, 2), size=(1000, 500), dpi=120, left_margin=6Plots.mm, bottom_margin=6Plots.mm)
plot!(fig3[1], ustrip.(u"m/s", jl_wind_skew), d3.z; label="Julia", color=:tomato, title="Skewed PAI", xlabel="m/s", ylabel="Height (m)")
plot!(fig3[1], d3.wind_skew, d3.z; label="R", color=:steelblue)
plot!(fig3[2], ustrip.(u"m/s", jl_wind_unif), d3.z; label="Julia", color=:tomato, title="Uniform PAI", xlabel="m/s")
plot!(fig3[2], d3.wind_unif, d3.z; label="R", color=:steelblue)
display(fig3)
savefig(fig3, joinpath(outdir, "03_wind_comparison.png"))

# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  4: leaf temperature -- fed R's own Rabs/conductance/wind directly, to   ║
# ║  isolate the energy-balance solve itself from stomatal-model differences ║
# ╚══════════════════════════════════════════════════════════════════════════╝
println("\n" * "="^72); println("4: leaf temperature (R's Rabs/gs/wind fed directly into Julia's solver)"); println("="^72)

d4 = DataFrame(CSV.File(joinpath(outdir, "04_leaftemperature.csv")))
n4 = nrow(d4)
vegp4_len, vegp4_wid = 0.15u"m", 0.07u"m"  # createplant_inputs("BDT")
body4 = leaf_body(vegp4_len, vegp4_wid, 1.6)

air_temperature4 = fill(u"K"(25.0u"°C"), n4)
relative_humidity4 = fill(0.80, n4)
atmospheric_pressure4 = 101.3u"kPa" |> p -> uconvert(u"Pa", p)
leaf_water_potential4 = -0.5e3u"J/kg"

jl_tleaf4 = zeros(n4)
for i in 1:n4
    absorbed_radiation_i = d4.Rabs[i] * 1.0u"W/m^2"
    wind_speed_i = d4.uz[i] * 1.0u"m/s"
    stomatal_conductance_i = LeafEvaporationParameters(;
        abaxial_vapour_conductance=d4.gs[i] * 1.0u"mol/m^2/s", adaxial_vapour_conductance=0.0u"mol/m^2/s",
        cuticular_conductance=0.0u"mol/m^2/s")
    air_vapor_density_i = Microclimate.wet_air_properties(air_temperature4[i], relative_humidity4[i], atmospheric_pressure4).vapour_density
    net_heat(T) = ustrip(u"W", Microclimate.leaf_heat_balance(T * u"K", absorbed_radiation_i, air_temperature4[i],
        air_vapor_density_i, wind_speed_i, atmospheric_pressure4, 0.97, stomatal_conductance_i,
        leaf_water_potential4, body4, 1.0u"m^2").net_heat_flow)
    T_air_i = ustrip(u"K", air_temperature4[i])
    jl_tleaf4[i] = ustrip(u"°C", find_zero(net_heat, (T_air_i - 30, T_air_i + 30), Bisection()) * u"K")
end

println("  " * rpad("tleaf", 12) * fmt(compute_stats(d4.tleaf, jl_tleaf4)))

fig4 = plot(size=(600, 500), dpi=120, xlabel="Leaf temperature (°C)", ylabel="Height (m)", title="Leaf temperature")
plot!(fig4, jl_tleaf4, d4.z; label="Julia", color=:tomato, lw=2)
plot!(fig4, d4.tleaf, d4.z; label="R", color=:steelblue, lw=2, 
    xlims=(ustrip(u"°C", air_temperature4[1])-5, ustrip(u"°C", air_temperature4[1])+5))
savefig(fig4, joinpath(outdir, "04_leaftemperature_comparison.png"))
display(fig4)
# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  5: below-canopy air temperature and humidity -- full canopy_energy_     ║
# ║  balance! Picard solve vs. R's hand-rolled Aitken-relaxed loop. Different ║
# ║  air-profile theory/iteration on each side (KTheoryAirProfile vs.        ║
# ║  Raupach LNF) and different stomatal models, so qualitative agreement is ║
# ║  the bar here, not the tight match sections 1-4 aim for.                 ║
# ╚══════════════════════════════════════════════════════════════════════════╝
println("\n" * "="^72); println("5: below-canopy air temperature/humidity (qualitative)"); println("="^72)

d5 = DataFrame(CSV.File(joinpath(outdir, "05_airtemphumidity.csv")))
can5 = DataFrame(CSV.File(joinpath(outdir, "05_wholecanopy.csv")))[1, :]
n5 = nrow(d5)
canopy_height5 = 20.0u"m"  # createplant_inputs("BDT")$h
heights5_below = collect(1:n5) .* (20.0 / n5) .* u"m"
heights5 = vcat(heights5_below, [22.0u"m"])
d5_paii = DataFrame(CSV.File(joinpath(outdir, "05_paii.csv")))
plant_area_index5 = reverse(d5_paii.paii)  # R bottom-to-top -> Julia top-to-bottom

boundary_layer_model5 = MoninObukhov(; thermal_roughness_model=ScalarRoughnessRatio())
model5 = MultilayerCanopy(;
    canopy_height=canopy_height5, plant_area_index=plant_area_index5,
    shortwave_model=TwoStreamRadiation(; leaf_reflectance=0.4, leaf_transmittance=0.2),
    leaf_parameters=LeafParameters(; leaf_length=0.15u"m", leaf_width=0.07u"m", leaf_emissivity=0.97, canopy_projection_ratio=1.6),
    longwave_model=BlackBodyLongwaveExchange(),
    air_profile_model=RaupachLTheoryAirProfile(; formulation=BulkRaupachFormulation()),  # R's temp_below/relhum_below are Raupach LNF, not K-theory
    convergence_model=AndersonCanopyConvergence(; air_temperature_tolerance=0.01u"K", maxiters=200),
)
buffers5 = Microclimate.allocate_canopy(model5, heights5, boundary_layer_model5;
    ground_roughness_length=0.004u"m", vapour_pressure_equation=Microclimate.GoffGratch(), soil_hydraulic_model=nothing)

site5 = Site(; latitude=49.96807u"°", longitude=-5.215668u"°", elevation=0.0u"m", slope=0.0u"°", aspect=0.0u"°",
    horizon_angles=fill(0.0u"°", 24), sky_view_fraction=1.0)
environment_instant5 = (;
    atmospheric_pressure=uconvert(u"Pa", 101.399u"kPa"), reference_temperature=u"K"(25.684u"°C"),
    reference_wind_speed=1.431u"m/s", reference_humidity=0.5372, zenith_angle=30.0u"°",
    cloud_emissivity=1.0, cloud_cover=0.2, surface_emissivity=0.97, shade=0.0,
    longwave_radiation=414.7725u"W/m^2", ground_roughness_length=0.004u"m",
)
inputs5 = Microclimate.CanopyEnergyBalanceInputs(model5;
    environment_instant=environment_instant5, zenith_angle=30.0u"°",
    direct_horizontal_irradiance=(839.008 - 223.0) * 1.0u"W/m^2", diffuse_horizontal_irradiance=223.0u"W/m^2",
    ground=bare_ground(0.15; wetness=0.87),  # approximates R's soilrh = 87
    ground_temperature=u"K"(22.0u"°C"), canopy_source_temperature=u"K"(25.684u"°C"),
)
result5 = Microclimate.canopy_energy_balance!(buffers5, model5, boundary_layer_model5, inputs5; site=site5)
println("Julia Anderson iterations: ", result5.iterations, "  (R Aitken iterations: see run_micropoint.R output)")

# Boundary conditions feeding Raupach -- compare directly against R's own
# solve_wholecanopy output (05_wholecanopy.csv: uf, th, TL) to check whether
# the section-5 divergence is upstream of canopy_air_profile! (a different
# friction_velocity/canopy_top_air_temperature/T_L reaching Raupach) rather
# than inside it.
a1_raupach = model5.air_profile_model.canopy_top_velocity_standard_deviation_factor
z_eval5 = max(canopy_height5 - result5.displacement_height, 1.0e-3u"m")
Φ_h5 = isfinite(result5.obukhov_length) ?
    Microclimate.heat_gradient_stability_factor(boundary_layer_model5, uconvert(NoUnits, z_eval5 / result5.obukhov_length)) : 1.0
a2_5 = Φ_h5 * boundary_layer_model5.karman_constant * (1.0 - result5.displacement_height / canopy_height5) / a1_raupach^2
T_L_julia5 = a2_5 * canopy_height5 / result5.friction_velocity
println("  Boundary state (Julia vs R):")
println("    friction_velocity:  Julia=", round(ustrip(u"m/s", result5.friction_velocity); digits=4), " m/s   R uf=", can5.uf, " m/s")
println("    canopy_top_temp:    Julia=", round(ustrip(u"°C", result5.canopy_top_air_temperature); digits=3), " °C    R th=", can5.th, " °C")
println("    obukhov_length:     Julia=", result5.obukhov_length)
println("    displacement_height:Julia=", result5.displacement_height)
println("    T_L:                Julia=", round(ustrip(u"s", T_L_julia5); digits=4), " s      R TL=", can5.TL, " s")
# canopy_source_temperature that actually drove the final Picard pass's
# wind/stability solve (leaf_temperature_buffer[1], NOT canopy_top_air_temperature
# above -- two different quantities) vs the reference air temperature it's compared against.
println("    top leaf_temperature (drives stability): ", round(ustrip(u"°C", buffers5.leaf.leaf_temperature[1]); digits=3), " °C")
println("    reference_temperature:                   ", round(ustrip(u"°C", environment_instant5.reference_temperature); digits=3), " °C")
println("    ΔT (reference - top leaf):                ", round(ustrip(u"K", environment_instant5.reference_temperature - buffers5.leaf.leaf_temperature[1]); digits=3), " K")

jl_tleaf5 = reverse(ustrip.(u"°C", buffers5.leaf.leaf_temperature))
jl_tair5 = reverse(ustrip.(u"°C", buffers5.air_profile.air_temperature))
jl_rh5 = reverse(buffers5.air_profile.relative_humidity .* 100.0)

for (label, jl, r) in [("tleaf", jl_tleaf5, d5.tleaf), ("tair", jl_tair5, d5.tair), ("rh", jl_rh5, d5.rh)]
    println("  " * rpad(label, 12) * fmt(compute_stats(r, jl)))
end

fig5 = plot(layout=(1, 3), size=(1300, 500), dpi=120, left_margin=6Plots.mm, bottom_margin=6Plots.mm)
plot!(fig5[1], jl_tleaf5, d5.z; label="Julia", color=:tomato, title="Leaf temp", xlabel="°C", ylabel="Height (m)")
plot!(fig5[1], d5.tleaf, d5.z; label="R", color=:steelblue)
plot!(fig5[2], jl_tair5, d5.z; label="Julia", color=:tomato, title="Air temp", xlabel="°C")
plot!(fig5[2], d5.tair, d5.z; label="R", color=:steelblue)
plot!(fig5[3], jl_rh5, d5.z; label="Julia", color=:tomato, title="Relative humidity", xlabel="%")
plot!(fig5[3], d5.rh, d5.z; label="R", color=:steelblue)
savefig(fig5, joinpath(outdir, "05_airtemphumidity_comparison.png"))
display(fig5)