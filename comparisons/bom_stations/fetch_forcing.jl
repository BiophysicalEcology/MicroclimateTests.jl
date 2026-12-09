# Fetches and caches SILO station records and BARRA-R2 forcing
#   julia --project=c:/git/BiophysicalEcologyEnv comparisons/bom_stations/fetch_forcing.jl [station numbers...]

include("config.jl")
include("observations.jl")
include("forcing.jl")

stations = load_frost_stations()
wanted = isempty(ARGS) ? PILOT_STATIONS : parse.(Int, ARGS)
for row in eachrow(filter(r -> r.station_number in wanted, stations))
    station = station_with_elevation(row)
    println("Station $(station.station_number) $(station.station_name), elevation $(station.elevation) m")
    t = @elapsed forcing = barra_surface_forcing(station)
    println("  $(nrow(forcing)) hours in $(round(t / 60; digits = 1)) min")
end
