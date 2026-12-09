# BoM station records from the BOM MySQL database (cached by fetch_bom_database.R)

const BOM_DATABASE_DIRECTORY = joinpath(DATA_DIRECTORY, "bom_database")
const SYNOPTIC_HOURS = (0, 3, 6, 9, 12, 15, 18, 21)  # local standard time

synoptic_column(name, hour) = Symbol(name, lpad(hour, 2, '0'), "hrs")
oktas(x) = ismissing(x) || x > 8 ? missing : x  # 9: sky obscured

# Saturation over water, hPa, from dew point in °C (Magnus)
vapour_pressure_from_dew_point(dew_point_C) = ismissing(dew_point_C) ? missing : 6.1094 * exp(17.625 * dew_point_C / (dew_point_C + 243.04))

function load_bom_three_hourly()
    table = CSV.read(joinpath(BOM_DATABASE_DIRECTORY, "bom_three_hourly.csv"), DataFrame; missingstring = "NA")
    rename!(table, :Station => :station_number, :Tmin => :minimum_temperature, :Tmax => :maximum_temperature)
    table.date = Date.(table.Year, table.Month, table.Day)
    table.vapour_pressure_0900 = vapour_pressure_from_dew_point.(table.Dewpoint09hrs)
    return table
end

# One station's observations at one synoptic hour, with their local standard times
function synoptic_observations(observed, hour)
    return DataFrame(time = DateTime.(observed.date) .+ Hour(hour),
        air_temperature = observed[!, synoptic_column("Tair", hour)],
        dew_point = observed[!, synoptic_column("Dewpoint", hour)],
        wind_speed = observed[!, synoptic_column("Windspeed", hour)],
        cloud_oktas = oktas.(observed[!, synoptic_column("Cloud", hour)]))
end
