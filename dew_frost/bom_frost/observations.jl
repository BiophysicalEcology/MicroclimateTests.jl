# BoM frost observations and 2012 NicheMapR predictions, from the cached roctest files

using CSV, DataFrames, Dates

# State from the BoM district (first digits of the station number)
function station_state(station_number)
    district = station_number ÷ 1000
    district <= 13 && return :WA
    district <= 15 && return :NT
    district <= 26 && return :SA
    district <= 45 && return :QLD
    district <= 75 && return :NSW
    district <= 90 && return :VIC
    return :TAS
end

const STANDARD_UTC_OFFSET = Dict(:WA => Minute(480), :NT => Minute(570), :SA => Minute(570),
                                 :QLD => Minute(600), :NSW => Minute(600), :VIC => Minute(600), :TAS => Minute(600))

roctest_file(station_number) = joinpath(OBSERVATION_DIRECTORY, "roctest $(station_number) .csv")

function load_frost_stations()
    sites = CSV.read(FROST_SITES_FILE, DataFrame)
    stations = DataFrame(
        station_number = parse.(Int, string.(sites.Station)),
        station_name = strip.(string.(sites.Name)),
        latitude = Float64.(sites.latitude),
        longitude = Float64.(sites.longitude),
    )
    filter!(row -> isfile(roctest_file(row.station_number)), stations)
    stations.state = station_state.(stations.station_number)
    stations.utc_offset = [STANDARD_UTC_OFFSET[s] for s in stations.state]
    return stations
end

as_float(x) = x isa Number ? Float64(x) : (x === missing || strip(string(x)) in ("", "NA") ? missing : parse(Float64, string(x)))

# One row per day with a frost observation. Dates from Year/Month/Day: the file's first column is mislabelled.
function load_station_observations(station_number)
    raw = CSV.read(roctest_file(station_number), DataFrame; missingstring = ["NA", ""])
    observations = DataFrame(
        date = Date.(raw.Year, raw.Month, raw.Day),
        frost_observed = strip.(string.(raw.Frost)) .== "Y",
        grass_minimum_temperature = as_float.(raw.Mintemp),
        screen_minimum_temperature = as_float.(raw.Tmin),
        screen_maximum_temperature = as_float.(raw.Tmax),
        rainfall = as_float.(raw.Rainfall),
        relative_humidity_0600 = as_float.(raw.Relhum06hrs),
        wind_speed_0600 = as_float.(raw.Windspeed06hrs),
        cloud_cover_0600 = as_float.(raw.Cloud06hrs),
        relative_humidity_0900 = as_float.(raw.Relhum09hrs),
        wind_speed_0900 = as_float.(raw.Windspeed09hrs),
        cloud_cover_0900 = as_float.(raw.Cloud09hrs),
        nichemapr_frost_predicted = [ismissing(x) ? missing : x == 1 for x in raw.frost_model],
        nichemapr_minimum_surface_temperature = as_float.(raw.Tsurface),
        nichemapr_minimum_air_temperature = as_float.(raw.Tair),
        awap_minimum_temperature = as_float.(raw.tmin),
    )
    sort!(observations, :date)
    unique!(observations, :date)
    observations.terrestrial_frost_observed = [ismissing(t) ? missing : t <= TERRESTRIAL_FROST_THRESHOLD
                                               for t in observations.grass_minimum_temperature]
    observations.reporting_valid = reporting_valid_days(observations)
    return observations
end

# Excludes years with only frost rows (N days not stored) and years with no frost reports despite cold nights
function reporting_valid_days(observations)
    years = year.(observations.date)
    valid_year = Dict{Int,Bool}()
    for y in unique(years)
        rows = years .== y
        frost_reports = count(observations.frost_observed[rows])
        only_frost_rows = frost_reports == count(rows)
        cold_nights = count(i -> rows[i] && is_cold_night(observations, i), eachindex(rows))
        valid_year[y] = !only_frost_rows && !(frost_reports == 0 && cold_nights >= MINIMUM_COLD_NIGHTS_FOR_REPORTING)
    end
    return [valid_year[y] for y in years]
end

function is_cold_night(observations, i)
    grass = observations.grass_minimum_temperature[i]
    screen = observations.screen_minimum_temperature[i]
    (!ismissing(grass) && grass <= TERRESTRIAL_FROST_THRESHOLD) || (!ismissing(screen) && screen <= 0.0)
end

# Approximate daylight saving rules, 1990–2009
first_sunday(y, m) = tofirst(Date(y, m, 1), Sunday)
last_sunday(y, m) = tolast(Date(y, m, 1), Sunday)
function daylight_saving_period(state, season_start_year)
    y = season_start_year
    if state == :WA  # 2006–09 trial
        y == 2006 && return Date(2006, 12, 3):Day(1):last_sunday(2007, 3) - Day(1)
        y in (2007, 2008) && return last_sunday(y, 10):Day(1):last_sunday(y + 1, 3) - Day(1)
        return nothing
    end
    state in (:NSW, :VIC, :SA, :TAS) || return nothing
    start = y >= 2008 || state == :TAS ? first_sunday(y, 10) : y == 2000 ? Date(2000, 8, 27) : last_sunday(y, 10)
    finish = y >= 2007 ? first_sunday(y + 1, 4) : last_sunday(y + 1, 3)
    return start:Day(1):finish - Day(1)
end
function is_daylight_saving(state, date)
    for season_start in (year(date) - 1, year(date))
        period = daylight_saving_period(state, season_start)
        period !== nothing && date in period && return true
    end
    return false
end

# Station row with elevation (from SILO) for the forcing
function station_with_elevation(station)
    silo = silo_station_data(station.station_number)
    return merge(NamedTuple(station), (; elevation = first(silo.elevation)))
end
