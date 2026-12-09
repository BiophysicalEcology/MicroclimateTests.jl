# Hourly BARRA-R2 surface forcing at a station, SILO station records, and BARRA calibrated to them

using Downloads, CSV, DataFrames, Dates, Statistics, Unitful, FluidProperties
using Microclimate: atmospheric_pressure

const OZFLUX_DIRECTORY = joinpath(@__DIR__, "..", "ozflux")
const BARRA_DIR = BARRA_CACHE_DIRECTORY
include(joinpath(OZFLUX_DIRECTORY, "barra.jl"))  # _barra_point: NCSS point requests

# 2 m and surface fields: instants on the hour (states) or hour means at the half hour (fluxes), UTC
# Pressure from station elevation; BARRA rain only to spread SILO's daily totals
const BARRA_SURFACE_VARIABLES = ("tas", "huss", "sfcWind", "rsds", "rlds", "pr")
const BARRA_WIND_HEIGHT = 10.0  # m, sfcWind

# ── Time ────────────────────────────────────────────────────────────────────

# Microclimate.jl takes hours as local solar time
solar_offset(longitude) = Millisecond(round(Int, longitude / 15 * 3_600_000))
solar_to_utc(t, longitude) = t - solar_offset(longitude)
# Local clock time (standard + daylight saving) to solar time
function clock_to_solar(t, station)
    standard = t - (is_daylight_saving(station.state, Date(t)) ? Hour(1) : Hour(0))
    return standard - station.utc_offset + solar_offset(station.longitude)
end

# Linear interpolation of a sorted (time, value) series at time τ; ends held
function interpolate_series(times, values, τ)
    i = searchsortedlast(times, τ)
    i == 0 && return values[1]
    i == length(times) && return values[end]
    f = (τ - times[i]) / (times[i + 1] - times[i])
    return values[i] + f * (values[i + 1] - values[i])
end

# ── BARRA-R2 ────────────────────────────────────────────────────────────────

barra_cache_file(station) = joinpath(BARRA_CACHE_DIRECTORY,
    "barra_r2_surface_$(station.station_number)_$(first(SIMULATION_YEARS))-$(last(SIMULATION_YEARS)).csv")

# Hourly forcing on local solar hours, lapse-corrected to the station elevation; cached
function barra_surface_forcing(station; years = SIMULATION_YEARS)
    path = barra_cache_file(station)
    if isfile(path)
        cached = CSV.read(path, DataFrame)
        any(c -> any(x -> x isa AbstractFloat && isnan(x), c), eachcol(cached)) || return cached  # NaN: rebuilt
    end
    mkpath(BARRA_CACHE_DIRECTORY)
    latitude, longitude = station.latitude * u"°", station.longitude * u"°"
    solar_hours = DateTime(first(years), 1, 1):Hour(1):DateTime(last(years), 12, 31, 23)
    first_utc, last_utc = solar_to_utc(first(solar_hours), station.longitude) - Hour(2), solar_to_utc(last(solar_hours), station.longitude) + Hour(2)
    months = Date(year(first_utc), month(first_utc)):Month(1):Date(year(last_utc), month(last_utc))
    requests = [(variable, month) for variable in BARRA_SURFACE_VARIABLES for month in months]
    println("  BARRA-R2: $(length(requests)) requests for station $(station.station_number)")
    piece_directory = joinpath(BARRA_CACHE_DIRECTORY, "pieces_$(station.station_number)")
    fetched = asyncmap(((variable, month),) -> cached_barra_piece(piece_directory, variable, latitude, longitude, month),
                       requests; ntasks = BARRA_PARALLEL_REQUESTS)
    series = Dict(variable => Tuple{DateTime,Float64}[] for variable in BARRA_SURFACE_VARIABLES)
    for ((variable, _), points) in zip(requests, fetched)
        append!(series[variable], [(p.time, p.value) for p in points if !isnan(p.value)])  # gaps interpolated
    end
    sorted = Dict(v => (sort!(unique!(s)); (first.(s), last.(s))) for (v, s) in series)
    at(variable, τ) = interpolate_series(sorted[variable]..., τ)

    grid_height = only(_barra_point("orog", latitude, longitude)).value
    height_difference = station.elevation - grid_height
    station_pressure = ustrip(u"Pa", atmospheric_pressure(station.elevation * u"m"))
    rows = map(solar_hours) do t
        τ = solar_to_utc(t, station.longitude)
        grid_temperature = at("tas", τ)
        air_temperature = grid_temperature - STANDARD_LAPSE_RATE * height_difference
        pressure = station_pressure
        specific_humidity = at("huss", τ)
        (datetime = t, air_temperature = air_temperature - 273.15,
         relative_humidity = relative_humidity_from_specific(specific_humidity, air_temperature, pressure),
         wind_speed = max(at("sfcWind", τ), 0.0), pressure,
         downwelling_shortwave = max(at("rsds", τ), 0.0), downwelling_longwave = at("rlds", τ),
         barra_rainfall = max(at("pr", τ), 0.0) * 3600)
    end
    forcing = DataFrame(rows)
    forcing.grid_height .= grid_height
    CSV.write(path, forcing)
    return forcing
end

const BARRA_PARALLEL_REQUESTS = 10  # NCI resets connections under heavier load

# One variable-month, cached so an interrupted fetch resumes
function cached_barra_piece(piece_directory, variable, latitude, longitude, month)
    path = joinpath(piece_directory, "$(variable)_$(Dates.format(month, "yyyymm")).csv")
    has_nan(points) = any(p -> isnan(p.value), points)
    if isfile(path)
        points = [(time = r.time, value = r.value) for r in eachrow(CSV.read(path, DataFrame))]
        has_nan(points) || return points
    end
    fetch_piece() = retry(() -> _barra_point(variable, latitude, longitude; month);
                          delays = ExponentialBackOff(n = 8, first_delay = 30.0, max_delay = 600.0))()
    points = fetch_piece()
    for _ in 1:3  # partial responses under load come back with NaN
        has_nan(points) || break
        sleep(30)
        points = fetch_piece()
    end
    mkpath(piece_directory)
    CSV.write(path * ".partial", DataFrame(points))
    mv(path * ".partial", path; force = true)
    return points
end

# Fraction (0–1), capped at saturation
function relative_humidity_from_specific(specific_humidity, temperature_K, pressure_Pa)
    vapour_pressure = specific_humidity * pressure_Pa / (0.622 + 0.378 * specific_humidity)
    saturation = ustrip(u"Pa", FluidProperties.vapour_pressure(GoffGratch(), temperature_K * u"K"))
    return clamp(vapour_pressure / saturation, 0.0, 1.0)
end

saturation_vapour_pressure(temperature_C) = ustrip(u"Pa", FluidProperties.vapour_pressure(GoffGratch(), u"K"(temperature_C * u"°C")))
vapour_pressure(relative_humidity, temperature_C) = relative_humidity * saturation_vapour_pressure(temperature_C)
relative_humidity_at(vapour_pressure, temperature_C) = clamp(vapour_pressure / saturation_vapour_pressure(temperature_C), 0.0, 1.0)

const CALIBRATION_TAG = "vapour_kept"  # in calibrated chunk file names; change with the calibration

# ── SILO station records ────────────────────────────────────────────────────

const SILO_URL = "https://www.longpaddock.qld.gov.au/cgi-bin/silo/PatchedPointDataset.php"

silo_get(query) = String(take!(Downloads.download("$SILO_URL?$query", IOBuffer())))

# Daily rain, Tmax, Tmin, vapour pressure, radiation and source codes (0 = station observation); cached
function silo_station_data(station_number; years = SIMULATION_YEARS)
    path = joinpath(SILO_CACHE_DIRECTORY, "silo_station_$(station_number).csv")
    isfile(path) && return CSV.read(path, DataFrame)
    haskey(ENV, "SILO_EMAIL") || error("Set SILO_EMAIL (SILO requires an email)")
    mkpath(SILO_CACHE_DIRECTORY)
    query = join(["station=$station_number", "start=$(first(years) - 1)1201", "finish=$(last(years) + 1)0131",
                  "format=csv", "comment=RXNVJ", "username=$(ENV["SILO_EMAIL"])"], "&")
    text = retry(() -> silo_get(query); delays = ExponentialBackOff(n = 3, first_delay = 5.0))()
    startswith(lowercase(strip(text)), "station") || error("SILO returned for $station_number:\n", first(text, 300))
    table = CSV.read(IOBuffer(text), DataFrame)
    filter!(row -> !ismissing(row."YYYY-MM-DD"), table)
    rename!(table, "YYYY-MM-DD" => "date")
    elevation = parse(Float64, match(r"elevation=\s*([-\d\.]+)", text)[1])
    select!(table, :date, :daily_rain, :daily_rain_source, :max_temp, :max_temp_source,
            :min_temp, :min_temp_source, :vp, :vp_source, :radiation, :radiation_source)
    table.elevation .= elevation
    CSV.write(path, table)
    return table
end

# SILO daily rain (24 h to 09:00 clock time) spread over that window's hours as BARRA's rain; all in the first hour if BARRA has none, mm
function silo_hourly_rain(silo, forcing, station)
    rain = zeros(nrow(forcing))
    index = Dict(t => i for (i, t) in enumerate(forcing.datetime))
    nine(d) = round(clock_to_solar(DateTime(d) + Hour(OBSERVATION_HOUR), station), Hour)
    for (date, amount) in zip(silo.date, silo.daily_rain)
        (ismissing(amount) || amount <= 0) && continue
        hours = [index[t] for t in nine(date - Day(1)):Hour(1):nine(date) - Hour(1) if haskey(index, t)]
        isempty(hours) && continue
        barra_total = sum(forcing.barra_rainfall[hours])
        if barra_total > 0
            rain[hours] .+= amount .* forcing.barra_rainfall[hours] ./ barra_total
        else
            rain[first(hours)] += amount
        end
    end
    return rain
end

# Station minimum/maximum observed (source 0), else missing
observed_minimum(silo) = [s == 0 ? t : missing for (t, s) in zip(silo.min_temp, silo.min_temp_source)]
observed_maximum(silo) = [s == 0 ? t : missing for (t, s) in zip(silo.max_temp, silo.max_temp_source)]

# ── BARRA calibrated to the station ─────────────────────────────────────────

# BoM day d: Tmin over 09:00 (d−1) to 09:00 d, Tmax over 09:00 d to 09:00 (d+1), local clock time
function observation_windows(station, dates)
    nine(d) = clock_to_solar(DateTime(d) + Hour(OBSERVATION_HOUR), station)
    minimum_windows = Dict(d => (nine(d - Day(1)), nine(d)) for d in dates)
    maximum_windows = Dict(d => (nine(d), nine(d + Day(1))) for d in dates)
    return minimum_windows, maximum_windows
end

# Hour index and value of the window's extreme
function window_extreme(times, values, window, extreme)
    rows = findall(t -> window[1] < t <= window[2], times)
    isempty(rows) && return nothing
    k = extreme === minimum ? argmin(values[rows]) : argmax(values[rows])
    return (index = rows[k], value = values[rows[k]])
end

# Corrections at each window extreme, interpolated between them in time
function anchored_temperature(times, temperature, anchors)
    sort!(anchors; by = first)
    isempty(anchors) && return copy(temperature)
    anchor_index, anchor_correction = first.(anchors), last.(anchors)
    correction = [interpolate_series(anchor_index, anchor_correction, i) for i in eachindex(times)]
    return temperature .+ correction
end

# :daily_anchored (each day to the station's observed Tmin/Tmax) or :monthly_quantile_mapped
# (BARRA daily extremes mapped to the station's distribution per month, trained on even years)
function calibrate_barra_temperature(barra, silo, station; method = :daily_anchored)
    times, temperature = barra.datetime, barra.air_temperature
    dates = filter(d -> first(times) + Day(1) <= DateTime(d) <= last(times) - Day(1), silo.date)
    minimum_windows, maximum_windows = observation_windows(station, dates)
    station_minimum = Dict(zip(silo.date, observed_minimum(silo)))
    station_maximum = Dict(zip(silo.date, observed_maximum(silo)))
    barra_minima = Dict(d => window_extreme(times, temperature, minimum_windows[d], minimum) for d in dates)
    barra_maxima = Dict(d => window_extreme(times, temperature, maximum_windows[d], maximum) for d in dates)

    target_minimum, target_maximum = if method === :daily_anchored
        station_minimum, station_maximum
    elseif method === :monthly_quantile_mapped
        quantile_mapped_targets(dates, barra_minima, station_minimum), quantile_mapped_targets(dates, barra_maxima, station_maximum)
    else
        error("unknown calibration method $method")
    end
    anchors = Tuple{Int,Float64}[]
    for d in dates, (extremes, targets) in ((barra_minima, target_minimum), (barra_maxima, target_maximum))
        e = extremes[d]
        (e === nothing || ismissing(get(targets, d, missing))) && continue
        push!(anchors, (e.index, targets[d] - e.value))
    end
    calibrated = copy(barra)
    calibrated.air_temperature = anchored_temperature(times, temperature, anchors)
    calibrated.relative_humidity = relative_humidity_at.(vapour_pressure.(barra.relative_humidity, temperature), calibrated.air_temperature)  # BARRA's vapour pressure kept
    return calibrated
end

# Station values for every day from BARRA's, by per-month empirical quantile mapping fitted on even years
function quantile_mapped_targets(dates, barra_extremes, station_values; probabilities = 0.02:0.04:0.98)
    targets = Dict{Date,Union{Missing,Float64}}()
    for m in 1:12
        in_month = filter(d -> month(d) == m, dates)
        training = filter(d -> iseven(year(d)) && barra_extremes[d] !== nothing && !ismissing(get(station_values, d, missing)), in_month)
        length(training) < 30 && continue
        barra_quantiles = quantile([barra_extremes[d].value for d in training], probabilities)
        station_quantiles = quantile([station_values[d] for d in training], probabilities)
        for d in in_month
            e = barra_extremes[d]
            e === nothing && continue
            x = e.value
            k = clamp(searchsortedlast(barra_quantiles, x), 1, length(probabilities) - 1)
            span = barra_quantiles[k + 1] - barra_quantiles[k]
            f = span == 0 ? 0.0 : (x - barra_quantiles[k]) / span
            targets[d] = station_quantiles[k] + f * (station_quantiles[k + 1] - station_quantiles[k])  # linear, extrapolated at the ends
        end
    end
    return targets
end

# Daily BARRA extremes over the BoM windows, for checks against the station
function barra_daily_extremes(barra, station, dates)
    minimum_windows, maximum_windows = observation_windows(station, dates)
    DataFrame(date = dates,
        barra_minimum_temperature = [something(window_extreme(barra.datetime, barra.air_temperature, minimum_windows[d], minimum), (; value = missing)).value for d in dates],
        barra_maximum_temperature = [something(window_extreme(barra.datetime, barra.air_temperature, maximum_windows[d], maximum), (; value = missing)).value for d in dates])
end

# Deep-soil boundary: centred 365-day running mean of daily mean air temperature, °C per day
function deep_soil_temperature_series(forcing)
    daily = combine(groupby(DataFrame(date = Date.(forcing.datetime), t = forcing.air_temperature), :date), :t => mean => :temperature)
    n = nrow(daily)
    running = map(1:n) do i
        first_day = clamp(i - 182, 1, max(1, n - 364))
        mean(daily.temperature[first_day:min(n, first_day + 364)])
    end
    return DataFrame(date = daily.date, deep_soil_temperature = running)
end

# ── BARRA wind mapped to the station's ─────────────────────────────────────

# Paired BARRA and station quantiles at one synoptic hour, or nothing if too few pairs
function wind_quantile_map(barra_times, barra_wind, observation_times, observed_wind; probabilities = 0.01:0.02:0.99)
    pairs = [(interpolate_series(barra_times, barra_wind, τ), w) for (τ, w) in zip(observation_times, observed_wind) if !ismissing(w)]
    length(pairs) < MINIMUM_WIND_PAIRS && return nothing
    return (barra = quantile(first.(pairs), probabilities), station = quantile(last.(pairs), probabilities))
end

# Piecewise linear through the quantiles; above the top, scaled by the top quantiles' ratio
function map_wind(q, x)
    x >= q.barra[end] && return q.barra[end] > 0 ? x * q.station[end] / q.barra[end] : q.station[end]
    x <= q.barra[1] && return q.barra[1] > 0 ? x * q.station[1] / q.barra[1] : q.station[1]
    k = searchsortedlast(q.barra, x)
    span = q.barra[k + 1] - q.barra[k]
    f = span == 0 ? 0.0 : (x - q.barra[k]) / span
    return q.station[k] + f * (q.station[k + 1] - q.station[k])
end

# BARRA wind quantile-mapped to the station's at each synoptic hour, blended in time between
# hours; mapped winds are put back to BARRA's 10 m height
function station_mapped_wind(barra, observed, station)
    to_solar(t) = t - station.utc_offset + solar_offset(station.longitude)
    maps = Tuple{Int,Any}[]
    for hour in SYNOPTIC_HOURS
        o = synoptic_observations(observed, hour)
        q = wind_quantile_map(barra.datetime, barra.wind_speed, to_solar.(o.time), o.wind_speed)
        q === nothing || push!(maps, (hour, q))
    end
    isempty(maps) && return nothing
    height_ratio = (BARRA_WIND_HEIGHT / BOM_WIND_HEIGHT)^0.15
    solar_minus_standard = solar_offset(station.longitude) - station.utc_offset
    return map(zip(barra.datetime, barra.wind_speed)) do (t, x)
        standard_hour = Dates.value(Millisecond(t - solar_minus_standard - floor(t - solar_minus_standard, Day))) / 3_600_000
        before = findlast(m -> m[1] <= standard_hour, maps)
        before === nothing && (before = length(maps))
        after = before == length(maps) ? 1 : before + 1
        h0, h1 = maps[before][1], maps[after][1]
        gap = mod(h1 - h0, 24); gap == 0 && (gap = 24)
        f = mod(standard_hour - h0, 24) / gap
        mapped = (1 - f) * map_wind(maps[before][2], x) + f * map_wind(maps[after][2], x)
        max(mapped, 0.0) * height_ratio
    end
end

# Model forcing: BARRA (raw or calibrated to the station) plus SILO station rain;
# `observed` (BoM 3-hourly records) maps the wind to the station's
function station_forcing(station, barra, silo; calibration = :none, observed = nothing)
    forcing = calibration === :none ? copy(barra) : calibrate_barra_temperature(barra, silo, station; method = calibration)
    if observed !== nothing
        mapped = station_mapped_wind(barra, observed, station)
        mapped === nothing && return nothing  # too few wind observations
        forcing.wind_speed = mapped
    end
    forcing.rainfall = silo_hourly_rain(silo, forcing, station)
    return forcing
end
