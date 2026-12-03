# silo.jl — SILO daily rain (DataDrill point query, needs ENV["SILO_EMAIL"]), on the tower's hours

import PointDataSources

const SILO_DIR = joinpath(OZFLUX_DATA_DIR, "silo")

# Daily rain (mm, 24 h to 9 am on the date) over `years` and the next 1 January, cached in SILO_DIR
function silo_daily_rain(site_name, latitude, longitude, years)
    path = joinpath(SILO_DIR, "$(site_name)_$(join(years, '-'))_daily_rain.csv")
    isfile(path) && return CSV.read(path, DataFrame)
    dates = (Date(minimum(years), 1, 1), Date(maximum(years) + 1, 1, 1))
    series = PointDataSources.getpoint(RasterDataSources.SILO, :daily_rain;
        lon=ustrip(u"°", longitude), lat=ustrip(u"°", latitude), date=dates)
    rain = DataFrame(date=series.times, daily_rain=series.values)
    mkpath(SILO_DIR)
    CSV.write(path, rain)
    return rain
end

# SILO's daily rain spread over the hours (local standard time) in proportion to BARRA-R2's
# in the same 9 am-9 am window, or all in the midnight hour if BARRA-R2 had none
function silo_hourly_rain(resolved, times, barra_mm)
    (; site_name, latitude, longitude, years) = resolved
    rain = silo_daily_rain(site_name, latitude, longitude, years)
    daily = Dict(zip(rain.date, rain.daily_rain))
    silo_day = Date.(times .- Hour(9)) .+ Day(1)
    barra_mm = coalesce.(barra_mm, 0.0)
    out = Vector{Union{Float64,Missing}}(missing, length(times))
    first_hour = 1
    while first_hour <= length(times)
        last_hour = first_hour
        while last_hour < length(times) && silo_day[last_hour + 1] == silo_day[first_hour]
            last_hour += 1
        end
        idx = first_hour:last_hour
        total = get(daily, silo_day[first_hour], missing)
        if !ismissing(total)
            out[idx] .= 0.0
            b = sum(barra_mm[idx])
            if total > 0 && b > 0
                out[idx] .= barra_mm[idx] .* (total / b)
            elseif total > 0
                midnight = findfirst(i -> hour(times[i]) == 0, idx)
                out[midnight === nothing ? first_hour : idx[midnight]] = total
            end
        end
        first_hour = last_hour + 1
    end
    return out
end
