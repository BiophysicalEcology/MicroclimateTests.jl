# Frost predictions from hourly model output, and scores against observations

using Statistics, Distributions

# ── Scores ──────────────────────────────────────────────────────────────────

# Pairs with a missing value are dropped
function confusion_matrix(predicted, observed)
    keep = .!ismissing.(predicted) .& .!ismissing.(observed)
    p, o = Bool.(predicted[keep]), Bool.(observed[keep])
    true_positive = count(p .& o)
    false_positive = count(p .& .!o)
    false_negative = count(.!p .& o)
    true_negative = count(.!p .& .!o)
    total = length(p)
    hit_rate = true_positive / max(true_positive + false_negative, 1)
    false_alarm_rate = false_positive / max(false_positive + true_negative, 1)
    random_hits = (true_positive + false_positive) * (true_positive + false_negative) / max(total, 1)
    (; true_positive, false_positive, false_negative, true_negative, total,
       error_rate = (false_positive + false_negative) / max(total, 1),
       hit_rate, false_alarm_rate,
       frequency_bias = (true_positive + false_positive) / max(true_positive + false_negative, 1),
       critical_success_index = true_positive / max(true_positive + false_positive + false_negative, 1),
       equitable_threat_score = (true_positive - random_hits) / max(true_positive + false_positive + false_negative - random_hits, 1e-9),
       peirce_skill_score = hit_rate - false_alarm_rate)
end

# Area under the ROC curve (Mann–Whitney); higher score = more likely frost
function area_under_curve(score, observed)
    keep = .!ismissing.(score) .& .!ismissing.(observed)
    s, o = Float64.(score[keep]), Bool.(observed[keep])
    n_positive, n_negative = count(o), count(.!o)
    (n_positive == 0 || n_negative == 0) && return missing
    ranks = tied_ranks(s)
    return (sum(ranks[o]) - n_positive * (n_positive + 1) / 2) / (n_positive * n_negative)
end

function tied_ranks(x)
    order = sortperm(x)
    ranks = similar(x, Float64)
    i = 1
    while i <= length(x)
        j = i
        while j < length(x) && x[order[j + 1]] == x[order[i]]
            j += 1
        end
        ranks[order[i:j]] .= (i + j) / 2
        i = j + 1
    end
    return ranks
end

# ROC points over thresholds; frost predicted when score ≥ threshold
function roc_curve(score, observed; thresholds = sort(unique(skipmissing(score))))
    map(thresholds) do threshold
        c = confusion_matrix([ismissing(s) ? missing : s >= threshold for s in score], observed)
        (; threshold, c.hit_rate, c.false_alarm_rate)
    end
end

# Correlation of daily minima at day lags (model shifted by lag days)
function lag_correlation(dates, model_minimum, observed_minimum; lags = -1:1)
    model = Dict(zip(dates, model_minimum))
    map(lags) do lag
        pairs = [(o, model[d + Day(lag)]) for (d, o) in zip(dates, observed_minimum)
                 if !ismissing(o) && haskey(model, d + Day(lag)) && !ismissing(model[d + Day(lag)])]
        (; lag, correlation = cor(first.(pairs), last.(pairs)), n = length(pairs))
    end
end

function minimum_temperature_errors(model_minimum, observed_minimum)
    keep = .!ismissing.(model_minimum) .& .!ismissing.(observed_minimum)
    m, o = Float64.(model_minimum[keep]), Float64.(observed_minimum[keep])
    isempty(m) && return (; bias = missing, rmse = missing, correlation = missing, n = 0)
    (; bias = mean(m .- o), rmse = sqrt(mean((m .- o) .^ 2)), correlation = cor(m, o), n = length(m))
end

# ── Annual summaries (2012 rules) ───────────────────────────────────────────

# Years with ≥ 90% of days observed; a season with one frost day has length 1
function annual_frost_summary(dates, frost_flags, minimum_temperatures)
    years = year.(dates)
    rows = map(sort(unique(years))) do y
        in_year = years .== y
        observed_days = count(in_year)
        frost_days = dates[in_year .& coalesce.(frost_flags, false)]
        frost_day_count = length(frost_days)
        first_frost = frost_day_count == 0 ? 0 : dayofyear(minimum(frost_days))
        last_frost = frost_day_count == 0 ? 0 : dayofyear(maximum(frost_days))
        season = frost_day_count == 0 ? 0 : frost_day_count == 1 ? 1 : last_frost - first_frost
        temperatures = collect(skipmissing(minimum_temperatures[in_year]))
        (; year = y, observed_days, frost_day_count, first_frost_day_of_year = first_frost,
           last_frost_day_of_year = last_frost, frost_season_length = season,
           minimum_temperature = isempty(temperatures) ? missing : minimum(temperatures))
    end
    return filter(r -> r.observed_days >= 0.9 * 365, DataFrame(rows))
end

# frost_day_count ~ year
function frost_day_trend(annual; column = :frost_day_count)
    x, y = Float64.(annual.year), Float64.(annual[!, column])
    n = length(x)
    n < 3 && return (; slope = missing, r_squared = missing, p_value = missing, n)
    slope = cov(x, y) / var(x)
    residuals = y .- (mean(y) .+ slope .* (x .- mean(x)))
    total = sum((y .- mean(y)) .^ 2)
    r_squared = total == 0 ? missing : 1 - sum(residuals .^ 2) / total
    standard_error = sqrt(sum(residuals .^ 2) / (n - 2) / sum((x .- mean(x)) .^ 2))
    p_value = standard_error == 0 ? missing : 2 * ccdf(TDist(n - 2), abs(slope / standard_error))
    (; slope, r_squared, p_value, n)
end

# ── Daily predictions from hourly model output ──────────────────────────────

# Window 18:00 (previous day) to 09:00 local clock time ending on each date; `hourly.datetime` in local solar time
function daily_frost_predictions(hourly, station; frost_column = :ground_frost, standing_frost_column = :ground_standing_frost,
                                 temperature_columns = (:surface_temperature, :local_air_temperature, :top_leaf_temperature,
                                                        :thermometer_temperature, :screen_air_temperature))
    index = Dict(t => i for (i, t) in enumerate(hourly.datetime))
    dates = unique(Date.(hourly.datetime))[2:end]
    to_hour(t) = round(t, Hour)
    rows = map(dates) do date
        window_start = to_hour(clock_to_solar(DateTime(date - Day(1)) + Hour(WINDOW_START_HOUR), station))
        observation_time = to_hour(clock_to_solar(DateTime(date) + Hour(OBSERVATION_HOUR), station))
        hours = [index[t] for t in window_start:Hour(1):observation_time if haskey(index, t)]
        frost_formed = sum(hourly[hours, frost_column])
        standing_frost = haskey(index, observation_time) ? hourly[index[observation_time], standing_frost_column] : missing
        peak_standing_frost = isempty(hours) ? missing : maximum(hourly[hours, standing_frost_column])
        minima = NamedTuple(Symbol(:minimum_, c) => minimum(hourly[hours, c]) for c in temperature_columns if c in propertynames(hourly))
        (; date, frost_formed, standing_frost_at_observation = standing_frost, peak_standing_frost,
           frost_predicted = !ismissing(peak_standing_frost) && peak_standing_frost >= VISIBLE_FROST_THRESHOLD, minima...)
    end
    return DataFrame(rows)
end
