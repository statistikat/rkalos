#include "kalos/x13_estimated_calendar.hpp"
#include "kalos/detail/calendar_airline_likelihood.hpp"
#include "kalos/detail/fdlibm.hpp"
#include "kalos/transformation_decision.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace kalos {
namespace {
constexpr std::array<int, 4> durations{0, 1, 8, 15};

struct Input {
    std::vector<double> series;
    double adjustment = 0;
};

Input transform(const std::vector<double>& observations, const calendar_domain& domain,
                bool log, bool leap_adjustment) {
    Input input{observations};
    if (!log) return input;
    const int difference_degree = domain.frequency + 1;
    if (leap_adjustment) {
        const auto factors = x13_rsa2c_leap_factors(domain, false);
        for (std::size_t i = 0; i < factors.size(); ++i) {
            const double factor = factors[i];
            if (factor == 1.0) continue;
            input.series[i] *= factor;
            if (i >= difference_degree) input.adjustment += detail::fdlibm_log(factor);
        }
    }
    double sum = 0;
    for (std::size_t i = 0; i < input.series.size(); ++i) {
        input.series[i] = detail::fdlibm_log(input.series[i]);
        if (i >= difference_degree) sum += input.series[i];
    }
    input.adjustment -= sum;
    return input;
}

X13Rsa2cCalendarCandidate fit_candidate(const Input& input, const X13Rsa2cCalendar& calendar,
                                        bool log, const calendar_domain& domain,
                                        detail::CalendarAirlineProcessor processor = detail::CalendarAirlineProcessor::gls) {
    const auto columns = x13_rsa2c_calendar_columns(calendar, log, domain);
    const auto fit = detail::fit_calendar_airline(input.series, columns, processor == detail::CalendarAirlineProcessor::gls ? 1e-5 : 1e-7, processor, false, true, domain.frequency);
    const int n = domain.length - domain.frequency - 1;
    const int k = 3 + static_cast<int>(columns.size()); // two moving averages and the variance
    const double aicc = -2 * (fit.log_likelihood + input.adjustment -
                             static_cast<double>(n) * k / (n - k - 1));
    return {n, k, input.adjustment, fit.log_likelihood, fit.ssq, aicc, {fit.ma[0], fit.ma[1]}};
}
calendar_domain calendar_input(const std::vector<double>& observations,
                               int start_year, int start_month, int frequency, bool log) {
    if ((frequency != 12 && frequency != 4) || start_month < 1 || start_month > 12 ||
        start_year < 1 || start_year > 9999 || (start_month - 1) % (12 / frequency) != 0 ||
        observations.size() <= static_cast<std::size_t>(frequency + 8) || observations.size() > std::numeric_limits<int>::max() ||
        std::any_of(observations.begin(), observations.end(), [log](double v) {
            return !std::isfinite(v) || (log && v <= 0);
        })) throw std::invalid_argument("RSA2c requires a complete monthly or quarterly series on its selected scale");
    return {start_year, start_month, frequency, static_cast<int>(observations.size())};
}

} // namespace

std::vector<double> x13_rsa2c_leap_factors(const calendar_domain& domain, bool reverse) {
    if (domain.frequency != 12 && domain.frequency != 4)
        throw std::invalid_argument("RSA2c requires monthly or quarterly leap-year factors");
    const double average = domain.frequency == 12 ? 28.25 : 90.25;
    auto days = length_of_period_column(calendar_lop::leap_year, domain);
    for (double& d : days) {
        const double actual = average + d;
        d = reverse ? actual / average : average / actual;
    }
    return days;
}

std::vector<std::vector<double>> x13_rsa2c_calendar_columns(const X13Rsa2cCalendar& calendar,
        bool log, const calendar_domain& domain) {
    if ((domain.frequency != 12 && domain.frequency != 4) || std::find(durations.begin(), durations.end(), calendar.easter_duration) == durations.end())
        throw std::invalid_argument("RSA2c requires monthly or quarterly dates and a stock Easter duration");
    std::vector<std::vector<double>> columns;
    if (calendar.working_days) {
        columns = trading_days_contrast(day_clustering::td2, domain);
        if (!log) columns.push_back(length_of_period_column(calendar_lop::leap_year, domain));
    }
    if (calendar.easter_duration) {
        columns.push_back(easter_column(calendar.easter_duration, easter_correction::pre_computed, -1, domain));
    }
    return columns;
}

X13Rsa2cScale x13_rsa2c_scale(const std::vector<double>& observations, int start_year, int start_month, int frequency) {
    const auto domain = calendar_input(observations, start_year, start_month, frequency, false);
    X13Rsa2cScale result;
    if (std::any_of(observations.begin(), observations.end(), [](double y) { return y <= 0; })) return result;
    constexpr auto processor = detail::CalendarAirlineProcessor::reg_sarima;
    result.level = fit_candidate({observations}, {true, 0}, false, domain, processor);
    result.logarithm = fit_candidate(transform(observations, domain, true, true), {true, 0}, true, domain, processor);
    result.compared = true;
    result.log = log_level_choose_log(result.level.aicc, result.logarithm.aicc, -2.0);
    return result;
}

X13Rsa2cCalendarTest x13_rsa2c_calendar_test(const std::vector<double>& observations,
        int start_year, int start_month, bool log, int frequency) {
    const auto domain = calendar_input(observations, start_year, start_month, frequency, log);
    const auto unadjusted = transform(observations, domain, log, false);
    const auto adjusted = transform(observations, domain, log, true);
    X13Rsa2cCalendarTest result;
    result.trading_days[0] = fit_candidate(unadjusted, {}, log, domain);
    result.trading_days[1] = fit_candidate(adjusted, {true, 0}, log, domain);
    result.selected.working_days = result.trading_days[1].aicc < result.trading_days[0].aicc;
    result.easter[0] = result.trading_days[result.selected.working_days];
    const auto& chosen = result.selected.working_days ? adjusted : unadjusted;
    std::size_t best = 0;
    for (std::size_t i = 1; i < durations.size(); ++i) {
        result.easter[i] = fit_candidate(chosen, {result.selected.working_days, durations[i]}, log, domain);
        if (result.easter[i].aicc < result.easter[best].aicc) best = i;
    }
    result.transformed = chosen.series;
    result.selected.easter_duration = durations[best];
    return result;
}

} // namespace kalos
