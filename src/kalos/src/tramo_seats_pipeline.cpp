#include "kalos/tramo_seats_pipeline.hpp"

#include "kalos/detail/fdlibm.hpp"
#include "kalos/outlier_scoring.hpp"
#include "kalos/calendar_generation.hpp"
#include "kalos/tramo_seats_bridge.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace kalos {
namespace {

using Row = seats_component_series;
using Component = seats_component;
using Info = seats_information;
constexpr std::array<Info, 3> kinds{Info::value, Info::forecast, Info::backcast};
constexpr std::array<Component, 5> components{Component::series, Component::trend,
    Component::seasonal, Component::seasonally_adjusted, Component::irregular};
using Grid = std::array<std::array<const Row*, 3>, 5>;

void require(bool ok, const char* reason) {
    if (!ok) throw std::invalid_argument(std::string("merge_tramo_seats_components: ") + reason);
}

Grid component_grid(const std::vector<Row>& wk) {
    Grid rows{};
    for (const auto& row : wk) {
        if (row.information == Info::stdev || row.information == Info::stdev_forecast ||
            row.information == Info::stdev_backcast) continue;
        const auto t = static_cast<std::size_t>(row.component);
        require(t < components.size(), "unsupported WK component");
        const auto span = std::find(kinds.begin(), kinds.end(), row.information);
        require(span != kinds.end(), "unsupported WK information");
        auto& slot = rows[t][static_cast<std::size_t>(span - kinds.begin())];
        require(!slot, "duplicate WK component");
        slot = &row;
    }
    return rows;
}

std::vector<Row> merge(const std::vector<double>& original, const std::vector<TramoFitVariable>& variables,
                       const TramoFittedCalendar& calendar, const tramo_seats_model_request& model,
                       const std::vector<Row>& wk) {
    const auto rows = component_grid(wk);
    const auto& series = rows.front();
    require(series[0] && series[0]->values == model.series,
            "observed WK series disagrees with the fitted bridge input");
    const std::size_t n = model.series.size();
    const std::size_t nf = series[1] ? series[1]->values.size() : 0;
    const std::size_t nb = series[2] ? series[2]->values.size() : 0;
    const std::size_t limit = std::numeric_limits<int>::max();
    require(n <= limit && nf <= limit - n && nb <= limit - n - nf, "extended domain exceeds index range");
    const int period = model.frequency, width = 12 / period;
    const auto first = static_cast<std::int64_t>(model.start_year) * period + (model.start_month - 1) / width;
    const std::array<std::int64_t, 3> starts{first, first + static_cast<std::int64_t>(n),
                                           first - static_cast<std::int64_t>(nb)};
    const std::array<std::size_t, 3> lengths{n, nf, nb};
    const std::array<std::size_t, 3> offsets{nb, nb + n, 0};
    const auto first_ext = first - static_cast<std::int64_t>(nb);
    const int first_month = static_cast<int>((first_ext % period + period) % period) + 1;
    const calendar_domain extended{static_cast<int>((first_ext - (first_month - 1)) / period), (first_month - 1) * width + 1,
                                   period, static_cast<int>(n + nf + nb)};
    auto seasonal = tramo_stock_calendar_effect(calendar, extended);
    std::vector<double> trend(n + nf + nb), irregular(trend.size());
    for (const auto& var : variables) {
        auto& target = var.type == TramoOutlierKind::So ? seasonal :
            var.type == TramoOutlierKind::Ls ? trend : irregular;
        std::vector<double> column(target.size());
        fill_outlier_column(static_cast<OutlierType>(var.type),
                            nb + static_cast<std::size_t>(var.position), period, var.tc_rate, column);
        for (std::size_t i = 0; i < column.size(); ++i) target[i] += column[i] * var.coefficient;
    }
    if (model.log) {
        for (double& x : seasonal) x = detail::fdlibm_exp(x);
        const auto factors = tramo_period_factors(calendar.selection.preadjustment, extended);
        for (std::size_t i = 0; i < factors.size(); ++i) seasonal[i] /= factors[i];
        for (double& x : trend) x = detail::fdlibm_exp(x);
        for (double& x : irregular) x = detail::fdlibm_exp(x);
    }
    auto combine = [log = model.log](double a, double b) { return log ? a * b : a + b; };
    std::vector<Row> output;
    for (std::size_t t = 0; t < components.size(); ++t) {
        for (std::size_t s = 0; s < kinds.size(); ++s) {
            const Row* row = rows[t][s];
            if (!lengths[s]) {
                require(!row || row->values.empty(), "nonempty WK component outside its series domain");
                continue;
            }
            const int month = static_cast<int>((starts[s] % period + period) % period) + 1;
            const auto year = (starts[s] - (month - 1)) / period;
            if (row) {
                require(row->values.size() == lengths[s], "incomplete WK domain");
                require(row->start_month == (month - 1) * width + 1 && row->start_year == year, "misaligned WK component");
                output.push_back(*row);
            } else {
                // TwoStepsDecomposition combines the deterministic seasonal effect
                // with an absent stochastic component using the operation's identity.
                require(components[t] == Component::seasonal && !rows[t][0] && !rows[t][1] && !rows[t][2],
                        "incomplete WK domain");
                output.push_back({components[t], kinds[s], year, (month - 1) * width + 1,
                                  std::vector<double>(lengths[s], model.log ? 1.0 : 0.0)});
            }
            auto& values = output.back().values;
            if (components[t] == Component::series && kinds[s] == Info::value) {
                values = original;
                if (calendar.selection.regressors) {
                    const auto effect = tramo_user_effect(calendar,
                        {model.start_year, model.start_month, period, static_cast<int>(n)});
                    for (std::size_t i = 0; i < values.size(); ++i)
                        values[i] = model.log ? values[i] / detail::fdlibm_exp(effect[i]) : values[i] - effect[i];
                }
                continue;
            }
            for (std::size_t j = 0; j < values.size(); ++j) {
                const std::size_t i = offsets[s] + j;
                switch (components[t]) {
                case Component::trend: values[j] = combine(trend[i], values[j]); break;
                case Component::irregular: values[j] = combine(irregular[i], values[j]); break;
                case Component::seasonal: values[j] = combine(seasonal[i], values[j]); break;
                case Component::series:
                    values[j] = combine(combine(combine(trend[i], seasonal[i]), irregular[i]), values[j]); break;
                case Component::seasonally_adjusted:
                    values[j] = combine(combine(trend[i], irregular[i]), values[j]); break;
                default: break;
                }
            }
        }
    }
    return output;
}

tramo_seats_pipeline_result extract_and_merge(const std::vector<double>& original,
        const std::vector<TramoFitVariable>& variables, const TramoFittedCalendar& calendar,
        const tramo_seats_model_request& model) {
    tramo_seats_pipeline_result result;
    result.extraction = seats_extract_wk(model);
    result.effective_backcast = result.extraction.effective_backcast;
    result.effective_forecast = result.extraction.effective_forecast;
    if (result.extraction.fact("status") == "ok")
        result.finals = merge(original, variables, calendar, model, result.extraction.final_components());
    return result;
}

}  // namespace

std::vector<seats_component_series> merge_tramo_seats_components(
        const TramoFitResult& fit, const std::vector<seats_component_series>& wk_final) {
    return merge(fit.builder.interpolated, fit.variables, fit.calendar, make_tramo_seats_model(fit), wk_final);
}

tramo_seats_pipeline_result run_tramo_seats_pipeline(const TramoFitResult& fit,
        int backcast_count, int forecast_count) {
    return run_tramo_seats_pipeline(fit, backcast_count, forecast_count, {});
}

tramo_seats_pipeline_result run_tramo_seats_pipeline(const TramoFitResult& fit,
        int backcast_count, int forecast_count, const TramoSeatsControl& control) {
    auto model = make_tramo_seats_model(fit, control.original_series, control.allocated_effect);
    if (control.fixed_drift) model.mean_correction = true;
    model.backcast_count = backcast_count;
    model.forecast_count = forecast_count;
    model.xl = control.xl;
    model.epsphi = control.epsphi;
    model.rmod = control.rmod;
    model.smod = control.smod;
    model.smod_pi = control.smod_pi;
    model.mode = control.mode;
    model.bias = control.bias;
    model.components_method = control.method;
    return extract_and_merge(fit.builder.interpolated, fit.variables, fit.calendar, model);
}

tramo_seats_rsa0_result run_tramo_seats_rsa0(const std::vector<double>& series, int start_year,
        int start_month, int backcast_count, int forecast_count) {
    return run_tramo_seats_rsa0_at_frequency(series, start_year, start_month, backcast_count, forecast_count, 12);
}

tramo_seats_rsa0_result run_tramo_seats_rsa0_at_frequency(const std::vector<double>& series, int start_year,
        int start_month, int backcast_count, int forecast_count, int period) {
    tramo_seats_rsa0_result result;
    result.preprocessing = estimate_tramo_tr0(series, start_year, start_month, period);
    auto& model = result.preprocessing.model;
    model.backcast_count = backcast_count;
    model.forecast_count = forecast_count;
    result.decomposition = extract_and_merge(model.series, {}, {}, model);
    return result;
}

tramo_seats_automatic_result run_tramo_seats_rsa1(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count, int forecast_count) {
    return run_tramo_seats_rsa1_at_frequency(series, start_year, start_month, backcast_count, forecast_count, 12);
}

tramo_seats_automatic_result run_tramo_seats_rsa1_at_frequency(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count, int forecast_count, int period) {
    auto fit = estimate_tramo_tr1_at_frequency(series, start_year, start_month, period);
    auto decomposition = run_tramo_seats_pipeline(fit, backcast_count, forecast_count);
    return {std::move(fit), std::move(decomposition)};
}

tramo_seats_automatic_result run_tramo_seats_rsa3(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count, int forecast_count) {
    return run_tramo_seats_rsa3_at_frequency(series, start_year, start_month, backcast_count, forecast_count, 12);
}

tramo_seats_automatic_result run_tramo_seats_rsa3_at_frequency(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count, int forecast_count, int period) {
    auto fit = estimate_tramo_tr3_at_frequency(series, start_year, start_month, period);
    auto decomposition = run_tramo_seats_pipeline(fit, backcast_count, forecast_count);
    return {std::move(fit), std::move(decomposition)};
}

tramo_seats_automatic_result run_tramo_seats_rsafull(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count, int forecast_count) {
    return run_tramo_seats_rsafull_at_frequency(series, start_year, start_month, backcast_count, forecast_count, 12);
}

tramo_seats_automatic_result run_tramo_seats_rsafull_at_frequency(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count, int forecast_count, int period) {
    auto fit = estimate_tramo_trfull_at_frequency(series, start_year, start_month, period);
    auto decomposition = run_tramo_seats_pipeline(fit, backcast_count, forecast_count);
    return {std::move(fit), std::move(decomposition)};
}

}  // namespace kalos
