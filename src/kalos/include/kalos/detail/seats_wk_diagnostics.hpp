#pragma once

// JD+ 3.9.0 SeatsTests, WienerKolmogorovDiagnostics and BartlettApproximation.
// The final estimators describe the estimates, not the underlying signals.
#include "kalos/detail/seats_wk_estimators.hpp"
#include "kalos/seats_extract_wk.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <numeric>
#include <optional>
#include <utility>
#include <vector>

namespace kalos::detail::seats_wk {
namespace diagnostic_detail {

constexpr int max_lag = 1000;
using Values = std::vector<double>;

inline seats_wk_test test(int n, double estimate, double theory, double se,
                          bool zero_energy = false) {
  seats_wk_test result{"numerical_failure", n, estimate, theory, se};
  if (!(se > 0) || !std::isfinite(se) || !std::isfinite(theory)) return result;
  // A present, constant component gives an undefined sample correlation.
  // JD+ treats its non-finite probability interval as the full real line.
  // An absent component never reaches this calculation.
  if (!std::isfinite(estimate) && !zero_energy) return result;
  result.p_value = zero_energy ? 0.0 :
      std::erfc(std::abs(theory - estimate) / se / std::sqrt(2.0));
  result.status = "available";
  return result;
}

struct Component {
  Values values;
  Values correlations;
  LinearProc process;
  double variance;
};

// Apply the component's unit-root polynomial to the initial estimates on
// the estimation scale, then center over the entire transformed sample.
inline Values stationary(const Values& raw, const Values& delta) {
  if (delta.empty() || raw.size() < delta.size()) return {};
  Values x(raw.size() + 1 - delta.size());
  for (std::size_t t = 0; t < x.size(); ++t) {
    for (std::size_t j = 0; j < delta.size(); ++j)
      x[t] += delta[delta.size() - 1 - j] * raw[t + j];
  }
  const double mean = std::accumulate(x.begin(), x.end(), 0.0) / x.size();
  for (double& v : x) v -= mean;
  return x;
}

inline std::optional<Component> component(WkEstimators& wk, int index,
    const Values* raw, double ser, seats_wk_test& result) {
  if (!raw || raw->empty()) return std::nullopt;
  auto st = wk.final_stationary_estimator(index, true);
  if (!st) return std::nullopt;
  auto x = stationary(*raw, st->delta.p.c);
  if (x.empty() || x.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
    return std::nullopt;

  const int n = static_cast<int>(x.size());
  double ss = 0;
  for (double v : x) ss += v * v;
  auto& acf = st->proc.get_auto_covariance_function();
  const int limit = acf.has_bound() ? std::min(max_lag, acf.get_bound()) : max_lag;
  auto ac = acf.values(limit + 1);
  const double variance = ac[0];
  if (!(variance > 0) || !std::isfinite(variance) || !std::isfinite(ss)) {
    result.status = "numerical_failure";
    return std::nullopt;
  }
  // Bartlett variance of the sample variance. The positive lags count twice.
  double sum = 2 * variance * variance;
  for (int k = 1; k <= limit; ++k) sum += 4 * ac[k] * ac[k];
  result = test(n, (ss / n) / (ser * ser), variance, std::sqrt(sum / n));
  for (double& a : ac) a /= variance;
  return Component{std::move(x), std::move(ac), std::move(st->proc), variance};
}

inline seats_wk_test cross_correlation(Component& x, Component& y) {
  // End-align the differenced series. Keep their original centered means,
  // but compute all three products on the same overlap.
  const std::size_t n = std::min(x.values.size(), y.values.size());
  const auto* xs = x.values.data() + (x.values.size() - n);
  const auto* ys = y.values.data() + (y.values.size() - n);
  double xx = 0, yy = 0, xy = 0;
  for (std::size_t t = 0; t < n; ++t) {
    xx += xs[t] * xs[t];
    yy += ys[t] * ys[t];
    xy += xs[t] * ys[t];
  }
  const bool zero_energy = xx == 0 || yy == 0;
  const double observed = zero_energy ? std::numeric_limits<double>::quiet_NaN() :
      (xy / n) / std::sqrt((xx / n) * (yy / n));

  // The cross-covariance filter is the product of the first estimator and
  // the time reversal of the second, scaled by the innovations.
  auto& f = x.process.rf;
  auto& g = y.process.rf;
  auto num = seats_lfilters::ff_multiply(FiniteFilter(*f.get_numerator()),
                                        FiniteFilter(*g.get_numerator()).mirror());
  auto back = f.back.get_denominator().times(g.fore.get_denominator().mirror());
  auto fore = f.fore.get_denominator().times(g.back.get_denominator().mirror());
  auto cc = RationalFilter::of_wbf(num, back, fore);
  const double scale = std::sqrt(x.process.var * y.process.var);
  const double den = std::sqrt(x.variance * y.variance);
  // JD+ uses the backward shift for a finite lower bound. Reflected lags
  // outside these bounds contribute zero, even on asymmetric filters.
  const int lo = cc.has_lower_bound() ? cc.get_l_bound() : -max_lag;
  const int hi = cc.has_upper_bound() ? cc.get_u_bound() : max_lag;
  if (lo > 0 || hi < 0 || !(den > 0) || !std::isfinite(den)) return {};
  Values c(hi - lo + 1);
  cc.prepare(-lo + 1, hi + 1);
  for (int k = lo; k <= hi; ++k) c[k - lo] = cc.weight(k) * scale / den;

  // Bartlett standard error at lag zero. Both forward terms use c(k),
  // while the second mixed term uses c(-k).
  const double rho = c[-lo];
  double sum = 0;
  for (int k = lo; k <= hi; ++k) {
    const auto lag = static_cast<std::size_t>(std::abs(k));
    const double a = lag < x.correlations.size() ? x.correlations[lag] : 0;
    const double b = lag < y.correlations.size() ? y.correlations[lag] : 0;
    const double u = c[k - lo], w = -k >= lo && -k <= hi ? c[-k - lo] : 0;
    sum += a * b + u * u - 2 * rho * (a * u + w * b)
           + rho * rho * (u * u + 0.5 * a * a + 0.5 * b * b);
  }
  return test(static_cast<int>(n), observed, rho, std::sqrt(sum / n), zero_energy);
}

// A failure to factor a diagnostic filter must not invalidate an otherwise
// usable decomposition or discard the other component's variance test.
inline std::optional<Component> evaluate(WkEstimators& wk, int index,
    const Values* raw, double ser, seats_wk_test& result) {
  try {
    return component(wk, index, raw, ser, result);
  } catch (const std::bad_alloc&) {
    throw;
  } catch (...) {
    result.status = "numerical_failure";
    return std::nullopt;
  }
}

}  // namespace diagnostic_detail

inline seats_wk_diagnostics diagnostics(WkEstimators& wk,
    const std::vector<seats_component_series>& rows, double ser) {
  seats_wk_diagnostics result;
  if (!(ser > 0) || !std::isfinite(ser)) return result;
  const auto observed = [&](seats_component key) -> const std::vector<double>* {
    for (const auto& row : rows)
      if (row.component == key && row.information == seats_information::value)
        return &row.values;
    return nullptr;
  };
  auto s = diagnostic_detail::evaluate(wk, 1, observed(seats_component::seasonal),
                                       ser, result.seasonal_variance);
  auto i = diagnostic_detail::evaluate(wk, 2, observed(seats_component::irregular),
                                       ser, result.irregular_variance);
  if (s && i) {
    try {
      result.cross_correlation = diagnostic_detail::cross_correlation(*s, *i);
    } catch (const std::bad_alloc&) {
      throw;
    } catch (...) {
      result.cross_correlation.status = "numerical_failure";
    }
  }
  return result;
}
}  // namespace kalos::detail::seats_wk
