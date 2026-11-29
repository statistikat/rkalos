// m23-yef native design-row dump (21-I stage-3 prerequisite): regenerate the
// LANDED final regression design over the forecast-extended domain through
// the same public factories the patched x13_automatic_forecast_errors uses
// (calendar_generation mirrors + the sparse UnitRoots.D step response) and
// print the extended rows in the JVM YefProbe "dmxrow j v..." line shape for
// the byte-level design pairing. Reads the frozen td1-corpora file for
// clean/tdeff and the embedded kAir array; template shapes mirror
// drivers/yef_capture.cpp.
#include "kalos/x13_automatic.hpp"
#include "kalos/calendar_generation.hpp"

#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

const double kAir[144] = {
    112, 118, 132, 129, 121, 135, 148, 148, 136, 119, 104, 118, 115, 126, 141,
    135, 125, 149, 170, 170, 158, 133, 114, 140, 145, 150, 178, 163, 172, 178,
    199, 199, 184, 162, 146, 166, 171, 180, 193, 181, 183, 218, 230, 242, 209,
    191, 172, 194, 196, 196, 236, 235, 229, 243, 264, 272, 237, 211, 180, 201,
    204, 188, 235, 227, 234, 264, 302, 293, 259, 229, 203, 229, 242, 233, 267,
    269, 270, 315, 364, 347, 312, 274, 237, 278, 284, 277, 317, 313, 318, 374,
    413, 405, 355, 306, 271, 306, 315, 301, 356, 348, 355, 422, 465, 467, 404,
    347, 305, 336, 340, 318, 362, 348, 363, 435, 491, 505, 404, 359, 310, 337,
    360, 342, 406, 396, 420, 472, 548, 559, 463, 407, 362, 405, 417, 391, 419,
    461, 472, 535, 622, 606, 508, 461, 390, 432};

std::vector<double> read_series(const std::string& path, const std::string& kind) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open " + path);
  std::string line;
  std::vector<double> out;
  bool active = false;
  while (std::getline(in, line)) {
    std::istringstream head(line);
    std::string tag;
    if (head >> tag && tag == "series") {
      std::string name;
      head >> name;
      active = name == kind;
      continue;
    }
    if (active) out.push_back(std::stod(line));
  }
  return out;
}

kalos::X13AutomaticRequest shape(std::vector<double> input, int year) {
  kalos::X13AutomaticRequest r{};
  r.input = std::move(input);
  r.frequency = 12;
  r.first_period = 1;
  r.first_year = year;
  r.aicc_log_correction = -2.;
  r.max_d = 2;
  r.max_bd = 1;
  r.ub1 = 1. / 1.0309278350515465;
  r.ub2 = 1. / 1.1363636363636365;
  r.cancel = 0.1;
  r.differencing_precision = 1e-7;
  r.models_count = 5;
  r.max_p = 2;
  r.max_q = 2;
  r.max_bp = 1;
  r.max_bq = 1;
  r.balanced = false;
  r.mixed = true;
  r.arma_accept_white_noise = false;
  r.arma_eps = 1e-7;
  r.outliers_used = true;
  r.outlier_types = {kalos::OutlierType::Additive, kalos::OutlierType::LevelShift,
                     kalos::OutlierType::TransitoryChange};
  r.outlier_max_round = 30;
  r.outlier_max_outliers = 30;
  r.tcrate = 0.7;
  r.precision = 1e-7;
  r.mean_precision = 1e-5;
  r.va = 0.;
  r.reduce_va = 0.14286;
  r.ljung_box_limit = 0.95;
  r.check_mu = true;
  r.accept_airline = false;
  r.ur_limit = 0.95;
  r.mean_test_initial = 1.96;
  r.mean_test_final = 1.;
  r.tsig = 1.;
  r.seasonal.assign(12, kalos::X11SeasonalRequest::msr);
  r.trend_length = 0;
  r.sigma = kalos::X11SigmaPolicy::legacy;
  r.lower_sigma = 1.5;
  r.upper_sigma = 2.5;
  r.msr_policy = kalos::X11MsrIterationPolicy::jdplus;
  r.mode = kalos::X11DecompositionMode::additive;
  r.backcast = 0;
  r.forecast = -1;
  r.automatic_trading_days = true;
  r.td_leap_year = true;
  r.td_aicc_diff = 0.;
  r.td_estimation_eps = 1e-5;
  return r;
}

// Mirror of the patched file-static trend_constant_column (sparse
// UnitRoots.D: (1 - B^d)(1 - B^(12 bd)) step response).
std::vector<double> trend_constant_column(int d, int bd, std::size_t len) {
  std::vector<double> difference(static_cast<std::size_t>(d + 12 * bd + 1), 0.);
  difference[0] = 1.;
  if (d > 0) difference[d] -= 1.;
  if (bd > 0) difference[12 * bd] -= 1.;
  if (d > 0 && bd > 0) difference[d + 12 * bd] += 1.;
  const std::size_t degree = difference.size() - 1;
  std::vector<double> column(len, 0.);
  for (std::size_t t = degree; t < len; ++t) {
    double value = 1.;
    for (std::size_t i = 1; i <= degree; ++i) value -= difference[i] * column[t - i];
    column[t] = value;
  }
  return column;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    std::fprintf(stderr,
                 "usage: yef_dmx_dump <rsa3|td2noe|td7noe|td2noadj|rsa4|rsa5c|eonotd> "
                 "<clean|tdeff|air> [corpora-file]\n");
    return 2;
  }
  const std::string tpl = argv[1], kind = argv[2];
  std::vector<double> input;
  int year = 1949;
  if (kind == "air") {
    input.assign(kAir, kAir + 144);
  } else {
    if (argc < 4) {
      std::fprintf(stderr, "corpora file required for %s\n", kind.c_str());
      return 2;
    }
    input = read_series(argv[3], kind);
    year = 1990;
  }
  auto req = shape(std::move(input), year);
  if (tpl == "rsa3") {
    req.automatic_trading_days = false;
  } else if (tpl == "td2noe") {
    req.td_clustering = 0;
  } else if (tpl == "td7noe") {
    req.td_clustering = 8;
  } else if (tpl == "td2noadj") {
    req.td_clustering = 0;
    req.td_auto_adjust = false;
  } else if (tpl == "rsa4") {
    req.td_clustering = 0;
    req.use_easter_detection = true;
  } else if (tpl == "rsa5c") {
    req.td_clustering = 8;
    req.use_easter_detection = true;
  } else if (tpl == "eonotd") {
    req.automatic_trading_days = false;
    req.use_easter_detection = true;
  } else {
    std::fprintf(stderr, "unknown template %s\n", tpl.c_str());
    return 2;
  }

  kalos::X13AutomaticFitResult out = kalos::x13_automatic_fit(req);
  if (out.status != "available") {
    std::printf("run NOT AVAILABLE %s\n", out.status.c_str());
    return 1;
  }
  const auto& observed = out.fit.preadjustment.a1;
  const int months = 12;
  const kalos::calendar_domain domain{out.stock_likelihood->start_year,
      out.stock_likelihood->start_month, 12, static_cast<int>(observed.size()) + months};
  const std::size_t len = observed.size() + months;

  std::vector<std::vector<double>> columns;
  if (out.mean) columns.push_back(trend_constant_column(out.d, out.bd, len));
  if (out.auto_calendar) {
    const auto& landing = *out.auto_calendar;
    if (!landing.names.empty() && landing.names.front() == "td") {
      auto td_columns = kalos::trading_days_contrast(
          static_cast<kalos::day_clustering>(landing.td_clustering), domain);
      columns.insert(columns.end(), td_columns.begin(), td_columns.end());
      if (landing.td_lp_column)
        columns.push_back(kalos::length_of_period_column(kalos::calendar_lop::leap_year, domain));
    }
    if (landing.easter_duration)
      columns.push_back(kalos::easter_column(landing.easter_duration,
          kalos::easter_correction::pre_computed, -1, domain));
  }
  // Only the CALENDAR columns are printed (mean + td + lp + easter, in model
  // order): the JVM pairing compares the dmxrow PREFIX of the same length.
  // Outlier columns are covered by the y_ef surface itself (the engine's
  // fill_outlier_column arm is untouched by this slice and already tiered
  // against JVM in the P5 unit).
  const std::size_t ncalendar = columns.size();
  std::printf("case %s/%s\n", tpl.c_str(), kind.c_str());
  std::printf("natdmx shape %zu calendar=%zu\n", len, ncalendar);
  for (std::size_t j = observed.size(); j < len; ++j) {
    std::printf("natdmxrow %zu", j);
    for (const auto& column : columns) std::printf(" %.17g", column[j]);
    std::printf("\n");
  }
  return 0;
}
