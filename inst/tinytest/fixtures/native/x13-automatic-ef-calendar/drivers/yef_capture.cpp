// m23-yef native capture (21-I stage-3 prerequisite): replay the JVM YefProbe
// battery cells through the native automatic route and print the y_ef surface
// in the battery's line shapes for the residual tables. Reads the frozen
// td1-corpora file for clean/tdeff and the embedded kAir array; template
// shapes mirror the frozen td1_replay/ea_replay drivers (X-11 forecast -1).
#include "kalos/x13_automatic.hpp"
#include "kalos/x13_estimated_calendar.hpp"
#include "kalos/detail/fdlibm.hpp"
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

unsigned long long bits(double v) {
  unsigned long long b;
  std::memcpy(&b, &v, sizeof(b));
  return b;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    std::fprintf(stderr,
                 "usage: yef_capture <rsa3|td2noe|td7noe|td2noadj|rsa4|rsa5c|eonotd> "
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
  const int horizon = out.fit.forecast;
  std::printf("case %s/%s\n", tpl.c_str(), kind.c_str());
  std::printf("fact %s/%s log %s mean %s lopTransform %s\n", tpl.c_str(), kind.c_str(),
              out.log ? "true" : "false", out.mean ? "true" : "false",
              out.auto_calendar && out.auto_calendar->preadjusted ? "LeapYear" : "None");
  std::size_t var_count = out.variables.size();
  std::vector<std::pair<std::string, int>> vars;  // name, dim
  if (out.mean) vars.emplace_back("const", 1);
  if (out.auto_calendar)
    for (const auto& name : out.auto_calendar->names) {
      if (!vars.empty() && vars.back().first == name && name == "td")
        vars.back().second++;
      else
        vars.emplace_back(name, 1);
    }
  for (const auto& v : out.variables) vars.emplace_back(v.name, 1);
  std::printf("fact %s/%s variables %zu\n", tpl.c_str(), kind.c_str(), vars.size());
  for (std::size_t i = 0; i < vars.size(); ++i)
    std::printf("var %zu name=%s dim=%d core=native\n", i, vars[i].first.c_str(),
                vars[i].second);
  std::printf("fact %s/%s armapars", tpl.c_str(), kind.c_str());
  for (const auto& block : out.coefficients)
    for (double v : block) std::printf(" %.17g", v);
  std::printf("\n");
  std::printf("fact orders %d %d %d %d %d %d\n", out.p, out.d, out.q, out.bp, out.bd, out.bq);
  const auto& surface = *out.stock_likelihood;
  std::printf("fact stats eff %zu npar %zu ssq %016llx\n", out.effective_observations,
              surface.estimated_parameters, bits(surface.residual_ssq));
  std::printf("coefficients");
  for (double c : surface.coefficients) std::printf(" %016llx", bits(c));
  std::printf("\n");
  for (const int h : {1, 7, 12}) {
    const auto errors = kalos::x13_automatic_forecast_errors(out, h);
    if (errors.status != "available") {
      std::printf("y_ef_%d status %s\n", h, errors.status.c_str());
      continue;
    }
    const int offset = req.first_period - 1 + static_cast<int>(req.input.size());
    std::printf("y_ef_%d %d %d %d", h, req.first_year + offset / 12, offset % 12 + 1, h);
    for (double v : errors.standard_errors) std::printf(" %016llx", bits(v));
    std::printf("\n");
  }
  // Witness-only sections (parsed by the panel test; emitted after the y_ef
  // rows to mirror the JVM driver — order is immaterial on both sides, see
  // the driver's capture-order audit). The UNSCALED final likelihood
  // covariance and the response the entry filters (raw a1, leap factors on
  // the preadjust arm, then the log).
  std::printf("cov");
  for (std::size_t i = 0; i < out.stock_likelihood->regression_covariance.size(); ++i)
    std::printf(" %016llx", bits(out.stock_likelihood->regression_covariance[i]));
  std::printf("\n");
  {
    std::vector<double> response = out.fit.preadjustment.a1;
    const kalos::calendar_domain cdom{out.stock_likelihood->start_year,
        out.stock_likelihood->start_month, 12, static_cast<int>(response.size()) + 12};
    if (out.auto_calendar && out.auto_calendar->preadjusted) {
      const auto f = kalos::x13_rsa2c_leap_factors(cdom, false);
      for (std::size_t i = 0; i < response.size(); ++i) response[i] *= f[i];
    }
    if (out.log)
      for (auto& v : response) v = kalos::detail::fdlibm_log(v);
    std::printf("ty %d %d %zu", cdom.year, cdom.month, response.size());
    for (double v : response) std::printf(" %016llx", bits(v));
    std::printf("\n");
  }
  if (horizon < 0) std::printf("warning horizon %d\n", horizon);
  return 0;
}
