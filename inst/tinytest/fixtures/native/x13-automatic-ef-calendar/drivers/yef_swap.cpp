// m23-yef ARMA-swap sensitivity witness: rebuild the native fit, overwrite
// ONLY the ARMA blocks with the JVM-published parameter decimals (exact
// %.17g round-trip), and re-run y_ef. If the swapped surface pairs with the
// JVM rows at the engine floor, the residual on the NATURAL input is fully
// attributable to the pre-landing ARMA ulp noise (x'Vx and the design are
// bit-equal on these cells). Usage:
//   yef_swap <tpl> <kind> <corpora> <arma-decimals...>
#include "kalos/x13_automatic.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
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

unsigned long long bits(double v) {
  unsigned long long b;
  std::memcpy(&b, &v, sizeof(b));
  return b;
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 5) return 2;
  const std::string tpl = argv[1], kind = argv[2];
  std::vector<double> input;
  int year = 1949;
  if (kind == "air") input.assign(kAir, kAir + 144);
  else { input = read_series(argv[3], kind); year = 1990; }

  kalos::X13AutomaticRequest r{};
  r.input = std::move(input);
  r.frequency = 12; r.first_period = 1; r.first_year = year;
  r.aicc_log_correction = -2.; r.max_d = 2; r.max_bd = 1;
  r.ub1 = 1. / 1.0309278350515465; r.ub2 = 1. / 1.1363636363636365;
  r.cancel = 0.1; r.differencing_precision = 1e-7; r.models_count = 5;
  r.max_p = 2; r.max_q = 2; r.max_bp = 1; r.max_bq = 1;
  r.balanced = false; r.mixed = true; r.arma_accept_white_noise = false; r.arma_eps = 1e-7;
  r.outliers_used = true;
  r.outlier_types = {kalos::OutlierType::Additive, kalos::OutlierType::LevelShift,
                     kalos::OutlierType::TransitoryChange};
  r.outlier_max_round = 30; r.outlier_max_outliers = 30; r.tcrate = 0.7;
  r.precision = 1e-7; r.mean_precision = 1e-5; r.va = 0.; r.reduce_va = 0.14286;
  r.ljung_box_limit = 0.95; r.check_mu = true; r.accept_airline = false; r.ur_limit = 0.95;
  r.mean_test_initial = 1.96; r.mean_test_final = 1.; r.tsig = 1.;
  r.seasonal.assign(12, kalos::X11SeasonalRequest::msr);
  r.trend_length = 0; r.sigma = kalos::X11SigmaPolicy::legacy;
  r.lower_sigma = 1.5; r.upper_sigma = 2.5;
  r.msr_policy = kalos::X11MsrIterationPolicy::jdplus;
  r.mode = kalos::X11DecompositionMode::additive;
  r.backcast = 0; r.forecast = -1;
  r.automatic_trading_days = true; r.td_leap_year = true;
  r.td_aicc_diff = 0.; r.td_estimation_eps = 1e-5;
  if (tpl == "td2noe") r.td_clustering = 0;
  else if (tpl == "td7noe") r.td_clustering = 8;
  else if (tpl == "td2noadj") { r.td_clustering = 0; r.td_auto_adjust = false; }
  else if (tpl == "rsa4") { r.td_clustering = 0; r.use_easter_detection = true; }
  else if (tpl == "rsa5c") { r.td_clustering = 8; r.use_easter_detection = true; }
  else if (tpl == "rsa3") r.automatic_trading_days = false;
  else if (tpl == "eonotd") { r.automatic_trading_days = false; r.use_easter_detection = true; }
  else return 2;

  kalos::X13AutomaticFitResult fit = kalos::x13_automatic_fit(r);
  if (fit.status != "available") return 1;
  // Swap: consume remaining argv as the JVM ARMA decimals in block order.
  std::vector<double> swap;
  for (int i = 4; i < argc; ++i) swap.push_back(std::strtod(argv[i], nullptr));
  std::size_t k = 0;
  for (auto& block : fit.coefficients)
    for (auto& v : block) v = swap.at(k++);
  std::printf("swap %s/%s params %zu\n", tpl.c_str(), kind.c_str(), swap.size());
  for (const int h : {1, 7, 12}) {
    const auto e = kalos::x13_automatic_forecast_errors(fit, h);
    if (e.status != "available") { std::printf("y_ef_%d status %s\n", h, e.status.c_str()); continue; }
    std::printf("y_ef_%d 0 0 %d", h, h);
    for (double v : e.standard_errors) std::printf(" %016llx", bits(v));
    std::printf("\n");
  }
  return 0;
}
