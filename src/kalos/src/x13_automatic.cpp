// kalos :: x13_automatic.cpp
//
// Item 21-H.1: the automatic-spec X-13 pipeline driver (stage Z). This file
// is the pinned RegArimaKernel.calc transcription
// (docs/contracts/x13-automatic-pipeline-contract.md, bytecode re-derived
// from the current-jar dump cur/RegArimaKernel_full.txt per the pinning
// notes SECTION 12) composed on the qualified stage-Z units: the 21-B
// decide_transformation, the 21-G run_mean_controller /
// run_regression_variable_tests / final_mean_rule_adds_mean, the 21-C
// detect_outliers with the GLS refit callbacks, the 21-F
// refine_arma_model, the slice-1 model_controller_accept accept machine, the
// seven-filter pass2 gate with checkUnitRoots/checkMA/redoEstimation/
// lastSolution, and the FinalEstimator cascade on final_estimator_test over
// the 21-H.0 final_information producer. The downstream composition reuses
// the fixed fit's qualified seams in the pinned X13Kernel order
// (x13_preadjust -> x11_selection_pass -> results-builder -> x13_restore);
// the fixed path is untouched by construction (x13_fit.cpp carries no
// change; the two file-local helpers below are verbatim copies of its
// pinned stages).
//
// The outlier driver scans the original series domain. Its refits use the
// differenced response and design, with the same Hannan-Rissanen initialization
// and single GLS Levenberg-Marquardt fit as the JVM outlier module.

#include "kalos/batch_fit.hpp"
#include "kalos/detail/x13_effective_mode.hpp"
#include "kalos/detail/x11_pinned.hpp"
#include "kalos/tramo_outlier_rounds.hpp"
#include "kalos/x13_automatic.hpp"
#include "outlier_detail.hpp"
#include "sarima_forecast_uncertainty.hpp"
#include "tramo_airline_forecast.hpp"

#include "kalos/detail/fdlibm.hpp"
#include "kalos/detail/hostlineage.hpp"
#include "kalos/calendar_generation.hpp"
#include "kalos/tramo_calendar_f_test.hpp"
#include "kalos/tramo_regression_tests.hpp"

#include "kalos/detail/ssq_deviances.hpp"
#include "kalos/detail/missing_airline.hpp"
#include "kalos/hannan_rissanen.hpp"
#include "kalos/final_information.hpp"
#include "kalos/linear_algebra.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <deque>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>

namespace kalos {
namespace {

// ---------------------------------------------------------------------------
// Transcription constants (JVM call-site literals; the decoder-derived
// scalars are request data, these are the kernel's own ldc operands).
// ---------------------------------------------------------------------------

constexpr double kCheckMuCalc = 1.96;   // calc's checkMu(m, 1.96)
constexpr double kCheckMuRedo = 1.6;    // redoEstimation's checkMu(m, 1.6)
constexpr double kPcrLoop1 = 0.025;     // pass2's pcr increment, loop == 1
constexpr double kPcrOther = 0.015;     // pass2's pcr increment, else
constexpr double kPlboxMid = 0.75;      // pass2 filters 1/3
constexpr double kFct = 1.0126582278481011;  // ModelController.FCT (filter 3)
constexpr double kFilter5Phi = -0.82;   // filter 5 phi(1) shape bound
constexpr double kFilter6Bphi = -0.65;  // filter 6 bphi(1) shape bound
constexpr double kMinCurva = 2.8;       // MINCV, the curva reduction floor
constexpr double kImWindow = 0.05;      // searchur |im| window
constexpr double kMaSingular = 1e-3;    // checkMA |MA(1)| rejection bound
constexpr int kMaxRounds = 5;           // the round < 5 loop bound
constexpr int kMaxCascadeRounds = 5;    // FinalEstimator.estimate's loop

constexpr double kFeps = 1e-4;  // RegSarimaComputer DEF_INTERNAL_EPS

// ---------------------------------------------------------------------------
// JVM comparison flavours. dcmpg pushes +1 for a NaN operand and dcmpl -1
// (JVM20 §6.5), so every guarded comparison of the pinned kernel - "dcmpg
// (a, b) ifge skip" (the a < b guard), "dcmpl(a, b) iflt skip" (the a >= b
// guard), "dcmpg(a, b) ifgt take" (the a > b take) - reduces to the plain
// IEEE spelling with NaN on the FALSE (skip/take-the-other-branch) side:
// jvm_lt/jvm_ge/jvm_gt below are those readings. The only NaN-true readings
// are the bare dcmpg/dcmpl stores (none here) and Math.max, where a NaN
// operand propagates (java_max below; std::max would silently drop it).
// ---------------------------------------------------------------------------

bool jvm_lt(double a, double b) { return a < b; }   // false for NaN
bool jvm_ge(double a, double b) { return a >= b; }  // false for NaN
bool jvm_gt(double a, double b) { return a > b; }   // false for NaN

// Java Math.max: NaN on either side returns NaN.
double java_max(double a, double b) {
  if (std::isnan(a) || std::isnan(b)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return std::max(a, b);
}

// ---------------------------------------------------------------------------
// Polynomials. The Kalos convention: AR block phi with polynomial 1 - phi(B),
// MA block theta with 1 + theta(B). The JVM SarimaModel stores the AR with
// the negated signs ("1 + phi(B)" storage with phi = -phiK, per the
// ssq_deviances header), so the raw JVM coordinate vector
// [phi | bphi | theta | btheta] is [-arK | -sarK | maK | smaK].
// ---------------------------------------------------------------------------

// SarimaModel.getRegularAR().asPolynomial() (ascending): [1, -phiK ...].
std::vector<double> jvm_ar_ascending(const std::vector<double>& arK) {
  std::vector<double> out(arK.size() + 1, 0.);
  out[0] = 1.;
  for (std::size_t i = 0; i < arK.size(); ++i) {
    out[i + 1] = -arK[i];
  }
  return out;
}

// Polynomial.mirror(): the reversed coefficient sequence (ascending input,
// ascending output of the mirrored polynomial).
std::vector<double> mirror_ascending(const std::vector<double>& ascending) {
  return std::vector<double>(ascending.rbegin(), ascending.rend());
}

// SarimaModel.getRegularMA().evaluateAt(1.0) = 1 + sum theta (the Kalos MA
// block matches the JVM MA storage: 1 + theta(B)).
double ma_evaluate_at_1(const std::vector<double>& maK) {
  double value = 1.;
  for (const double theta : maK) {
    value += theta;
  }
  return value;
}

int arma_dim_of(const std::array<std::vector<double>, 4>& blocks) {
  return static_cast<int>(blocks[0].size() + blocks[1].size() +
                          blocks[2].size() + blocks[3].size());
}

// SaVariable.defaultComponentTypeOf(IOutlier), re-derived from the bytecode
// (G3 probe, 21-H.1: AO/TransitoryChange/SwitchOutlier -> Irregular,
// LevelShift -> Trend, PeriodicOutlier -> Seasonal; the contract's
// "LS -> LevelShift" expectation was superseded by the probe - LevelShift is
// not a ComponentType).
X13Component outlier_effect(OutlierType type) {
  switch (type) {
    case OutlierType::Additive:
    case OutlierType::TransitoryChange:
      return X13Component::irregular;
    case OutlierType::LevelShift:
      return X13Component::trend;
    case OutlierType::SeasonalOutlier:
      return X13Component::seasonal;
  }
  return X13Component::undefined;
}

const char* component_name(X13Component effect) {
  switch (effect) {
    case X13Component::trend: return "Trend";
    case X13Component::seasonal: return "Seasonal";
    case X13Component::irregular: return "Irregular";
    default: return "Undefined";
  }
}


} // namespace
// X11Kernel uses different normalizations for the three log-additive bias
// corrections. The input date includes backcasts.
void detail::x13_log_additive_results(const X11SelectionPass& selection, const X11Options& options,
    int period, int first_period,
    const std::vector<double>& input, std::vector<double>& d10,
    std::vector<double>& d11, std::vector<double>& d12,
    std::vector<double>& d13) {
    const auto& step10=selection.d.d10.values;
    const auto& step12=selection.d.d12.values;
    const auto& step13=selection.d.d13.values;
    const std::size_t n=step10.size();
    d10.resize(n); d11.resize(n); d12.resize(n); d13.resize(n);
    for(std::size_t i=0;i<n;++i){
        // Raw libm, intentionally (CI-FDLIBM ledger): third copy of the
        // X13Kernel log-additive results builder (A/B/C). Its bit contract is
        // the x13-allocation/x13-fit fixture corpora, captured WITHOUT the
        // DisableIntrinsic recipe, so those fixtures froze the HotSpot _dexp
        // stub bits (IBM-APML lineage: glibc and the macOS libm derive from
        // it, which is why host-libm bits hold the pinned 1e-15 exp-boundary
        // class on every qualified platform, while fdlibm_exp moves 1-2 ulp
        // at the q_log export arguments). The bytecode-recipe consumers
        // (oracle/sweep) reach these tables through tolerance bands only.
        // See src/x13_allocation.cpp for the recorded measurement.
        d10[i]=detail::glibc_exp(step10[i]);
        d12[i]=detail::glibc_exp(step12[i]);
    }
    if(!options.seasonal) {
        for(std::size_t i=0;i<n;++i) {
            d11[i]=detail::glibc_exp(selection.d.d11.values[i]);
            d13[i]=detail::glibc_exp(step13[i]);
        }
        return;
    }
    if(options.bias==X11BiasCorrection::ratio) {
        const auto first=static_cast<std::size_t>(first_period-1);
        const auto length=(n-first)/period*period;
        double seasonal=0., irregular=0.;
        for(std::size_t i=first;i<first+length;++i) seasonal+=d10[i];
        for(double value:step13) irregular+=detail::glibc_exp(value);
        seasonal/=static_cast<double>(length);
        const auto factor=seasonal*(irregular/static_cast<double>(n));
        for(std::size_t i=0;i<n;++i) {
            d10[i]/=seasonal;
            d12[i]*=factor;
        }
    } else {
        const bool legacy=options.bias==X11BiasCorrection::legacy;
        const auto& errors=legacy ? selection.c.c13.values : step13;
        double ssq=0.;
        for(double value:errors) ssq+=value*value;
        const double factor=detail::glibc_exp(ssq/(2.*n));
        const MaskedSeries seasonal{d10,std::vector<std::uint8_t>(n)};
        auto adjustment=legacy ? detail::pinned_trend_filter(seasonal,period,2*period-1,{})
            : x11_symmetric_filter(seasonal,X11FilterKind::trend,period,0,{});
        if(!legacy) {
            const auto radius=static_cast<std::size_t>(period/2);
            for(std::size_t i=0;i<radius;++i) {
                adjustment.values[i]=adjustment.values[radius];
                adjustment.values[n-i-1]=adjustment.values[n-radius-1];
            }
        }
        for(std::size_t i=0;i<n;++i) d12[i]=d12[i]*adjustment.values[i]*factor;
    }
    detail::make_positivity(d12);
    for(std::size_t i=0;i<n;++i){
        d11[i]=input[i]/d10[i];
        d13[i]=d11[i]/d12[i];
    }
}

namespace {
// ---------------------------------------------------------------------------
// The modelling state (the pinned RegSarimaModelling + ModelDescription
// fields this kernel reads and writes: log, mean, specification, ami
// outliers, the retained candidate).
// ---------------------------------------------------------------------------

struct OutlierVariable {
  OutlierType type = OutlierType::Additive;
  std::size_t position = 0;
  std::string name;
  X13Component effect = X13Component::irregular;
};

struct Estimation {
  std::array<std::vector<double>, 4> coefficients;  // [ar, ma, sar, sma]
  std::string status;
  double log_likelihood = 0.;
};

// Cold outlier refits always use the same controls, frequency, zero initial
// ARMA values and free-regressor policy for the lifetime of this pipeline.
// The transformed response, orders and ordered design can
// change between calls. Compare their double storage exactly, including -0.
class OutlierWorkCache {
 public:
  void prepare(const SarimaEstimationRequest& base) {
    const auto& response = base.series.values;
    if (response.size() > max_values) {
      refits_.clear();
      scans_.clear();
      response_.clear();
      saved_values_ = 0;
      return;
    }
    const auto shape = std::array{
        base.blocks[0].initial.size(), base.blocks[1].initial.size(),
        base.blocks[2].initial.size(), base.blocks[3].initial.size(),
        static_cast<std::size_t>(base.d), static_cast<std::size_t>(base.seasonal_d)};
    if (shape == shape_ && same_values(response_, response)) return;

    refits_.clear();
    scans_.clear();
    response_ = response;
    saved_values_ = response_.size();
    shape_ = shape;
  }

  const OutlierEstimation* find(const RegressionDesign& design) const {
    for (const auto& entry : refits_) {
      if (same_values(entry.design, design.values)) return &entry.fit;
    }
    return nullptr;
  }

  void remember(const RegressionDesign& design, const OutlierEstimation& fit) {
    const auto count = design.values.size();
    if (!fit.available || response_.empty() || count > max_values - response_.size()) return;
    while (refits_.size() == max_entries || count > max_values - saved_values_) {
      saved_values_ -= refits_.front().design.size();
      refits_.pop_front();
    }
    refits_.push_back({design.values, fit});
    saved_values_ += count;
  }

  OutlierScanResult scan(const OutlierScanRequest& request, const Interrupt& interrupt) {
    // Factory order, rate and the full-series scan span belong to the fit.
    // The critical value is applied by the caller after this scan.
    for (const auto& entry : scans_) {
      if (entry.excluded == request.excluded &&
          same_values(entry.design, request.design.values) &&
          std::equal(entry.arma.begin(), entry.arma.end(), request.arma.begin(), same_values)) {
        if (interrupt) interrupt();
        return entry.result;
      }
    }
    auto result = scan_outlier_candidates(request, interrupt);
    const auto values = request.design.values.size() + result.t_table.size() +
        result.coefficient_table.size();
    if (result.available && !response_.empty() && values <= max_values / max_entries) {
      if (scans_.size() == max_entries) scans_.pop_front();
      scans_.push_back({request.design.values, request.arma, request.excluded, result});
    }
    return result;
  }

 private:
  static constexpr std::size_t max_entries = 8;
  static constexpr std::size_t max_values = 256 * 1024 / sizeof(double);
  struct Refit {
    std::vector<double> design;
    OutlierEstimation fit;
  };
  struct Scan {
    std::vector<double> design;
    std::array<std::vector<double>, 4> arma;
    std::vector<std::uint8_t> excluded;
    OutlierScanResult result;
  };
  static bool same_values(const std::vector<double>& a, const std::vector<double>& b) {
    return a.size() == b.size() && (a.empty() ||
        std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
  }

  std::vector<double> response_;
  std::array<std::size_t, 6> shape_{};
  std::size_t saved_values_ = 0;
  std::deque<Refit> refits_;
  std::deque<Scan> scans_;
};

// Both the estimation domain and the extended forecast domain use the
// same calendar convention. Compute reverse factors directly to avoid
// rounding twice when restoring forecasts.
std::vector<double> period_factors(bool length, const calendar_domain& domain, bool reverse) {
  if (!length) return x13_rsa2c_leap_factors(domain, reverse);
  const double average = 365.25 / domain.frequency;
  auto factors = length_of_period_column(calendar_lop::length_of_period, domain);
  for (auto& f : factors) {
    const double days = std::round(f + average);
    f = reverse ? days / average : average / days;
  }
  return factors;
}

std::vector<double> holiday_column(int duration, bool julian, const calendar_domain& domain) {
  return julian ? julian_easter_column(duration, true, domain) :
                  easter_column(duration, easter_correction::pre_computed, -1, domain);
}

struct Description {
  bool log = false;
  bool mean = false;
  // The specification (SarimaOrders): stationary part + differencing. The
  // X13ModelBuilder start is the AIRLINE (0,1,1)(0,1,1) - q and bq are 1
  // from the start (odmscan spec echoes: "0 1 1 0 1 1"); the ODM/refine
  // units size their whitening and search from these orders.
  int p = 0, q = 1, bp = 0, bq = 1;
  int d = 1, bd = 1;  // the airline differencing (freq != 1)
  std::vector<OutlierVariable> variables;  // ami outliers (no user
                                           // variables inside the envelope)
};

struct Modelling {
  // X13ModelBuilder initializes the automatic airline before adding fixed
  // regressors. JD3 rebuilds its working response on a transformation or
  // differencing change. The flags travel with a restored reference model.
  bool fixed_effects_active = false;
  Description desc;
  std::optional<Estimation> estimation;  // nullopt == needEstimation()
  std::array<std::vector<double>, 4> last_coefficients;  // desc.arima()
  bool has_coefficients = false;
  // The ATD calendar state carried by the JVM reference copy (21-I stage
  // 1): RegSarimaModelling.copyOf snapshots the description, and the td/lp
  // variables plus the preadjustment flag travel with it. The stage-2
  // landed easter variable (0 = absent) travels the same way.
  bool td_landed = false, td_lp_column = false, td_preadjust = false;
  int selected_clustering = -1;
  int easter_duration = 0;
};

// ---------------------------------------------------------------------------
// The driver.
// ---------------------------------------------------------------------------

class AutomaticPipeline {
 public:
  AutomaticPipeline(const X13AutomaticRequest& request, const X13AutomaticRequest& full,
                    X13AutomaticFitResult& result, int backcast, int forecast,
                    const std::vector<std::size_t>& gaps)
      : request_(request), full_(full), gaps_(gaps), result_(result),
        backcast_(backcast), forecast_(forecast) {}

  // The failed: stage/round of the last calc position (entry-point use).
  const std::string& stage() const { return stage_; }
  int round() const { return round_; }

  void run(bool fixed_structure, bool calendar, const detail::MissingAirlineFit* missing) {
    if (!request_.preprocessing) {
      stage_ = "x11";
      result_.log = request_.mode == X11DecompositionMode::multiplicative ||
                    request_.mode == X11DecompositionMode::log_additive;
      result_.estimation_status = "disabled";
      compose(nullptr);
      return;
    }
    result_.excluded_observations = full_.input.size() - request_.input.size();
    transitory_rate_ = transitory_change_rate(request_.frequency,
                                             request_.tcrate);
    y_ = request_.input;  // the level domain; log below if chosen
    for (const auto& column : request_.trading_day_columns) {
      auto begin = column.begin() + backcast_;
      custom_days_.emplace_back(begin, begin + y_.size());
    }
    for (const auto& reg : request_.regressors) {
      auto begin = reg.values.begin() + backcast_;
      if (reg.fixed) {
        if (fixed_effect_.empty()) fixed_effect_.resize(y_.size());
        for (std::size_t i = 0; i < y_.size(); ++i)
          fixed_effect_[i] += *reg.fixed * begin[i];
      } else {
        external_columns_.emplace_back(begin, begin + y_.size());
      }
    }

    // (init) the X13ModelBuilder airline start + the critical-value rule
    // (process(): va0 = options.va > 0 ? va : X13Utility.calcCv(n)).
    model_.desc = Description{};  // log=false, mean=false, (0,1,1)(0,1,1)
    model_.fixed_effects_active = fixed_structure;
    result_.monthly_tc_rate = request_.tcrate;
    result_.fixed_parameter_count = static_cast<int>(std::count_if(
        request_.fixed_coefficients.begin(), request_.fixed_coefficients.end(),
        [](const auto& value) { return value.has_value(); }));
    if (request_.fixed_orders) {
      auto& desc = model_.desc;
      const auto& orders = *request_.fixed_orders;
      desc.p = orders[0]; desc.d = orders[1]; desc.q = orders[2];
      desc.bp = orders[3]; desc.bd = orders[4]; desc.bq = orders[5];
    }
    model_.desc.mean = request_.initial_mean;
    easter_duration_ = request_.initial_easter_duration;
    for (const auto& effect : request_.specified_outliers) {
      model_.desc.variables.push_back(make_outlier(effect.first, effect.second));
    }
    // Stock RSA0 goes straight from the fixed airline description to the
    // final estimator. Its outlier factory list and regression design are empty.
    if (fixed_structure && !request_.fixed_orders && !request_.outliers_used) {
      stage_ = "final estimation";
      if (missing) {
        Estimation fit;
        fit.coefficients[1] = {missing->theta};
        fit.coefficients[3] = {missing->btheta};
        fit.log_likelihood = missing->log_likelihood;
        fit.status = missing->status;
        model_.estimation = std::move(fit);
      } else {
        estimate_final_parameters();
      }
      stage_ = "final";
      build_result(true, missing);
      return;
    }

    pcr_ = request_.ljung_box_limit;  // clear(): pcr = options.ljungBoxLimit
    // X13Utility.calcCv uses the full observed domain, even when the
    // likelihood and outlier search are restricted to a subdomain.
    va0_ = request_.va > 0. ? request_.va : default_critical_value(full_.input.size());
    curva_ = va0_;
    need_outliers_ = request_.outliers_used;
    need_auto_modelling_ = !fixed_structure;
    {
      AutoDecisionRecord entry;
      entry.stage = "init";
      entry.scalars = {{"curva", curva_},
                       {"pcr", pcr_},
                       {"n", static_cast<double>(y_.size())}};
      entry.notes = {request_.va > 0. ? "curva=va" : "curva=calcCv(n)",
                     "airline start (0,1,1)(0,1,1), mean off"};
      result_.chain.push_back(std::move(entry));
    }

    stage_ = "transformation";
    if (request_.fixed_log.has_value()) {
      model_.desc.log = *request_.fixed_log;
      if (model_.desc.log && std::any_of(y_.begin(), y_.end(), [](double v) { return v <= 0.; }))
        throw std::runtime_error("log transformation requires strictly positive observations");
      td_landed_ = !compare_days() && (request_.automatic_trading_days || request_.retain_trading_days);
      // On a forced log transformation the airline response was built
      // before calendar testing. Leap-year adjustment first enters the
      // with-TD model in the AIC test, never its no-TD counterpart.
      td_preadjust_ = td_landed_ && td_fork_preadjusts() &&
          (request_.retain_trading_days || fixed_effect_.empty() || fixed_structure);
      if (!td_landed_ && model_.desc.log && request_.period_adjustment) td_preadjust_ = true;
      td_lp_column_ = td_landed_ && request_.td_leap_year && !td_preadjust_;
      apply_td_state();
    } else if (calendar) {
      const auto scale = x13_rsa2c_scale(y_, request_.first_year, start_month(), request_.frequency);
      auto compared = x13_rsa2c_calendar_test(y_, request_.first_year, start_month(), scale.log, request_.frequency);
      model_.desc.log = scale.log;
      calendar_ = compared.selected;
      y_ = std::move(compared.transformed);
      fill_calendar_design();
      auto best = std::min_element(compared.easter.begin(), compared.easter.end(),
          [](const auto& left, const auto& right) { return left.aicc < right.aicc; });
      Estimation retained{};
      retained.coefficients[1] = {best->ma[0]};
      retained.coefficients[3] = {best->ma[1]};
      retained.log_likelihood = best->log_likelihood;
      retained.status = "available";
      model_.estimation = retained;
      model_.last_coefficients = retained.coefficients;
      model_.has_coefficients = true;
      calendar_adjustment_ = best->transformation_adjustment;
      unadjusted_jacobian_ = compared.trading_days[0].transformation_adjustment;
    } else {
      transformation_prepass();
    }

    // The regAIC calendar step (JVM regAIC, calc offsets 121-126): the ATD
    // firing right after the log-level test, then the easter battery (the
    // two IRegressionModule tests, in that order), before the initial mean
    // test. The stock RSA2c prepass above includes its own ATD/easter tests.
    if ((compare_days() || request_.automatic_trading_days) && !calendar_) run_atd("atd0", 0);
    if (request_.use_easter_detection && !calendar_) run_eas("eas0", 0);

    stage_ = "meantest";
    // The stock RSA2c prepass above includes the two regAIC tests.
    check_mu(kCheckMuCalc, "meantest0", 0, nullptr);

    if (need_outliers_) {
      stage_ = "outliers";
      const bool changed =
          process_outliers(curva_, 0, "outliers0", nullptr);
      // A changed outlier set invalidates its fit. Java re-estimates it
      // before testing the mean and calendar regressors in regressionTest0.
      if (changed) {
        stage_ = "estimation";
        estimate_if_needed();
        stage_ = "regtest";
        run_regtest(request_.mean_test_initial, "regtest0", 0);
      }
    }

    if (fixed_structure) {
      stage_ = "final estimation";
      estimate_final_parameters();
      stage_ = "final";
      build_result(true);
      return;
    }
    stage_ = "estimation";
    estimate_if_needed();
    reference_ = snapshot_reference();
    stage_ = "accept";
    accept_refresh("accept0", 0, nullptr);
    const bool accepted_airline = last_accept_ && last_accept_->accepted;

    if (!(request_.accept_airline && accepted_airline)) {
      loop_ = 1;
      for (int round = 1; round <= kMaxRounds; ++round) {
        round_ = round;
        stage_ = "round";
        if (calc_round(round)) {
          break;  // the cascade ended the loop
        }
      }
    }

    stage_ = "final";
    build_result();
  }

 private:
  // ---- chain plumbing -------------------------------------------------------

  // Chain entries are appended by value (references into result_.chain must
  // never be held across appends: the vector reallocates).
  void push(AutoDecisionRecord entry) {
    result_.chain.push_back(std::move(entry));
  }

  // The JVM reference copy (RegSarimaModelling.copyOf): the description -
  // including the ATD calendar state - and the retained estimation.
  std::unique_ptr<Modelling> snapshot_reference() {
    auto snapshot = std::make_unique<Modelling>(model_);
    snapshot->td_landed = td_landed_;
    snapshot->td_lp_column = td_lp_column_;
    snapshot->td_preadjust = td_preadjust_;
    snapshot->easter_duration = easter_duration_;
    return snapshot;
  }

  // Rebuild the working data and the design calendar columns from the live
  // td state (the JVM recomputes transformData from the description on every
  // setup, so the data is a pure function of the state), then append the
  // landed easter column (stage 2 — the sortedVariables bucket after
  // days-related).
  void apply_td_state() {
    td_factors_.clear();
    y_ = request_.input;
    if (td_preadjust_) {
      td_factors_ = period_factors(length_adjustment(), td_domain(), false);
      for (std::size_t i = 0; i < y_.size(); ++i)
        y_[i] = detail::fdlibm_log(y_[i] * td_factors_[i]);
    } else if (model_.desc.log) {
      for (auto& value : y_) value = detail::fdlibm_log(value);
    }
    remove_fixed_effects();
    fill_td_design(td_landed_);
    if (easter_duration_) calendar_columns_.push_back(make_easter_column(easter_duration_));
  }

  // ---- the working data ------------------------------------------------------

  std::vector<double> y_;  // the transformed (level or log) working series
  double transitory_rate_ = 0.;

  std::optional<X13Rsa2cCalendar> calendar_;
  std::vector<std::vector<double>> calendar_columns_;
  std::vector<std::vector<double>> external_columns_;
  std::vector<double> fixed_effect_;

  void rebuild_response() {
    if (model_.fixed_effects_active || fixed_effect_.empty()) return;
    model_.fixed_effects_active = true;
    apply_td_state();
  }
  void remove_fixed_effects(bool rebuild = false) {
    if (!model_.fixed_effects_active && !rebuild) return;
    for (std::size_t i = 0; i < fixed_effect_.size(); ++i) y_[i] -= fixed_effect_[i];
  }
  OutlierWorkCache outlier_work_;
  double calendar_adjustment_ = 0, unadjusted_jacobian_ = 0;

  // ---- the CEDM ATD machine (21-I stage 1) -----------------------------------
  // The live description's calendar state: the "td" variable and, per the LoP
  // fork (CalendarEffectsDetectionModule.test offsets 108-162), the "lp"
  // column or the length-of-period preadjustment folded into y_. Mutually
  // exclusive with the stock calendar_ (automatic TD requests never reach the
  // stock prepass). sortVariables pins the merged design order: mean, days-
  // related (td, lp), outliers (ami sorted) - so the td/lp columns enter
  // calendar_columns_ ahead of the outlier columns, as build_design already
  // lays out.
  bool td_landed_ = false, td_lp_column_ = false, td_preadjust_ = false;
  std::vector<double> td_factors_;  // the preadjust arm's leap factors

  // The EasterDetectionModule battery (21-I stage 2). The live description's
  // easter state: the sortedVariables order puts the moving-holiday bucket
  // AFTER the days-related one, so the landed easter column enters
  // calendar_columns_ behind the td/lp columns and ahead of the outliers.
  // 0 = no easter variable landed.
  int easter_duration_ = 0;
  std::vector<double> make_easter_column(int duration) const {
    return holiday_column(duration, request_.julian_easter, td_domain());
  }

  day_clustering td_clustering() const {
    return static_cast<day_clustering>(model_.selected_clustering >= 0 ?
        model_.selected_clustering : request_.td_clustering);
  }
  int start_month() const {
    return (request_.first_period - 1) * (12 / request_.frequency) + 1;
  }
  calendar_domain td_domain() const {
    return {request_.first_year, start_month(), request_.frequency,
            static_cast<int>(request_.input.size())};
  }
  // The LoP variable is live when the td spec carries LeapYear; the fork
  // preadjusts (log && autoAdjust) and otherwise adds the lp column.
  bool length_adjustment() const {
    return td_landed_ ? request_.td_length_of_period : request_.period_adjustment == 2;
  }
  calendar_lop lp_type() const {
    return request_.td_length_of_period ? calendar_lop::length_of_period : calendar_lop::leap_year;
  }
  bool td_fork_preadjusts() const {
    return request_.td_leap_year && request_.td_auto_adjust && model_.desc.log;
  }
  std::vector<std::vector<double>> custom_days_;
  std::vector<std::vector<double>> td_columns() const {
    if (request_.stock_day) return stock_trading_days(request_.stock_day, td_domain());
    return custom_days_.empty() ? trading_days_contrast(td_clustering(), td_domain()) : custom_days_;
  }
  std::size_t td_dim() const {
    return td_columns().size();
  }
  bool compare_days() const {
    return request_.calendar_test != X13AutomaticRequest::CalendarTest::standard;
  }
  // An explicitly log-adjusted initial description already carries the
  // LP regressor. It precedes the replacement TD block and leaves with it.
  bool leading_lp() const {
    return request_.fixed_log.value_or(false) && request_.period_adjustment &&
           request_.automatic_trading_days && request_.td_auto_adjust &&
           request_.td_leap_year && !compare_days();
  }
  void fill_td_design(bool with_td) {
    calendar_columns_.clear();
    if (with_td && leading_lp())
      calendar_columns_.push_back(length_of_period_column(lp_type(), td_domain()));
    if (with_td)
      for (auto& column : td_columns())
        calendar_columns_.push_back(std::move(column));
    if (compare_days() ? td_lp_column_ : with_td && request_.td_leap_year && !td_fork_preadjusts())
      calendar_columns_.push_back(
          length_of_period_column(lp_type(), td_domain()));
  }

  void fill_calendar_design() {
    calendar_columns_ = x13_rsa2c_calendar_columns(*calendar_, model_.desc.log,
        td_domain());
  }

  std::vector<std::string> calendar_names() const {
    std::vector<std::string> names;
    if (calendar_->working_days) {
      names.push_back("td");
      if (!model_.desc.log) names.push_back("lp");
    }
    if (calendar_->easter_duration) names.push_back("easter");
    return names;
  }

  // Whether the retained estimation was fitted with the mean column in the
  // design. The transformation prepass retains the CHOSEN-branch estimation,
  // which is always a mean-free fit; a mean-on description paired with it is
  // design-mismatched (JVM estimate-if-needed semantics re-fit before the
  // mean controller reads the cl statistics).
  bool estimation_has_mean_ = false;

  // The JVM differenced-model surface (RegArmaModel.of, current jar, probed
  // 21-H.1): the response is the unit-root-filtered series and the mean is a
  // GRIFFIES mean - the differenced design's FIRST column carries raw 1.0
  // (bytecode 328-342/421-435: isMean() writes iterator.next().set(1.0)
  // ahead of the BackFilter.apply of every X column). The Kalos estimation
  // and profile units take this surface as the pre-differenced mode (d = 0,
  // spec_d/spec_bd carry the spec differencing); a constant on the raw
  // domain would difference to zero for an integrated model.
  std::vector<double> yd_;   // the differenced response (n - d - 12*bd rows)
  std::vector<double> yd_filter_;  // (1 - B)^d (1 - B^12)^bd, ascending

  void ensure_domain() {
    yd_filter_ = detail::pinned_differencing_polynomial(
        request_.frequency, model_.desc.d, model_.desc.bd);
    yd_ = (model_.desc.d == 0 && model_.desc.bd == 0)
              ? y_
              : detail::pinned_backfilter_apply(yd_filter_, y_);
  }

  std::vector<double> diff_column(std::vector<double> column) const {
    if (model_.desc.d == 0 && model_.desc.bd == 0) {
      return column;
    }
    return detail::pinned_backfilter_apply(yd_filter_, column);
  }

  std::vector<double> indicator(std::size_t index) const {
    std::vector<double> column(y_.size());
    // RegArmaModel writes the reversed differencing polynomial directly
    // into the indicator column. With an odd number of difference factors
    // that is the negative of BackFilter.apply(indicator).
    column.at(index) = (model_.desc.d + model_.desc.bd) % 2 ? -1. : 1.;
    return column;
  }

  // Missing values are nuisance coordinates. Report only ordinary
  // coefficients to the mean and calendar tests, retaining corrections
  // for the linearized series passed to automatic model identification.
  RegressionLikelihood regression_terms(RegressionLikelihood fit) {
    if (gaps_.empty() || fit.status != "available") return fit;
    const auto m = gaps_.size(), n = fit.coefficients.size();
    if (n < m || fit.unscaled_covariance.size() != n * n || fit.finite_count <= m)
      throw std::runtime_error("invalid regression profile for incomplete observations");
    corrections_.assign(fit.coefficients.begin(), fit.coefficients.begin() + m);
    fit.coefficients.erase(fit.coefficients.begin(), fit.coefficients.begin() + m);
    std::vector<double> covariance;
    for (std::size_t i = m; i < n; ++i)
      for (std::size_t j = m; j < n; ++j)
        covariance.push_back(fit.unscaled_covariance[i * n + j]);
    fit.unscaled_covariance = std::move(covariance);
    fit.finite_count -= m;
    fit.profiled_variance = fit.sum_squared_standardized / fit.finite_count;
    return fit;
  }

  OutlierVariable make_outlier(OutlierType type, std::size_t position) const {
    return {type, position, monthly_outlier_name(type,
        (position + request_.first_period - 1) * (12 / request_.frequency),
        request_.first_year, 1), outlier_effect(type)};
  }

  // Specified variables form the leading block of the outlier design.
  std::size_t specified_count() const { return request_.specified_outliers.size(); }
  void remove_automatic_outliers() {
    if (model_.desc.variables.size() > specified_count()) {
      model_.desc.variables.resize(specified_count());
      clear_estimation();
    }
  }

  std::vector<double> outlier_column(const OutlierVariable& variable) const {
    std::vector<double> column(y_.size(), 0.);
    fill_outlier_column(variable.type, variable.position, request_.frequency,
                        transitory_rate_, column);
    return column;
  }

  // The design (mean column first, then one column per ami outlier in model
  // order). All coefficients free.
  RegressionDesign build_design(
      const std::vector<OutlierVariable>* variables = nullptr) {
    ensure_domain();
    const std::vector<OutlierVariable>* set =
        variables != nullptr ? variables : &model_.desc.variables;
    const std::size_t n = yd_.size();
    RegressionDesign design;
    std::vector<std::vector<double>> columns;
    for (auto index : gaps_) columns.push_back(diff_column(indicator(index)));
    if (model_.desc.mean) {
      columns.emplace_back(n, 1.);  // the Griffies mean column (raw ones)
    }
    for (const auto& col : external_columns_) columns.push_back(diff_column(col));
    for (const auto& col : calendar_columns_) columns.push_back(diff_column(col));
    for (const OutlierVariable& variable : *set) {
      columns.push_back(diff_column(outlier_column(variable)));
    }
    design.columns = columns.size();
    design.values.assign(design.columns * n, 0.);
    design.coefficients.assign(design.columns, 0.);
    design.fixed.assign(design.columns, 0);
    for (std::size_t j = 0; j < columns.size(); ++j) {
      for (std::size_t i = 0; i < n; ++i) {
        design.values[j * n + i] = columns[j][i];
      }
    }
    return design;
  }

  // Calendar and outlier regressors on the original series domain.
  RegressionDesign build_raw_design() const {
    const std::size_t n = y_.size();
    RegressionDesign design;
    auto columns = external_columns_;
    columns.insert(columns.end(), calendar_columns_.begin(), calendar_columns_.end());
    for (const OutlierVariable& variable : model_.desc.variables) {
      columns.push_back(outlier_column(variable));
    }
    design.columns = columns.size();
    design.values.assign(design.columns * n, 0.);
    design.coefficients.assign(design.columns, 0.);
    design.fixed.assign(design.columns, 0);
    for (std::size_t j = 0; j < columns.size(); ++j) {
      for (std::size_t i = 0; i < n; ++i) {
        design.values[j * n + i] = columns[j][i];
      }
    }
    return design;
  }

  // The base estimation request over the current design (the JVM
  // differenced-model surface): the series carries the filtered response and
  // the design the differenced-domain columns, the differencing travels in
  // spec_d/spec_bd (the estimation units' pre-differenced mode).
  void constrain_coefficients(SarimaEstimationRequest& fit) const {
    if (request_.fixed_coefficients.empty()) return;
    std::size_t offset = 0;
    for (std::size_t b = 0; b < fit.blocks.size(); ++b) {
      auto& block = fit.blocks[b];
      for (std::size_t j = 0; j < block.initial.size(); ++j) {
        const auto value = request_.fixed_coefficients.at(offset++);
        if (value) {
          block.initial[j] = (b == 0 || b == 2) ? -*value : *value;
          block.fixed[j] = 1;
        }
      }
    }
  }

  SarimaEstimationRequest base_request(
      double eps, EstimationStartingPoint start, bool fast_derivatives,
      const RegressionDesign* design = nullptr) {
    ensure_domain();
    SarimaEstimationRequest out;
    out.series.values = yd_;
    out.series.missing.assign(yd_.size(), 0);
    out.design = design != nullptr ? *design : build_design();
    out.missing_columns = gaps_.size();
    out.blocks[0].initial.assign(static_cast<std::size_t>(model_.desc.p), 0.);
    out.blocks[1].initial.assign(static_cast<std::size_t>(model_.desc.q), 0.);
    out.blocks[2].initial.assign(static_cast<std::size_t>(model_.desc.bp), 0.);
    out.blocks[3].initial.assign(static_cast<std::size_t>(model_.desc.bq), 0.);
    for (auto& block : out.blocks) {
      block.fixed.assign(block.initial.size(), 0);
    }
    constrain_coefficients(out);
    out.period = request_.frequency;
    out.d = 0;
    out.seasonal_d = 0;
    out.spec_d = model_.desc.d;
    out.spec_bd = model_.desc.bd;
    out.control.eps = eps;
    out.control.feps = kFeps;
    out.control.maximum_likelihood = true;
    out.control.unit_root_search = false;
    out.control.corrected_degrees_of_freedom = true;
    out.control.fast_derivatives = fast_derivatives;
    // With a partially fixed SARIMA, ModelDescription.estimate calls
    // optimize on the supplied model instead of initializing by HR. The
    // X-13 decoder resets the free part to the default SARIMA coefficients.
    out.control.starting_point = result_.fixed_parameter_count
        ? EstimationStartingPoint::Default : start;
    // CI-FDLIBM: the landing estimate runs on the transcribed JVM LM machine
    // (RegArmaSsqFunction + Levenberg-Marquardt, detail/ssq_levmar.hpp — the
    // same machine the differencing and initial-ARMA paths already replay
    // bit-exactly), superseding the Bfgs product default of maintainer
    // ruling #2. Rationale (measured 2026-11-21; contract "CI-FDLIBM routing"
    // section): with the transcendental surface pinned to the JVM's bytecode
    // semantics, Bfgs landing deterministically lands in a different basin
    // than the JVM's LM landing on the four knife-edge cases (8/36 out of the
    // 1e-2 coefficient band, worst-rel 0.0622 — the CI run-#17 signature,
    // machine-independent); on the LM machine the family collapses to 0 bad,
    // 15/36 bit-exact, worst-rel 5.75e-4, legacy suite 140/140, shim/hwcaps
    // invariant. The solver remains explicitly set — the "never implicit"
    // half of ruling #2 stands.
    out.control.solver = EstimationSolver::PinnedLevenbergMarquardt;
    return out;
  }

  // The scan builds candidate outlier columns on the original domain.
  SarimaEstimationRequest outlier_request() const {
    SarimaEstimationRequest out;
    out.series = make_series();
    out.design = build_raw_design();
    out.blocks[0].initial.assign(static_cast<std::size_t>(model_.desc.p), 0.);
    out.blocks[1].initial.assign(static_cast<std::size_t>(model_.desc.q), 0.);
    out.blocks[2].initial.assign(static_cast<std::size_t>(model_.desc.bp), 0.);
    out.blocks[3].initial.assign(static_cast<std::size_t>(model_.desc.bq), 0.);
    for (auto& block : out.blocks) {
      block.fixed.assign(block.initial.size(), 0);
    }
    constrain_coefficients(out);
    out.period = request_.frequency;
    out.d = model_.desc.d;
    out.seasonal_d = model_.desc.bd;
    // OutliersDetectionModule's GLS controls. The callbacks supply the start
    // and run a single pass, so the Multiple-start precision is unused.
    out.control = {1e-7, kFeps, true, false, true, true,
        EstimationStartingPoint::HannanRissanen, EstimationSolver::PinnedLevenbergMarquardt};
    if (model_.desc.mean) {
      // Invert the difference so the scan sees the same column of ones
      // as the differenced model used for estimation.
      const auto difference = detail::pinned_differencing_polynomial(
          out.period, out.d, out.seasonal_d);
      auto& design = out.design;
      design.values.insert(design.values.begin(), y_.size(), 0.);
      for (std::size_t t = difference.size() - 1; t < y_.size(); ++t) {
        double value = 1.;
        for (std::size_t lag = 1; lag < difference.size(); ++lag) {
          value -= difference[lag] * design.values[t - lag];
        }
        design.values[t] = value;
      }
      design.coefficients.insert(design.coefficients.begin(), 0.);
      design.fixed.insert(design.fixed.begin(), 0);
      ++design.columns;
    }
    out.missing_columns = gaps_.size();
    if (!gaps_.empty()) {
      auto& design = out.design;
      design.values.insert(design.values.begin(), y_.size() * gaps_.size(), 0.);
      for (std::size_t i = 0; i < gaps_.size(); ++i)
        design.values[i * y_.size() + gaps_[i]] = (model_.desc.d + model_.desc.bd) % 2 ? -1. : 1.;
      design.coefficients.insert(design.coefficients.begin(), gaps_.size(), 0.);
      design.fixed.insert(design.fixed.begin(), gaps_.size(), 0);
      design.columns += gaps_.size();
    }
    return out;
  }

  MaskedSeries make_series() const {
    MaskedSeries series;
    series.values = y_;
    series.missing.assign(y_.size(), 0);
    return series;
  }

  MaskedSeries make_differenced_series() {
    ensure_domain();
    MaskedSeries series;
    series.values = yd_;
    series.missing.assign(yd_.size(), 0);
    return series;
  }

  // ---- the retained candidate -------------------------------------------------

  // The row-1 kernel-round estimation (m.estimate(options.precision):
  // RegSarimaComputer HR start, PinnedLevenbergMarquardt per the contract
  // adapter row 1 — CI-FDLIBM ruling; the Bfgs default it replaced is
  // recorded in the contract's CI-FDLIBM section).
  void estimate_row1() {
    auto request =
        base_request(request_.precision, EstimationStartingPoint::HannanRissanen,
                     true);
    SarimaEstimationResult fit = estimate_sarima_fixed(request);
    Estimation estimation;
    estimation.coefficients = fit.coefficients;
    estimation.status = std::move(fit.status);
    estimation.log_likelihood = fit.log_likelihood;
    model_.last_coefficients = estimation.coefficients;
    model_.has_coefficients = true;
    model_.estimation = std::move(estimation);
    estimation_has_mean_ = model_.desc.mean;  // build_design carries the mean
  }

  void estimate_if_needed() {
    if (!model_.estimation) {
      estimate_row1();
    }
  }

  void clear_estimation() {
    model_.estimation.reset();
    estimation_has_mean_ = false;
  }

  // The retained candidate must exist wherever the JVM dereferences the
  // estimation (its NPE maps onto our failed: status).
  const Estimation& estimation_required() const {
    if (!model_.estimation) {
      throw std::runtime_error("estimation required but cleared");
    }
    return *model_.estimation;
  }

  // The G2 landing composition: the regression likelihood at the retained
  // ARMA candidate on the differenced-model surface (the 21-C sweep recipe,
  // basin-tier qualified; the Griffies mean column of ones is the JVM one).
  RegressionLikelihood landing_fit() {
    const Estimation& estimation = estimation_required();
    return regression_terms(sarima_regression_likelihood(
        make_differenced_series(), build_design(), estimation.coefficients[0],
        estimation.coefficients[1], estimation.coefficients[2],
        estimation.coefficients[3], request_.frequency, 0, 0));
  }

  // The concentrated-likelihood statistics view (RegressionTestStatistics)
  // at a likelihood: the dimension recovery follows the sweep recipe,
  // round(ssq / profiled variance), the finite count otherwise.
  static RegressionTestStatistics statistics_of(
      const RegressionLikelihood& fit) {
    RegressionTestStatistics statistics;
    statistics.coefficients = fit.coefficients;
    statistics.unscaled_covariance = fit.unscaled_covariance;  // symmetric
    statistics.ssq = fit.sum_squared_standardized;
    int dim = 0;
    if (std::isfinite(fit.profiled_variance) && fit.profiled_variance > 0. &&
        std::isfinite(fit.sum_squared_standardized)) {
      const double rounded =
          std::round(fit.sum_squared_standardized / fit.profiled_variance);
      if (rounded >= 0. && rounded <= static_cast<double>(fit.finite_count)) {
        dim = static_cast<int>(rounded);
      }
    }
    if (dim <= 0) {
      dim = static_cast<int>(fit.finite_count);
    }
    statistics.dim = dim;
    return statistics;
  }

  RegressionTestStatistics landing_statistics() {
    RegressionLikelihood fit = landing_fit();
    if (fit.status != "available") {
      throw std::runtime_error("landing likelihood unavailable: " +
                               fit.status);
    }
    return statistics_of(fit);
  }

  // ---- the pre-round machines --------------------------------------------------

  // LogLevelModule.process: the 21-B decision; the CHOSEN branch estimation
  // is retained in the modelling (pinning note 12.8).
  void transformation_prepass() {
    SarimaEstimationRequest branch;
    branch.series.values = request_.input;  // the LEVEL data; the unit
                                            // builds the log twin
    branch.series.missing.assign(request_.input.size(), 0);
    branch.design.columns = 0;
    branch.blocks[0].initial.assign(model_.desc.p, 0.);
    branch.blocks[1].initial.assign(model_.desc.q, 0.);
    branch.blocks[2].initial.assign(model_.desc.bp, 0.);
    branch.blocks[3].initial.assign(model_.desc.bq, 0.);
    for (auto& block : branch.blocks) {
      block.fixed.assign(block.initial.size(), 0);
    }
    constrain_coefficients(branch);
    branch.period = request_.frequency;
    branch.d = model_.desc.d;
    branch.seasonal_d = model_.desc.bd;
    branch.control.eps = request_.precision;  // readTransformation 1e-7
    branch.control.feps = kFeps;
    branch.control.maximum_likelihood = true;
    branch.control.unit_root_search = false;
    branch.control.corrected_degrees_of_freedom = true;
    branch.control.fast_derivatives = true;
    branch.control.starting_point = EstimationStartingPoint::Multiple;
    branch.control.solver = EstimationSolver::PinnedLevenbergMarquardt;

    TransformationDecisionRequest decision_request;
    decision_request.branch = std::move(branch);
    decision_request.aicc_log_correction = request_.aicc_log_correction;
    decision_request.fixed_effect = fixed_effect_;
    decision_request.initial_level_transformed = !model_.fixed_effects_active;
    decision_request.branch.missing_columns = gaps_.size();
    for (auto i : gaps_) {
      decision_request.level_columns.push_back(indicator(i));
      decision_request.log_columns.push_back(indicator(i));
    }
    for (const auto& column : external_columns_) {
      decision_request.level_columns.push_back(column);
      decision_request.log_columns.push_back(column);
    }
    if (!compare_days() && (request_.automatic_trading_days || request_.retain_trading_days)) {
      // The spec td/lp variables are in the initial description
      // (X13SpecDecoder) and readTransformation hands the module
      // preadjust = autoAdjust ? lp : None: the level branch carries
      // [td, lp], the log branch drops lp and (under the preadjustment)
      // estimates on the length-of-period adjusted data.
      for (const auto& column : td_columns()) {
        decision_request.level_columns.push_back(column);
        decision_request.log_columns.push_back(column);
      }
      if (request_.td_leap_year) {
        decision_request.level_columns.push_back(
            length_of_period_column(lp_type(), td_domain()));
        if (request_.td_auto_adjust) {
          decision_request.log_preadjust_factors =
              period_factors(request_.td_length_of_period, td_domain(), false);
        } else {
          decision_request.log_columns.push_back(
              length_of_period_column(lp_type(), td_domain()));
        }
      }
    }
    if (easter_duration_) {
      decision_request.level_columns.push_back(make_easter_column(easter_duration_));
      decision_request.log_columns.push_back(decision_request.level_columns.back());
    }
    for (const auto& variable : model_.desc.variables) {
      decision_request.level_columns.push_back(outlier_column(variable));
      decision_request.log_columns.push_back(decision_request.level_columns.back());
    }
    if (request_.period_adjustment && decision_request.log_preadjust_factors.empty())
      decision_request.log_preadjust_factors = period_factors(request_.period_adjustment == 2, td_domain(), false);
    // LogLevelModule.outliers adds temporary AO and zero-ended LS columns
    // to both branches. It runs the airline fast detector on levels, even
    // when the subsequent fit uses different orders or outlier factories.
    std::size_t temporary = 0;
    if (request_.robust_transform &&
        std::all_of(y_.begin(), y_.end(), [](double value) { return value > 0.; })) {
      TramoOutlierScanRequest scan{};
      scan.y = y_;
      if (model_.fixed_effects_active && !fixed_effect_.empty())
        for (std::size_t i = 0; i < scan.y.size(); ++i) scan.y[i] -= fixed_effect_[i];
      scan.frequency = request_.frequency;
      scan.d = scan.bd = scan.q = scan.bq = 1;
      scan.ao = scan.ls = scan.robust_transform = true;
      scan.tc_rate = 0.7;
      scan.cv = 5.;
      scan.precision = 1e-3;
      // The fast detector constructor crosses the builder's two caps.
      scan.max_round = 15;
      scan.max_outliers = 20;
      scan.upper_bound = static_cast<int>(scan.y.size());
      scan.calendar_regressors = decision_request.level_columns;
      const auto detected = tramo_outlier_rounds(scan);
      if (detected.status == TramoOutlierRoundsResult::Status::Ok) {
        for (const auto& pair : detected.outliers) {
          std::vector<double> column(y_.size());
          fill_outlier_column(static_cast<OutlierType>(pair[1]), pair[0],
                              request_.frequency, scan.tc_rate, column);
          decision_request.level_columns.push_back(column);
          decision_request.log_columns.push_back(std::move(column));
          ++temporary;
        }
      }
    }
    TransformationDecisionResult decision =
        decide_transformation(decision_request);

    AutoDecisionRecord entry;
    entry.stage = "transformation";
    entry.scalars = {{"log_chosen", decision.log_chosen ? 1. : 0.},
                     {"aicc_level", decision.aicc_level},
                     {"aicc_log", decision.aicc_log}};
    entry.notes = {decision.outcome};
    if (request_.robust_transform)
      entry.scalars.emplace_back("temporary_outliers", static_cast<double>(temporary));
    entry.transformation = decision;
    push(std::move(entry));

    if (decision.outcome == "decided") {
      const TransformationBranchReport& chosen =
          decision.log_chosen ? decision.log : decision.level;
      if (decision.log_chosen) {
        model_.fixed_effects_active = true;
        model_.desc.log = true;
        y_.clear();
        y_.reserve(request_.input.size());
        for (const double value : request_.input) {
          y_.push_back(detail::fdlibm_log(value));  // decided-log implies all > 0
        }
      }
      // Removing the temporary regressors also invalidates the branch fit.
      if (chosen.available && !model_.desc.mean && temporary == 0) {
        Estimation estimation;
        estimation.coefficients = chosen.estimation.coefficients;
        estimation.status = chosen.estimation.status;
        estimation.log_likelihood = chosen.log_likelihood;
        model_.last_coefficients = estimation.coefficients;
        model_.has_coefficients = true;
        model_.estimation = std::move(estimation);
        estimation_has_mean_ = false;  // the branch fit is always mean-free
      }
    }
    if (request_.automatic_trading_days || request_.retain_trading_days || easter_duration_ || !fixed_effect_.empty() || request_.period_adjustment) {
      // The description carries the spec td/lp variables from the start (the
      // CEDM at atd0 only re-tests them): the forked log mode keeps the
      // preadjustment the log module chose, every other mode carries the lp
      // column (LogLevelModule offsets 146-162 with the decoder's preadjust).
      model_.desc.log = decision.log_chosen;
      td_landed_ = !compare_days() && (request_.automatic_trading_days || request_.retain_trading_days);
      td_preadjust_ = td_landed_ && decision.log_chosen && request_.td_auto_adjust &&
          request_.td_leap_year;
      if (!td_landed_ && model_.desc.log && request_.period_adjustment) td_preadjust_ = true;
      td_lp_column_ = td_landed_ && request_.td_leap_year && !td_preadjust_;
      apply_td_state();
    }
  }

  // checkMu(m, cval): MeanController(cval).test(m) through the 21-G unit.
  // With the mean off the machine estimates the mean-added trial at
  // mean_precision (the row-3 recipe); with the mean on it reads the
  // CURRENT estimation's cl.
  bool check_mu(double cval, const char* tag, int round, const char* note) {
    if (!request_.check_mu) {
      return false;  // Unchanged, the machine never runs
    }
    MeanControllerRequest controller;
    if (model_.desc.mean && model_.estimation && estimation_has_mean_) {
      // JVM checkMu reads the CURRENT estimation's cl. The retained
      // estimation exists exactly where the landing composition is
      // 21-G-qualified to reproduce it (redoEstimation's checkMu(1.6),
      // the final mean rule); elsewhere — the round-0 test precedes the
      // first estimate — the JVM's "current estimation" is the mean-included
      // differenced-design fit, which the mean-on landing surface cannot
      // express (the Griffies column is inexpressible there).
      controller.statistics = landing_statistics();
    } else {
      // RegArimaUtility.processor(true, 1e-5) on the mean-added
      // description: a trial estimation with the mean column forced on.
      const bool mean_before = model_.desc.mean;
      model_.desc.mean = true;
      RegressionDesign trial_design = build_design();
      model_.desc.mean = mean_before;
      auto trial = base_request(request_.mean_precision,
                                EstimationStartingPoint::Multiple, true,
                                &trial_design);
      SarimaEstimationResult fit = estimate_sarima_fixed(trial);
      RegressionLikelihood likelihood = sarima_regression_likelihood(
          make_differenced_series(), trial_design, fit.coefficients[0],
          fit.coefficients[1], fit.coefficients[2], fit.coefficients[3],
          request_.frequency, 0, 0);
      if (likelihood.status != "available") {
        throw std::runtime_error("mean-added trial likelihood unavailable: " +
                                 likelihood.status);
      }
      controller.statistics = statistics_of(regression_terms(std::move(likelihood)));
    }
    controller.mean = model_.desc.mean;
    controller.cval = cval;
    MeanControllerResult controller_result = run_mean_controller(controller);
    if (controller_result.changed) {
      model_.desc.mean = controller_result.mean;
      clear_estimation();
    } else if (model_.desc.mean && !estimation_has_mean_) {
      // The mean stayed on and the retained estimation is design-mismatched
      // (mean-free branch fit): the JVM's estimate-if-needed re-fit replaced
      // it before the machine read the cl; drop the stale carrier so the
      // next estimate_if_needed rebuilds the current-design estimation.
      clear_estimation();
    }
    AutoDecisionRecord entry;
    entry.stage = tag;
    entry.round = round;
    entry.scalars = {{"cval", cval},
                     {"tstat", controller_result.tstat},
                     {"mean_after", controller_result.mean ? 1. : 0.},
                     {"changed", controller_result.changed ? 1. : 0.}};
    if (note != nullptr) {
      entry.notes = {note};
    }
    entry.mean = controller_result;
    push(std::move(entry));
    return controller_result.changed;
  }

  // ---- the outlier machine ---------------------------------------------------

  bool process_outliers(double cv, int round, const char* tag,
                        const char* note) {
    if (!request_.outliers_used) {
      return false;
    }
    OutlierScoringRequest scoring;
    scoring.base = outlier_request();
    // The pinned ODM chain estimates first when the model holds no
    // estimation (mod.estimate before the detector reads estimation.getArima()),
    // so the whitening parameters are the RETAINED estimation - never the
    // spec-change-surviving desc.arima() carrier (which may carry stale
    // block shapes after a refinement changed the orders).
    estimate_if_needed();
    scoring.initial_coefficients = estimation_required().coefficients;
    scoring.types = request_.outlier_types;
    scoring.critical_value = cv;
    scoring.transitory_rate = transitory_rate_;
    scoring.lower_bound = 0;
    scoring.upper_bound = y_.size();
    if (request_.outlier_span) {
      scoring.lower_bound = static_cast<std::size_t>(request_.outlier_span->first);
      scoring.upper_bound = static_cast<std::size_t>(request_.outlier_span->second) + 1;
    }
    scoring.max_round = request_.outlier_max_round;
    scoring.max_outliers = request_.outlier_max_outliers;

    outlier_work_.prepare(scoring.base);
    const auto estimate = [&](const SarimaEstimationRequest& candidate,
                              const Interrupt& interrupt) {
      if (const auto* hit = outlier_work_.find(candidate.design)) {
        if (interrupt) interrupt();
        return *hit;
      }
      auto fit = estimate_outlier_model(candidate, nullptr, interrupt);
      outlier_work_.remember(candidate.design, fit);
      return fit;
    };
    const auto optimize = [](const SarimaEstimationRequest& candidate,
                             const std::array<std::vector<double>, 4>& start,
                             const Interrupt& interrupt) {
      return estimate_outlier_model(candidate, &start, interrupt);
    };
    std::vector<OutlierDecision> seeded;
    seeded.reserve(model_.desc.variables.size());
    const double unknown = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t i = specified_count(); i < model_.desc.variables.size(); ++i) {
      const auto& variable = model_.desc.variables[i];
      seeded.push_back({variable.position, variable.type, unknown, unknown});
    }
    OutlierScoringResult outcome =
        outlier_detail::detect_outliers_with_scan(scoring, estimate, optimize,
            [&](const OutlierScanRequest& scan, const Interrupt& interrupt) {
              if (!specified_count() && request_.fixed_outliers.empty() && gaps_.empty())
                return outlier_work_.scan(scan, interrupt);
              auto restricted = scan;
              for (auto index : gaps_)
                for (std::size_t t = 0; t < scan.types.size(); ++t)
                  restricted.excluded[index + t * y_.size()] = 1;
              for (const auto* terms : {&request_.specified_outliers, &request_.fixed_outliers}) {
                for (const auto& effect : *terms) {
                  auto it = std::find(scan.types.begin(), scan.types.end(), effect.first);
                  if (it != scan.types.end())
                    restricted.excluded[effect.second + (it - scan.types.begin()) * y_.size()] = 1;
                }
              }
              return outlier_work_.scan(restricted, interrupt);
            }, {}, seeded);

    const bool changed = outcome.changed;
    if (changed) {
      // ODM.process's Changed path: remove all ami outliers, re-add the
      // selected set with the pinned attributes, clearEstimation.
      model_.desc.variables.resize(specified_count());
      for (const auto& decision : outcome.outliers)
        model_.desc.variables.push_back(make_outlier(decision.type, decision.position));
      // The model description stores automatic outliers in date order.
      std::stable_sort(model_.desc.variables.begin() + specified_count(), model_.desc.variables.end(),
          [](const OutlierVariable& a, const OutlierVariable& b) {
            return a.position < b.position;
          });
      clear_estimation();
    }
    AutoDecisionRecord entry;
    entry.stage = tag;
    entry.round = round;
    entry.scalars = {
        {"cv", cv},
        {"changed", changed ? 1. : 0.},
        {"n_outliers", static_cast<double>(outcome.outliers.size())},
        {"rounds", static_cast<double>(outcome.rounds)}};
    entry.notes = {outcome.stop_reason};
    if (note != nullptr) {
      entry.notes.push_back(note);
    }
    entry.outliers = std::move(outcome);
    push(std::move(entry));
    return changed;
  }

  // GlsSarimaComputer runs one LM pass on the differenced RegArmaModel.
  // Forward adds start cold. Verification after a deletion starts from
  // the incumbent fit.
  static OutlierEstimation estimate_outlier_model(
      const SarimaEstimationRequest& raw,
      const std::array<std::vector<double>, 4>* incumbent,
      const Interrupt& interrupt) {
    const auto difference = detail::pinned_differencing_polynomial(
        raw.period, raw.d, raw.seasonal_d);
    auto estimate_request = raw;
    estimate_request.series.values =
        detail::pinned_backfilter_apply(difference, raw.series.values);
    estimate_request.series.missing.assign(estimate_request.series.values.size(), 0);
    estimate_request.d = 0;
    estimate_request.seasonal_d = 0;
    auto& design = estimate_request.design;
    design.values.clear();
    const std::size_t rows = raw.series.values.size();
    const std::size_t n = estimate_request.series.values.size();
    design.values.reserve(n * design.columns);
    std::vector<std::vector<double>> columns;
    columns.reserve(design.columns);
    for (std::size_t c = 0; c < design.columns; ++c) {
      const auto first = raw.design.values.begin() + c * rows;
      columns.push_back(detail::pinned_backfilter_apply(
          difference, std::vector<double>(first, first + rows)));
      design.values.insert(design.values.end(), columns.back().begin(), columns.back().end());
    }

    const auto p = raw.blocks[0].initial.size();
    const auto q = raw.blocks[1].initial.size();
    const auto bp = raw.blocks[2].initial.size();
    const auto bq = raw.blocks[3].initial.size();
    std::array<std::vector<double>, 4> start;
    if (incumbent) {
      start = *incumbent;
    } else if (p + q + bp + bq != 0) {
      const auto hr = hannan_rissanen_start(estimate_request.series.values, design,
          {static_cast<int>(p), static_cast<int>(bp), static_cast<int>(q),
              static_cast<int>(bq), raw.period}, interrupt);
      start = {hr.coefficients[0], hr.coefficients[2],
          hr.coefficients[1], hr.coefficients[3]};
    }
    auto fit = optimize_sarima_from(estimate_request, start, interrupt);
    OutlierEstimation out{false, std::move(fit.coefficients), {}, std::move(fit.status)};
    if (!std::isfinite(fit.log_likelihood)) return out;
    if (!columns.empty()) {
      // The concentrated likelihood uses JVM [phi, bphi, theta, btheta] order.
      std::vector<double> parameters;
      parameters.reserve(p + bp + q + bq);
      for (const int block : {0, 2, 1, 3}) {
        for (const double value : out.coefficients[block]) {
          parameters.push_back((block == 0 || block == 2) ? -value : value);
        }
      }
      const auto point = detail::pinned_gls_point(estimate_request.series.values,
          p, bp, q, bq, raw.period, columns, parameters, 0);
      if (!point) return out;
      out.t_statistics.reserve(columns.size());
      for (std::size_t i = 0; i < columns.size(); ++i) {
        out.t_statistics.push_back(point->b[i] /
            std::sqrt(point->uc_diag[i] * point->ssq_err / static_cast<double>(n - raw.missing_columns)));
      }
    }
    out.available = true;
    return out;
  }

  // ---- the accept machine -------------------------------------------------------

  static void fold_column(std::vector<double>& residuals,
                          const std::vector<double>& filter,
                          const std::vector<double>& column,
                          double coefficient) {
    if (coefficient == 0.) {
      return;  // the pinned addAY zero skip
    }
    const bool identity = filter.size() == 1 && filter[0] == 1.;
    const std::vector<double> filtered =
        identity ? column : detail::pinned_backfilter_apply(filter, column);
    if (coefficient == 1.) {
      for (std::size_t i = 0; i < residuals.size(); ++i) {
        residuals[i] -= filtered[i];  // the exact x - y fold
      }
      return;
    }
    for (std::size_t i = 0; i < residuals.size(); ++i) {
      residuals[i] -= coefficient * filtered[i];  // pinned mul then sub
    }
  }

  // ModelController(ljung_box_limit).accept: the differenced linear-model
  // residuals (diff(y) - X b, the pinned differencing filter applied to
  // every column) drive the qualified slice-1 unit.
  ModelControllerResult accept_model() {
    const Estimation& estimation = estimation_required();
    RegressionLikelihood fit = landing_fit();
    if (fit.status != "available") {
      throw std::runtime_error("accept likelihood unavailable: " +
                               fit.status);
    }
    ensure_domain();
    // The LinearModel residuals on the differenced-model surface: yd minus
    // the Griffies design fold (identity filter - the columns enter already
    // filtered; the mean term is b * 1, never annihilated).
    const std::vector<double> identity{1.};
    std::vector<double> residuals = yd_;
    for (std::size_t i = 0; i < gaps_.size(); ++i)
      fold_column(residuals, identity, diff_column(indicator(gaps_[i])), corrections_.at(i));
    const std::vector<double>& coefficients = fit.coefficients;  // allCoefficients
    std::size_t col = 0;
    if (model_.desc.mean) {
      fold_column(residuals, identity, std::vector<double>(yd_.size(), 1.),
                  coefficients[col++]);
    }
    // The days-related bucket folds before the outliers (sortVariables:
    // mean, users, calendar, ami outliers) - the JVM folds the whole design.
    for (const auto& column : external_columns_) {
      fold_column(residuals, identity, diff_column(column), coefficients[col++]);
    }
    for (const std::vector<double>& column : calendar_columns_) {
      fold_column(residuals, identity, diff_column(column), coefficients[col++]);
    }
    for (const OutlierVariable& variable : model_.desc.variables) {
      fold_column(residuals, identity, diff_column(outlier_column(variable)),
                  coefficients[col++]);
    }

    ModelControllerRequest controller;
    controller.residuals = std::move(residuals);
    controller.phi = estimation.coefficients[0];
    controller.theta = estimation.coefficients[1];
    controller.bphi = estimation.coefficients[2];
    controller.btheta = estimation.coefficients[3];
    controller.period = request_.frequency;
    controller.effective_observations = static_cast<int>(yd_.size());
    controller.annual_frequency = request_.frequency;
    controller.free_parameters = arma_dim_of(estimation.coefficients);
    controller.lb_limit = request_.ljung_box_limit;
    return model_controller_accept(controller);
  }

  void accept_refresh(const char* tag, int round, const char* note) {
    ModelControllerResult controller = accept_model();
    plbox0_ = 1.0 - controller.lb_p;
    rvr0_ = controller.rvr;
    rtval0_ = controller.rtval;
    last_accept_ = controller;
    AutoDecisionRecord entry;
    entry.stage = tag;
    entry.round = round;
    entry.scalars = {{"plbox0", plbox0_},
                     {"rvr0", rvr0_},
                     {"rtval0", rtval0_},
                     {"accepted", controller.accepted ? 1. : 0.}};
    if (note != nullptr) {
      entry.notes = {note};
    }
    entry.accept = std::move(controller);
    push(std::move(entry));
  }

  // ---- the RegressionVariablesTest machine ---------------------------------------

  // ---- the regAIC calendar step (CEDM ATD, 21-I stage 1) -----------------------

  // One CEDM candidate arm: the desc0/desc1 trial of
  // CalendarEffectsDetectionModule.test. Both arms rebuild the working data
  // from the original input and the live description's log flag (arm0 always
  // unadjusted - the desc0 copy takes setPreadjustment(None) whenever the
  // live description is adjusted); arm1 carries the td contrast columns and
  // the fork's lp state. The stage-2 landed easter column is LIVE IN BOTH
  // ARMS (desc0's removeVariable predicates are isTradingDays/isLengthOfPeriod
  // only - offsets 36-44/74-82 - the moving-holiday variable is untouched).
  // Each arm is estimated fresh through the pinned
  // row-1 recipe at the CEDM processor precision
  // (RegArimaUtility.processor(true, eps): HannanRissanen starts,
  // Levenberg-Marquardt, corrected degrees of freedom).
  struct AtdArm {
    SarimaEstimationResult fit;
    double ssq = std::numeric_limits<double>::quiet_NaN();
    double aicc = std::numeric_limits<double>::quiet_NaN();
    double effective = 0., parameters = 0.;
  };

  // Prepare each arm on the calling thread while its working series and
  // columns are installed. Workers only read their independent requests.
  struct CalendarArmRequest {
    SarimaEstimationRequest fit;
    std::optional<double> adjustment;
  };

  static AtdArm estimate_calendar_arm(const CalendarArmRequest& prepared) {
    const auto& request = prepared.fit;
    AtdArm arm;
    arm.fit = estimate_sarima_fixed(request);
    const auto landing = sarima_regression_likelihood(
        request.series, request.design, arm.fit.coefficients[0], arm.fit.coefficients[1],
        arm.fit.coefficients[2], arm.fit.coefficients[3], request.period, 0, 0);
    arm.ssq = landing.sum_squared_standardized;
    arm.effective = static_cast<double>(request.series.values.size() - request.missing_columns);
    arm.parameters = static_cast<double>(request.design.columns + 1 - request.missing_columns);
    for (const auto& block : request.blocks)
      arm.parameters += std::count(block.fixed.begin(), block.fixed.end(), 0);
    double adjusted = arm.fit.log_likelihood;
    if (prepared.adjustment) adjusted += *prepared.adjustment;
    const double neff = arm.effective, par = arm.parameters;
    arm.aicc = -2. * (adjusted - neff * par / (neff - par - 1.));
    return arm;
  }

  static std::vector<AtdArm> fit_calendar_arms(const std::vector<CalendarArmRequest>& requests) {
    auto fitted = fit_batch(requests.size(), [&](std::size_t i) {
      return estimate_calendar_arm(requests[i]);
    });
    std::vector<AtdArm> arms;
    arms.reserve(fitted.size());
    for (auto& arm : fitted) {
      if (const auto* failure = std::get_if<0>(&arm)) std::rethrow_exception(*failure);
      arms.push_back(std::move(std::get<1>(arm)));
    }
    return arms;
  }

  CalendarArmRequest prepare_td_arm(bool with_td) {
    const std::vector<double> saved_y = y_;
    const std::vector<std::vector<double>> saved_columns = calendar_columns_;
    std::vector<double> factors;
    y_ = request_.input;
    if (with_td && td_fork_preadjusts()) {
      // transformData order: the LoP transformation on the level data (the
      // pinned leap factors), then the log.
      factors = period_factors(request_.td_length_of_period, td_domain(), false);
      if (model_.desc.log) {
        for (std::size_t i = 0; i < y_.size(); ++i)
          y_[i] = detail::fdlibm_log(y_[i] * factors[i]);
      } else {
        for (std::size_t i = 0; i < y_.size(); ++i) y_[i] *= factors[i];
      }
    } else if (model_.desc.log) {
      for (auto& value : y_) value = detail::fdlibm_log(value);
    }
    const bool rebuild = (with_td && td_fork_preadjusts()) != td_preadjust_;
    remove_fixed_effects(rebuild);
    fill_td_design(with_td);
    if (easter_duration_)
      calendar_columns_.push_back(make_easter_column(easter_duration_));
    auto request = base_request(request_.td_estimation_eps,
                                EstimationStartingPoint::HannanRissanen, true);
    const int skip = model_.desc.d + model_.desc.bd * request_.frequency;
    std::optional<double> adjustment;
    if (model_.desc.log) {
      // LogJacobian: plus sum log f (LoP, factors != 1) minus sum z, where
      // z are the log-transformed working values (= sum log of the level
      // data, the build_result/input-side convention).
      double jacobian = 0., zsum = 0.;
      for (std::size_t i = static_cast<std::size_t>(skip); i < y_.size(); ++i) {
        if (!factors.empty() && factors[i] != 1.0)
          jacobian += detail::fdlibm_log(factors[i]);
        zsum += fixed_effect_.empty() || (!model_.fixed_effects_active && !rebuild) ? y_[i] : y_[i] + fixed_effect_[i];
      }
      adjustment = jacobian - zsum;
    }
    y_ = saved_y;
    calendar_columns_ = saved_columns;
    return {std::move(request), adjustment};
  }

  // Both methods use the TradingDaysRegressionComparator airline with
  // a mean, independently of the orders selected for the final model.
  void compare_calendar(const char* tag, int round) {
    using Test = X13AutomaticRequest::CalendarTest;
    TramoCalendarControl options;
    options.automatic = true;
    options.selection = request_.calendar_test == Test::bic ?
        TramoCalendarControl::Selection::Bic : TramoCalendarControl::Selection::Aicc;
    options.terms.leap_year = request_.td_leap_year && !td_preadjust_;
    options.terms.length_of_period = request_.td_length_of_period;
    options.auto_adjust = model_.desc.log && request_.td_auto_adjust;
    auto columns = external_columns_;
    if (easter_duration_) columns.push_back(make_easter_column(easter_duration_));
    for (const auto& effect : model_.desc.variables) columns.push_back(outlier_column(effect));
    TramoStockCalendar winner;
    // The X13 R specification gives both Wald thresholds as zero. No
    // candidate can meet the strict upper-tail probability test then.
    if (request_.calendar_test != Test::wald)
      winner = tramo_test_initial_calendar(y_, request_.first_year, start_month(), options,
          TramoOrders{0, 1, 1, 0, 1, 1}, false, true, request_.frequency, columns,
          {gaps_.begin(), gaps_.end()}).selection;
    using TD = TramoTradingDays;
    int group = -1;
    switch (winner.trading_days) {
      case TD::None: break;
      case TD::WorkingDays: group = 0; break;
      case TD::TD2c: group = 1; break;
      case TD::TD3: group = 3; break;
      case TD::TD3c: group = 4; break;
      case TD::TD4: group = 5; break;
      case TD::TradingDays: group = 8; break;
    }
    const bool adjusted = winner.preadjustment != tramo_lop::none;
    if (td_preadjust_ != adjusted) model_.fixed_effects_active = true;
    const bool changed = group != model_.selected_clustering || td_lp_column_ != winner.leap_year ||
                         td_preadjust_ != adjusted;
    model_.selected_clustering = group;
    td_landed_ = group >= 0;
    td_lp_column_ = winner.leap_year;
    td_preadjust_ = adjusted;
    apply_td_state();
    if (changed) clear_estimation();
    AutoDecisionRecord entry;
    entry.stage = tag;
    entry.round = round;
    entry.scalars = {{"clustering", static_cast<double>(group)}, {"lp", td_lp_column_ ? 1. : 0.},
                     {"preadjust", adjusted ? 1. : 0.}};
    push(std::move(entry));
  }

  // One regAIC calendar firing. The with-TD and no-TD arms are prepared and
  // collected in the pinned est1, est0 order. The comparator returns 0 (best=1)
  // iff aicc1 - aicDiff < aicc0 strictly (dcmpg: NaN answers -1, no td). The
  // winner's description and estimation replace the live pair wholesale
  // (RegSarimaModelling.set), so the machine never leaves a cleared
  // estimation. The module's Changed/Unchanged result is logged only - both
  // JVM firing points pop it.
  void run_atd(const char* tag, int round) {
    stage_ = "atd";
    if (compare_days()) return compare_calendar(tag, round);
    const bool was_td = td_landed_;
    const bool fork_adjust = td_fork_preadjusts();
    std::vector<CalendarArmRequest> prepared;
    prepared.reserve(2);
    prepared.push_back(prepare_td_arm(true));
    prepared.push_back(prepare_td_arm(false));
    const auto arms = fit_calendar_arms(prepared);
    const AtdArm& with_td = arms[0];
    const AtdArm& no_td = arms[1];
    const bool td_wins =
        with_td.aicc - request_.td_aicc_diff < no_td.aicc;
    const AtdArm& winner = td_wins ? with_td : no_td;
    // Apply the winning description: the td/lp state and the working data.
    td_landed_ = td_wins;
    td_lp_column_ = td_wins && request_.td_leap_year && (!fork_adjust || leading_lp());
    if (td_preadjust_ != (td_wins && fork_adjust)) model_.fixed_effects_active = true;
    td_preadjust_ = td_wins && fork_adjust;
    apply_td_state();
    Estimation estimation;
    estimation.coefficients = winner.fit.coefficients;
    estimation.status = winner.fit.status;
    estimation.log_likelihood = winner.fit.log_likelihood;
    model_.last_coefficients = estimation.coefficients;
    model_.has_coefficients = true;
    model_.estimation = std::move(estimation);
    estimation_has_mean_ = model_.desc.mean;
    AutoAtdRecord record;
    record.names = {"no td", custom_days_.empty() ? trading_days_name(td_clustering()) : "user td"};
    record.best = td_wins ? 1 : 0;
    record.arms[0] = {static_cast<double>(request_.input.size()),
                      no_td.effective, no_td.parameters, no_td.ssq, no_td.aicc};
    record.arms[1] = {static_cast<double>(request_.input.size()),
                      with_td.effective, with_td.parameters, with_td.ssq,
                      with_td.aicc};
    AutoDecisionRecord entry;
    entry.stage = tag;
    entry.round = round;
    entry.scalars = {{"best", record.best ? 1. : 0.},
                     {"changed", (td_wins != was_td) ? 1. : 0.},
                     {"preadjust", td_preadjust_ ? 1. : 0.}};
    entry.atd = std::move(record);
    push(std::move(entry));
  }

  // ---- the regAIC easter step (EasterDetectionModule, 21-I stage 2) ---------

  // One easter battery arm: the desc0/desc_i trial of
  // EasterDetectionModule.test (offsets 83-162). All arms share the live
  // working data and the live td state - the battery's desc0 is
  // copyOf(desc) with remove("easter") only: td/lp and the LoP
  // preadjustment stay as they are. Each candidate description is a copy of
  // the EASTER-STRIPPED desc0 plus the candidate column (the loop copies
  // desc0, not the live desc - offsets 115-120), so a landing round always
  // rebuilds over the stripped base. Estimated fresh through the same row-1
  // recipe at the EAS builder eps (EasterDetectionModule$Builder: 1e-5).
  CalendarArmRequest prepare_eas_arm(int duration) {
    const std::vector<std::vector<double>> saved_columns = calendar_columns_;
    fill_td_design(td_landed_);
    if (duration > 0)
      calendar_columns_.push_back(make_easter_column(duration));
    auto request = base_request(request_.easter_estimation_eps,
                                EstimationStartingPoint::HannanRissanen, true);
    const int skip = model_.desc.d + model_.desc.bd * request_.frequency;
    std::optional<double> adjustment;
    if (model_.desc.log) {
      double jacobian = 0., zsum = 0.;
      for (std::size_t i = static_cast<std::size_t>(skip); i < y_.size(); ++i) {
        if (td_preadjust_ && td_factors_[i] != 1.0)
          jacobian += detail::fdlibm_log(td_factors_[i]);
        zsum += fixed_effect_.empty() || !model_.fixed_effects_active ? y_[i] : y_[i] + fixed_effect_[i];
      }
      adjustment = jacobian - zsum;
    }
    calendar_columns_ = saved_columns;
    return {std::move(request), adjustment};
  }

  // One regAIC easter firing. The slots keep the easter-stripped baseline
  // first and the candidates in duration order. Selection uses the same
  // AICcComparator array overload, implemented once by
  // jvm_aicc_select_best (see the header: strict-< best-candidate loop over
  // the non-null candidates, ties keeping the EARLIER candidate, then the
  // strict baseline gate; NaN answers -1). The winner's description/estimation
  // replace the live pair wholesale (RegSarimaModelling.set, offsets
  // 183-210): a baseline win REMOVES a previously landed easter variable.
  // The module's Changed/Unchanged result is logged only - both JVM firing
  // points pop it - but the record carries the JVM reading (the JVM's
  // "old best" is the constant -1: Changed iff best >= 0, offsets 55/305-321).
  void run_eas(const char* tag, int round) {
    stage_ = "eas";
    std::vector<CalendarArmRequest> prepared;
    prepared.reserve(request_.easter_durations.size() + 1);
    prepared.push_back(prepare_eas_arm(0));
    for (const int duration : request_.easter_durations)
      prepared.push_back(prepare_eas_arm(duration));
    const auto arms = fit_calendar_arms(prepared);
    const auto& baseline = arms.front();
    std::vector<double> aicc_stream;
    aicc_stream.reserve(arms.size() - 1);
    for (std::size_t i = 1; i < arms.size(); ++i) aicc_stream.push_back(arms[i].aicc);
    // The comparator: the AICcComparator array overload, shared with the ATD
    // step's decoder-built AICcComparator (one instance for both modules).
    const int best = jvm_aicc_select_best(baseline.aicc, aicc_stream,
                                          request_.td_aicc_diff);
    easter_duration_ = best < 0 ? 0 : request_.easter_durations[best];
    apply_td_state();
    const AtdArm& winner = arms[static_cast<std::size_t>(best + 1)];
    Estimation estimation;
    estimation.coefficients = winner.fit.coefficients;
    estimation.status = winner.fit.status;
    estimation.log_likelihood = winner.fit.log_likelihood;
    model_.last_coefficients = estimation.coefficients;
    model_.has_coefficients = true;
    model_.estimation = std::move(estimation);
    estimation_has_mean_ = model_.desc.mean;
    AutoEasRecord record;
    record.best = best;
    for (const int duration : request_.easter_durations)
      record.names.push_back(easter_description(duration));
    record.baseline = {static_cast<double>(request_.input.size()),
                       baseline.effective, baseline.parameters, baseline.ssq,
                       baseline.aicc};
    for (std::size_t i = 1; i < arms.size(); ++i) {
      const auto& arm = arms[i];
      record.arms.push_back({static_cast<double>(request_.input.size()),
                             arm.effective, arm.parameters, arm.ssq,
                             arm.aicc});
    }
    AutoDecisionRecord entry;
    entry.stage = tag;
    entry.round = round;
    entry.scalars = {{"best", static_cast<double>(best)},
                     {"changed", best >= 0 ? 1. : 0.},
                     {"duration", static_cast<double>(easter_duration_)}};
    entry.eas = std::move(record);
    push(std::move(entry));
  }

  bool run_regtest(double mean_cutoff, const char* tag, int round) {
    RegressionVariableTestRequest test;
    test.statistics = landing_statistics();
    // Coefficient indices count the Griffies mean column when the mean is
    // on (the pinned bytecode reads tvals[k-1]; the unit's validate() pins
    // the same convention).
    int position = static_cast<int>(external_columns_.size()) + (model_.desc.mean ? 1 : 0);
    const auto names = calendar_ ? calendar_names() : std::vector<std::string>{};
    for (const auto& name : names) {
      const auto kind = name == "td" ? RegressionVariableKind::trading_days
                      : name == "lp" ? RegressionVariableKind::length_of_period
                                     : RegressionVariableKind::moving_holiday;
      test.variables.push_back({kind, position++, 1});
    }
    if (td_lp_column_ && leading_lp())
      test.variables.push_back({RegressionVariableKind::length_of_period, position++, 1});
    if (td_landed_) {
      // The days-related bucket of the sorted description (sortVariables):
      // the td contrast variable (dim = contrast columns), then the lp
      // column when the fork added it. position counts design columns.
      test.variables.push_back({RegressionVariableKind::trading_days, position,
                                static_cast<int>(td_dim())});
      position += static_cast<int>(td_dim());
    }
    if (td_lp_column_ && !leading_lp()) {
      test.variables.push_back({RegressionVariableKind::length_of_period, position++, 1});
    }
    if (easter_duration_) {
      // The moving-holiday bucket (sortVariables pass 4): one dim-1 variable
      // right after the days-related block (21-I stage 2).
      test.variables.push_back(
          {RegressionVariableKind::moving_holiday, position++, 1});
    }
    for (std::size_t i = 0; i < model_.desc.variables.size(); ++i) {
      // ami outliers are never tested by the live machine (kind other); the
      // layout keeps the description order for the audit fields.
      test.variables.push_back(
          RegressionVariableLayout{RegressionVariableKind::other, position++, 1});
    }
    test.mean_test = mean_cutoff;
    // Builder scalars are constant through the run (decoder): the automatic
    // TD decode shape (TEST_REMOVE) always carries tdTest 1.96.
    test.td_test = calendar_ || request_.automatic_trading_days ? 1.96 : 0.;
    // Decoder offsets 449-479: movingHolidaysTest(1.96) whenever the easter
    // spec is live - an automatic-easter request carries it whether or not a
    // candidate has landed (the cutoff only fires for a live moving-holiday
    // variable, supplied by the layout entry above when one has).
    test.mh_test = calendar_ || request_.use_easter_detection ? 1.96 : 0.;
    // The decoder sets tdTest(1.96, derived=true) whenever the td spec's
    // RegressionTestSpec is not None (X13SpecDecoder offsets 429-448): the
    // automatic-TD decode shape (TEST_REMOVE) always asks for the derived
    // second life.
    test.derived_test = calendar_.has_value() || request_.automatic_trading_days;
    test.td_joint = 0.;  // the dead joint branch, unit-rejects nonzero
    test.mean = model_.desc.mean;
    test.adjusted =
        (calendar_ && calendar_->working_days && model_.desc.log) ||
        td_preadjust_;
    test.preadjustment = test.adjusted ? 1 : 0;
    const std::size_t td_count =
        (td_landed_ ? 1u : 0u) + (td_lp_column_ ? 1u : 0u);
    RegressionVariableTestResult outcome = run_regression_variable_tests(test);
    const bool changed = outcome.changed;
    if (changed) {
      model_.desc.mean = outcome.mean;
      if (calendar_) {
        for (std::size_t j = 0; j < names.size(); ++j) {
          if (!outcome.removed[j]) continue;
          if (names[j] == "easter") calendar_->easter_duration = 0;
          else calendar_->working_days = false;
        }
        if (test.adjusted && !calendar_->working_days) {
          y_ = request_.input;
          for (auto& y : y_) y = detail::fdlibm_log(y);
          calendar_adjustment_ = unadjusted_jacobian_;
        }
        fill_calendar_design();
      }
      for (std::size_t j = names.size(); j < names.size() + td_count; ++j) {
        if (!outcome.removed[j]) continue;
        // The derived td/lp pair falls together (the pinned unit's derived
        // second life); removing the td variable also clears the LoP
        // preadjustment (the desc keeps preadjustment with the td variable).
        td_landed_ = false;
        td_lp_column_ = false;
        if (td_preadjust_) model_.fixed_effects_active = true;
        td_preadjust_ = false;
        apply_td_state();
        break;
      }
      if (easter_duration_ && outcome.removed[names.size() + td_count]) {
        // The moving holiday falls to its plain 1.96 cutoff (no derived
        // second life - the decoder's derived flag belongs to the td test).
        easter_duration_ = 0;
        apply_td_state();
      }
      clear_estimation();
    }
    AutoDecisionRecord entry;
    entry.stage = tag;
    entry.round = round;
    entry.scalars = {{"mean_cutoff", mean_cutoff},
                     {"changed", changed ? 1. : 0.},
                     {"mean_after", outcome.mean ? 1. : 0.}};
    entry.regtest = std::move(outcome);
    push(std::move(entry));
    return changed;
  }

  // ---- searchur / checkUnitRoots / checkMA / redoEstimation -----------------------

  struct SearchurResult {
    int count = 0;
    double margin = std::numeric_limits<double>::quiet_NaN();
  };

  // The pinned searchur count over the AR mirror roots: the JVM's
  // Random-seeded Polynomial.roots replaced by the deterministic native
  // port; the margin feeds the slice-3 boundary-removal rule.
  SearchurResult searchur(const std::vector<double>& mirror) {
    SearchurResult result;
    if (mirror.size() < 2) {
      return result;  // a constant polynomial has no zeros
    }
    for (const ComplexRoot& root : polynomial_roots(mirror)) {
      const double im = std::abs(root.imag);
      const double modulus =
          std::sqrt(root.real * root.real + root.imag * root.imag);
      const double distance =
          std::min(std::abs(im - kImWindow),
                   std::abs(modulus - request_.ur_limit));
      if (std::isnan(result.margin) || distance < result.margin) {
        result.margin = distance;
      }
      if (jvm_gt(modulus, request_.ur_limit) && im <= kImWindow &&
          root.real > 0.) {
        ++result.count;
      }
    }
    return result;
  }

  bool check_unit_roots(int round) {
    const Estimation& estimation = estimation_required();
    AutoUnitRootsRecord record;
    Description& spec = model_.desc;
    bool fired = false;
    if (spec.p > 0 && spec.d < 2) {
      const auto result = searchur(
          mirror_ascending(jvm_ar_ascending(estimation.coefficients[0])));
      record.regular_count = result.count;
      record.regular_margin = result.margin;
      if (result.count != 0) {
        record.regular_fired = true;
        --spec.p;
        ++spec.d;
        fired = true;
      }
    }
    if (spec.bp > 0 && spec.bd < 1) {
      // SarimaModel.getSeasonalAR tests roots in the compact seasonal
      // polynomial. Expanding the lags changes the modulus threshold.
      const auto result = searchur(
          mirror_ascending(jvm_ar_ascending(estimation.coefficients[2])));
      record.seasonal_count = result.count;
      record.seasonal_margin = result.margin;
      if (result.count != 0) {
        record.seasonal_fired = true;
        --spec.bp;
        ++spec.bd;
        fired = true;
      }
    }
    record.p_after = spec.p;
    record.d_after = spec.d;
    record.bp_after = spec.bp;
    record.bd_after = spec.bd;
    if (fired) {
      rebuild_response();
      record.redo_estimation = true;
      redo_estimation(round);
    }
    AutoDecisionRecord entry;
    entry.stage = "round" + std::to_string(round) + ".unitroots";
    entry.round = round;
    entry.scalars = {{"regular_count", record.regular_count},
                     {"seasonal_count", record.seasonal_count},
                     {"regular_fired", record.regular_fired ? 1. : 0.},
                     {"seasonal_fired", record.seasonal_fired ? 1. : 0.},
                     {"regular_margin", record.regular_margin},
                     {"seasonal_margin", record.seasonal_margin},
                     {"p_after", record.p_after},
                     {"d_after", record.d_after},
                     {"bp_after", record.bp_after},
                     {"bd_after", record.bd_after}};
    entry.unitroots = record;
    push(std::move(entry));
    return !fired;
  }

  bool check_ma(int round) {
    Description& spec = model_.desc;
    AutoMaTestRecord record;
    if (spec.q == 0 || spec.d == 0) {
      record.q_after = spec.q;
      record.d_after = spec.d;
      AutoDecisionRecord entry;
      entry.stage = "round" + std::to_string(round) + ".matest";
      entry.round = round;
      entry.scalars = {{"scanned", 0.},
                       {"q_after", record.q_after},
                       {"d_after", record.d_after}};
      entry.matest = record;
      push(std::move(entry));
      return true;
    }
    record.scanned = true;
    const double value =
        ma_evaluate_at_1(estimation_required().coefficients[1]);
    record.abs_theta_at_1 = std::abs(value);
    if (std::abs(value) < kMaSingular) {
      record.fired = true;
      --spec.q;
      --spec.d;
      rebuild_response();
      model_.desc.mean = true;
      record.mean_set = true;
      record.redo_estimation = true;
      redo_estimation(round);
    }
    record.q_after = spec.q;
    record.d_after = spec.d;
    AutoDecisionRecord entry;
    entry.stage = "round" + std::to_string(round) + ".matest";
    entry.round = round;
    entry.scalars = {{"scanned", 1.},
                     {"abs_theta_at_1", record.abs_theta_at_1},
                     {"fired", record.fired ? 1. : 0.},
                     {"q_after", record.q_after},
                     {"d_after", record.d_after},
                     {"mean_set", record.mean_set ? 1. : 0.}};
    entry.matest = record;
    push(std::move(entry));
    return !record.fired;
  }

  void redo_estimation(int round) {
    stage_ = "estimation";
    estimate_row1();  // the pinned unconditional m.estimate(precision)
    if (model_.desc.mean) {
      stage_ = "meantest";
      check_mu(kCheckMuRedo,
               ("round" + std::to_string(round) + ".meantest").c_str(), round,
               "redo");
    }
    remove_automatic_outliers();
    stage_ = "estimation";
    estimate_if_needed();
    if (request_.outliers_used) {
      stage_ = "outliers";
      process_outliers(curva_, round,
                       ("round" + std::to_string(round) + ".outliers").c_str(),
                       "redo");
      stage_ = "estimation";
      estimate_if_needed();
    }
    stage_ = "accept";
    accept_refresh(("round" + std::to_string(round) + ".accept").c_str(),
                   round, "redo");
    reference_ = snapshot_reference();
  }

  // ---- pass2 (the seven-filter reference-restore gate) --------------------------

  bool pass2(bool stable_in, int round) {
    if (!reference_) {
      throw std::runtime_error("pass2 without a reference");
    }
    stage_ = "accept";
    ModelControllerResult controller = accept_model();
    const double rtval = controller.rtval;
    const double rvr = controller.rvr;
    double plbox = 1.0 - controller.lb_p;
    stage_ = "pass2";

    const Description& ref_desc = reference_->desc;
    const int n_out = static_cast<int>(model_.desc.variables.size());
    const int n0 = static_cast<int>(ref_desc.variables.size());
    const bool mean0 = ref_desc.mean;
    const bool mean = model_.desc.mean;
    const Description spec = model_.desc;

    int filter = 0;
    const bool same_model =
        ref_desc.p == spec.p && ref_desc.q == spec.q &&
        ref_desc.bp == spec.bp && ref_desc.bq == spec.bq &&
        ref_desc.d == spec.d && ref_desc.bd == spec.bd && mean0 == mean;
    if (!(n0 > n_out) && !same_model) {
      if (jvm_lt(plbox, request_.ljung_box_limit) &&
          jvm_lt(plbox, kPlboxMid) && jvm_lt(rvr0_, rvr)) {
        filter = 1;
      } else if (loop_ == 1 &&
                 jvm_ge(plbox, request_.ljung_box_limit) &&
                 jvm_lt(plbox0_, request_.ljung_box_limit)) {
        filter = 2;
      } else if (jvm_lt(plbox, request_.ljung_box_limit) &&
                 jvm_lt(plbox0_, kPlboxMid) && jvm_lt(plbox0_, plbox) &&
                 jvm_lt(rvr0_, kFct * rvr)) {
        filter = 3;
      } else if (jvm_ge(plbox, request_.ljung_box_limit) &&
                 jvm_lt(plbox0_, request_.ljung_box_limit) &&
                 jvm_lt(rvr0_, 1.0 * rvr)) {
        filter = 4;
      } else if (spec.d == 0 && spec.bd == 1 && spec.p == 1 &&
                 spec.bp == 0 && spec.q == 1 && spec.bq == 1 &&
                 model_.has_coefficients &&
                 jvm_lt(-model_.last_coefficients[0][0], kFilter5Phi)) {
        filter = 5;
      } else if (spec.d == 1 && spec.bd == 0 && spec.p == 0 &&
                 spec.bp == 1 && spec.q == 1 && spec.bq == 1 &&
                 model_.has_coefficients &&
                 jvm_lt(-model_.last_coefficients[2][0], kFilter6Bphi)) {
        filter = 6;
      }
    }

    AutoPass2Record record;
    record.filter = filter;
    bool stable = stable_in;
    if (filter > 0) {
      record.restored = true;
      model_ = *reference_;
      // The reference description carries the ATD/easter calendar (JVM copyOf).
      td_landed_ = reference_->td_landed;
      td_lp_column_ = reference_->td_lp_column;
      td_preadjust_ = reference_->td_preadjust;
      easter_duration_ = reference_->easter_duration;
      apply_td_state();
      plbox = plbox0_;
      stable = true;
    } else {
      rtval0_ = rtval;
      rvr0_ = rvr;
      plbox0_ = plbox;
      reference_ = snapshot_reference();
    }
    pcr_ += loop_ == 1 ? kPcrLoop1 : kPcrOther;
    ++loop_;
    record.plbox = plbox;
    record.plbox0 = plbox0_;
    record.rvr = rvr;
    record.rtval = rtval;
    record.pcr_after = pcr_;
    record.loop_after = loop_;

    if (plbox <= pcr_) {
      // The dcmpg/ifgt reading (bytecode 566: dcmpg, ifgt 572): plbox > pcr
      // takes the false path and a NaN plbox/pcr takes it too (dcmpg -> +1);
      // only a non-NaN plbox <= pcr returns true (calc keeps the round body).
      record.continue_round = true;
      record.need_outliers_after = need_outliers_;
      record.need_auto_modelling_after = need_auto_modelling_;
      record.curva_after = curva_;
      attach_pass2(record, round);
      return true;
    }
    bool var21 = false;
    if (loop_ == 2 && request_.outliers_used) {
      if (jvm_gt(curva_, kMinCurva)) {
        // Bytecode 590: dcmpl(curva, 2.8) ifle skips, so a NaN curva skips
        // the reduction; Math.max then propagates a NaN reduceVa (java_max).
        curva_ = java_max(kMinCurva, curva_ * (1. - request_.reduce_va));
        var21 = true;
        record.curva_reduced = true;
      }
      need_outliers_ = true;  // unconditional in this branch (bytecode 640)
    }
    need_auto_modelling_ = !stable;
    if (loop_ > 2 || !var21) {
      record.last_solution = true;
      last_solution();
      if (loop_ == 2) {
        loop_ = 3;
      }
    }
    record.need_outliers_after = need_outliers_;
    record.need_auto_modelling_after = need_auto_modelling_;
    record.curva_after = curva_;
    attach_pass2(record, round);
    return false;
  }

  void attach_pass2(const AutoPass2Record& record, int round) {
    AutoDecisionRecord entry;
    entry.stage = "round" + std::to_string(round) + ".pass2";
    entry.round = round;
    entry.scalars = {{"filter", record.filter},
                     {"plbox", record.plbox},
                     {"plbox0", record.plbox0},
                     {"rvr", record.rvr},
                     {"rtval", record.rtval},
                     {"pcr_after", record.pcr_after},
                     {"loop_after", record.loop_after},
                     {"curva_after", record.curva_after},
                     {"continue_round", record.continue_round ? 1. : 0.}};
    if (record.last_solution) {
      entry.notes = {"last chance model"};
    }
    if (record.curva_reduced) {
      entry.notes.push_back("curva reduction");
    }
    entry.pass2 = record;
    push(std::move(entry));
  }

  void last_solution() {
    Description& spec = model_.desc;
    spec.p = request_.frequency == 2 ? 1 : (request_.frequency == 3 ? 2 : 3);
    if (spec.bd > 0 || request_.frequency == 1) {
      spec.bp = 0;  // the pinned bytecode condition
    }
    spec.q = request_.mixed ? 1 : 0;
    if (request_.frequency > 1) {
      spec.bq = 1;
    }
    stage_ = "estimation";
    clear_estimation();  // the spec changed
    estimate_row1();     // the pinned m.estimate(options.precision)
    if (request_.outliers_used) {
      curva_ = va0_;
      need_outliers_ = true;
    }
    need_auto_modelling_ = false;
  }

  // ---- the round body --------------------------------------------------------------

  // One calc loop round; returns true iff the cascade ended the loop.
  bool calc_round(int round) {
    const std::string prefix = "round" + std::to_string(round) + ".";
    bool stable = false;
    bool refine_failed_no_estimation = false;

    if (need_auto_modelling_) {
      stage_ = "auto modelling";
      if (!model_.estimation) {
        // The pinned module entry guard (needEstimation -> Failed): the
        // machine never runs, stable stays false and the removal branch
        // below mirrors the JVM's Failed handling.
        refine_failed_no_estimation = true;
        AutoDecisionRecord entry;
        entry.stage = prefix + "refine";
        entry.round = round;
        entry.notes = {"failed:no estimation"};
        push(std::move(entry));
      } else {
        ArmaRefinementRequest refinement;
        refinement.series = y_;
        refinement.mean = model_.desc.mean;
        // AutoModellingModule.linearizedData removes the non-mean design
        // columns with the concentrated-likelihood coefficients; the 21-F
        // unit consumes exactly those inputs (regressors = the live
        // description's non-mean columns: users, calendar and outliers).
        refinement.regressors = external_columns_;
        refinement.regressors.insert(refinement.regressors.end(),
                                     calendar_columns_.begin(), calendar_columns_.end());
        for (const OutlierVariable& variable : model_.desc.variables) {
          refinement.regressors.push_back(outlier_column(variable));
        }
        {
          RegressionLikelihood fit = landing_fit();
          if (fit.status != "available") {
            throw std::runtime_error("refine likelihood unavailable: " +
                                     fit.status);
          }
          refinement.regression_coefficients = fit.coefficients;
          for (std::size_t i = 0; i < gaps_.size(); ++i)
            refinement.series[gaps_[i]] -= corrections_.at(i);
        }
        refinement.p = model_.desc.p;
        refinement.q = model_.desc.q;
        refinement.bp = model_.desc.bp;
        refinement.bq = model_.desc.bq;
        refinement.d = model_.desc.d;
        refinement.seasonal_d = model_.desc.bd;
        refinement.period = request_.frequency;
        refinement.max_d = request_.max_d;
        refinement.max_seasonal_d = request_.max_bd;
        refinement.ub1 = request_.ub1;
        refinement.ub2 = request_.ub2;
        refinement.cancel = request_.cancel;
        refinement.precision = request_.differencing_precision;
        refinement.models_count = request_.models_count;
        refinement.max_p = request_.max_p;
        refinement.max_q = request_.max_q;
        refinement.max_bp = request_.max_bp;
        refinement.max_bq = request_.max_bq;
        refinement.balanced = request_.balanced;
        refinement.mixed = request_.mixed;
        refinement.accept_white_noise = request_.arma_accept_white_noise;
        refinement.eps = request_.arma_eps;

        ArmaRefinement outcome = refine_arma_model(refinement);
        stable = !outcome.changed;
        AutoDecisionRecord entry;
        entry.stage = prefix + "refine";
        entry.round = round;
        entry.scalars = {{"p", outcome.p},
                         {"q", outcome.q},
                         {"bp", outcome.bp},
                         {"bq", outcome.bq},
                         {"d", outcome.d},
                         {"bd", outcome.seasonal_d},
                         {"mean", outcome.mean ? 1. : 0.},
                         {"changed", outcome.changed ? 1. : 0.},
                         {"fallback", outcome.fallback ? 1. : 0.}};
        if (outcome.fallback) {
          entry.notes = {"fallback:" + outcome.fallback_stage};
        }
        entry.refine = std::move(outcome);
        push(std::move(entry));
        const ArmaRefinement& applied = *result_.chain.back().refine;
        model_.desc.p = applied.p;
        model_.desc.q = applied.q;
        model_.desc.bp = applied.bp;
        model_.desc.bq = applied.bq;
        if (model_.desc.d != applied.d || model_.desc.bd != applied.seasonal_d)
          rebuild_response();
        model_.desc.d = applied.d;
        model_.desc.bd = applied.seasonal_d;
        model_.desc.mean = applied.mean;
        if (!stable) {
          // AutoModellingModule.process's Changed path: the
          // specification/mean change drives clearEstimation (contract
          // 21-F: "specification_changed || mean_changed drives
          // clearEstimation + Changed") BEFORE calc's removal branch - the
          // stale candidate (old orders) must never survive into the
          // estimate_if_needed below.
          clear_estimation();
        }
      }
      if (!stable) {
        // removeVariable(isOutlier(v, true)): all ami outliers.
        if (model_.desc.variables.size() > specified_count()) {
          remove_automatic_outliers();
          if (!result_.chain.empty() && refine_failed_no_estimation == false) {
            result_.chain.back().notes.push_back("outliers removed");
          }
        }
        need_outliers_ = request_.outliers_used;
      }
      stage_ = "estimation";
      estimate_if_needed();
      // The regAIC refire (calc offsets 405-423): fires unless the round is
      // stable with loop <= 1 (the JVM's skip branch) - and then fires BOTH
      // halves in regAIC order: calendarTest (ATD) then easterTest, the TD ×
      // easter interplay of one refiring round (the easter battery sees the
      // ATD winner's description; the next round's ATD arms carry the landed
      // easter column).
      if (!stable || loop_ > 1) {
        if (compare_days() || request_.automatic_trading_days)
          run_atd(("round" + std::to_string(round) + ".atd").c_str(), round);
        if (request_.use_easter_detection)
          run_eas(("round" + std::to_string(round) + ".eas").c_str(), round);
      }
    }

    if (need_outliers_) {
      stage_ = "outliers";
      process_outliers(curva_, round,
                       (prefix + "outliers").c_str(), nullptr);
      stage_ = "estimation";
      estimate_if_needed();
    }

    if (request_.outliers_used && loop_ <= 2) {
      stage_ = "pass2";
      if (!pass2(stable, round)) {
        return false;  // calc TAIL (round++)
      }
    } else {
      stage_ = "accept";
      accept_refresh((prefix + "accept").c_str(), round, nullptr);
    }

    stage_ = "regtest";
    {
      const bool regtest_changed =
          run_regtest(request_.mean_test_final,
                      (prefix + "regtest").c_str(), round);
      if (regtest_changed) {
        if (loop_ < 3) {
          loop_ = 3;
        }
        stage_ = "estimation";
        estimate_if_needed();
        stage_ = "accept";
        accept_refresh((prefix + "accept").c_str(), round, "regtest");
      }
    }

    bool ok = false;
    while (!ok) {
      stage_ = "unit roots";
      const bool unit_ok = check_unit_roots(round);
      stage_ = "ma test";
      const bool ma_ok = check_ma(round);
      ok = unit_ok && ma_ok;
    }

    stage_ = "mean rule";
    {
      const bool adds = final_mean_rule_adds_mean(true, model_.desc.mean,
                                                  request_.check_mu, rtval0_);
      AutoMeanRuleRecord record;
      record.rtval0 = rtval0_;
      record.mean_added = adds;
      if (adds) {
        model_.desc.mean = true;
        clear_estimation();
      }
      AutoDecisionRecord entry;
      entry.stage = prefix + "meanrule";
      entry.round = round;
      entry.scalars = {{"rtval0", rtval0_}, {"mean_added", adds ? 1. : 0.}};
      entry.meanrule = record;
      push(std::move(entry));
    }

    stage_ = "final estimation";
    {
      std::vector<AutoCascadeRoundRecord> records;
      const bool cascade_ok = run_cascade(records);
      AutoDecisionRecord entry;
      entry.stage = prefix + "cascade";
      entry.round = round;
      for (const AutoCascadeRoundRecord& record : records) {
        entry.scalars.push_back({"status", record.status});
      }
      entry.cascade = std::move(records);
      push(std::move(entry));
      if (cascade_ok) {
        return true;
      }
    }
    if (loop_ <= 2 && request_.outliers_used) {
      curva_ = java_max(kMinCurva, curva_ * (1. - request_.reduce_va));
      need_outliers_ = true;
      need_auto_modelling_ = true;
    }
    return false;
  }

  // ---- the FinalEstimator cascade ---------------------------------------------------

  SarimaOrders final_orders() const {
    SarimaOrders orders;
    orders.p = model_.desc.p;
    orders.bp = model_.desc.bp;
    orders.q = model_.desc.q;
    orders.bq = model_.desc.bq;
    return orders;
  }

  // The raw JVM coordinate vector [phi | bphi | theta | btheta] of the
  // retained candidate.
  std::vector<double> raw_point() const {
    const Estimation& estimation = estimation_required();
    std::vector<double> point;
    for (const double phi : estimation.coefficients[0]) {
      point.push_back(-phi);
    }
    for (const double bphi : estimation.coefficients[2]) {
      point.push_back(-bphi);
    }
    for (const double theta : estimation.coefficients[1]) {
      point.push_back(theta);
    }
    for (const double btheta : estimation.coefficients[3]) {
      point.push_back(btheta);
    }
    return point;
  }

  // Raw [phi | bphi | theta | btheta] -> Kalos blocks [ar, ma, sar, sma]
  // under the current orders (the AR sign flip of the storage conventions).
  std::array<std::vector<double>, 4> raw_blocks(
      const std::vector<double>& raw) const {
    std::array<std::vector<double>, 4> blocks;
    std::size_t at = 0;
    auto take = [&](int n) {
      std::vector<double> out;
      for (int i = 0; i < n && at < raw.size(); ++i, ++at) {
        out.push_back(raw[at]);
      }
      return out;
    };
    std::vector<double> phi = take(model_.desc.p);
    std::vector<double> bphi = take(model_.desc.bp);
    std::vector<double> theta = take(model_.desc.q);
    std::vector<double> btheta = take(model_.desc.bq);
    for (double& v : phi) v = -v;
    for (double& v : bphi) v = -v;
    blocks[0] = std::move(phi);
    blocks[1] = std::move(theta);
    blocks[2] = std::move(bphi);
    blocks[3] = std::move(btheta);
    return blocks;
  }

  void estimate_final_parameters() {
    auto request = base_request(request_.precision,
                                EstimationStartingPoint::Multiple, false);
    SarimaEstimationResult fit_result = estimate_sarima_fixed(request);
    Estimation estimation;
    estimation.coefficients = fit_result.coefficients;
    estimation.status = fit_result.status;
    estimation.log_likelihood = fit_result.log_likelihood;
    model_.last_coefficients = estimation.coefficients;
    model_.has_coefficients = true;
    model_.estimation = std::move(estimation);
    estimation_has_mean_ = model_.desc.mean;
  }

  bool run_cascade(std::vector<AutoCascadeRoundRecord>& records) {
    for (int cround = 0; cround < kMaxCascadeRounds; ++cround) {
      AutoCascadeRoundRecord record;
      record.round = cround;
      record.fi_status = "none";
      record.p_before = model_.desc.p;
      record.bp_before = model_.desc.bp;
      record.q_before = model_.desc.q;
      record.bq_before = model_.desc.bq;
      record.p_after = record.p_before;
      record.bp_after = record.bp_before;
      record.q_after = record.q_before;
      record.bq_after = record.bq_before;
      try {
        // Row 4: the FinalEstimator computer (RegSarimaComputer + LM
        // minimizer + Multiple start + exact final derivatives). Kalos:
        // since CI-FDLIBM the same PinnedLevenbergMarquardt machine as row 1
        // (base_request), fast_derivatives = false; the recorded solver
        // delta against the JVM's LM minimizer is retired by the ruling.
        stage_ = "final estimation";
        estimate_final_parameters();
        record.estimation_status = model_.estimation->status;
        record.estimation_ok = true;

        // FinalEstimator.estimate's dim is desc.mapping().getDim() and
        // ModelDescription.mapping() (no fixed parameters, freeArimaParameters
        // already ran) is SarimaMapping2.of(orders): the dim is the ARMA
        // parameter count (the design never enters it - it is the X matrix),
        // so the dim == 0 early-true fires on a parameter-less ARMA, not on
        // an empty regression design.
        const int arma_parameters = model_.desc.p + model_.desc.bp +
                                    model_.desc.q + model_.desc.bq;
        if (arma_parameters == 0) {
          record.status = -2;  // the pinned dim == 0 early-true
          record.cascade_ok = true;
          records.push_back(std::move(record));
          return true;
        }
        // ami == (autoModel != null) == true for this kind: the test runs.

        stage_ = "final information";
        final_information_request information;
        information.orders = final_orders();
        information.point = raw_point();
        ensure_domain();
        const std::vector<double>& y_d = yd_;
        // RegSarimaComputer's cdf correction (RegSarimaComputer bytecode
        // 58-96, builder default cdf = true): the nobs fed to the
        // information/gradient scalings is y.length() - X.getColumnsCount()
        // - mapping.getDim() on the differenced-model surface.
        const auto design = build_design();
        const int xcols = static_cast<int>(design.columns);
        const int arma_dim = arma_parameters;
        information.nobs = static_cast<int>(y_d.size()) - xcols - arma_dim;
        record.nobs = information.nobs;
        const auto orders = information.orders;
        const auto rows = static_cast<std::ptrdiff_t>(y_d.size());
        std::vector<std::vector<double>> columns;
        for (int j = 0; j < xcols; ++j) {
          const auto first = design.values.begin() + j * rows;
          columns.emplace_back(first, first + rows);
        }
        bool rejected = false;
        detail::PinnedDeviancesWorkspace workspace;
        information.deviance = [&](const std::vector<double>& raw) -> std::optional<double> {
          const auto point = columns.empty()
              ? detail::pinned_deviances_evaluate(
                    y_d, orders.p, orders.bp, orders.q, orders.bq, request_.frequency, {}, raw)
              : workspace.evaluate(
                    y_d, orders.p, orders.bp, orders.q, orders.bq, request_.frequency, columns, raw,
                    detail::PinnedComputerShape::Full, nullptr, gaps_.size());
          if (!point || (!columns.empty() && (point->rank != xcols ||
              point->e.size() != y_d.size() || !std::isfinite(point->ssq_e)))) {
            rejected = true;
            return std::nullopt;
          }
          return point->ssq_e;
        };
        auto information_result = final_information(information);
        if (xcols > 0 && (rejected || information_result.status != final_information_status::available)) {
          // Use one arithmetic path for the entire stencil. In particular,
          // a rejected scalar node must not mix a general likelihood into
          // a finite difference.
          const MaskedSeries series = make_differenced_series();
          information.deviance =
              [&](const std::vector<double>& raw) -> std::optional<double> {
            const auto blocks = raw_blocks(raw);
            const auto fit = sarima_regression_likelihood(
                series, design, blocks[0], blocks[1], blocks[2], blocks[3],
                request_.frequency, 0, 0);
            if (fit.status != "available" ||
                !std::isfinite(fit.sum_squared_standardized) ||
                fit.finite_count == 0 ||
                !std::isfinite(fit.sum_log_finite_variances)) {
              return std::nullopt;
            }
            return fit.sum_squared_standardized *
                   detail::fdlibm_exp(fit.sum_log_finite_variances /
                            static_cast<double>(fit.finite_count));
          };
          information_result = final_information(information);
        }
        record.fx = information_result.fx;
        switch (information_result.status) {
          case final_information_status::available:
            record.fi_status = "available";
            break;
          case final_information_status::inverse_failed:
            record.fi_status = "inverse_failed";
            break;
          case final_information_status::final_point_rejected:
            record.fi_status = "final_point_rejected";
            break;
        }
        if (information_result.status != final_information_status::available) {
          // The JVM throw analogue (no LLPoint): the pinned catch maps the
          // cascade round onto failure.
          record.status = -1;
          record.cascade_ok = false;
          records.push_back(std::move(record));
          break;
        }
        record.asy_diagonal = information_result.asymptotic_covariance_diagonal;

        stage_ = "cascade test";
        FinalEstimatorRound test = final_estimator_test(
            information.orders, information.point, record.asy_diagonal,
            static_cast<int>(y_.size()), request_.tsig);
        record.status = test.status;
        record.p_after = test.orders.p;
        record.bp_after = test.orders.bp;
        record.q_after = test.orders.q;
        record.bq_after = test.orders.bq;
        records.push_back(std::move(record));
        if (test.status == 0) {
          records.back().cascade_ok = true;
          return true;
        }
        if (test.status > 1) {
          break;  // the pinned return false (round failure)
        }
        // status == 1: the reduced specification re-estimates next round
        // (setSpecification; the retained candidate stays, the next row-4
        // estimation overwrites it exactly as the JVM loop re-estimates).
        model_.desc.p = test.orders.p;
        model_.desc.q = test.orders.q;
        model_.desc.bp = test.orders.bp;
        model_.desc.bq = test.orders.bq;
      } catch (const std::exception&) {
        // The pinned catch(RuntimeException): "estimation faied", the round
        // fails; the modelling keeps whatever the partial run retained.
        record.status = -1;
        record.cascade_ok = false;
        records.push_back(std::move(record));
        break;
      }
    }
    return false;  // the five inconclusive rounds
  }

  // ---- the final description + downstream composition ------------------------------

  // The public model differences the regression-adjusted series, then runs
  // FastKalmanFilter on the stationary ARMA. Its residuals have one value
  // per stationary observation even when GLS estimates regression terms.
  std::vector<double> stock_regression() {
    ensure_domain();
    const auto design = build_raw_design();
    const auto& desc = model_.desc;
    const auto point = raw_point();
    std::vector<std::vector<double>> columns;
    for (auto index : gaps_) columns.push_back(diff_column(indicator(index)));
    if (desc.mean) columns.emplace_back(yd_.size(), 1.);
    for (std::size_t j = 0; j < design.columns; ++j) {
      const auto begin = design.values.begin() + j * y_.size();
      columns.push_back(diff_column(std::vector<double>(begin, begin + y_.size())));
    }
    detail::PinnedRegressionDiagnostics diagnostics;
    detail::PinnedDeviancesWorkspace workspace;
    const auto fit = workspace.evaluate(
        yd_, desc.p, desc.bp, desc.q, desc.bq, request_.frequency, columns, point,
        detail::PinnedComputerShape::Full, &diagnostics, gaps_.size());
    if (!fit || fit->b.size() != columns.size())
      throw std::runtime_error("stock X-13 final likelihood unavailable");

    auto residuals = std::move(diagnostics.qr_residuals);
    std::vector<double> adjusted;
    const auto m = gaps_.size(), ordinary = columns.size() - m;
    corrections_.assign(fit->b.begin(), fit->b.begin() + m);
    if (ordinary) {
      adjusted = y_;
      for (std::size_t j = 0; j < m; ++j) adjusted[gaps_[j]] -= corrections_[j];
      for (std::size_t j = 0; j < design.columns; ++j) {
        const double coefficient = fit->b[j + m + desc.mean];
        for (std::size_t i = 0; i < adjusted.size(); ++i)
          adjusted[i] += -coefficient * design.values[j * adjusted.size() + i];
      }
      auto stationary = diff_column(adjusted);
      if (desc.mean)
        for (auto& value : stationary) value -= fit->b[m];
      auto innovations = detail::pinned_fast_kalman_residuals(
          stationary, desc.p, desc.bp, desc.q, desc.bq, request_.frequency, point);
      if (!innovations)
        throw std::runtime_error("stock X-13 final residuals unavailable");
      residuals = std::move(*innovations);
    }
    if (residuals.size() != yd_.size() - (ordinary ? 0 : m))
      throw std::runtime_error("invalid stock X-13 residual length");
    const auto npar = 1 + columns.size() + point.size() - result_.fixed_parameter_count;
    if (yd_.size() <= npar || diagnostics.unscaled_covariance.size() != columns.size() * columns.size())
      throw std::runtime_error("invalid stock X-13 final covariance");
    detail::MissingAirlineUncertainty missing;
    if (m) {
      missing.positions = gaps_;
      if (full_.estimation_span)
        for (auto& index : missing.positions) index += full_.estimation_span->first;
      auto conditional = diagnostics.unscaled_covariance;
      if (ordinary) {
        detail::PinnedRegressionDiagnostics indicators;
        if (!workspace.evaluate(yd_, desc.p, desc.bp, desc.q, desc.bq, request_.frequency,
                {columns.begin(), columns.begin() + m}, point, detail::PinnedComputerShape::Fixed,
                &indicators, m))
          throw std::runtime_error("missing observation covariance unavailable");
        conditional = std::move(indicators.unscaled_covariance);
      }
      missing.covariance = detail::missing_prediction_covariance(diagnostics.unscaled_covariance,
          conditional, ordinary, m, fit->ssq_err, yd_.size() - npar);
      diagnostics.unscaled_covariance.clear();
      for (std::size_t i = 0; i < ordinary; ++i)
        for (std::size_t j = 0; j < ordinary; ++j)
          diagnostics.unscaled_covariance.push_back(missing.covariance[i * columns.size() + j]);
    }
    const double scale = m ? 1. : fit->ssq_err / static_cast<double>(yd_.size() - npar + 1);
    for (double& v : diagnostics.unscaled_covariance) v *= scale;
    result_.stock_likelihood = X13StockLikelihood{
        fit->ssq_err, npar - m, std::move(residuals), request_.first_year, start_month(),
        std::move(diagnostics.unscaled_covariance), {fit->b.begin() + m, fit->b.end()}, std::move(missing)};
    // Keep the exact stationary input to RegArmaProcessor. Differencing
    // the displayed linearized series instead changes finite differences.
    if (!result_.fixed_parameter_count && !point.empty()) {
      auto& response = result_.stock_likelihood->arma_response;
      result_.stock_likelihood->arma_level = std::move(adjusted);
      response = yd_;
      for (std::size_t j = 0; j < columns.size(); ++j)
        for (std::size_t i = 0; i < response.size(); ++i)
          response[i] -= columns[j][i] * fit->b[j];
    }
    result_.log_likelihood = fit->log_likelihood;
    return result_.stock_likelihood->coefficients;
  }

  void build_result(bool stock = false, const detail::MissingAirlineFit* missing = nullptr) {
    X13AutomaticFitResult& out = result_;
    out.log = model_.desc.log;
    out.mean = model_.desc.mean;
    out.p = model_.desc.p;
    out.q = model_.desc.q;
    out.bp = model_.desc.bp;
    out.bq = model_.desc.bq;
    out.d = model_.desc.d;
    out.bd = model_.desc.bd;

    const Estimation& estimation = estimation_required();
    // Export convention (pinned by the oracle's arma facts, 21-H.3): the
    // JVM surface is SarimaSpec.parameters(), where the AR and SAR blocks
    // carry the all-plus polynomial signs (a = -phi); MA/SMA already match
    // the driver's theta convention. The internal estimation keeps phi.
    out.coefficients = estimation.coefficients;
    for (const int block : {0, 2}) {
      for (double& v : out.coefficients[static_cast<std::size_t>(block)]) {
        v = -v;
      }
    }
    out.estimation_status = estimation.status;
    out.log_likelihood = estimation.log_likelihood;
    out.effective_observations = static_cast<std::size_t>(
        static_cast<int>(y_.size()) -
        (model_.desc.d + model_.desc.bd * request_.frequency));

    // The landing composition at the final point (the G2 recipe; never
    // bit-claimed): the outlier coefficients and the AICC echo.
    std::vector<double> regression;
    if (missing) {
      out.effective_observations -= missing->uncertainty.positions.size();
      out.stock_likelihood = X13StockLikelihood{missing->ssq, 3, missing->residuals,
          request_.first_year, start_month(), {}, {}, missing->uncertainty};
    } else if (stock || !gaps_.empty()) {
      out.effective_observations -= gaps_.size();
      regression = stock_regression();
    } else {
      auto fit = landing_fit();
      if (fit.status != "available")
        throw std::runtime_error("final likelihood unavailable: " + fit.status);
      regression = std::move(fit.coefficients);
    }
    std::size_t col = 0;
    if (model_.desc.mean) {
      ++col;
    }
    out.regressors = full_.regressors;
    for (const auto& reg : out.regressors)
      out.regressor_coefficients.push_back(reg.fixed ? *reg.fixed : regression.at(col++));
    if (calendar_) {
      X13StockCalendarFit record{*calendar_, calendar_names(), {}};
      for (std::size_t j = 0; j < record.names.size(); ++j) record.coefficients.push_back(regression.at(col++));
      out.stock_calendar = std::move(record);
    }
    if (td_landed_ || td_lp_column_ || easter_duration_ || td_preadjust_) {
      // The landed calendar variables (fitted model order: td columns, then
      // the lp column of the fork's column arm, then the landed easter
      // column of the stage-2 battery), one name entry per column.
      AutoCalendarLanding record;
      record.preadjusted = td_preadjust_;
      record.length_of_period = length_adjustment();
      record.julian_easter = request_.julian_easter;
      record.td_clustering = static_cast<int>(td_clustering());
      record.td_lp_column = td_lp_column_;
      record.easter_duration = easter_duration_;
      if (td_lp_column_ && leading_lp()) {
        record.names.push_back("lp");
        record.coefficients.push_back(regression.at(col++));
      }
      if (td_landed_) {
        record.trading_day_columns = full_.trading_day_columns;
        record.stock_day = request_.stock_day;
        const auto count = td_dim();
        for (std::size_t j = 0; j < count; ++j) {
          record.names.push_back("td");
          record.coefficients.push_back(regression.at(col++));
        }
      }
      if (td_lp_column_ && !leading_lp()) {
        record.names.push_back("lp");
        record.coefficients.push_back(regression.at(col++));
      }
      if (easter_duration_) {
        record.names.push_back("easter");
        record.coefficients.push_back(regression.at(col++));
      }
      for (const auto& column : calendar_columns_)
        record.columns.push_back(column);
      out.auto_calendar = std::move(record);
    }
    for (const OutlierVariable& variable : model_.desc.variables) {
      AutoVariableRecord record;
      record.automatic = out.variables.size() >= specified_count();
      record.name = variable.name;
      record.type = variable.type;
      record.regeffect = component_name(variable.effect);
      record.position = variable.position + (full_.estimation_span ? full_.estimation_span->first : 0);
      record.coefficient =
          col < regression.size() ? regression[col] : 0.;
      record.column.resize(full_.input.size());
      fill_outlier_column(record.type, record.position, full_.frequency, transitory_rate_, record.column);
      out.variables.push_back(std::move(record));
      ++col;
    }
    {
      const double neff = static_cast<double>(out.effective_observations);
      const double parameters =
          static_cast<double>(arma_dim_of(estimation.coefficients) - out.fixed_parameter_count +
                              regression.size() + 1);
      // AICC rides the ADJUSTED log-likelihood (LikelihoodStatistics.calc
      // reads adjustedLogLikelihood; the Builder adds the transformation
      // Jacobian): in log mode the JVM subtracts sum(log y_t) over the
      // estimation domain - the last n - d - 12*bd original values (pinned
      // by the oracle stats facts: ao -333.0415626 with d=0, bd=1; rw
      // -450.5425654 with d=1, bd=0; level cases carry no adjustment).
      double adjusted_log_likelihood = out.log_likelihood;
      if (calendar_) {
        adjusted_log_likelihood += calendar_adjustment_;
      } else if (out.log && td_preadjust_) {
        // The ATD preadjust arm: the LoP LogJacobian (sum log f over the
        // estimation domain, factors != 1 - the rsa2c accumulator
        // structure) minus the sum log z of the adjusted log series.
        const std::size_t skip = static_cast<std::size_t>(
            model_.desc.d + model_.desc.bd * request_.frequency);
        double jacobian = 0., zsum = 0.;
        for (std::size_t i = skip; i < y_.size(); ++i) {
          if (td_factors_[i] != 1.0) jacobian += detail::fdlibm_log(td_factors_[i]);
          zsum += fixed_effect_.empty() || !model_.fixed_effects_active ? y_[i] : y_[i] + fixed_effect_[i];
        }
        adjusted_log_likelihood += jacobian - zsum;
      } else if (out.log) {
        const std::size_t skip = static_cast<std::size_t>(
            model_.desc.d + model_.desc.bd * request_.frequency);
        for (std::size_t i = skip; i < request_.input.size(); ++i) {
          adjusted_log_likelihood -= detail::fdlibm_log(request_.input[i]);
        }
      }
      out.aicc = -2. *
                 (adjusted_log_likelihood -
                  neff * parameters / (neff - parameters - 1.));
    }

    compose(&estimation);
    if (out.status != "available") return;
    if (!stock && gaps_.empty()) {
      // M7 (item 27 cutover): the public automatic-route residual surface
      // (the probe's residuals / residuals.ser / residuals.lb /
      // residuals.doornikhansen getters, nine-case double-JVM oracle
      // validation/evidence/native/x13-automatic-diagnostics/). The stock
      // final-model producer is model-generic inside; the automatic route
      // reuses it verbatim, success path only. The landing_fit coefficient
      // echo above (never bit-claimed) stays the exported regression
      // surface; only the estimated log-likelihood is restored, because
      // the stock producer publishes the final-likelihood value the
      // estimated templates claim bit-exact.
      const double landing_log_likelihood = out.log_likelihood;
      stock_regression();
      out.log_likelihood = landing_log_likelihood;
    }
  }

  // Allocation, extension and X-11 run on the original series even if
  // only part of its history was used to estimate the model.
  void compose(const Estimation* estimation) {
    auto& out = result_;
    // The downstream composition in the pinned X13Kernel order (the fixed
    // fit's seam, decoder-shaped X-11 block: Msr seasonal requests and the
    // automatic Henderson length pass straight to the qualified unit).
    X13FitResult& fit_result = out.fit;
    fit_result.frequency = full_.frequency;
    fit_result.first_period = full_.first_period;
    fit_result.log = out.log;
    fit_result.seasonal = full_.seasonal;
    fit_result.trend_length = full_.trend_length;
    fit_result.sigma_set = full_.sigma.has_value();
    if (full_.sigma) {
      fit_result.sigma = *full_.sigma;
    }
    fit_result.lower_sigma = full_.lower_sigma;
    fit_result.upper_sigma = full_.upper_sigma;
    fit_result.msr_policy = full_.msr_policy;
    fit_result.mode_requested = full_.mode;
    fit_result.preprocessing = full_.preprocessing;
    fit_result.undefined_mode = !full_.preprocessing && full_.x11.undefined_mode;
    fit_result.seasonal_component = full_.x11.seasonal;
    fit_result.mode_effective = detail::x13_effective_mode(out.log, full_.mode);
    // The pinned process semantics (item 21-H.4): the spec horizons are
    // month counts; a negative value means |h| annual frequencies.
    const int nb = estimation ? backcast_ : 0;
    const int nf = estimation ? forecast_ : 0;
    fit_result.backcast = nb;
    fit_result.forecast = nf;

    X13PreadjustInput preadjust;
    preadjust.input = full_.input;
    for (std::size_t i = 0; i < gaps_.size(); ++i) {
      auto& value = preadjust.input[gaps_[i] + (full_.estimation_span ? full_.estimation_span->first : 0)];
      if (out.log) value = detail::fdlibm_exp(detail::fdlibm_log(value) - corrections_.at(i));
      else value -= corrections_.at(i);
    }
    preadjust.log = out.log;
    preadjust.backcast = nb;
    preadjust.forecast = nf;
    if (nb != 0 || nf != 0) {
      // The landing stochastic component on the JVM SarimaModel surface
      // (the AR blocks carry the all-plus polynomial signs, the same export
      // convention as the oracle's arma facts) plus the mean-correction
      // flag, the exact inputs of the pinned ExactArimaForecasts route.
      ArimaForecastModel forecasts_model;
      forecasts_model.period = full_.frequency;
      forecasts_model.p = out.p;
      forecasts_model.q = out.q;
      forecasts_model.bp = out.bp;
      forecasts_model.bq = out.bq;
      forecasts_model.d = out.d;
      forecasts_model.bd = out.bd;
      forecasts_model.mean_correction = out.mean || full_.fixed_drift;
      // The estimation block layout is [ar, ma, sar, sma] (the export flips
      // the two AR blocks {0,2}); the JVM SarimaModel parameter surface is
      // [ar, sar, ma, sma] with the all-plus polynomial signs on the AR
      // blocks (SarimaModel.parameters(), probe-verified in the pinning
      // notes section E).
      const std::array<std::vector<double>, 4>& blocks = estimation->coefficients;
      forecasts_model.phi.assign(blocks[0].size(), 0.);
      forecasts_model.bphi.assign(blocks[2].size(), 0.);
      for (std::size_t i = 0; i < blocks[0].size(); ++i)
        forecasts_model.phi[i] = -blocks[0][i];
      for (std::size_t i = 0; i < blocks[2].size(); ++i)
        forecasts_model.bphi[i] = -blocks[2][i];
      forecasts_model.theta = blocks[1];
      forecasts_model.btheta = blocks[3];
      preadjust.arima = forecasts_model;
    }
    const auto offset = static_cast<std::int64_t>(full_.first_period - 1) - nb;
    const int period = full_.frequency;
    const int first = static_cast<int>((offset % period + period) % period);
    const auto year = full_.first_year + (offset - first) / period;
    if ((out.stock_calendar || out.auto_calendar) && (year < 1 || year > 9999))
      throw std::invalid_argument("extended X-13 calendar is outside the supported year range");
    const calendar_domain extended{static_cast<int>(year), first * (12 / period) + 1, period,
        static_cast<int>(full_.input.size()) + nb + nf};
    if (out.stock_calendar) {
      const auto& record = *out.stock_calendar;
      const auto columns = x13_rsa2c_calendar_columns(record.selection, out.log, extended);
      for (std::size_t i = 0; i < columns.size(); ++i) {
        const auto cls = record.names[i] == "easter" ? X13VariableClass::moving_holiday : X13VariableClass::days_related;
        preadjust.variables.push_back({cls, X13Component::calendar_effect, {record.coefficients[i]}, {columns[i]}});
      }
      if (out.log && record.selection.working_days) {
        preadjust.leap_forward = x13_rsa2c_leap_factors(extended, false);
        preadjust.leap_reverse = x13_rsa2c_leap_factors(extended, true);
      }
    }
    if (out.auto_calendar) {
      // The landed calendar enters the downstream composition as the
      // days-related/moving-holiday calendar the stock pattern uses:
      // contrast columns (plus the lp column of the fork's column arm, then
      // the landed easter column) over the extended calendar, and the leap
      // factor pair when the preadjust arm is live.
      const auto& record = *out.auto_calendar;
      std::vector<std::vector<double>> columns;
      if (td_landed_) {
        if (record.stock_day) columns = stock_trading_days(record.stock_day, extended);
        else columns = custom_days_.empty() ? trading_days_contrast(td_clustering(), extended)
                                            : record.trading_day_columns;
      }
      if (td_lp_column_) columns.insert(leading_lp() ? columns.begin() : columns.end(),
                                        length_of_period_column(lp_type(), extended));
      std::size_t landed = 0;
      for (const auto& column : columns)
        preadjust.variables.push_back({X13VariableClass::days_related,
            X13Component::calendar_effect, {record.coefficients[landed++]},
            {column}});
      if (easter_duration_)
        preadjust.variables.push_back({X13VariableClass::moving_holiday,
            X13Component::calendar_effect, {record.coefficients[landed++]},
            {holiday_column(easter_duration_, record.julian_easter, extended)}});
      if (record.preadjusted) {
        preadjust.leap_forward = period_factors(record.length_of_period, extended, false);
        preadjust.leap_reverse = period_factors(record.length_of_period, extended, true);
      }
    }
    for (std::size_t j = 0; j < out.regressors.size(); ++j) {
      const auto& reg = out.regressors[j];
      preadjust.variables.push_back({reg.cls, reg.effect,
          {out.regressor_coefficients[j]}, {reg.values}});
    }
    for (const AutoVariableRecord& variable : out.variables) {
      X13AllocationVariable allocation;
      allocation.cls = X13VariableClass::outlier;
      allocation.effect = outlier_effect(variable.type);
      allocation.coefficient = {variable.coefficient};
      // The pinned factory fill over the extended calendar: the zero-ended
      // LS/SO patterns reach back across the position into the backcast
      // window, the TC ramp runs into the forecast one (the JVM reg-column
      // probe, pinning notes section J).
      std::vector<double> column(
          static_cast<std::size_t>(nb) + full_.input.size() +
              static_cast<std::size_t>(nf),
          0.);
      fill_outlier_column(variable.type,
          static_cast<std::size_t>(nb) + variable.position, full_.frequency,
          transitory_rate_, column);
      allocation.columns = {std::move(column)};
      preadjust.variables.push_back(std::move(allocation));
    }
    fit_result.preadjustment = x13_preadjust(preadjust);
    if (fit_result.preadjustment.status != "available") {
      fit_result.status = fit_result.preadjustment.status;  // verbatim
      out.status = fit_result.status;
      AutoDecisionRecord entry;
      entry.stage = "final";
      entry.notes = {"preadjust refused", fit_result.status};
      push(std::move(entry));
      return;
    }

    const int extended_first_period =
        ((full_.first_period - 1 - nb) % full_.frequency +
            full_.frequency) %
            full_.frequency +
        1;
    MaskedSeries series;
    series.values = fit_result.preadjustment.out;
    series.missing.assign(fit_result.preadjustment.out.size(), 0);
    // With preprocessing disabled JD does not extend the series. X-11
    // still excludes the specified endpoint counts during filter selection.
    const int selection_nb = estimation ? nb : backcast_;
    const int selection_nf = estimation ? nf : forecast_;
    fit_result.selection = x11_selection_pass(
        series, full_.frequency, extended_first_period, full_.seasonal,
        full_.trend_length, *full_.sigma, full_.msr_policy,
        full_.lower_sigma, full_.upper_sigma, selection_nb, selection_nf,
        fit_result.mode_effective, {}, full_.x11);
    if (fit_result.selection.status != "available") {
      fit_result.status = fit_result.selection.status;  // verbatim
      out.status = fit_result.status;
      AutoDecisionRecord entry;
      entry.stage = "final";
      entry.notes = {"downstream refused", fit_result.status};
      push(std::move(entry));
      return;
    }
    if (fit_result.mode_effective == X11DecompositionMode::log_additive) {
      detail::x13_log_additive_results(fit_result.selection, full_.x11, full_.frequency, extended_first_period,
                         fit_result.preadjustment.out, fit_result.d10,
                         fit_result.d11, fit_result.d12, fit_result.d13);
    } else {
      fit_result.d10 = fit_result.selection.d.d10.values;
      fit_result.d11 = fit_result.selection.d.d11.values;
      fit_result.d12 = fit_result.selection.d.d12.values;
      fit_result.d13 = fit_result.selection.d.d13.values;
    }
    fit_result.c17 = fit_result.selection.c.c17.values;
    X13RestoreInput restore;
    restore.pre = fit_result.preadjustment;
    restore.d10 = fit_result.d10;
    restore.d11 = fit_result.d11;
    restore.d12 = fit_result.d12;
    restore.d13 = fit_result.d13;
    restore.c17 = fit_result.c17;
    restore.mode = fit_result.mode_effective;
    restore.preprocessing = fit_result.preprocessing;
    restore.backcast = nb;
    restore.forecast = nf;
    fit_result.finals = x13_restore(restore);
    fit_result.finalSA = fit_result.finals.d11final;
    fit_result.finalTrend = fit_result.finals.d12final;
    fit_result.finalIrregular = fit_result.finals.d13final;
    fit_result.status = "available";

    AutoDecisionRecord entry;
    entry.stage = "final";
    entry.scalars = {{"p", out.p},
                     {"q", out.q},
                     {"bp", out.bp},
                     {"bq", out.bq},
                     {"d", out.d},
                     {"bd", out.bd},
                     {"mean", out.mean ? 1. : 0.},
                     {"log", out.log ? 1. : 0.},
                     {"n_outliers", static_cast<double>(out.variables.size())},
                     {"log_likelihood", out.log_likelihood},
                     {"aicc", out.aicc}};
    entry.notes = {"downstream composed", "available"};
    push(std::move(entry));
    out.status = "available";
  }

  // ---- state ------------------------------------------------------------------------

  const X13AutomaticRequest& request_;
  const X13AutomaticRequest& full_;
  const std::vector<std::size_t>& gaps_;
  std::vector<double> corrections_;
  X13AutomaticFitResult& result_;
  const int backcast_;
  const int forecast_;

  Modelling model_;
  std::unique_ptr<Modelling> reference_;

  double va0_ = 0.;
  double curva_ = 0.;
  double pcr_ = 0.;
  int loop_ = 0;
  int round_ = 0;
  double plbox0_ = 0.;
  double rvr0_ = 0.;
  double rtval0_ = 0.;
  bool need_outliers_ = false;
  bool need_auto_modelling_ = false;
  std::optional<ModelControllerResult> last_accept_;
  std::string stage_ = "init";
};

}  // namespace

// ---------------------------------------------------------------------------
// The public entry point.
// ---------------------------------------------------------------------------

namespace {
X13AutomaticFitResult fit_regular(const X13AutomaticRequest& request, bool fixed_structure,
    bool calendar = false, const detail::MissingAirlineFit* missing = nullptr,
    const std::vector<std::size_t>& gaps = {}) {
  X13AutomaticFitResult out;

  // Validate the supported frequencies before the frequency-dependent shape.
  if (request.input.empty()) {
    throw std::invalid_argument("x13 automatic fit requires a non-empty series");
  }
  if (request.frequency != 12 && request.frequency != 4) {
    out.status = "unsupported:x13 automatic fit monthly or quarterly series only";
    return out;
  }
  if (request.first_period < 1 || request.first_period > request.frequency) {
    throw std::invalid_argument(
        "x13 automatic fit first_period must be between 1 and frequency");
  }
  if (request.seasonal.size() != static_cast<std::size_t>(request.frequency)) {
    throw std::invalid_argument(
        "x13 automatic fit seasonal requests have one entry per calendar period");
  }
  if (request.input.size() <= 13) {
    throw std::invalid_argument(
        "x13 automatic fit series too short for the airline start");
  }
  if (request.outliers_used && request.outlier_types.empty()) {
    throw std::invalid_argument(
        "x13 automatic fit outlier detection needs at least one type");
  }

  if (request.preprocessing &&
      (request.allow_endpoint_gaps || (std::isfinite(request.input.front()) && std::isfinite(request.input.back()))) &&
      std::none_of(request.input.begin(), request.input.end(), [](double v) { return std::isinf(v); }) &&
      std::any_of(request.input.begin(), request.input.end(), [](double v) { return std::isnan(v); })) {
    auto prepared = request;
    auto positions = detail::initialize_missing(prepared.input, request.allow_endpoint_gaps);
    // Interpolate on the observed domain, then index the likelihood
    // columns relative to the estimation sample, including boundary gaps.
    if (request.estimation_span) {
      const auto [first, last] = *request.estimation_span;
      if (first < 0 || last < first || positions.front() < static_cast<std::size_t>(first) ||
          positions.back() > static_cast<std::size_t>(last))
        throw std::invalid_argument("missing observations must lie within the X-13 estimation span");
      for (auto& index : positions) index -= first;
    }
    return fit_regular(prepared, fixed_structure, calendar, nullptr, positions);
  }
  // The fail-closed matrix, in the contract order (the monthly refusal
  // already ran above, as the first shape-independent domain gate).
  for (const double value : request.input) {
    if (!std::isfinite(value)) {
      out.status =
          "unsupported:x13 automatic fit requires a complete finite series";
      return out;
    }
  }
  if (!request.sigma) {
    out.status = "unsupported:x13 fit requires an explicit sigma policy";
    return out;
  }
  // 21-I narrowed gate: the calendar and user-variable flags still refuse
  // verbatim (the string is pinned by the contract matrix and the envelope);
  // automatic_trading_days runs the CEDM ATD machine (stage 1) and
  // use_easter_detection the EasterDetectionModule battery (stage 2).
  if (request.use_calendar_detection || request.use_user_variables) {
    out.status =
        "unsupported:x13 automatic fit defers calendar/easter/TD/user "
        "detection (21-I)";
    return out;
  }
  if (request.stock_day < 0 || request.stock_day > 31 ||
      (request.stock_day && !request.trading_day_columns.empty()))
    throw std::invalid_argument("invalid stock trading-day configuration");
  if (request.initial_easter_duration < 0 || request.initial_easter_duration > 28)
    throw std::invalid_argument("Easter duration must lie between 1 and 28 days");
  if ((request.automatic_trading_days || request.retain_trading_days) &&
      (request.td_clustering < 0 || request.td_clustering > 8 ||
       !(request.td_estimation_eps > 0.))) {
    throw std::invalid_argument(
        "x13 automatic fit td machine requests an unsupported clustering/eps");
  }
  if (request.use_easter_detection &&
      (!(request.easter_estimation_eps > 0.) ||
       request.easter_durations.empty() ||
       std::any_of(request.easter_durations.begin(),
                   request.easter_durations.end(),
                   [](int d) { return d < 1 || d > 28; }))) {
    throw std::invalid_argument(
        "x13 automatic fit easter battery requests unsupported durations/eps");
  }
  const auto months = [&](int count) -> std::int64_t {
    return count < 0 ? -static_cast<std::int64_t>(count) * request.frequency : count;
  };
  const auto backcast = months(request.backcast);
  const auto forecast = months(request.forecast);
  const auto max_length = std::min<std::size_t>(
      std::numeric_limits<int>::max(), request.input.max_size());
  if (request.input.size() > max_length ||
      static_cast<std::uint64_t>(backcast + forecast) > max_length - request.input.size()) {
    throw std::invalid_argument("x13 automatic fit extended series exceeds the supported index range");
  }
  if (request.outlier_span &&
      (request.outlier_span->first < 0 ||
       request.outlier_span->second < request.outlier_span->first ||
       static_cast<std::size_t>(request.outlier_span->second) >= request.input.size()))
    throw std::invalid_argument("outlier detection span is outside the observed series");
  if (!request.fixed_coefficients.empty() && !request.fixed_orders)
    throw std::invalid_argument("fixed coefficients require fixed orders");
  if (request.fixed_orders) {
    const auto& orders = *request.fixed_orders;
    if (std::any_of(orders.begin(), orders.end(), [](int n) { return n < 0 || n > 16; }) ||
        static_cast<std::size_t>(orders[1] + request.frequency * orders[4]) >= request.input.size())
      throw std::invalid_argument("invalid fixed X-13 SARIMA orders for this series");
    const auto n = static_cast<std::size_t>(orders[0] + orders[2] + orders[3] + orders[5]);
    if ((!request.fixed_coefficients.empty() && request.fixed_coefficients.size() != n) ||
        std::any_of(request.fixed_coefficients.begin(), request.fixed_coefficients.end(),
                    [](const auto& v) { return v && !std::isfinite(*v); }))
      throw std::invalid_argument("fixed coefficients must match the ARMA orders and be finite");
  }
  for (const auto* terms : {&request.specified_outliers, &request.fixed_outliers}) {
    for (auto it = terms->begin(); it != terms->end(); ++it) {
      if (it->second >= request.input.size() || std::find(terms->begin(), it, *it) != it)
        throw std::invalid_argument("specified outliers must be unique and inside the observed series");
    }
  }

  for (const auto& column : request.trading_day_columns) {
    if (column.size() != request.input.size() + backcast + forecast ||
        std::any_of(column.begin(), column.end(), [](double x) { return !std::isfinite(x); }))
      throw std::invalid_argument("trading-day regressors must cover the full extended domain");
  }
  for (const auto& reg : request.regressors) {
    if (reg.values.size() != request.input.size() + backcast + forecast ||
        (reg.fixed && !std::isfinite(*reg.fixed)) ||
        std::any_of(reg.values.begin(), reg.values.end(), [](double x) { return !std::isfinite(x); }))
      throw std::invalid_argument("regressors must be finite over the full extended domain");
  }
  // Fixed calendar variables use the same columns and extended domain
  // as their estimated counterparts. Only free columns enter the GLS fit.
  if (request.preprocessing && (!request.fixed_td.empty() || request.fixed_lp || request.fixed_easter)) {
    auto spec = request;
    const auto offset = request.first_period - 1 - backcast;
    const int f = request.frequency;
    const int month = static_cast<int>((offset % f + f) % f);
    const auto year = request.first_year + (offset - month) / f;
    if (year < std::numeric_limits<int>::min()) throw std::invalid_argument("invalid calendar year");
    const calendar_domain domain{static_cast<int>(year), month * (12 / f) + 1, f,
        static_cast<int>(request.input.size() + backcast + forecast)};
    const auto add = [&](const char* name, X13VariableClass cls, std::vector<double> values,
                         std::optional<double> coefficient) {
      spec.regressors.push_back({std::move(values), cls, X13Component::calendar_effect, coefficient, name});
    };
    if (!spec.fixed_td.empty() && spec.retain_trading_days) {
      auto columns = spec.stock_day ? stock_trading_days(spec.stock_day, domain) :
          trading_days_contrast(static_cast<day_clustering>(spec.td_clustering), domain);
      if (spec.fixed_td.size() != columns.size())
        throw std::invalid_argument("coefficient count must match the trading-day contrasts");
      for (std::size_t j = 0; j < columns.size(); ++j)
        add("td", X13VariableClass::days_related, std::move(columns[j]), spec.fixed_td[j]);
      spec.retain_trading_days = false;
    }
    if (request.retain_trading_days && (request.fixed_lp || !request.fixed_td.empty()) &&
        request.td_leap_year) {
      const auto type = request.td_length_of_period ? calendar_lop::length_of_period : calendar_lop::leap_year;
      add("lp", X13VariableClass::days_related, length_of_period_column(type, domain), request.fixed_lp);
      spec.td_leap_year = false;
    }
    if (request.fixed_easter && request.initial_easter_duration && !request.use_easter_detection) {
      add("easter", X13VariableClass::moving_holiday,
          holiday_column(request.initial_easter_duration, request.julian_easter, domain), request.fixed_easter);
      spec.initial_easter_duration = 0;
    }
    spec.fixed_td.clear();
    spec.fixed_lp.reset();
    spec.fixed_easter.reset();
    return fit_regular(spec, fixed_structure, calendar, missing, gaps);
  }
  std::optional<X13AutomaticRequest> selected;
  if (request.preprocessing && request.estimation_span) {
    const int first = request.estimation_span->first, last = request.estimation_span->second;
    if (first < 0 || last < first || static_cast<std::size_t>(last) >= request.input.size() ||
        last - first < 13 || (request.fixed_orders && (*request.fixed_orders)[1] +
          request.frequency * (*request.fixed_orders)[4] > last - first))
      throw std::invalid_argument("invalid X-13 estimation span");
    auto& part = selected.emplace(request);
    const auto start = static_cast<std::int64_t>(first) + request.first_period - 1;
    const auto year = request.first_year + start / request.frequency;
    if (year > std::numeric_limits<int>::max()) throw std::invalid_argument("invalid estimation year");
    part.first_year = static_cast<int>(year);
    part.first_period = static_cast<int>(start % request.frequency) + 1;
    const auto tail = request.input.size() - last - 1;
    const auto crop = [first, tail](std::vector<double>& values) {
      values.resize(values.size() - tail);
      values.erase(values.begin(), values.begin() + first);
    };
    crop(part.input);
    for (auto& col : part.trading_day_columns) crop(col);
    for (auto& reg : part.regressors) crop(reg.values);
    for (auto* terms : {&part.specified_outliers, &part.fixed_outliers}) {
      terms->erase(std::remove_if(terms->begin(), terms->end(), [first, last](const auto& pair) {
        return pair.second < static_cast<std::size_t>(first) || pair.second > static_cast<std::size_t>(last);
      }), terms->end());
      for (auto& pair : *terms) pair.second -= first;
    }
    if (part.outlier_span) {
      auto& [lo, hi] = *part.outlier_span;
      lo = std::max(first, lo) - first;
      hi = std::min(last, hi) - first;
      if (lo > hi) {
        part.outlier_span.reset();
        part.outliers_used = false;
      }
    }
  }
  AutomaticPipeline pipeline(selected ? *selected : request, request, out,
                             static_cast<int>(backcast), static_cast<int>(forecast), gaps);
  try {
    pipeline.run(fixed_structure, calendar, missing);
    if (selected && out.stock_likelihood) {
      out.stock_likelihood->start_year = request.first_year;
      out.stock_likelihood->start_month = (request.first_period - 1) * (12 / request.frequency) + 1;
    }
  } catch (const std::runtime_error& error) {
    // The pinned catch(Exception) -> return null: the failed: status with
    // the chain kept so far (the invalid_argument shape violations of the
    // seams below propagate to the caller, as documented).
    out.status = "failed:" + pipeline.stage();
    AutoDecisionRecord entry;
    entry.stage = "failed";
    entry.round = pipeline.round();
    entry.notes = {error.what()};
    out.chain.push_back(std::move(entry));
  }
  return out;
}

X13AutomaticFitResult fit_stock_airline(const std::vector<double>& observations,
                                        int year, int first_period, int frequency, bool detect_outliers, bool calendar = false) {
  auto spec = x13_estimated_request(observations, year, first_period, frequency, detect_outliers, calendar);
  if (detect_outliers &&
      std::any_of(observations.begin(), observations.end(), [](double v) { return std::isnan(v); }))
    return x13_automatic_fit(spec);
  // Unmodified templates use the specialized airline calendar pass.
  spec.fixed_orders.reset();
  spec.automatic_trading_days = spec.use_easter_detection = false;
  if (!detect_outliers && !calendar &&
      std::any_of(observations.begin(), observations.end(), [](double v) { return std::isnan(v); })) {
    const auto fit = detail::estimate_missing_airline(observations, frequency, false);
    spec.input = fit.series;
    return fit_regular(spec, true, false, &fit);
  }
  return fit_regular(spec, true, calendar);
}
}  // namespace

X13AutomaticRequest x13_estimated_request(const std::vector<double>& observations,
    int year, int first_period, int frequency, bool detect_outliers, bool calendar) {
  if (year < 1 || year > 9999)
    throw std::invalid_argument("estimated X-13 requires a start year between 1 and 9999");
  X13AutomaticRequest spec{};
  spec.input = observations;
  spec.first_year = year;
  spec.first_period = first_period;
  spec.frequency = frequency;
  spec.precision = 1e-7;
  spec.tcrate = 0.7;
  spec.mean_test_initial = 1.96;
  spec.outliers_used = detect_outliers;
  spec.aicc_log_correction = -2.;
  spec.outlier_max_round = spec.outlier_max_outliers = 30;
  if (detect_outliers) {
    spec.outlier_types = {OutlierType::Additive, OutlierType::LevelShift,
                          OutlierType::TransitoryChange};
  }
  if (frequency == 12 || frequency == 4) spec.seasonal.assign(frequency, X11SeasonalRequest::msr);
  spec.sigma = X11SigmaPolicy::legacy;
  spec.forecast = -1;
  spec.fixed_orders = std::array<int, 6>{0, 1, 1, 0, 1, 1};
  if (!detect_outliers) spec.fixed_log = false;
  spec.automatic_trading_days = spec.use_easter_detection = calendar;
  return spec;
}

int jvm_aicc_select_best(double baseline_aicc,
                         const std::vector<double>& candidates_aicc,
                         double aic_diff) {
  int best = -1;
  double val = 0.;
  for (std::size_t k = 0; k < candidates_aicc.size(); ++k) {
    const double aicc = candidates_aicc[k];
    if (best < 0 || jvm_lt(aicc, val)) {
      val = aicc;
      best = static_cast<int>(k);
    }
  }
  if (best >= 0 && !jvm_lt(val, baseline_aicc - aic_diff)) best = -1;
  return best;
}

X13AutomaticFitResult x13_automatic_fit(const X13AutomaticRequest& request) {
  if (!request.fixed_orders) return fit_regular(request, false);
  auto fixed = request;
  fixed.check_mu = false;
  fixed.mean_test_initial = 0.;
  return fit_regular(fixed, true);
}

X13AutomaticFitResult x13_estimated_rsa0(const std::vector<double>& observations, int year, int month) {
  return x13_estimated_rsa0_at_frequency(observations, year, month, 12);
}

X13AutomaticFitResult x13_estimated_rsa0_at_frequency(const std::vector<double>& observations, int year, int first_period, int frequency) {
  return fit_stock_airline(observations, year, first_period, frequency, false);
}

X13AutomaticFitResult x13_estimated_rsa1(const std::vector<double>& observations, int year, int month) {
  return x13_estimated_rsa1_at_frequency(observations, year, month, 12);
}

X13AutomaticFitResult x13_estimated_rsa1_at_frequency(const std::vector<double>& observations, int year, int first_period, int frequency) {
  return fit_stock_airline(observations, year, first_period, frequency, true);
}

X13AutomaticFitResult x13_estimated_rsa2c(const std::vector<double>& observations, int year, int month) {
  return x13_estimated_rsa2c_at_frequency(observations, year, month, 12);
}

X13AutomaticFitResult x13_estimated_rsa2c_at_frequency(const std::vector<double>& observations, int year, int first_period, int frequency) {
  return fit_stock_airline(observations, year, first_period, frequency, true, true);
}


namespace {
bool residual_count_matches(const X13AutomaticFitResult& fit) {
  const auto& stats = *fit.stock_likelihood;
  const auto corrections = stats.coefficients.empty() ? 0 : stats.missing.positions.size();
  return stats.full_residuals.size() == fit.effective_observations + corrections;
}

const X13StockLikelihood& stock_likelihood(const X13AutomaticFitResult& fit) {
  if (fit.status != "available" || !fit.stock_likelihood || fit.p || fit.bp || fit.mean ||
      fit.q != 1 || fit.bq != 1 || fit.d != 1 || fit.bd != 1 ||
      fit.coefficients[1].size() != 1 || fit.coefficients[3].size() != 1 ||
      fit.effective_observations <= fit.stock_likelihood->estimated_parameters ||
      !residual_count_matches(fit))
    throw std::invalid_argument("requires a complete stock X-13 airline fit");
  return *fit.stock_likelihood;
}
} // namespace

X13StockResidualDiagnostics x13_stock_residual_diagnostics(const X13AutomaticFitResult& fit) {
  const auto& stats = stock_likelihood(fit);
  return {tramo_residual_standard_error(stats.residual_ssq, static_cast<int>(fit.effective_observations),
                                        static_cast<int>(stats.estimated_parameters)),
          fit.fit.frequency == 4 ? tramo_residual_ljung_box(stats.full_residuals, 2, 16) :
            monthly_airline_residual_ljung_box(stats.full_residuals), portable_residual_normality(stats.full_residuals)};
}

X13StockResidualDiagnostics x13_automatic_residual_diagnostics(const X13AutomaticFitResult& fit) {
  if (fit.status != "available" || !fit.stock_likelihood ||
      !residual_count_matches(fit) ||
      fit.effective_observations <= fit.stock_likelihood->estimated_parameters)
    throw std::invalid_argument("requires an available X-13 automatic fit with the final-model residual surface");
  const auto& stats = *fit.stock_likelihood;
  // The Ljung-Box hyperparameter count mirrors the free regular+seasonal
  // ARMA parameter count (the 24-lag statistic; the oracle's df annotations
  // 22/21/20 for the (0,1,1)(0,1,1), (1,0,1)(0,1,1) and (2,0,1)(0,1,1)
  // landings pin the rule). Doornik-Hansen mirrors the bridge capture
  // domain, where Math.pow runs on the intrinsic path
  // (tramo_residual_normality, the pinned precedent of the
  // tramo-seats-bridge residual diagnostics panels); the stock consumer
  // above pins the estimated-template capture domain, where the pow
  // intrinsics are disabled and the StrictMath bytecode semantics are
  // mirrored by portable_residual_normality.
  return {tramo_residual_standard_error(stats.residual_ssq, static_cast<int>(fit.effective_observations),
                                        static_cast<int>(stats.estimated_parameters)),
          tramo_residual_ljung_box(stats.full_residuals, fit.p + fit.q + fit.bp + fit.bq - fit.fixed_parameter_count, fit.fit.frequency == 4 ? 16 : 24),
          tramo_residual_normality(stats.full_residuals)};
}

X13StockForecastErrors x13_stock_forecast_errors(const X13AutomaticFitResult& fit, int months) {
  const auto& stats = stock_likelihood(fit);
  if (!stats.missing.positions.empty()) return x13_automatic_forecast_errors(fit, months);
  const auto& observed = fit.fit.preadjustment.a1;
  const int period = fit.fit.frequency;
  if (months < 0 || observed.size() != fit.effective_observations + stats.missing.positions.size() + period + 1)
    throw std::invalid_argument("invalid stock X-13 forecast domain");
  if (!months) return {"no_requested_predictions", {}};
  if (observed.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() - months))
    throw std::length_error("extended stock X-13 forecast domain exceeds index range");
  const calendar_domain domain{stats.start_year, stats.start_month, period, static_cast<int>(observed.size()) + months};
  std::vector<double> response = observed, coefficients;
  std::vector<std::vector<double>> columns;
  if (fit.stock_calendar) {
    const auto& calendar = *fit.stock_calendar;
    columns = x13_rsa2c_calendar_columns(calendar.selection, fit.log, domain);
    coefficients = calendar.coefficients;
    if (coefficients.size() != columns.size()) throw std::invalid_argument("invalid stock X-13 calendar design");
    if (fit.log && calendar.selection.working_days) {
      const auto factors = x13_rsa2c_leap_factors(domain, false);
      for (std::size_t i = 0; i < response.size(); ++i) response[i] *= factors[i];
    }
  }
  if (fit.log) for (auto& value : response) value = detail::fdlibm_log(value);
  std::size_t regressor_position = fit.mean ? 1 : 0;
  for (const auto& reg : fit.regressors) {
    if (reg.values.size() < fit.fit.backcast + observed.size() + months)
      throw std::invalid_argument("regressor does not cover the forecast horizon");
    auto begin = reg.values.begin() + fit.fit.backcast;
    if (reg.fixed) {
      for (std::size_t i = 0; i < observed.size(); ++i) response[i] -= *reg.fixed * begin[i];
    } else {
      columns.insert(columns.begin() + regressor_position++,
                     std::vector<double>(begin, begin + observed.size() + months));
    }
  }
  for (const auto& effect : fit.variables) {
    auto& column = columns.emplace_back(observed.size() + months);
    fill_outlier_column(effect.type, effect.position, period, transitory_change_rate(period, fit.monthly_tc_rate), column);
    coefficients.push_back(effect.coefficient);
  }
  const auto p = coefficients.size();
  if (p + 3 != stats.estimated_parameters || stats.regression_covariance.size() != p * p)
    throw std::invalid_argument("invalid stock X-13 regression covariance");
  const double variance = stats.residual_ssq / static_cast<double>(fit.effective_observations - stats.estimated_parameters);
  auto errors = detail::airline_forecast_uncertainty(std::move(response), columns, false, fit.log,
      fit.coefficients[1][0], fit.coefficients[3][0], coefficients, stats.regression_covariance, variance, months, period);
  if (!errors) return {"covariance_range", {}};
  return {"available", std::move(*errors)};
}

namespace {

// The JVM mean-correction design column (TrendConstantFactory.compute, whose
// recurrence polynomial is UnitRoots.D(d).times(UnitRoots.D(period, bd)) -
// UnitRoots.D(k) is the SPARSE 1 - B^k, coefficients [0] = 1 and [k] = -1
// (javap UnitRoots D(int): fromDegree(k) with [0] = 1, [k] = -1), NOT the
// binomial (1 - B)^k - and D(period, 0) is Polynomial.ONE). The column is the
// zero-seeded step response of that polynomial: zeros before degree
// d + 12*bd, then value 1 - sum_i poly_i * value[t - i]. With d = 1 the two
// readings coincide and the column is the whole-year counter 0, 1, ... the
// captures show; with no differencing it degenerates to the constant one. At
// d = 2 the sparse reading is the paired-step column (0, 0, 1, 1, 2, 2, ...)
// the TrendConstantFactory probe and the td7noe/tdeff dmx rows show - the
// binomial (1 - B)^2 reading would grow quadratically and diverge.
std::vector<double> trend_constant_column(int d, int bd, std::size_t len, int frequency) {
  std::vector<double> difference(static_cast<std::size_t>(d + frequency * bd + 1), 0.);
  difference[0] = 1.;
  if (d > 0) difference[d] -= 1.;
  if (bd > 0) difference[frequency * bd] -= 1.;
  if (d > 0 && bd > 0) difference[d + frequency * bd] += 1.;
  const std::size_t degree = difference.size() - 1;
  std::vector<double> column(len, 0.);
  for (std::size_t t = degree; t < len; ++t) {
    double value = 1.;
    for (std::size_t i = 1; i <= degree; ++i) value -= difference[i] * column[t - i];
    column[t] = value;
  }
  return column;
}

} // namespace

X13StockForecastErrors x13_automatic_forecast_errors(const X13AutomaticFitResult& fit, int months) {
  if (fit.status != "available" || !fit.stock_likelihood ||
      !residual_count_matches(fit) ||
      fit.effective_observations <= fit.stock_likelihood->estimated_parameters)
    throw std::invalid_argument("requires an available X-13 automatic fit with the final-model likelihood surface");
  if (months < 0) throw std::invalid_argument("invalid X-13 forecast horizon");
  if (!months) return {"no_requested_predictions", {}};
  const auto& stats = *fit.stock_likelihood;
  const auto& observed = fit.fit.preadjustment.a1;
  if (observed.empty() ||
      observed.size() != fit.effective_observations + fit.excluded_observations + stats.missing.positions.size() +
          static_cast<std::size_t>(fit.d + fit.fit.frequency * fit.bd))
    throw std::invalid_argument("invalid X-13 automatic forecast domain");
  if (observed.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() - months))
    throw std::length_error("extended X-13 automatic forecast domain exceeds index range");
  if (fit.coefficients[0].size() != static_cast<std::size_t>(fit.p) ||
      fit.coefficients[1].size() != static_cast<std::size_t>(fit.q) ||
      fit.coefficients[2].size() != static_cast<std::size_t>(fit.bp) ||
      fit.coefficients[3].size() != static_cast<std::size_t>(fit.bq))
    throw std::invalid_argument("X-13 automatic ARMA blocks mismatch the description");
  const calendar_domain domain{stats.start_year, stats.start_month, fit.fit.frequency,
      static_cast<int>(observed.size()) + months};

  // The transformed series including every in-sample effect (the JVM regY()
  // response: no RSA3 variable is flagged preadjustment, so nothing is
  // removed before the filter).
  std::vector<double> response = observed;
  if (!fit.excluded_observations && (fit.d + fit.bd) % 2)
    detail::conditional_missing_levels(response, stats.missing.positions, fit.log);
  std::vector<std::vector<double>> columns;
  if (fit.mean) columns.push_back(trend_constant_column(fit.d, fit.bd, response.size() + months, fit.fit.frequency));
  if (fit.stock_calendar) {
    const auto& calendar = *fit.stock_calendar;
    auto calendar_columns = x13_rsa2c_calendar_columns(calendar.selection, fit.log, domain);
    columns.insert(columns.end(), calendar_columns.begin(), calendar_columns.end());
    if (fit.log && calendar.selection.working_days) {
      const auto factors = x13_rsa2c_leap_factors(domain, false);
      for (std::size_t i = 0; i < response.size(); ++i) response[i] *= factors[i];
    }
  }
  if (fit.auto_calendar) {
    // The 21-I landed calendar (stages 1-2): the JVM forecast design is the
    // landed regression matrix evaluated on the extended domain
    // (internalForecasts, bytecode offsets 118-124: regressionMatrix(
    // domain.extend(0, h))), the landed td/lp/easter columns computing their
    // future rows through the same pinned factories the landing estimation
    // ran on (the calendar_generation mirror is bit-exact there). The LoP
    // preadjust arm additionally carries the leap factors inside the
    // response — regY() removes the preadjusted effect from the transformed
    // series, the driver's y_ = log(a1 * f) data (mirroring the RSA2c
    // working-day arm above).
    const auto& landing = *fit.auto_calendar;
    if (landing.preadjusted) {
      const auto factors = period_factors(landing.length_of_period, domain, false);
      for (std::size_t i = 0; i < response.size(); ++i) response[i] *= factors[i];
    }
    const auto calendar_start = columns.size();
    if (!landing.trading_day_columns.empty()) {
      for (const auto& column : landing.trading_day_columns) {
        if (column.size() < fit.fit.backcast + observed.size() + months)
          throw std::invalid_argument("custom trading days do not cover the forecast horizon");
        auto begin = column.begin() + fit.fit.backcast;
        columns.emplace_back(begin, begin + observed.size() + months);
      }
    } else if (std::find(landing.names.begin(), landing.names.end(), "td") != landing.names.end()) {
      const auto td_columns = landing.stock_day ? stock_trading_days(landing.stock_day, domain) :
          trading_days_contrast(static_cast<day_clustering>(landing.td_clustering), domain);
      columns.insert(columns.end(), td_columns.begin(), td_columns.end());
    }
    if (landing.td_lp_column) {
      const auto where = !landing.names.empty() && landing.names.front() == "lp" ?
          columns.begin() + calendar_start : columns.end();
      columns.insert(where, length_of_period_column(landing.length_of_period ?
          calendar_lop::length_of_period : calendar_lop::leap_year, domain));
    }
    if (landing.easter_duration)
      columns.push_back(holiday_column(landing.easter_duration, landing.julian_easter, domain));
  }
  if (fit.log) for (auto& value : response) value = detail::fdlibm_log(value);
  std::size_t regressor_position = fit.mean ? 1 : 0;
  for (const auto& reg : fit.regressors) {
    if (reg.values.size() < fit.fit.backcast + observed.size() + months)
      throw std::invalid_argument("regressor does not cover the forecast horizon");
    auto begin = reg.values.begin() + fit.fit.backcast;
    if (reg.fixed) {
      for (std::size_t i = 0; i < observed.size(); ++i) response[i] -= *reg.fixed * begin[i];
    } else {
      columns.insert(columns.begin() + regressor_position++,
                     std::vector<double>(begin, begin + observed.size() + months));
    }
  }
  for (const auto& effect : fit.variables) {
    auto& column = columns.emplace_back(observed.size() + months);
    fill_outlier_column(effect.type, effect.position, fit.fit.frequency, transitory_change_rate(fit.fit.frequency, fit.monthly_tc_rate), column);
  }
  const auto p = columns.size();
  if (stats.coefficients.size() != p || stats.regression_covariance.size() != p * p ||
      1 + p + static_cast<std::size_t>(fit.p + fit.q + fit.bp + fit.bq - fit.fixed_parameter_count) != stats.estimated_parameters)
    throw std::invalid_argument("invalid X-13 automatic regression surface");
  const double variance =
      stats.residual_ssq / static_cast<double>(fit.effective_observations - stats.estimated_parameters);
  if (fit.excluded_observations && !stats.missing.positions.empty()) {
    // Interpolation uncertainty over the estimation span is not the
    // conditional uncertainty given the full observation history.
    for (auto index : stats.missing.positions) response.at(index) = std::numeric_limits<double>::quiet_NaN();
    auto errors = detail::sarima_forecast_uncertainty(response, columns,
        fit.coefficients[0], fit.coefficients[2], fit.coefficients[1], fit.coefficients[3],
        fit.d, fit.bd, stats.coefficients, stats.regression_covariance, variance, fit.log, months, fit.fit.frequency);
    if (!errors) return {"covariance_range", {}};
    return {"available", std::move(*errors)};
  }
  for (auto index : stats.missing.positions)
    columns.emplace_back(response.size() + months, 0.).at(index) = (fit.d + fit.bd) % 2 ? -1. : 1.;
  auto coefficients = stats.coefficients;
  coefficients.resize(columns.size());
  const auto& covariance = stats.missing.positions.empty() ?
      stats.regression_covariance : stats.missing.covariance;
  auto errors = detail::sarima_forecast_uncertainty(response, columns,
      fit.coefficients[0], fit.coefficients[2],
      fit.coefficients[1], fit.coefficients[3], fit.d, fit.bd,
      coefficients, covariance, variance, fit.log, months, fit.fit.frequency);
  if (!errors) return {"covariance_range", {}};
  return {"available", std::move(*errors)};
}

X13AutomaticIrregularForecast x13_automatic_irregular_forecast(const X13AutomaticFitResult& fit) {
  if (fit.status != "available")
    throw std::invalid_argument("requires an available X-13 automatic fit");
  // The JVM X13Extractor i_f gate chain (X13Extractor.class lambda$new$28):
  // finals absent -> null; D12a absent or empty -> null; else the constant.
  const auto& finals = fit.fit.finals;
  if (finals.status != "available") return {"unavailable", {}};
  if (fit.fit.forecast < 0 ||
      finals.d12a.size() != static_cast<std::size_t>(fit.fit.forecast))
    throw std::invalid_argument("invalid X-13 automatic irregular-forecast domain");
  if (finals.d12a.empty()) return {"no_requested_predictions", {}};
  const bool multiplicative =
      fit.fit.mode_effective == X11DecompositionMode::multiplicative ||
      fit.fit.mode_effective == X11DecompositionMode::log_additive;
  return {"available", std::vector<double>(finals.d12a.size(), multiplicative ? 1. : 0.)};
}
}  // namespace kalos
