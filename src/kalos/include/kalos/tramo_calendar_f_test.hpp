#ifndef KALOS_TRAMO_CALENDAR_F_TEST_HPP
#define KALOS_TRAMO_CALENDAR_F_TEST_HPP

#include "kalos/tramo_differencing_battery.hpp"
#include "kalos/tramo_model_builder.hpp"

#include <array>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace kalos {

// TRAMO's AutomaticFRegressionTest candidate comparison. The observations
// are on the model's estimation scale. This entry fits a monthly airline
// model with optional mean and no pre-existing regressors. Selection here
// precedes the module's LP, Easter and mean significance updates.
struct TramoCalendarFCandidate {
    double residual_ssq;
    int degrees_of_freedom;  // Before subtracting the two free MA parameters.
    double mean_square;
    double lower_probability;
};

enum class TramoTradingDays { None, WorkingDays, TradingDays, TD2c, TD3, TD3c, TD4 };
int tramo_trading_days_dimension(TramoTradingDays days);

// User columns precede calendar terms in the regression and keep the same
// dated design through selection, forecasting and SEATS extraction.
struct TramoRegressors {
    long long first_period = 0; // year * frequency + zero-based position
    std::vector<std::vector<double>> columns;
    // Undefined effects participate in estimation but stay in the SEATS input.
    std::vector<bool> unallocated;
};

struct TramoStockCalendar {
    TramoTradingDays trading_days = TramoTradingDays::None;
    bool leap_year = false;
    bool easter = false;
    int easter_end_position = 0;
    int easter_duration = 6;
    bool julian = false;
    bool length_of_period = false; // when LP is enabled, use full month length
    bool test_days = true, test_easter = true;
    std::shared_ptr<const TramoRegressors> regressors{};
    tramo_lop preadjustment = tramo_lop::none;
    // Number of leading external columns tested as one trading-day variable.
    int tested_td = 0;
    int stock_day = 0;
    void remove_trading_days();
    std::size_t regressor_count() const { return regressors ? regressors->columns.size() : 0; }
};

struct TramoCalendarControl {
    TramoStockCalendar terms;
    bool automatic = false;
    bool joint_test = false;
    double significance = 0.01;
    std::vector<double> fixed_parameters{};
    bool auto_adjust = false;
    enum class Selection { FTest, Aicc, Bic } selection = Selection::FTest;
};

TramoCalendarControl tramo_template_calendar(const std::string& name);

struct TramoTestedCalendar {
    TramoStockCalendar selection;
    bool mean;
};

TramoTestedCalendar tramo_test_initial_calendar(const std::vector<double>& estimation_series,
    int year, int month, TramoTradingDays trading_days, bool seasonal, bool test_mean, bool mean, int period = 12);

// Each candidate carries the same ARIMA orders and prespecified columns.
TramoTestedCalendar tramo_test_initial_calendar(const std::vector<double>& estimation_series,
    int year, int month, const TramoCalendarControl& calendar, const TramoOrders& orders,
    bool test_mean, bool mean, int period, const std::vector<std::vector<double>>& manual,
    const std::vector<int>& missing = {});

struct TramoFittedCalendar {
    TramoStockCalendar selection;
    std::vector<double> coefficients; // User terms, TD contrasts, leap year, then Easter
    std::vector<bool> fixed{}; // If present, one flag per coefficient. Only free columns enter the covariance.
};

struct calendar_domain;
// Multipliers applied before logging a series. An empty vector means no adjustment.
std::vector<double> tramo_period_factors(tramo_lop type, const calendar_domain& domain);
std::vector<std::vector<double>> tramo_stock_calendar_columns(const TramoStockCalendar& selection,
    const calendar_domain& domain);
std::vector<double> tramo_user_effect(const TramoFittedCalendar& fit, const calendar_domain& domain);

std::vector<double> tramo_stock_calendar_effect(const TramoFittedCalendar& fit, const calendar_domain& domain,
    bool include_regressors = false);

// Original-series scale of the public cal and cal_f getters.
std::vector<double> tramo_stock_calendar_effect_original_scale(const TramoFittedCalendar& fit,
    const calendar_domain& domain, bool log);

struct TramoCalendarFTestResult {
    double base_ssq;
    TramoCalendarFCandidate working_days;
    TramoCalendarFCandidate trading_days;
    TramoTradingDays selected;
};

TramoCalendarFTestResult tramo_calendar_f_test(const std::vector<double>& series,
    int start_year, int start_month, bool mean, double significance, double precision);

// Initial TRfull regression module on a monthly airline description with a
// mean, no existing regressors, and no length-of-period preadjustment.
struct TramoFullCalendarResult {
    TramoCalendarFTestResult comparison;
    double mean_t;
    std::optional<double> leap_year_t;
    double easter_t;
    bool keep_mean;
    bool keep_leap_year;
    bool keep_easter;
    // The module marks changes to mean, LP and Easter in its processing status.
    bool module_changed() const { return !keep_mean || keep_leap_year || keep_easter; }
};

TramoFullCalendarResult tramo_full_initial_calendar(const std::vector<double>& series,
    int start_year, int start_month, bool log);

// When the seasonality pretest clears seasonal differencing and seasonal MA,
// all calendar candidates inherit the resulting nonseasonal IMA(1,1) model.
TramoFullCalendarResult tramo_full_initial_calendar(const std::vector<double>& series,
    int start_year, int start_month, bool log, bool seasonal, int period = 12);

// The late TradingDaysController checks the concentrated-likelihood residuals
// against a working-days contrast on their actual right-aligned monthly domain.
struct TramoResidualTradingDays {
    double statistic;
    double upper_probability;
    bool needs_processing;
};

// A missing result means OLS could not be evaluated; the controller skips the refit.
std::optional<TramoResidualTradingDays> tramo_residual_trading_days(
    const std::vector<double>& residuals, int estimation_start_year, int estimation_start_month,
    int estimation_length, double significance, int period = 12);

// Late TradingDaysController for a monthly airline model on its estimation
// scale. The initial model has an optional mean. Every candidate refit is
// recorded, including candidates rejected by the comparison.
struct TramoCalendarAirlineFit {
    bool mean;
    bool working_days;
    std::vector<double> ma_parameters;
    std::vector<double> coefficients;
    std::vector<double> residuals;
    double residual_ssq;
    std::optional<double> mean_t;
    BatteryPanel statistics;
    // Automatically detected (position, AO/LS/TC factory index), in regression order.
    std::vector<std::array<int, 2>> outliers;
};

struct TramoTradingDaysControllerResult {
    TramoCalendarAirlineFit original;
    std::optional<TramoResidualTradingDays> residual_test;
    std::vector<TramoCalendarAirlineFit> candidates;
    bool changed;
    const TramoCalendarAirlineFit& selected() const { return changed ? candidates.back() : original; }
};

TramoTradingDaysControllerResult tramo_airline_trading_days_controller(const std::vector<double>& series,
    int start_year, int start_month, bool mean, double significance, double precision);

// Detect AO, LS and TC variables on each fitted description when a critical value is supplied.
TramoTradingDaysControllerResult tramo_airline_trading_days_controller(const std::vector<double>& series,
    int start_year, int start_month, bool mean, double significance, double precision,
    std::optional<double> outlier_critical_value);

} // namespace kalos
#endif
