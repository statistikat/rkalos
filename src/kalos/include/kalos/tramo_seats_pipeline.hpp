#pragma once

#include "kalos/seats_extract_wk.hpp"
#include "kalos/tramo_fit.hpp"
#include "kalos/tramo_tr0.hpp"

namespace kalos {

// 24-D component merge at the fixed fitted-model boundary. Expects all five
// value components and complete component rows for each supplied forecast or
// backcast interval. Conditional WK standard deviations remain in the WK result.
std::vector<seats_component_series> merge_tramo_seats_components(
    const TramoFitResult& fit, const std::vector<seats_component_series>& wk_final);

struct tramo_seats_pipeline_result {
    seats_extract_wk_result extraction;
    std::vector<seats_component_series> finals;
    // The effective-horizon echo pair (2026-11-29): the backcast and
    // forecast month counts the SEATS kernel actually ran, mirroring the
    // X-13 effective_backcast/effective_forecast echo mechanism (the
    // X13FitResult.backcast/forecast provenance fields the automatic
    // driver sets from its normalized request horizons). The entry-point
    // counts follow the SEATS sign convention (a negative count is |h|
    // annual frequencies); the echo carries the converted month counts.
    // The values are the kernel's own (seats_extract_wk_result) and are
    // 0/0 whenever no extraction ran: the echo states what ran, never
    // what was requested.
    int effective_backcast = 0, effective_forecast = 0;
};

// Runs the bridge, the WK kernel, and the deterministic-effects merge for
// an available monthly TRAMO fit. Counts follow the SEATS convention (a
// negative count is in years). A WK error has its existing status and no
// finals. Unsupported fits and unqualified approximations raise an error.
tramo_seats_pipeline_result run_tramo_seats_pipeline(
    const TramoFitResult& fit, int backcast_count = 0, int forecast_count = -2);

struct TramoSeatsControl {
    double xl = 0.95, epsphi = 2, rmod = 0.5, smod = 0.8, smod_pi = 0.8;
    seats_approx_mode mode = seats_approx_mode::legacy;
    seats_bias_correction bias = seats_bias_correction::legacy;
    seats_components_method method = seats_components_method::burman;
    // SEATS removes only the allocated fixed effects from the original
    // series. TRAMO also removes the unallocated ones during estimation.
    std::vector<double> original_series{}, allocated_effect{};
    bool fixed_drift = false;  // SEATS sees any TrendConstant as a mean correction.
};
tramo_seats_pipeline_result run_tramo_seats_pipeline(const TramoFitResult& fit,
    int backcast_count, int forecast_count, const TramoSeatsControl& control);

struct tramo_seats_rsa0_result {
    tramo_tr0_result preprocessing;
    tramo_seats_pipeline_result decomposition;
};

// RSA0 from original observations to product finals.
// Defaults to the directly observed JVM horizon of two years of forecasts.
tramo_seats_rsa0_result run_tramo_seats_rsa0(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count = 0, int forecast_count = -2);
tramo_seats_rsa0_result run_tramo_seats_rsa0_at_frequency(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count, int forecast_count, int period);

struct tramo_seats_automatic_result {
    TramoFitResult preprocessing;
    tramo_seats_pipeline_result decomposition;
};

// RSA1 from observations. SEATS preserves its existing status or
// refusal for unsupported model and deterministic-effect shapes.
tramo_seats_automatic_result run_tramo_seats_rsa1(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count = 0, int forecast_count = -2);
tramo_seats_automatic_result run_tramo_seats_rsa1_at_frequency(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count, int forecast_count, int period);

// Monthly raw RSA3 for the identification/restart envelope of estimate_tramo_tr3.
tramo_seats_automatic_result run_tramo_seats_rsa3(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count = 0, int forecast_count = -2);
tramo_seats_automatic_result run_tramo_seats_rsa3_at_frequency(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count, int forecast_count, int period);

// Stock RSAfull with automatic TRAMO calendar selection.
tramo_seats_automatic_result run_tramo_seats_rsafull(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count = 0, int forecast_count = -2);
tramo_seats_automatic_result run_tramo_seats_rsafull_at_frequency(const std::vector<double>& series,
    int start_year, int start_month, int backcast_count, int forecast_count, int period);

}  // namespace kalos
