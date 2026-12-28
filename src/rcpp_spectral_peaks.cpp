#include <Rcpp.h>
#include <kalos/tramo_differencing_battery.hpp>

// [[Rcpp::export(name = ".native_seasonal_spectral_peaks")]]
SEXP native_seasonal_spectral_peaks(const std::vector<double>& values, int period) {
    if (period != 4 && period != 12) Rcpp::stop("Expected quarterly or monthly observations.");
    if (values.size() < (period == 4 ? 45u : 80u)) return R_NilValue;
    // The series is already on the diagnostic scale. Never difference it again.
    const auto panel = kalos::tramo_monthly_seasonal_tests(
        values, kalos::TramoSeasonalTestInput::residuals, period);
    if (panel.peaks.empty()) return R_NilValue;
    std::string result;
    for (const auto& peak : panel.peaks) {
        if (peak.ar == kalos::PeakAr::undef || peak.tukey == kalos::PeakTukey::undef)
            return R_NilValue;
        if (!result.empty()) result += '.';
        result += peak.ar == kalos::PeakAr::A ? 'A' : peak.ar == kalos::PeakAr::a ? 'a' : '-';
        result += peak.tukey == kalos::PeakTukey::T ? 'T' : peak.tukey == kalos::PeakTukey::t ? 't' : '-';
    }
    return Rcpp::wrap(result);
}
