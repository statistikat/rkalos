// m26 arithmetic-contract probe: full named-output dump of sarima_innovations
// at %.17g for byte-identity gates between build-head and variant libraries
// (item-30 dump role: every named DiffuseLikelihood quantity, statuses and
// counters included; here driven through the public library API so one driver
// links against every variant).
//
// usage: p31-dump cases.csv [case-id]
#include "kalos/diffuse_state_space.hpp"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::vector<double> split_list(const std::string& text, char sep = ';') {
    std::vector<double> out;
    std::stringstream in(text);
    std::string item;
    while (std::getline(in, item, sep)) {
        if (!item.empty()) out.push_back(std::stod(item));
    }
    return out;
}

std::vector<std::string> split_fields(const std::string& line, char sep) {
    std::vector<std::string> out;
    std::stringstream in(line);
    std::string item;
    while (std::getline(in, item, sep)) out.push_back(item);
    return out;
}

void load_series(const std::string& path, std::vector<double>& values,
                 std::vector<std::uint8_t>& missing) {
    std::ifstream in(path);
    std::string line;
    std::getline(in, line);
    while (std::getline(in, line)) {
        auto fields = split_fields(line, ',');
        if (fields.empty() || fields[0].empty() || fields[0] == "NA") {
            values.push_back(0);
            missing.push_back(1);
            continue;
        }
        values.push_back(std::stod(fields[0]));
        missing.push_back(fields.size() > 1 && fields[1] == "1" ? 1 : 0);
    }
}

void dump_vec(const char* tag, const std::vector<double>& v) {
    std::printf("%s n=%zu", tag, v.size());
    for (const auto value : v) std::printf(" %.17g", value);
    std::printf("\n");
}

void dump_mat(const char* tag, const kalos::DenseMatrix& matrix) {
    std::printf("%s rows=%zu cols=%zu", tag, matrix.rows(), matrix.columns());
    for (std::size_t j = 0; j < matrix.columns(); ++j)
        for (std::size_t i = 0; i < matrix.rows(); ++i)
            std::printf(" %.17g", matrix(i, j));
    std::printf("\n");
}

void dump_int_vec(const char* tag, const std::vector<int>& v) {
    std::printf("%s n=%zu", tag, v.size());
    for (const auto value : v) std::printf(" %d", value);
    std::printf("\n");
}

void dump_size_vec(const char* tag, const std::vector<std::size_t>& v) {
    std::printf("%s n=%zu", tag, v.size());
    for (const auto value : v) std::printf(" %zu", value);
    std::printf("\n");
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: p31-dump cases.csv [case-id]\n";
        return 2;
    }
    setenv("OPENBLAS_NUM_THREADS", "1", 1);
    setenv("OMP_NUM_THREADS", "1", 1);
    setenv("KALOS_NUM_THREADS", "1", 1);
    const std::string only = argc > 2 ? argv[2] : "";
    std::ifstream cases(argv[1]);
    std::string line;
    std::getline(cases, line);
    while (std::getline(cases, line)) {
        if (line.empty()) continue;
        auto f = split_fields(line, ',');
        if (f.size() < 11) continue;
        const std::string id = f[0];
        if (!only.empty() && id != only) continue;
        const int freq = std::stoi(f[1]);
        const int d = std::stoi(f[2]);
        const int seasonal_d = std::stoi(f[3]);
        const auto ar = split_list(f[4], ':');
        const auto ma = split_list(f[5], ':');
        const auto sar = split_list(f[6], ':');
        const auto sma = split_list(f[7], ':');
        std::vector<double> series_values;
        std::vector<std::uint8_t> series_missing;
        load_series(f[8], series_values, series_missing);
        if (f.size() > 11 && !f[11].empty()) { /* design ignored: filter-only dump */ }
        for (const auto index : split_list(f[10])) {
            const auto i = static_cast<std::size_t>(index) - 1;
            if (i < series_missing.size()) series_missing[i] = 1;
        }
        const kalos::MaskedSeries series{series_values, series_missing};
        const auto fit = kalos::sarima_innovations(series, ar, ma, sar, sma,
                                                   freq, d, seasonal_d, 0.0, 1.0,
                                                   {}, true);
        const auto& l = fit.likelihood;
        std::printf("CASE %s\n", id.c_str());
        std::printf("MODEL freq=%d d=%d seasonal_d=%d ar=%zu ma=%zu sar=%zu sma=%zu\n",
                    freq, d, seasonal_d, ar.size(), ma.size(), sar.size(), sma.size());
        dump_mat("T", fit.model.transition);
        dump_vec("Z", fit.model.observation);
        dump_mat("L", fit.model.noise_loading);
        std::printf("H %.17g\n", fit.model.observation_variance);
        dump_vec("EAR", fit.expanded_ar);
        dump_vec("EMA", fit.expanded_ma);
        dump_vec("DIFF", fit.difference);
        dump_vec("PRED", l.predictions);
        dump_vec("INNOV", l.innovations.values);
        dump_int_vec("INNOVMASK", l.innovations.missing.empty() ? std::vector<int>{}
                         : std::vector<int>(l.innovations.missing.begin(), l.innovations.missing.end()));
        dump_vec("STDI", l.standardized_innovations.values);
        dump_int_vec("STDMASK", l.standardized_innovations.missing.empty() ? std::vector<int>{}
                         : std::vector<int>(l.standardized_innovations.missing.begin(), l.standardized_innovations.missing.end()));
        dump_vec("FVAR", l.finite_variances);
        dump_vec("DVAR", l.diffuse_variances);
        dump_int_vec("UKIND", l.update_kind);
        dump_size_vec("RB", l.rank_before);
        dump_size_vec("RA", l.rank_after);
        std::printf("COUNTS observed=%zu diffuse=%zu finite=%zu initialrank=%zu remaining=%zu lastdiffuse=%zu\n",
                    l.observed_count, l.diffuse_count, l.finite_count,
                    l.initial_diffuse_rank, l.remaining_diffuse_rank, l.last_diffuse_index);
        std::printf("SSQ %.17g\nSLFV %.17g\nSLDV %.17g\nLLFIX %.17g\nPROFVAR %.17g\nPROFLL %.17g\n",
                    l.sum_squared_standardized, l.sum_log_finite_variances,
                    l.sum_log_diffuse_variances, l.fixed_log_likelihood,
                    l.profiled_variance, l.profiled_log_likelihood);
        std::printf("STATUS likelihood=%s profile=%s\n",
                    l.likelihood_status.c_str(), l.profile_status.c_str());
        dump_vec("FSTATE", l.final_state);
        dump_mat("P0F", l.initial_finite_covariance);
        dump_mat("P0D", l.initial_diffuse_covariance);
        dump_mat("PF", l.final_finite_covariance);
        dump_mat("PD", l.final_diffuse_covariance);
        const auto& nu = l.numerics;
        std::printf("NUMERICS rt=%.17g pt=%.17g checks=%zu maxres=%.17g exactcert=%d zeros=%zu pivots=%zu stable=%d recon=%zu frame=%zu fres=%.17g sqr=%d compressions=%zu clipped=%zu initres=%.17g route=%zu steps=%zu cres=%.17g rebuilds=%zu rres=%.17g\n",
                    nu.rank_tolerance, nu.projection_tolerance, nu.propagation_rank_checks,
                    nu.maximum_projection_residual, nu.exact_history_certification ? 1 : 0,
                    nu.exact_history_zero_count, nu.exact_history_pivot_count,
                    nu.stable_history_propagation ? 1 : 0, nu.history_reconstructions,
                    nu.history_frame_rebuilds, nu.maximum_history_normalization_residual,
                    nu.square_root_finite_covariance ? 1 : 0, nu.finite_factor_compressions,
                    nu.finite_factor_clipped_eigenvalues, nu.finite_factor_initialization_residual,
                    nu.post_pivot_route, nu.post_pivot_certified_steps,
                    nu.post_pivot_certificate_residual, nu.post_pivot_rebuilds,
                    nu.post_pivot_rebuild_residual);
        dump_vec("GAINS", l.observation_gains);
    }
    return 0;
}
