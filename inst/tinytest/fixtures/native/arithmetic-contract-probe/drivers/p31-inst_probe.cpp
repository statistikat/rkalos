// m26 arithmetic-contract probe: section-instrumented decomposition driver for
// the vinst library (extern "C" p31_inst_reset / p31_inst_dump live in the
// instrumented libkalos.a). usage: p31-inst_probe cases.csv case-id reps
#include "kalos/diffuse_state_space.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

extern "C" void p31_inst_reset();
extern "C" void p31_inst_dump();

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

} // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "usage: p31-inst_probe cases.csv case-id reps\n";
        return 2;
    }
    setenv("OPENBLAS_NUM_THREADS", "1", 1);
    setenv("OMP_NUM_THREADS", "1", 1);
    setenv("KALOS_NUM_THREADS", "1", 1);
    const int reps = std::stoi(argv[3]);
    std::ifstream cases(argv[1]);
    std::string line;
    std::getline(cases, line);
    while (std::getline(cases, line)) {
        if (line.empty()) continue;
        auto f = split_fields(line, ',');
        if (f.size() < 11 || f[0] != std::string(argv[2])) continue;
        const int freq = std::stoi(f[1]), d = std::stoi(f[2]), sd = std::stoi(f[3]);
        const auto ar = split_list(f[4], ':'), ma = split_list(f[5], ':'),
                   sar = split_list(f[6], ':'), sma = split_list(f[7], ':');
        std::vector<double> values;
        std::vector<std::uint8_t> missing;
        std::ifstream in(f[8]);
        std::string row;
        std::getline(in, row);
        while (std::getline(in, row)) {
            auto fields = split_fields(row, ',');
            if (fields.empty() || fields[0].empty() || fields[0] == "NA") {
                values.push_back(0);
                missing.push_back(1);
                continue;
            }
            values.push_back(std::stod(fields[0]));
            missing.push_back(fields.size() > 1 && fields[1] == "1" ? 1 : 0);
        }
        for (const auto index : split_list(f[10])) {
            const auto i = static_cast<std::size_t>(index) - 1;
            if (i < missing.size()) missing[i] = 1;
        }
        const kalos::MaskedSeries series{values, missing};
        const auto run = [&] {
            return kalos::sarima_innovations(series, ar, ma, sar, sma, freq, d, sd);
        };
        for (int r = 0; r < 3; ++r) run();  // warm
        p31_inst_reset();
        double total_ms = 0;
        for (int r = 0; r < reps; ++r) {
            const auto t0 = std::chrono::steady_clock::now();
            const auto lik = run();
            total_ms += std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - t0).count();
            if (lik.likelihood.observed_count == 0) std::cerr << "x";
        }
        std::printf("WALL %s reps=%d per_eval_ms=%.6f\n", f[0].c_str(), reps,
                    total_ms / static_cast<double>(reps));
        std::printf("INSTRWALL per-eval basis: sections below are sums over %d evaluations\n", reps);
        p31_inst_dump();
        break;
    }
    return 0;
}
