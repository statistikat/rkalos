// m26 probe: minimal ground-truth census driver — one case, exactly N calls.
// usage: p31-count cases.csv case-id n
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
    while (std::getline(in, item, sep)) if (!item.empty()) out.push_back(std::stod(item));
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
    if (argc < 4) { std::cerr << "usage\n"; return 2; }
    setenv("OPENBLAS_NUM_THREADS", "1", 1);
    setenv("OMP_NUM_THREADS", "1", 1);
    setenv("KALOS_NUM_THREADS", "1", 1);
    const int n = std::stoi(argv[3]);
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
                values.push_back(0); missing.push_back(1); continue;
            }
            values.push_back(std::stod(fields[0]));
            missing.push_back(fields.size() > 1 && fields[1] == "1" ? 1 : 0);
        }
        for (const auto index : split_list(f[10])) {
            const auto i = static_cast<std::size_t>(index) - 1;
            if (i < missing.size()) missing[i] = 1;
        }
        const kalos::MaskedSeries series{values, missing};
        double sink = 0;
        for (int i = 0; i < n; ++i)
            sink += kalos::sarima_innovations(series, ar, ma, sar, sma, freq, d, sd)
                        .likelihood.sum_squared_standardized;
        std::printf("COUNT %s calls=%d sink=%.17g\n", argv[2], n, sink);
        break;
    }
    return 0;
}
