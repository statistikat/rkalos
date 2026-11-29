// m26 arithmetic-contract probe: SIGPROF self-sampling over library
// sarima_innovations evaluations (item-30 sampler role; perf is blocked on
// this host at paranoid=4). Build -no-pie -g; symbolize with
// m15-item30-symbolize.py against `nm -C --defined-only` of this binary.
// usage: p31-sampler cases.csv case-id reps  (PC counts on stdout)
#include "kalos/diffuse_state_space.hpp"

#include <algorithm>
#include <chrono>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <sys/time.h>
#include <ucontext.h>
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

struct Case {
    std::string id;
    int freq, d, seasonal_d;
    std::vector<double> ar, ma, sar, sma, values;
    std::vector<std::uint8_t> missing;
};

Case load_case(const char* path, const std::string& id) {
    std::ifstream cases(path);
    std::string line;
    std::getline(cases, line);
    while (std::getline(cases, line)) {
        if (line.empty()) continue;
        auto f = split_fields(line, ',');
        if (f.size() < 11 || f[0] != id) continue;
        Case c;
        c.id = f[0];
        c.freq = std::stoi(f[1]);
        c.d = std::stoi(f[2]);
        c.seasonal_d = std::stoi(f[3]);
        c.ar = split_list(f[4], ':');
        c.ma = split_list(f[5], ':');
        c.sar = split_list(f[6], ':');
        c.sma = split_list(f[7], ':');
        std::ifstream in(f[8]);
        std::string row;
        std::getline(in, row);
        while (std::getline(in, row)) {
            auto fields = split_fields(row, ',');
            if (fields.empty() || fields[0].empty() || fields[0] == "NA") {
                c.values.push_back(0);
                c.missing.push_back(1);
                continue;
            }
            c.values.push_back(std::stod(fields[0]));
            c.missing.push_back(fields.size() > 1 && fields[1] == "1" ? 1 : 0);
        }
        for (const auto index : split_list(f[10])) {
            const auto i = static_cast<std::size_t>(index) - 1;
            if (i < c.missing.size()) c.missing[i] = 1;
        }
        return c;
    }
    std::cerr << "case not found: " << id << "\n";
    std::exit(2);
}

std::vector<uintptr_t> g_pcs;
uintptr_t g_overflow = 0;

void prof_handler(int, siginfo_t*, void* ucontext) {
    auto* ctx = static_cast<ucontext_t*>(ucontext);
    const uintptr_t pc = static_cast<uintptr_t>(ctx->uc_mcontext.gregs[REG_RIP]);
    if (g_pcs.size() < 4000000) g_pcs.push_back(pc); else ++g_overflow;
}

} // namespace

int main(int argc, char** argv) try {
    if (argc < 4) {
        std::cerr << "usage: p31-sampler cases.csv case-id reps\n";
        return 2;
    }
    setenv("OPENBLAS_NUM_THREADS", "1", 1);
    setenv("OMP_NUM_THREADS", "1", 1);
    setenv("KALOS_NUM_THREADS", "1", 1);
    const int reps = std::stoi(argv[3]);
    const auto c = load_case(argv[1], argv[2]);
    const kalos::MaskedSeries series{c.values, c.missing};
    std::printf("CASE %s n=%zu d=%d D=%d period=%d\n", c.id.c_str(), c.values.size(),
                c.d, c.seasonal_d, c.freq);
    const auto run = [&] {
        return kalos::sarima_innovations(series, c.ar, c.ma, c.sar, c.sma,
                                         c.freq, c.d, c.seasonal_d);
    };
    run(); // warm
    struct sigaction action{};
    action.sa_sigaction = prof_handler;
    action.sa_flags = SA_SIGINFO | SA_RESTART;
    sigaction(SIGPROF, &action, nullptr);
    struct itimerval timer{};
    timer.it_interval.tv_usec = 1000;
    timer.it_value.tv_usec = 1000;
    setitimer(ITIMER_PROF, &timer, nullptr);
    double sink = 0;
    for (int r = 0; r < reps; ++r) sink += run().likelihood.sum_squared_standardized;
    timer.it_interval.tv_usec = 0;
    timer.it_value.tv_usec = 0;
    setitimer(ITIMER_PROF, &timer, nullptr);
    std::fprintf(stderr, "sink %.17g overflow=%llu\n", sink,
                 static_cast<unsigned long long>(g_overflow));
    std::sort(g_pcs.begin(), g_pcs.end());
    for (std::size_t i = 0; i < g_pcs.size();) {
        std::size_t j = i;
        while (j < g_pcs.size() && g_pcs[j] == g_pcs[i]) ++j;
        std::printf("%p %zu\n", reinterpret_cast<void*>(g_pcs[i]), j - i);
        i = j;
    }
    std::fprintf(stderr, "SAMPLES %zu distinct\n", g_pcs.size());
    return 0;
} catch (const std::exception& error) {
    std::cerr << "error: " << error.what() << "\n";
    return 1;
}
