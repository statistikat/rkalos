#include <kalos/detail/fdlibm.hpp>
#include <kalos/detail/hostlineage.hpp>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using Unary = double (*)(double);
using namespace kalos::detail;

// libm is an independent reference. Allow two representable steps on either
// side for last-bit differences between the system and StrictMath kernels.
void compare(const char* name, double x, double expected, double actual) {
    bool ok;
    if (std::isnan(expected)) {
        ok = std::isnan(actual);
    } else if (expected == 0 || !std::isfinite(expected)) {
        ok = actual == expected && std::signbit(actual) == std::signbit(expected);
    } else {
        const double inf = std::numeric_limits<double>::infinity();
        const double low = std::nextafter(std::nextafter(expected, -inf), -inf);
        const double high = std::nextafter(std::nextafter(expected, inf), inf);
        ok = std::isfinite(actual) && low <= actual && actual <= high;
    }
    if (!ok) {
        std::cerr << name << '(' << std::hexfloat << x << ") returned " << actual
                  << ", reference " << expected << '\n';
        throw std::runtime_error("unexpected numerical result");
    }
}
void check(const char* name, Unary kernel, Unary reference, double x) {
    compare(name, x, reference(x), kernel(x));
}
} // namespace

int main() {
    using namespace kalos::detail;
    const double inf = std::numeric_limits<double>::infinity();
    const double tiny = std::numeric_limits<double>::denorm_min();
    const double pi = std::acos(-1.0);
    for (double x : {-inf, -746., -710., -40., -1.5, -1., -0.75, -0.5,
                     -tiny, -0., 0., tiny, 1e-14, 0.125, 0.375, 0.7,
                     std::nextafter(1., 0.), 1., 1.5, 2., 20., 39., 709.,
                     710., 1e30, inf, std::numeric_limits<double>::quiet_NaN()}) {
        check("glibc_exp", glibc_exp, std::exp, x);
        check("glibc_log", glibc_log, std::log, x);
        check("glibc_asin", glibc_asin, std::asin, x);
        check("glibc_acos", glibc_acos, std::acos, x);
        check("exp", fdlibm_exp, std::exp, x);
        check("expm1", fdlibm_expm1, std::expm1, x);
        check("log", fdlibm_log, std::log, x);
        check("log1p", fdlibm_log1p, std::log1p, x);
        check("tanh", fdlibm_tanh, std::tanh, x);
        check("atanh", fdlibm_atanh, std::atanh, x);
        check("power_one_third", fdlibm_power_one_third,
              [](double v) { return std::pow(v, 1. / 3.); }, x);
    }
    for (double angle : {0., tiny, 0.25, pi / 4, 1.25, pi / 2, pi,
                         3 * pi / 2, 2 * pi, 1024 * pi, 1e6, inf}) {
        for (double x : {angle, -angle}) {
            check("sin", fdlibm_sin, std::sin, x);
            check("cos", fdlibm_cos, std::cos, x);
        }
    }
    for (double x : {0., 0.6, 1.25, 2.5, 1e4, 1e25, 1e225, inf}) {
        for (double sign : {-1., 1.}) {
            check("glibc_sin", glibc_sin, std::sin, sign * x);
            check("glibc_cos", glibc_cos, std::cos, sign * x);
        }
    }
    for (double x : {-inf, -2., -1., -0., tiny, 1e-250, 0.5, 1., 2., 1e250, inf}) {
        for (double y : {-inf, -3., -0., tiny, 0.5, 1., 2., 3., 1e250, inf}) {
            compare("hypot", x, std::hypot(x, y), glibc_hypot(x, y));
            compare("atan2", x, std::atan2(y, x), glibc_atan2(y, x));
            compare("pow", x, std::pow(x, y), glibc_pow(x, y));
        }
    }
    for (Unary trig : {fdlibm_sin, fdlibm_cos}) {
        try {
            trig(1e8);
        } catch (const std::domain_error&) {
            continue;
        }
        throw std::runtime_error("expected huge finite angle to exceed reduction range");
    }
}
