#include <Rcpp.h>
#include <kalos/detail/ssq_deviances.hpp>
#include <kalos/final_information.hpp>

// A fitted stationary response, in the coordinates used by RegArmaProcessor.
// The exact derivative stencil is only needed for parameter inference.
// [[Rcpp::export(name = ".fitted_arma_derivatives", rng = false)]]
Rcpp::List fitted_arma_derivatives(const std::vector<double>& response,
        const std::vector<int>& orders, int period, int nobs, const std::vector<double>& parameters) {
    if (orders.size() != 4 || (period != 4 && period != 12) || nobs <= 0 ||
            static_cast<std::size_t>(nobs) > response.size() || parameters.empty())
        Rcpp::stop("Invalid ARMA information dimensions.");
    int count = 0;
    for (int order : orders) {
        if (order < 0 || order > 16) Rcpp::stop("Invalid ARMA order.");
        count += order;
    }
    if (parameters.size() != static_cast<std::size_t>(count)) Rcpp::stop("ARMA parameter count mismatch.");
    for (double y : response) if (!std::isfinite(y)) Rcpp::stop("Invalid ARMA response.");
    for (double x : parameters) if (!std::isfinite(x)) Rcpp::stop("Invalid ARMA parameter.");
    kalos::final_information_request req;
    req.nobs = nobs;
    req.orders = {orders[0], orders[1], orders[2], orders[3]};
    req.point = parameters;
    req.deviance = [&](const std::vector<double>& x) -> std::optional<double> {
        const auto point = kalos::detail::pinned_deviances_evaluate(response, orders[0],
            orders[1], orders[2], orders[3], period, {}, x);
        if (!point) return std::nullopt;
        return point->ssq_e;
    };
    const auto fit = kalos::final_information(req);
    return Rcpp::List::create(Rcpp::_["score"] = fit.score,
                              Rcpp::_["covariance"] = fit.asymptotic_covariance);
}
