#ifndef RKALOS_EXTERNAL_REGARIMA_HPP
#define RKALOS_EXTERNAL_REGARIMA_HPP

#include <Rcpp.h>

Rcpp::List fit_regarima(std::vector<double> y, Rcpp::NumericMatrix design,
    Rcpp::IntegerVector orders, int period, int backcast, int forecast,
    const Rcpp::NumericVector& fixed);

#endif
