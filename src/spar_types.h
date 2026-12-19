#ifndef SPAR_TYPES_H
#define SPAR_TYPES_H

#include <Rcpp.h>

// Element type of the sparse arrays. These are used in the signatures of the
// [[Rcpp::export]]-ed functions, so they must be visible to BOTH spar.cpp and
// the Rcpp-generated RcppExports.cpp. Rcpp::compileAttributes() automatically
// includes src/<package>_types.h in RcppExports.cpp, which is why they live here.
//
// Switch this block to the float variant to store continuous values instead of
// scaled integers.
#define sparType int
#define sparVector Rcpp::IntegerVector
#define SPAR_NA -2147483647

//#define sparType float
//#define sparVector Rcpp::NumericVector
//#define SPAR_NA NA_REAL

#endif
