
#include <string>
#include "Coeff.h"
#include "mn.h"
#include "Rfast/Dist.h"

using Rcpp::NumericMatrix;
using std::string;
using namespace arma;

namespace Coeff
{
    // The diagonal is computed like every other cell: a row compared with itself
    // gives 1 for cosine and the sum of the row for the other two methods.
    template <class Function>
    static NumericMatrix coeff_h(const mat &x, Function func)
    {
        const int ncl = x.n_cols;
        NumericMatrix f(ncl, ncl);
        for (int i = 0; i < ncl; ++i)
        {
            colvec xv = x.col(i);
            for (int j = i; j < ncl; ++j)
            {
                f(i, j) = f(j, i) = func(xv, x.col(j));
            }
        }
        return f;
    }

    static double product(colvec &x, colvec y) { return dot(x, y); }
}

//[[Rcpp::export]]
NumericMatrix coeff(NumericMatrix x, const string method)
{
    const mat xx(x.begin(), x.nrow(), x.ncol(), false);
    if (method == "bhattacharyya")
    {
        return Coeff::coeff_h(sqrt(xx), Coeff::product);
    }
    else if (method == "cosine")
    {
        return Coeff::coeff_h(normalise(xx), Coeff::product); // columns of length 1
    }
    else if (method == "harmonic_mean")
    {
        return Coeff::coeff_h(xx, Rfast::Dist::harmonic_mean);
    }
    stop("Unsupported Method: %s", method);
}

RcppExport SEXP Rfast_coeff(SEXP xSEXP, SEXP methodSEXP)
{
    BEGIN_RCPP
    RObject __result;
    RNGScope __rngScope;
    traits::input_parameter<NumericMatrix>::type x(xSEXP);
    traits::input_parameter<const string>::type method(methodSEXP);
    __result = coeff(x, method);
    return __result;
    END_RCPP
}

namespace CoeffVector
{
    template <class Function>
    static NumericVector coeff_h(const mat &x, Function func)
    {
        const int ncl = x.n_cols;
        NumericVector f(proper_size(x.n_rows, ncl));
        for (int i = 0, k = 0; i < ncl - 1; ++i)
        {
            colvec xv = x.col(i);
            for (int j = i + 1; j < ncl; ++j, ++k)
            {
                f[k] = func(xv, x.col(j));
            }
        }
        return f;
    }
}

//[[Rcpp::export]]
NumericVector coeff_vec(NumericMatrix x, const string method)
{
    const mat xx(x.begin(), x.nrow(), x.ncol(), false);
    if (method == "bhattacharyya")
    {
        return CoeffVector::coeff_h(sqrt(xx), Coeff::product);
    }
    else if (method == "cosine")
    {
        return CoeffVector::coeff_h(normalise(xx), Coeff::product); // columns of length 1
    }
    else if (method == "harmonic_mean")
    {
        return CoeffVector::coeff_h(xx, Rfast::Dist::harmonic_mean);
    }
    stop("Unsupported Method: %s", method);
}

RcppExport SEXP Rfast_coeff_vec(SEXP xSEXP, SEXP methodSEXP)
{
    BEGIN_RCPP
    RObject __result;
    RNGScope __rngScope;
    traits::input_parameter<NumericMatrix>::type x(xSEXP);
    traits::input_parameter<const string>::type method(methodSEXP);
    __result = coeff_vec(x, method);
    return __result;
    END_RCPP
}
