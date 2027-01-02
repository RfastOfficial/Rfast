// Prototype of a faster Rfast::Dist, next to the current code of Rfast (old.h).
//
// The matrix arrives transposed: every row of the data is a column here, so its
// values are next to each other in memory.

#define ARMA_64BIT_WORD
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;
using std::vector;

#ifndef BLOCK
#define BLOCK 32
#endif

struct Data
{
    const double *x;
    int n, d; // rows, variables

    const double *row(int i) const { return x + (size_t)i * d; }
};

// f applied to every value; computed once, before the pairs.
template <class F>
static vector<double> map(const double *x, size_t size, F f, int cores)
{
    vector<double> y(size);
#ifdef _OPENMP
#pragma omp parallel for num_threads(cores)
#endif
    for (long long i = 0; i < (long long)size; ++i)
        y[i] = f(x[i]);
    return y;
}

// Natural logarithm of a positive number, with the polynomial of fdlibm. It has no
// branches and no function call, so the compiler can compute several values at
// once; std::log cannot be vectorised and is slow on Windows. The error is below
// 1 unit in the last place. Not valid for 0, negative, subnormal, Inf and NaN.
static inline double fast_log(const double x)
{
    uint64_t u;
    std::memcpy(&u, &x, 8);
    // x = 2^k * m with m in [sqrt(1/2), sqrt(2))
    const uint64_t e = (u - 0x3fe6a09e667f3bcdULL + 0x3ff0000000000000ULL) >> 52;
    const uint64_t um = u - ((e - 1023ULL) << 52), ue = e | 0x4330000000000000ULL;
    double m, k;
    std::memcpy(&m, &um, 8);
    std::memcpy(&k, &ue, 8);
    k = k - 4503599627370496.0 - 1023.0; // e as double
    const double f = m - 1.0, q = f / (2.0 + f), z = q * q, w = z * z;
    const double r = w * (3.999999999940941908e-01 + w * (2.222219843214978396e-01 + w * 1.531383769920937332e-01)) +
                     z * (6.666666666666735130e-01 + w * (2.857142874366239149e-01 + w * (1.818357216161805012e-01 + w * 1.479819860511658591e-01)));
    const double h = 0.5 * f * f;
    return k * 6.93147180369123816490e-01 - ((h - (q * (h + r) + k * 1.90821492927058770002e-10)) - f);
}

#define DO_PRAGMA(x) _Pragma(#x)
#ifdef _OPENMP
#define OMP_SIMD(...) DO_PRAGMA(omp simd __VA_ARGS__)
#else
#define OMP_SIMD(...)
#endif

namespace new_simd
{
#define SIMD(...) OMP_SIMD(__VA_ARGS__)
#include "methods.h"
#undef SIMD
}

namespace new_plain
{
#define SIMD(...)
#include "methods.h"
#undef SIMD
}

static bool check_if_is_finite(double x)
{
    return x > 0 and !R_IsNA(x);
}

namespace old_simd
{
using namespace arma;
#define SIMD(...) OMP_SIMD(__VA_ARGS__)
#define USE_SIMD 1
#include "old.h"
#undef USE_SIMD
#undef SIMD
}

namespace old_plain
{
using namespace arma;
#define USE_SIMD 0
#include "old.h"
#undef USE_SIMD
}

// [[Rcpp::export]]
NumericMatrix dist_cpp(NumericMatrix x, std::string method, bool square, bool parallel, int cores, bool simd, bool old)
{
    int threads = 1;
#ifdef _OPENMP
    if (parallel)
        threads = cores > 0 ? cores : omp_get_max_threads();
#endif
    if (old)
        return simd ? old_simd::dispatch(x, method, square, parallel, threads) : old_plain::dispatch(x, method, square, parallel, threads);
    NumericMatrix f(no_init(x.ncol(), x.ncol()));
    const Data D{x.begin(), x.ncol(), x.nrow()};
    simd ? new_simd::dispatch(method, square, D, f.begin(), threads) : new_plain::dispatch(method, square, D, f.begin(), threads);
    return f;
}
