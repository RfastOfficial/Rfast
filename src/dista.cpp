// Prototype of a faster Rfast::dista.
//
// Each method is one struct that gives the distance of row i of xnew from row j
// of x. The loop, the threads, k, index and sum are written once, in `run`.
// The matrices arrive transposed: every row of the data is a column here, so its
// values are next to each other in memory.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <numeric>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;
using std::vector;

struct Data
{
    const double *x, *xnew;
    int n, nu, d; // rows of x, rows of xnew, variables

    const double *row(int j) const { return x + (size_t)j * d; }
    const double *newrow(int i) const { return xnew + (size_t)i * d; }
};

struct Output
{
    double *values; // matrix of distances, or null
    int *index;     // matrix of indices, or null
    double *sums;   // one sum for each row of xnew, or null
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

namespace with_simd
{
#ifdef _OPENMP
#define SIMD(...) DO_PRAGMA(omp simd __VA_ARGS__)
#else
#define SIMD(...)
#endif
#include "methods.h"
#undef SIMD
}

// The same code for processors with AVX or AVX2, which compute 4 doubles at a time
// instead of 2. AVX (2011) has only the operations on doubles, AVX2 (2013) also the
// ones on integers, which fast_log needs. Used only if the processor has them.
#if defined(_OPENMP) && defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__)
#define HAVE_AVX_CODE
#pragma GCC push_options
#pragma GCC target("avx")
namespace with_avx
{
#define SIMD(...) DO_PRAGMA(omp simd __VA_ARGS__)
#include "methods.h"
#undef SIMD
}
#pragma GCC pop_options

#pragma GCC push_options
#pragma GCC target("avx2")
namespace with_avx2
{
#define SIMD(...) DO_PRAGMA(omp simd __VA_ARGS__)
#include "methods.h"
#undef SIMD
}
#pragma GCC pop_options
#endif

static bool cpu_has_avx()
{
#ifdef HAVE_AVX_CODE
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx");
#else
    return false;
#endif
}

static bool cpu_has_avx2()
{
#ifdef HAVE_AVX_CODE
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2");
#else
    return false;
#endif
}

namespace without_simd
{
#define SIMD(...)
#include "methods.h"
#undef SIMD
}

// [[Rcpp::export]]
SEXP dista_cpp(NumericMatrix xnew, NumericMatrix x, std::string method, bool square, int k,
               bool index, bool sum, bool parallel, int cores, bool simd, bool avx, bool avx2)
{
    if (x.nrow() != xnew.nrow())
        stop("xnew and x must have the same number of columns.");
    if (k < 0 || k > x.ncol())
        stop("k must be between 0 and the number of rows of x.");
    int threads = 1;
#ifdef _OPENMP
    if (parallel)
        threads = cores > 0 ? cores : omp_get_max_threads();
#endif
    auto run_method = simd ? with_simd::dispatch : without_simd::dispatch;
    if (avx)
    {
        if (!cpu_has_avx())
            stop("This processor or compiler does not support AVX.");
#ifdef HAVE_AVX_CODE
        run_method = with_avx::dispatch;
#endif
    }
    if (avx2)
    {
        if (!cpu_has_avx2())
            stop("This processor or compiler does not support AVX2.");
#ifdef HAVE_AVX_CODE
        run_method = with_avx2::dispatch;
#endif
    }
    const Data D{x.begin(), xnew.begin(), x.ncol(), xnew.ncol(), x.nrow()};
    if (sum)
    {
        // one sum for each row, added in order: the same for any number of cores
        vector<double> sums(D.nu);
        run_method(method, square, D, Output{nullptr, nullptr, sums.data()}, k, threads);
        return wrap(std::accumulate(sums.begin(), sums.end(), 0.0));
    }
    if (index && k > 0)
    {
        IntegerMatrix f(no_init(k, D.nu));
        run_method(method, square, D, Output{nullptr, f.begin(), nullptr}, k, threads);
        return f;
    }
    NumericMatrix f(no_init(k > 0 ? k : D.n, D.nu));
    run_method(method, square, D, Output{f.begin(), nullptr, nullptr}, k, threads);
    return f;
}
