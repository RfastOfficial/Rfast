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
#define SIMD_SUM(...) _Pragma("omp simd reduction(+ : s)")
#else
#define SIMD_SUM(...)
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

// ------------------------------------------------------------------ methods

template <bool Square>
struct Euclidean
{
    const Data &D;
    Euclidean(const Data &D, int) : D(D) {}
    double operator()(int i, int j) const
    {
        const double *a = D.row(j), *b = D.newrow(i);
        const int d = D.d;
        double s = 0;
        SIMD_SUM()
        for (int l = 0; l < d; ++l)
            s += (a[l] - b[l]) * (a[l] - b[l]);
        return Square ? s : std::sqrt(s);
    }
};

struct Manhattan
{
    const Data &D;
    Manhattan(const Data &D, int) : D(D) {}
    double operator()(int i, int j) const
    {
        const double *a = D.row(j), *b = D.newrow(i);
        const int d = D.d;
        double s = 0;
        SIMD_SUM()
        for (int l = 0; l < d; ++l)
            s += std::fabs(a[l] - b[l]);
        return s;
    }
};

// sum|a - b| / sum(max(a, b))
struct Soergel
{
    const Data &D;
    Soergel(const Data &D, int) : D(D) {}
    double operator()(int i, int j) const
    {
        const double *a = D.row(j), *b = D.newrow(i);
        const int d = D.d;
        double s = 0, m = 0;
#ifdef _OPENMP
#pragma omp simd reduction(+ : s, m)
#endif
        for (int l = 0; l < d; ++l)
        {
            s += std::fabs(a[l] - b[l]);
            m += a[l] > b[l] ? a[l] : b[l];
        }
        return s / m;
    }
};

// sum(a / b - log(a / b) - 1), terms that are not finite are skipped, as in Rfast
struct ItakuraSaito
{
    const Data &D;
    vector<double> lx, lnew;
    ItakuraSaito(const Data &D, int cores)
        : D(D),
          lx(map(D.x, (size_t)D.n * D.d, [](double v) { return std::log(v); }, cores)),
          lnew(map(D.xnew, (size_t)D.nu * D.d, [](double v) { return std::log(v); }, cores)) {}
    double operator()(int i, int j) const
    {
        const double *a = D.row(j), *b = D.newrow(i);
        const double *la = lx.data() + (size_t)j * D.d, *lb = lnew.data() + (size_t)i * D.d;
        const int d = D.d;
        double s = 0;
        SIMD_SUM()
        for (int l = 0; l < d; ++l)
        {
            const double t = a[l] / b[l] - (la[l] - lb[l]) - 1;
            s += std::fabs(t) <= 1.7976931348623157e308 ? t : 0.0; // false for NaN and Inf
        }
        return s;
    }
};

// 0.5 * sum(a log a + b log b - (a + b) log((a + b) / 2)), positive terms only,
// as in Rfast
struct JensenShannon
{
    const Data &D;
    vector<double> lx, lnew;
    JensenShannon(const Data &D, int cores)
        : D(D),
          lx(map(D.x, (size_t)D.n * D.d, [](double v) { return v * std::log(v); }, cores)),
          lnew(map(D.xnew, (size_t)D.nu * D.d, [](double v) { return v * std::log(v); }, cores)) {}
    double operator()(int i, int j) const
    {
        const double *a = D.row(j), *b = D.newrow(i);
        const double *la = lx.data() + (size_t)j * D.d, *lb = lnew.data() + (size_t)i * D.d;
        const int d = D.d;
        double s = 0;
        SIMD_SUM()
        for (int l = 0; l < d; ++l)
        {
            const double v = a[l] + b[l];
            const double t = la[l] + lb[l] - v * fast_log(0.5 * v);
            s += t > 0 ? t : 0.0; // false for NaN
        }
        return 0.5 * s;
    }
};

// ----------------------------------------------------------------- the loop

struct Output
{
    double *values; // matrix of distances, or null
    int *index;     // matrix of indices, or null
    double *sums;   // one sum for each row of xnew, or null
};

template <class Method>
static void run(const Data &D, const Output &out, const int k, const int cores)
{
    const Method dist(D, cores);
    const int n = D.n;
    const bool direct = out.values && k == 0; // write straight into the result
#ifdef _OPENMP
#pragma omp parallel num_threads(cores)
#endif
    {
        vector<double> buffer(direct ? 0 : n); // one for each thread
        vector<int> order(out.index ? n : 0);
#ifdef _OPENMP
#pragma omp for
#endif
        for (int i = 0; i < D.nu; ++i)
        {
            double *v = direct ? out.values + (size_t)i * n : buffer.data();
            for (int j = 0; j < n; ++j)
                v[j] = dist(i, j);

            if (out.index)
            {
                std::iota(order.begin(), order.end(), 0);
                auto less = [v](int a, int b) { return v[a] < v[b] || (v[a] == v[b] && a < b); };
                std::nth_element(order.begin(), order.begin() + k - 1, order.end(), less);
                std::sort(order.begin(), order.begin() + k, less);
                for (int l = 0; l < k; ++l)
                    out.index[(size_t)i * k + l] = order[l] + 1;
                continue;
            }
            if (k > 0)
            {
                std::nth_element(v, v + k - 1, v + n);
                std::sort(v, v + k);
            }
            const int m = k > 0 ? k : n;
            if (out.sums)
                out.sums[i] = std::accumulate(v, v + m, 0.0);
            else if (!direct)
                std::copy_n(v, m, out.values + (size_t)i * m);
        }
    }
}

static void dispatch(const std::string &method, const bool square, const Data &D, const Output &out, const int k, const int cores)
{
    if (method == "euclidean")
        square ? run<Euclidean<true>>(D, out, k, cores) : run<Euclidean<false>>(D, out, k, cores);
    else if (method == "manhattan")
        run<Manhattan>(D, out, k, cores);
    else if (method == "soergel")
        run<Soergel>(D, out, k, cores);
    else if (method == "itakura_saito")
        run<ItakuraSaito>(D, out, k, cores);
    else if (method == "jensen_shannon")
        run<JensenShannon>(D, out, k, cores);
    else
        stop("Unsupported Method: %s", method);
}

// [[Rcpp::export]]
SEXP dista_cpp(NumericMatrix xnew, NumericMatrix x, std::string method, bool square, int k,
               bool index, bool sum, bool parallel, int cores)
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
    const Data D{x.begin(), xnew.begin(), x.ncol(), xnew.ncol(), x.nrow()};
    if (sum)
    {
        // one sum for each row, added in order: the same for any number of cores
        vector<double> sums(D.nu);
        dispatch(method, square, D, Output{nullptr, nullptr, sums.data()}, k, threads);
        return wrap(std::accumulate(sums.begin(), sums.end(), 0.0));
    }
    if (index && k > 0)
    {
        IntegerMatrix f(no_init(k, D.nu));
        dispatch(method, square, D, Output{nullptr, f.begin(), nullptr}, k, threads);
        return f;
    }
    NumericMatrix f(no_init(k > 0 ? k : D.n, D.nu));
    dispatch(method, square, D, Output{f.begin(), nullptr, nullptr}, k, threads);
    return f;
}
