// The current code of Rfast (src/dists.cpp and inst/include/Rfast/Dist.h).
// Included twice by dist.cpp: with USE_SIMD 0 it is the code as it is in Rfast;
// with USE_SIMD 1 only the sum of each pair changes, to a loop with omp simd. The
// loop over the pairs, the copies and the temporary vectors stay as they are.

#if USE_SIMD
template <bool sqr>
inline double euclidean(colvec &x, colvec &y)
{
    const double *a = x.memptr(), *b = y.memptr();
    const int d = x.n_elem;
    double s = 0;
    SIMD(reduction(+ : s))
    for (int l = 0; l < d; ++l)
        s += (b[l] - a[l]) * (b[l] - a[l]);
    return sqr ? std::sqrt(s) : s;
}

inline double manhattan(colvec &x, colvec y)
{
    const double *a = x.memptr(), *b = y.memptr();
    const int d = x.n_elem;
    double s = 0;
    SIMD(reduction(+ : s))
    for (int l = 0; l < d; ++l)
        s += std::fabs(a[l] - b[l]);
    return s;
}

inline double sum_max_elems(colvec x, colvec y)
{
    const double *a = x.memptr(), *b = y.memptr();
    const int d = x.n_elem;
    double s = 0;
    SIMD(reduction(+ : s))
    for (int l = 0; l < d; ++l)
        s += a[l] > b[l] ? a[l] : b[l];
    return s;
}

// the terms are already in x, as sum_with_condition of Rfast receives them
inline double sum_finite(colvec x)
{
    const double *a = x.memptr();
    const int d = x.n_elem;
    double s = 0;
    SIMD(reduction(+ : s))
    for (int l = 0; l < d; ++l)
        s += std::fabs(a[l]) <= 1.7976931348623157e308 ? a[l] : 0.0;
    return s;
}

inline double sum_positive(colvec x)
{
    const double *a = x.memptr();
    const int d = x.n_elem;
    double s = 0;
    SIMD(reduction(+ : s))
    for (int l = 0; l < d; ++l)
        s += a[l] > 0 ? a[l] : 0.0;
    return s;
}
#else
template <bool sqr>
inline double euclidean(colvec &x, colvec &y)
{
    if constexpr (sqr)
        return std::sqrt(sum(square(y - x)));
    else
        return sum(square(y - x));
}

inline double manhattan(colvec &x, colvec y)
{
    return sum(abs(x - y));
}

inline double sum_max_elems(colvec x, colvec y)
{
    double maxs = 0.0;
    for (unsigned int i = 0; i < x.n_elem; ++i)
        maxs += std::max(x[i], y[i]);
    return maxs;
}

inline double sum_finite(colvec x)
{
    double a = 0;
    for (colvec::iterator start = x.begin(); start != x.end(); ++start)
        if (std::isfinite(*start))
            a += *start;
    return a;
}

inline double sum_positive(colvec x)
{
    double a = 0;
    for (colvec::iterator start = x.begin(); start != x.end(); ++start)
        if (check_if_is_finite(*start))
            a += *start;
    return a;
}
#endif

inline double soergel(colvec &x, colvec y)
{
    return manhattan(x, y) / sum_max_elems(x, y);
}

template <class Function>
void dist_inner(mat &xx, colvec &xv, size_t i, size_t ncl, size_t nrw, mat &ff, Function func)
{
    for (size_t j = i + 1; j < ncl; ++j)
    {
        colvec y(xx.begin_col(j), nrw, false);
        double a = func(xv, y);
        ff(i, j) = a;
        ff(j, i) = a;
    }
}

template <class Function>
NumericMatrix dist_h(NumericMatrix &x, Function func, const bool parallel, const unsigned int cores)
{
    const size_t ncl = x.ncol(), nrw = x.nrow();
    NumericMatrix f(ncl, ncl);
    mat xx(x.begin(), nrw, ncl, false), ff(f.begin(), ncl, ncl, false);
    if (parallel)
    {
#ifdef _OPENMP
#pragma omp parallel for num_threads(cores)
#endif
        for (size_t i = 0; i < ncl - 1; ++i)
        {
            colvec xv(xx.begin_col(i), nrw, false);
            dist_inner<Function>(xx, xv, i, ncl, nrw, ff, func);
        }
    }
    else
    {
        for (size_t i = 0; i < ncl - 1; ++i)
        {
            colvec xv(xx.begin_col(i), nrw, false);
            dist_inner<Function>(xx, xv, i, ncl, nrw, ff, func);
        }
    }
    return f;
}

// This one and jensen_shannon ignore `parallel`, as in Rfast.
NumericMatrix itakura_saito(NumericMatrix &x)
{
    const size_t ncl = x.ncol(), nrw = x.nrow();
    NumericMatrix f(ncl, ncl), log_x(nrw, ncl);
    mat xx(x.begin(), nrw, ncl, false), log_xx(log_x.begin(), nrw, ncl, false);
    double a = 0;
    std::transform(x.begin(), x.end(), log_xx.begin(), [](double v) { return std::log(v); });

    for (size_t i = 0; i < ncl - 1; ++i)
    {
        colvec xv(xx.begin_col(i), nrw, false);
        colvec log_xv(log_xx.begin_col(i), nrw, false);
        for (size_t j = i + 1; j < ncl; ++j)
        {
            a = sum_finite(xv / xx.col(j) - (log_xv - log_xx.col(j)) - 1);
            f(i, j) = a;
            f(j, i) = a;
        }
    }
    return f;
}

NumericMatrix jensen_shannon(NumericMatrix &x, const double scale)
{
    const size_t ncl = x.ncol(), nrw = x.nrow();
    NumericMatrix f(ncl, ncl);
    mat xx(x.begin(), nrw, ncl, false);
    mat xlogx = xx % arma::log(xx);
    double a = 0;
    const double log0_5 = std::log(0.5);

    for (size_t i = 0; i < ncl - 1; ++i)
    {
        colvec xv(xx.begin_col(i), nrw, false);
        colvec xlogx_xv(xlogx.begin_col(i), nrw, false);
        for (size_t j = i + 1; j < ncl; ++j)
        {
            a = scale * sum_positive(xlogx_xv + xlogx.col(j) - (arma::log(xv + xx.col(j)) + log0_5) % (xv + xx.col(j)));
            f(i, j) = a;
            f(j, i) = a;
        }
    }
    return f;
}

static NumericMatrix dispatch(NumericMatrix &x, const std::string &method, const bool sqr, const bool parallel, const unsigned int cores)
{
    if (method == "euclidean")
        return sqr ? dist_h(x, euclidean<false>, parallel, cores) : dist_h(x, euclidean<true>, parallel, cores);
    else if (method == "manhattan")
        return dist_h(x, manhattan, parallel, cores);
    else if (method == "soergel")
        return dist_h(x, soergel, parallel, cores);
    else if (method == "itakura_saito")
        return itakura_saito(x);
    else if (method == "jensen_shannon")
        return jensen_shannon(x, 0.5);
    stop("Unsupported Method: %s", method);
}
