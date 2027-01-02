// Included twice by dist.cpp: with SIMD as `#pragma omp simd` and with SIMD empty,
// so that the same code can be timed with and without it.

// ------------------------------------------------------------------ methods

template <bool Square>
struct Euclidean
{
    const Data &D;
    Euclidean(const Data &D, int) : D(D) {}
    double operator()(int i, int j) const
    {
        const double *a = D.row(i), *b = D.row(j);
        const int d = D.d;
        double s = 0;
        SIMD(reduction(+ : s))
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
        const double *a = D.row(i), *b = D.row(j);
        const int d = D.d;
        double s = 0;
        SIMD(reduction(+ : s))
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
        const double *a = D.row(i), *b = D.row(j);
        const int d = D.d;
        double s = 0, m = 0;
        SIMD(reduction(+ : s, m))
        for (int l = 0; l < d; ++l)
        {
            s += std::fabs(a[l] - b[l]);
            m += a[l] > b[l] ? a[l] : b[l];
        }
        return s / m;
    }
};

// sum(a / b - log(a / b) - 1), terms that are not finite are skipped, as in Rfast.
// It is not symmetric: as in Rfast, a is the row that comes first.
struct ItakuraSaito
{
    const Data &D;
    vector<double> lx;
    ItakuraSaito(const Data &D, int cores)
        : D(D),
          lx(map(D.x, (size_t)D.n * D.d, [](double v) { return std::log(v); }, cores)) {}
    double operator()(int i, int j) const
    {
        const double *a = D.row(i), *b = D.row(j);
        const double *la = lx.data() + (size_t)i * D.d, *lb = lx.data() + (size_t)j * D.d;
        const int d = D.d;
        double s = 0;
        SIMD(reduction(+ : s))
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
    vector<double> lx;
    JensenShannon(const Data &D, int cores)
        : D(D),
          lx(map(D.x, (size_t)D.n * D.d, [](double v) { return v * std::log(v); }, cores)) {}
    double operator()(int i, int j) const
    {
        const double *a = D.row(i), *b = D.row(j);
        const double *la = lx.data() + (size_t)i * D.d, *lb = lx.data() + (size_t)j * D.d;
        const int d = D.d;
        double s = 0;
        SIMD(reduction(+ : s))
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

// The pairs are computed in squares of BLOCK x BLOCK. The rows of a square stay in
// the cache while it is computed, and so does the part of f where it is written,
// on both sides of the diagonal. Every square is an equal amount of work, so the
// threads share it evenly.
template <class Method>
static void run(const Data &D, double *f, const int cores)
{
    const Method dist(D, cores);
    const int n = D.n, blocks = (n + BLOCK - 1) / BLOCK;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(cores)
#endif
    for (long long q = 0; q < (long long)blocks * blocks; ++q)
    {
        const int bi = q / blocks, bj = q % blocks;
        if (bj < bi)
            continue;
        const int end_i = std::min(n, (bi + 1) * BLOCK), end_j = std::min(n, (bj + 1) * BLOCK);
        for (int i = bi * BLOCK; i < end_i; ++i)
        {
            if (bi == bj)
                f[i + (size_t)i * n] = 0;
            for (int j = std::max(i + 1, bj * BLOCK); j < end_j; ++j)
                f[j + (size_t)i * n] = f[i + (size_t)j * n] = dist(i, j);
        }
    }
}

static void dispatch(const std::string &method, const bool square, const Data &D, double *f, const int cores)
{
    if (method == "euclidean")
        square ? run<Euclidean<true>>(D, f, cores) : run<Euclidean<false>>(D, f, cores);
    else if (method == "manhattan")
        run<Manhattan>(D, f, cores);
    else if (method == "soergel")
        run<Soergel>(D, f, cores);
    else if (method == "itakura_saito")
        run<ItakuraSaito>(D, f, cores);
    else if (method == "jensen_shannon")
        run<JensenShannon>(D, f, cores);
    else
        stop("Unsupported Method: %s", method);
}
