// Included by dista.cpp with SIMD as `#pragma omp simd`, again for AVX and AVX2, and with
// SIMD empty, so that the same code can be timed with and without it.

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
        const double *a = D.row(j), *b = D.newrow(i);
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
        const double *a = D.row(j), *b = D.newrow(i);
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
