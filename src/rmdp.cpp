// Author: Manos Papadakis

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;
using std::vector;

// y is p x n: each observation is a column, so its values are next to each other
// in memory. Mean and variance of the m observations in s.
static void rmdp_mean_var(const double *y, const int p, const int *s, const int m, vector<double> &mu, vector<double> &var)
{
	double *mm = mu.data(), *vv = var.data();
	std::fill(mu.begin(), mu.end(), 0.0);
	std::fill(var.begin(), var.end(), 0.0);
	for (int i = 0; i < m; ++i)
	{
		const double *yi = y + (size_t)s[i] * p;
		for (int j = 0; j < p; ++j)
			mm[j] += yi[j];
	}
	for (int j = 0; j < p; ++j)
		mm[j] /= m;
	for (int i = 0; i < m; ++i)
	{
		const double *yi = y + (size_t)s[i] * p;
		for (int j = 0; j < p; ++j)
			vv[j] += (yi[j] - mm[j]) * (yi[j] - mm[j]);
	}
	for (int j = 0; j < p; ++j)
		vv[j] /= m - 1;
}

// [[Rcpp::export]]
NumericVector rmdp_cpp(NumericMatrix Y, const int h, IntegerMatrix rnd, const int itertime, const bool parallel = false)
{
	const int p = Y.nrow(), n = Y.ncol();
	const double *y = Y.begin();
	const int *id = rnd.begin();
	vector<double> logdet(itertime);
	vector<int> sets((size_t)itertime * h); // the subset of each iteration
#ifdef _OPENMP
#pragma omp parallel num_threads(parallel ? omp_get_max_threads() : 1)
#endif
	{
		// one of each for every thread
		vector<double> mu(p), var(p), w(p), disa(n);
		vector<int> order(n), s(h), previous(h);
#ifdef _OPENMP
#pragma omp for
#endif
		for (int A = 0; A < itertime; ++A)
		{
			rmdp_mean_var(y, p, id + (size_t)A * 2, 2, mu, var);
			std::fill(previous.begin(), previous.end(), -1);
			for (int l = 0; l < 16; ++l)
			{
				for (int j = 0; j < p; ++j)
					w[j] = 1.0 / var[j];
				for (int i = 0; i < n; ++i)
				{
					const double *yi = y + (size_t)i * p, *mm = mu.data(), *ww = w.data();
					double d = 0;
#ifdef _OPENMP
#pragma omp simd reduction(+ : d)
#endif
					for (int j = 0; j < p; ++j)
						d += (yi[j] - mm[j]) * (yi[j] - mm[j]) * ww[j];
					// 0 / 0 when the variance of a column is 0; NaN cannot be ordered
					disa[i] = std::isnan(d) ? R_PosInf : d;
				}
				// only the h smallest are needed, not their order
				std::iota(order.begin(), order.end(), 0);
				std::nth_element(order.begin(), order.begin() + h - 1, order.end(), [&](const int a, const int b)
								 { return disa[a] < disa[b] || (disa[a] == disa[b] && a < b); });
				std::copy_n(order.begin(), h, s.begin());
				std::sort(s.begin(), s.end());
				if (s == previous)
					break;
				previous = s;
				rmdp_mean_var(y, p, s.data(), h, mu, var);
			}
			// Logarithm of the determinant. The product of many variances becomes 0 or
			// Inf in double, and then the subsets cannot be compared.
			double d = 0;
			for (int j = 0; j < p; ++j)
				d += std::log(var[j]);
			logdet[A] = d;
			std::copy(previous.begin(), previous.end(), sets.begin() + (size_t)A * h);
		}
	}
	// the first of the best, whatever the number of threads
	const size_t best = std::min_element(logdet.begin(), logdet.end()) - logdet.begin();
	NumericVector f(n);
	for (int i = 0; i < h; ++i)
		f[sets[best * h + i]] = 1;
	return f;
}
