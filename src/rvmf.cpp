
// Author: Manos Papadakis

#define ARMA_64BIT_WORD
#include <RcppArmadillo.h>
#include <math.h>
#include <zigg/header>
#include "Rfast.h"
//[[Rcpp::depends(rangen)]]
#include <rangen.h>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;
using namespace arma;

// static zigg::Ziggurat ziggurat;
// Random::uniform<Random::real> rng(0, 1);

// class Gamma {
// 	double shape, rate, d, c;

//    public:
// 	Gamma() {}
// 	Gamma(double shape, double rate)
// 		: shape(shape), rate(1.0 / rate), d(this->shape - 1.0 / 3.0), c(1.0 / std::sqrt(9.0 * d)) {}

// 	inline double operator()() {
// 		// Marsaglia and Tsang method for rate >= 1
// 		while (true) {
// 			double x = rangen::norm(), x2 = x * x;
// 			double v = 1.0 + c * x;
// 			v = v * v * v;
// 			double u = rangen::sunif();

// 			if (v > 0 && (u < 1.0 - 0.0331 * x2 * x2 || std::log(u) < 0.5 * x2 + d * (1.0 - v + std::log(v)))) {
// 				return d * v * rate;
// 			}
// 		}
// 	}
// };

// class BetaOne {
//    protected:
// 	double alpha;
// 	Gamma alpha_d;

//    public:
// 	BetaOne() {}
// 	BetaOne(double alpha) : alpha(alpha), alpha_d(Gamma(alpha, 1.0)) {}

// 	inline double operator()() {
// 		double x = alpha_d();
// 		return x / (x + alpha_d());
// 	}
// };

// class Beta : public BetaOne {
// 	double beta;
// 	Gamma beta_d;

//    public:
// 	Beta(double alpha, double beta) : BetaOne(alpha), beta(beta), beta_d(Gamma(this->beta, 1.0)) {}

// 	inline double operator()() {
// 		double x = alpha_d();
// 		return x / (x + beta_d());
// 	}
// };

// Local generators for the draws that are not part of the rejection sampler.
// rangen::fill::rnorm / fill::runif draw from the package-wide rangen::norm /
// rangen::unif and reseed them (runif also resets the global bounds), so every
// rvmf / rvonmises call changed the state other functions draw from. These
// seed a local generator the same way -- Norm takes its Ziggurat seed from
// seed->next(), the uniform reads from *seed -- so the numbers are unchanged.
template <class T>
static void fill_std_normal(T &x, rangen::Seed *seed) {
	rangen::Norm gen;
	gen.setSeed(seed);
	for (auto &e : x) e = gen();
}

template <class T>
static void fill_uniform(T &x, double min, double max, rangen::Seed *seed) {
	rangen::rUniform gen(min, max);
	gen.setSeed(seed);
	for (auto &e : x) e = gen();
}

static mat rotation(colvec b) {
	double ab = b[b.n_elem - 1];
	colvec ca = -b * ab;
	++ca[ca.n_elem - 1];
	ca *= (1.0 / sqrt(sum(square(ca))));
	mat A = b * ca.t();
	A -= A.t();
	A = sqrt(1 - ab * ab) * A + (ab - 1) * (b * b.t() + ca * ca.t());
	A.diag() += 1;
	return A;
}

// static void randn_z(mat &res, double mean = 0.0, double stddev = 1.0)
// {
//     for (auto &elem : res)
//     {
//         elem = rangen::norm();
//     }
// }

// Draws w, the component of each sample along the mean direction, by Wood's
// rejection sampler.
//
// The samples are split into blocks of a fixed size. Each block gets its own
// child Seed from seed->derive() and its own generators, so what a sample
// receives depends only on the seed and its block -- not on `parallel`, not
// on `cores`, and not on which thread ran it.
//
// It used to work differently, in four ways that made it wrong:
//   - every thread called setSeed with the same Seed*, and rangen's
//     setSeed stores the pointer, so all threads advanced one PCG state at
//     the same time (a data race);
//   - rangen::BetaOne is BetaOneT<false>, which draws from the GLOBAL
//     rangen::norm and rangen::sunif, so the threads also raced on the global
//     Ziggurat, and each thread's setSeed rebuilt it under the others;
//   - the rejection loop uses a variable number of draws per sample and
//     omp for hands samples to threads, so even without races the result
//     changed with `cores`;
//   - the serial path reseeded the global rangen::sunif / rangen::norm,
//     which the whole package shares.
// The block size is a constant, not derived from `cores`, on purpose: tying
// it to the thread count would bring the dependence on `cores` back.
static colvec rvmf_h(unsigned int n, double ca, double d1, double x0, double m, double k, double b,
					 const bool parallel = false, const unsigned int cores = get_num_of_threads(),
					 rangen::Seed *seed  = new rangen::Seed(rangen::get_cur_nano())) {
	colvec w(n, fill::none);
	const double bp1 = 1.0 + b, bm1 = 1.0 - b;
	constexpr unsigned int block = 1024;
	const unsigned int nblocks = (n + block - 1) / block;
	std::vector<rangen::Seed> seeds = seed->derive(nblocks);

	auto run_block = [&](const unsigned int j) {
		rangen::Seed &s = seeds[j];
		rangen::BetaOne_parallel beta(m); // owns its Norm and uniform
		rangen::rUniform unif(0, 1);
		beta.setSeed(&s);
		unif.setSeed(&s); // same child Seed: this block runs on one thread
		const unsigned int last = std::min(n, (j + 1) * block);
		for (unsigned int i = j * block; i < last; ++i) {
			double ta, u, z, tmp = 0;
			for (ta = -1000.0, u = 1.0; ta - ca < log(u);) {
				z = beta();
				u = unif();
				tmp = (1.0 - bp1 * z) / (1.0 - bm1 * z);
				ta = k * tmp + d1 * log1p(-x0 * tmp);
			}
			w[i] = tmp;
		}
	};

	if (parallel) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(cores) schedule(dynamic)
#endif
		for (unsigned int j = 0; j < nblocks; ++j)
			run_block(j);
	} else {
		for (unsigned int j = 0; j < nblocks; ++j)
			run_block(j);
	}
	return w;
}

// void rvmf(unsigned int n, colvec mu, double k, mat &out) {
// 	if (k > 0.0) {
// 		mu = mu / sqrt(sum(square(mu)));
// 		colvec ini(mu.n_elem);
// 		ini[mu.n_elem - 1] = 1;
// 		const unsigned int d1 = mu.n_elem - 1;
// 		mat v1 = randn<mat>(n, d1);
// 		mat v = v1.each_col() / sqrt(sum(square(v1), 1));
// 		double b = (-2.0 * k + sqrt(4.0 * k * k + d1 * d1)) / d1;
// 		double x0 = (1.0 - b) / (1.0 + b);
// 		double m = 0.5 * d1;
// 		double ca = k * x0 + (mu.n_elem - 1) * log(1.0 - x0 * x0);
// 		colvec w = rvmf_h(n, ca, d1, x0, m, k, b);
// 		mat S = join_rows(v.each_col() % sqrt(1.0 - square(w)), w);
// 		if (approx_equal(ini, mu, "absdiff", 1e-13)) {
// 			out = S;
// 		} else if (approx_equal(-ini, mu, "absdiff", 1e-13)) {
// 			out = -S;
// 		} else {
// 			mat A = rotation(ini, mu);
// 			out = S * A.t();
// 		}
// 	} else {
// 		mat x1 = randn<mat>(n, mu.n_elem, distr_param(0, 1));
// 		out = x1.each_col() / sqrt(sum(square(x1), 1));
// 	}
// }

void rvmf(unsigned int n, colvec mu, double k, mat &out, const bool parallel, const unsigned int cores, 
	rangen::Seed *seed  = new rangen::Seed(rangen::get_cur_nano())) {

	if (k > 0.0) {
		if (mu.n_elem < 2) {
			stop("Error: mu must have at least 2 elements when k > 0.\n");
		}
		mu = mu / sqrt(sum(square(mu)));
		const unsigned int d1 = mu.n_elem - 1;
		mat S(n, d1 + 1, fill::none), S_h(S.begin(), n, d1, false);
		fill_std_normal(S_h, seed);
		double b = (-2.0 * k + sqrt(4.0 * k * k + d1 * d1)) / d1;
		double x0 = (1.0 - b) / (1.0 + b);
		double m = 0.5 * d1;
		double ca = k * x0 + (mu.n_elem - 1) * log1p(-x0 * x0);
		S.col(d1) = rvmf_h(n, ca, d1, x0, m, k, b, parallel, cores, seed);
		colvec tmp = (1.0 - square(S.col(d1)));
		colvec tmp2 = sum(square(S_h), 1);
		tmp = sqrt( tmp / tmp2);
        S_h.each_col() %= tmp;

		// Distance of mu from the reference direction ini = (0,...,0,1), measured
		// over the leading d1 coordinates only. Including mu[d1] here made M >= 1
		// always, so neither shortcut ever fired and rotation() normalised a zero
		// vector for mu = (0,...,0,+-1), returning NaN.
		const double M = accu(abs(mu(span(0, d1 - 1))));
		if (M + std::abs(1 - mu[mu.n_elem-1]) < 1e-13) {
			out = S;
		} else if (M + std::abs(1 + mu[mu.n_elem-1]) < 1e-13) {
			out = -S;
		} else {
			mat A = rotation(mu);
			if (parallel){
				mat tmp = Rfast::matrix_multiplication(S, A, false, true, cores);
				out = tmp;
			}else
				out = S * A.t();
		}
	} else {
		fill_std_normal(out, seed);
		out.each_col() /= sqrt(sum(square(out), 1));
	}
}

NumericMatrix rvmf(unsigned int n, NumericVector Mu, double k, const bool parallel = false, const unsigned int cores = get_num_of_threads(), rangen::Seed *seed  = new rangen::Seed(rangen::get_cur_nano())) {
	colvec mu(Mu.begin(), Mu.size(), false);
	NumericMatrix Res(n, mu.n_elem);
	mat res(Res.begin(), n, mu.n_elem, false);
	rvmf(n, mu, k, res, parallel, cores, seed);
	Nullable<CharacterVector> names = Mu.names();
	if (names.isNotNull()) colnames(Res) = static_cast<CharacterVector>(Mu.names());
	return Res;
}

template <class T>
T rvonmises(unsigned int n, T m, double k, const bool rads, const bool parallel = false, const unsigned int cores = get_num_of_threads(), rangen::Seed *seed  = new rangen::Seed(rangen::get_cur_nano())) {
	colvec u(n, fill::none);
	constexpr double pi = M_PI;
	constexpr double pi_180 = pi / 180.0;
	constexpr double deg_per_rad = 180.0 / pi;
	constexpr double pi_2 = 2.0 * pi;
	if (!rads) {
		m = m * pi_180;
	}
	// Rcout<<__LINE__<<endl;
	colvec mu(2 * m.n_elem, fill::none);
	mu(span(0, m.n_elem - 1)) = cos(m);
	mu(span(m.n_elem, mu.n_elem - 1)) = sin(m);
	if (k > 0) {
		mat x(n, mu.n_elem, fill::none);
		rvmf(n, mu, k, x, parallel, cores, seed);
		u = (atan(x.col(1) / x.col(0)) + pi * conv_to<colvec>::from(x.col(0) < 0));
		// for_each passes the element by reference and discards the return value,
		// so the modulo never took effect and angles were left unwrapped.
		u.for_each([&](double &v) { v -= std::floor(v / pi_2) * pi_2; });
	} else {
		fill_uniform(u, 0.0, pi_2, seed);
	}
	if (!rads) {
		// Radians back to degrees: multiplying by pi/180 converted the wrong way.
		u *= deg_per_rad;
	}
	return u;
}

template <>
NumericVector rvonmises<NumericVector>(unsigned int n, NumericVector m, double k, const bool rads, const bool parallel, const unsigned int cores, rangen::Seed *seed) {
	NumericVector Res(n);
	colvec res(Res.begin(), n, false), M(m.begin(), m.size(), false);
	colvec tmp = rvonmises<colvec>(n, m, k, rads, parallel, cores, seed);
	res = tmp;
	return Res;
}

//NumericMatrix rvonmises(unsigned int n, NumericVector M, double k, const bool rads, const bool parallel) {
//	colvec m(M.begin(), M.size(), false);
//	NumericMatrix F(n, m.n_elem);
//	mat f(F.begin(), n, m.n_elem, false);
//	for (unsigned int i = 0; i < m.n_elem; ++i) {
//		f.col(i) = rvonmises<colvec>(n, m[i], k, rads, parallel);
//	}
//	Nullable<CharacterVector> names = M.names();
//	if (names.isNotNull()) colnames(F) = static_cast<CharacterVector>(M.names());
//	return F;
//}

RcppExport SEXP Rfast_rvmf(SEXP nSEXP, SEXP mSEXP, SEXP kSEXP, SEXP parallelSEXP, SEXP coresSEXP, SEXP seedSEXP) {
	BEGIN_RCPP
	RObject __result;
	RNGScope __rngScope;
	traits::input_parameter<unsigned int>::type n(nSEXP);
	traits::input_parameter<NumericVector>::type m(mSEXP);
	traits::input_parameter<double>::type k(kSEXP);
	traits::input_parameter<const bool>::type parallel(parallelSEXP);
	traits::input_parameter<const unsigned int>::type cores(coresSEXP);
	Rcpp::XPtr<rangen::Seed> seed(seedSEXP);
	__result = rvmf(n, m, k, parallel, cores, seed);
	return __result;
	END_RCPP
}

RcppExport SEXP Rfast_rvonmises(SEXP nSEXP, SEXP mSEXP, SEXP kSEXP, SEXP radsSEXP, SEXP parallelSEXP, SEXP coresSEXP, SEXP seedSEXP) {
	BEGIN_RCPP
	RObject __result;
	RNGScope __rngScope;
	traits::input_parameter<unsigned int>::type n(nSEXP);
	traits::input_parameter<NumericVector>::type m(mSEXP);
	traits::input_parameter<double>::type k(kSEXP);
	traits::input_parameter<const bool>::type rads(radsSEXP);
	traits::input_parameter<const bool>::type parallel(parallelSEXP);
	traits::input_parameter<const unsigned int>::type cores(coresSEXP);
	Rcpp::XPtr<rangen::Seed> seed(seedSEXP);
	__result = rvonmises<NumericVector>(n, m, k, rads, parallel, cores, seed);
	return __result;
	END_RCPP
}
