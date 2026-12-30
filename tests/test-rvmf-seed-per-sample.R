## Regression test -- Rfast
## Branch: fix/rvmf-seed-per-sample  (replaces the test of
## fix/rvmf-parallel-reproducible, which it builds on)
##
## Needs rangen from its all-fixes branch.
##
## WHAT WAS WRONG (src/rvmf.cpp)
##   Originally every thread seeded its generators with the same Seed, BetaOne
##   drew from the global generators, and the samples a thread drew depended on
##   `cores`; the result was not reproducible. A first fix gave each block of
##   1024 samples its own Seed. One difference was left: with a general mean
##   direction, parallel = FALSE rotated with BLAS and parallel = TRUE with
##   Rfast::matrix_multiplication, so the results differed in the last digit.
##
## WHAT CHANGED
##   - One Seed per sample, seed->derive(n), and generators local to each thread.
##     The same code runs serially, on one thread.
##   - The same matrix_multiplication does the rotation in both cases.
##   - The other draws use rangen::fill with the seed, which no longer touches
##     the global generators in rangen's all-fixes branch.
##
## WHAT THIS TEST PINS
##   identical() results for parallel = FALSE and cores = 1, 2, 4, 8, with and
##   without a rotation, for k = 0 and for rvonmises, and that the draws are
##   still von Mises-Fisher. A fresh seed is made for every call, because a seed
##   advances when used.

library(Rfast)

s <- function() rangen::new.seed(20261230)
mu <- c(1, -2, 0.5, 3); mu <- mu / sqrt(sum(mu^2))
calls <- list(
  function(...) rvmf(5000, mu, 6, ..., seed = s()),
  function(...) rvmf(5000, c(0, 0, 0, 1), 6, ..., seed = s()),
  function(...) rvmf(5000, mu, 0, ..., seed = s()),
  function(...) rvmf(3, mu, 6, ..., seed = s()),
  function(...) rvonmises(5000, 1, 2, ..., seed = s())
)
for (f in calls) {
  ref <- f(parallel = FALSE)
  for (cr in c(1, 2, 4, 8)) stopifnot(identical(f(parallel = TRUE, cores = cr), ref))
}
stopifnot(!identical(rvmf(100, mu, 6, seed = rangen::new.seed(1)),
                     rvmf(100, mu, 6, seed = rangen::new.seed(2))))

## distribution: mean direction mu, mean length A_p(k), unit vectors
x <- rvmf(1e5, mu, 6, seed = s())
m <- colMeans(x); R <- sqrt(sum(m^2))
stopifnot(sum(m / R * mu) > 0.9999, abs(R - besselI(6, 2) / besselI(6, 1)) < 0.005)
stopifnot(isTRUE(all.equal(rowSums(x^2), rep(1, 1e5))))
## independent samples: neighbours are not correlated
w <- as.vector(x %*% mu)
stopifnot(abs(cor(w[-1], w[-1e5])) < 0.015)
