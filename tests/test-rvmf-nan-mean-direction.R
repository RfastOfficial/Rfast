## Regression test -- Rfast
## Branch: fix/rvmf-nan-mean-direction
##
## WHAT WAS WRONG
##   rvmf draws around the reference direction ini = (0,...,0,1) and rotates
##   onto the requested mu, short-circuiting the rotation when mu is already
##   ini or -ini. The distance it tested with was
##       const double M = accu(abs(-mu(span(0, d1))));   // d1 = n_elem - 1
##   but span(0, d1) is inclusive of BOTH ends, so it summed over all n_elem
##   coordinates instead of the leading d1. For a unit mu the last coordinate
##   contributes |mu[d1]|, leaving M >= 1 always -- so neither shortcut could
##   ever fire. The check was dead code.
##
##   That mattered because the general path is wrong for exactly those inputs.
##   For mu = (0,...,0,1), rotation() computes
##       ca = -mu * ab;  ++ca[d1];          // the zero vector
##       ca *= 1.0 / sqrt(sum(square(ca))); // 1/0 = Inf, then 0 * Inf = NaN
##   so the rotation matrix filled with NaN and rvmf(n, c(0,0,1), k) returned a
##   matrix of NaN -- for the most natural way of asking for the north pole.
##
## WHAT CHANGED
##   The span covers the leading d1 coordinates only, making both shortcuts
##   reachable; they return S or -S directly, which is already correct and also
##   skips a matrix multiply. A guard rejects mu shorter than two elements,
##   which previously computed b as (-2k + sqrt(4k^2)) / 0.
##
## WHAT THIS TEST PINS
##   No NaN for axis-aligned mean directions, and rows that are unit vectors.
##   An explicit seed is passed because on this branch the default seed
##   expression is still broken; that is a separate bug with its own branch.

library(Rfast)

for (mu in list(c(0, 0, 1), c(0, 0, -1), c(0, 1, 0), c(1, 0, 0),
                c(0, 0, 0, 1), c(0, 0, 0, -1))) {
  r <- rvmf(20, mu, 10, seed = rangen::new.seed(1))
  stopifnot(is.matrix(r), nrow(r) == 20L, ncol(r) == length(mu))
  stopifnot(!any(is.na(r)), all(is.finite(r)))
  ## every row lies on the unit sphere
  stopifnot(max(abs(sqrt(rowSums(r^2)) - 1)) < 1e-8)
}

## A general (non axis-aligned) direction must keep working.
mu <- c(1, 1, 1) / sqrt(3)
r <- rvmf(20, mu, 10, seed = rangen::new.seed(2))
stopifnot(!any(is.na(r)), max(abs(sqrt(rowSums(r^2)) - 1)) < 1e-8)
