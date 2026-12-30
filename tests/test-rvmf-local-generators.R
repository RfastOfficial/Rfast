## Regression test -- Rfast
## Branch: fix/rvmf-local-generators  (on top of fix/rvmf-seed-ignored)
##
## WHAT WAS WRONG (src/rvmf.cpp)
##   Apart from the rejection sampler, rvmf and rvonmises drew their other
##   random numbers with rangen::fill::rnorm / rangen::fill::runif. Those use
##   the package-wide generators rangen::norm and rangen::unif: they reseed
##   them on every call, and fill::runif also overwrites the global bounds.
##   So each call changed state that any other code using those generators
##   would see.
##
##   Honest scope: rangen is header-only, so these globals are Rfast's own
##   copy, and today rvmf.cpp is the only Rfast file using rangen. No other
##   Rfast function was affected, and the change cannot be observed from R.
##   It is preventive: the next function that uses rangen's generators
##   would otherwise inherit hidden coupling with rvmf.
##
## WHAT CHANGED
##   Two small helpers, fill_std_normal and fill_uniform, seed a LOCAL
##   rangen::Norm / rangen::rUniform exactly as the global ones were seeded
##   (Norm takes its Ziggurat seed from seed->next(); the uniform reads from
##   *seed). The numbers produced are therefore the same as before.
##
## WHAT THIS TEST PINS
##   Every path (k > 0 and k = 0, rvmf and rvonmises, serial and parallel)
##   gives the same result for the same seed, and the result does not depend
##   on calls made in between with other seeds -- which it would if any path
##   left state behind that a later call read.

library(Rfast)

s <- function(v = 77) rangen::new.seed(v)
calls <- list(
  function() rvmf(3000, c(1, -2, 0.5, 3), 6, seed = s()),
  function() rvmf(3000, c(1, 2, 3), 0, seed = s()),
  function() rvonmises(3000, 1, 2, seed = s()),
  function() rvonmises(3000, 1, 0, seed = s()),
  function() rvmf(3000, c(1, -2, 0.5, 3), 6, parallel = TRUE, cores = 2, seed = s())
)
first <- lapply(calls, function(f) f())
## unrelated draws in between, with other seeds and other bounds
invisible(rvonmises(500, 3, 0, seed = s(1))); invisible(rvmf(500, c(0, 1), 0, seed = s(2)))
again <- lapply(calls, function(f) f())
stopifnot(all(mapply(identical, first, again)))
## k = 0 paths still produce unit vectors / angles in [0, 2*pi)
stopifnot(isTRUE(all.equal(rowSums(first[[2]]^2), rep(1, 3000))))
stopifnot(all(first[[4]] >= 0 & first[[4]] < 2 * pi))
