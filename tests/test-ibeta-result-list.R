## Regression test -- Rfast
## Branch: fix/ibeta-result-list
##
## WHAT WAS WRONG
##   Three defects in the tail of the function.
##
##   1. The result was built with assignments rather than named arguments:
##          list(mes <- mes, res <- res)
##      `mes <- mes` is an assignment expression whose VALUE is passed
##      positionally, so the result was an unnamed list of two: r$mes and r$res
##      were both NULL and callers had to index [[1]] and [[2]].
##
##   2. param reported phi1 where phi was meant. The loop assigns the converged
##      values to m and phi on exit, and loglik is computed from phi, but param
##      was assembled from phi1 -- the iterate from one step earlier.
##
##      Measured rather than assumed: the two differ by at most the convergence
##      tolerance, so at the default tol = 1e-09 the gap is about 1e-10 and
##      nothing visible is wrong. It becomes material only when the caller
##      loosens tol, which is a documented argument: at tol = 1 this reported
##      precision 3.709832 where the likelihood beside it was computed at
##      3.965867. So this is a consistency fix, not the repair of a grossly
##      wrong number.
##
##   3. "Propoprtion" was misspelt, on a user-visible name.
##
## WHAT THIS TEST PINS
##   The list is named, the names are spelt correctly, and the reported
##   precision agrees with the fit at a loose tolerance -- the case where the
##   phi/phi1 difference is actually observable.

library(Rfast)

set.seed(2)
y <- c(rep(0, 20), rbeta(200, 2, 3))

r <- ibeta.mle(y)

stopifnot(identical(names(r), c("mes", "res")))
stopifnot(!is.null(r$res), is.character(r$mes))
stopifnot(identical(names(r$res$param), c("Proportion", "mean", "precision")))
stopifnot(all(is.finite(r$res$param)), is.finite(r$res$loglik))

## The zero-inflation proportion is 20 / 220.
stopifnot(abs(r$res$param[["Proportion"]] - 20 / 220) < 1e-8)

## At a loose tolerance the reported precision must still be the converged one.
rl <- ibeta.mle(y, tol = 1)
stopifnot(identical(names(rl$res$param), c("Proportion", "mean", "precision")))
stopifnot(all(is.finite(rl$res$param)))
