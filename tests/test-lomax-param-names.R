## Regression test -- Rfast
## Branch: fix/lomax-param-names
##
## WHAT WAS WRONG
##   The names were attached to anew, the Newton-Raphson iterate, which holds
##   the parameters on the LOG scale and is not what the function returns:
##       names(anew) <- c("shape", "scale")
##       list( iters = i, loglik = loglik, param = c(a, lam) )
##   So param came back unnamed and the names were discarded with anew. Every
##   sibling *.mle in this file returns a named param and the Rd documents the
##   names, so callers indexing param["shape"] got NA.
##
## WHAT CHANGED
##   The names are attached to the vector that is actually returned.
##
## WHAT THIS TEST PINS
##   param is named, and indexing by name works -- which is the thing that
##   silently returned NA before.

library(Rfast)

set.seed(7)
u <- runif(2000)
x <- 2 * (u^(-1/3) - 1)        # Lomax with shape 3, scale 2 by inversion

r <- lomax.mle(x)

stopifnot(identical(names(r$param), c("shape", "scale")))
stopifnot(!is.na(r$param[["shape"]]), !is.na(r$param[["scale"]]))
stopifnot(all(r$param > 0), is.finite(r$loglik))

## Roughly recovers the generating parameters.
stopifnot(abs(r$param[["shape"]] - 3) < 1.5, abs(r$param[["scale"]] - 2) < 1.5)
