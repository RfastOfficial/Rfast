## Regression test -- Rfast
## Branch: fix/duplicate-gammamle
##
## WHAT WAS WRONG
##   gammamle was defined twice -- in R/gammamle.R and in R/positive_mle.R --
##   and exported twice from NAMESPACE. The two definitions disagreed about the
##   name of the second parameter:
##       R/gammamle.R       names(param) <- c("shape", "scale")
##       R/positive_mle.R   names(param) <- c("shape", "rate")
##   Both compute b <- a2 / m, which is shape/mean, i.e. the RATE. So "scale"
##   was wrong by a reciprocal: a caller reading param["scale"] got 1/scale.
##   Which definition won was decided silently by collation order.
##
## WHAT CHANGED
##   The stale copy (the one labelling the rate "scale") is removed and the file
##   renamed after gammacon, the function it still contains. The duplicate
##   NAMESPACE entry is gone.
##
## WHAT THIS TEST PINS
##   NOTE: this test also passes BEFORE the fix, because collation already made
##   positive_mle.R win. It is not a demonstration of a behaviour change -- there
##   isn't one. It pins the surviving parameterisation so the deleted definition
##   cannot quietly come back, which is the actual risk here.

library(Rfast)

set.seed(1)
x <- rgamma(500, shape = 3, rate = 2)
r <- gammamle(x)

stopifnot(identical(names(r$param), c("shape", "rate")))

## The reported rate must satisfy the relation the code uses: b = shape / mean.
stopifnot(abs(r$param[["rate"]] - r$param[["shape"]] / mean(x)) < 1e-8)

## Sanity: rate near 2 for data generated with rate 2.
stopifnot(abs(r$param[["rate"]] - 2) < 0.5)
