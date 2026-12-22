## Regression test -- Rfast
## Branch: fix/integer-input-truncated
##
## WHAT WAS WRONG
##   Lbeta, Lgamma, Digamma, Trigamma and Log each had a branch for non-double
##   input that wrote the double result back into an INTEGER vector, truncating
##   it towards zero:
##       Lgamma(5L)   3   (should be 3.1781)      Digamma(2L)  0  (0.4228)
##       Trigamma(2L) 0   (0.6449)                Log(2L)      0  (0.6931)
##       Lbeta(2L,3L) -2  (-2.4849)
##   Lbeta also picked its branch from x alone, so a double x with an integer y
##   read y through REAL(), reinterpreting the integer bits as doubles.
##   Lchoose and Choose were checked and are correct.
##
##   This reached results users see: colgammamle, colinvgauss.mle,
##   colmaxboltz.mle, colpareto.mle and colrayleigh.mle call Rfast::Log(x) on the
##   data itself, so on an integer matrix all five returned different estimates
##   from the same data stored as double. Callers that pass an expression such as
##   Lgamma(x + 1) were NOT affected: x + 1 is already double in R, which is why
##   colpoisson.mle gives the same answer either way.
##
## WHAT CHANGED
##   Input is coerced to double first, so every type takes the REALSXP path.
##   Integer input now returns double, as base R's lgamma() and friends do.
##   Log still returns a matrix, as its Rd documents.
##
## WHAT THIS TEST PINS
##   Agreement with base R for integer, logical and mixed input; names kept;
##   and the downstream case: an MLE must not depend on storage mode.

library(Rfast)

near <- function(a, b) isTRUE(all.equal(as.vector(a), as.vector(b)))

stopifnot(near(Lgamma(5L), lgamma(5)), is.double(Lgamma(5L)))
stopifnot(near(Digamma(2L), digamma(2)))
stopifnot(near(Trigamma(2L), trigamma(2)))
stopifnot(near(Log(c(2L, 10L)), log(c(2, 10))))
stopifnot(near(Lbeta(2L, 3L), lbeta(2, 3)))

## Mixed types in Lbeta: double x, integer y, and the reverse.
stopifnot(near(Lbeta(c(2, 5), c(3L, 4L)), lbeta(c(2, 5), c(3, 4))))
stopifnot(near(Lbeta(c(2L, 5L), c(3, 4)), lbeta(c(2, 5), c(3, 4))))

## Logical input took the same broken branch.
stopifnot(near(Lgamma(c(TRUE, TRUE)), lgamma(c(1, 1))))

## Double input is unchanged.
stopifnot(near(Lgamma(c(0.5, 7.25)), lgamma(c(0.5, 7.25))))

## Names survive the coercion.
stopifnot(identical(names(Lgamma(c(a = 2L, b = 5L))), c("a", "b")))

## Downstream: these MLEs apply Log() to the data itself, so their estimates
## must not depend on whether the (positive) data are stored as integer.
set.seed(1)
xi <- matrix(rpois(200, 6) + 1L, ncol = 5)
stopifnot(is.integer(xi))
for (f in c("colgammamle", "colinvgauss.mle", "colmaxboltz.mle",
            "colpareto.mle", "colrayleigh.mle")) {
  mle <- get(f)
  stopifnot(isTRUE(all.equal(mle(xi), mle(xi + 0))))
}
