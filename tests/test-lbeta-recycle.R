## Regression test -- Rfast
## Branch: fix/lbeta-recycle
##
## WHAT WAS WRONG
##   Lbeta looped over the length of x and stepped through y in lock-step, with
##   no check of y's length. A y shorter than x was read past its end, so
##   Lbeta(x, 2) -- the obvious way to use a constant -- returned garbage for
##   every element after the first instead of recycling it. man/Lbeta.Rd said
##   "the dimensions of y must match those of x" but nothing enforced it.
##
## WHAT CHANGED
##   The shorter argument is recycled, as base lbeta() does, with the same
##   warning when the longer length is not a multiple of the shorter. The
##   result has the dimensions and names of the longer argument (x's when they
##   tie). Zero-length input gives numeric(0). The Rd says so.
##
##   This branch is built on fix/integer-input-truncated, because both change
##   the body of Lbeta.
##
## WHAT THIS TEST PINS
##   Agreement with lbeta() for scalar, shorter, longer and non-multiple y;
##   attributes; zero length.

library(Rfast)

near <- function(a, b) isTRUE(all.equal(as.vector(a), as.vector(b)))

x <- c(1, 2, 3, 4)
stopifnot(near(Lbeta(x, 2), lbeta(x, 2)))                 # scalar y
stopifnot(near(Lbeta(x, c(1, 2)), lbeta(x, c(1, 2))))     # shorter y
stopifnot(near(Lbeta(2, x), lbeta(2, x)))                 # shorter x
stopifnot(near(Lbeta(x, rev(x)), lbeta(x, rev(x))))       # same length

## Non-multiple lengths: recycled, with lbeta's warning.
w <- tryCatch(Lbeta(c(1, 2, 3), c(1, 2)), warning = function(w) w)
stopifnot(inherits(w, "warning"))
stopifnot(near(suppressWarnings(Lbeta(c(1, 2, 3), c(1, 2))),
               suppressWarnings(lbeta(c(1, 2, 3), c(1, 2)))))

## Attributes come from the longer argument.
m <- matrix(c(1, 2, 3, 4), 2)
stopifnot(identical(dim(Lbeta(m, 2)), c(2L, 2L)))
stopifnot(identical(names(Lbeta(2, c(a = 1, b = 3))), c("a", "b")))

## Zero length.
stopifnot(identical(Lbeta(numeric(0), 2), numeric(0)))
