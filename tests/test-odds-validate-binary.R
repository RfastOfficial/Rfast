## Regression test -- Rfast
## Branch: fix/odds-validate-binary
##
## WHAT WAS WRONG
##   odds() hands its data to a C++ helper that tallies a 4-slot table indexed
##   by abs(3 * x - y). That is only defined for 0/1 data -- which the Rd says x
##   and y must be -- but nothing checked it. A 2, or an NA, produced an index
##   outside the table: the count went into memory beyond it, and the function
##   returned an ordinary-looking, silently wrong result.
##
## WHAT CHANGED
##   odds() stops with a clear message unless x (and y, when given) contain
##   only 0 and 1. The check is a single pass over the data, the same order of
##   work as the 3 * x - y the function already computes.
##
## WHAT THIS TEST PINS
##   Valid input works and gives the same answer through both interfaces (two
##   matrices, or one matrix with ina); non-binary values and NA are rejected
##   in x and in y.

library(Rfast)

set.seed(1)
x <- matrix(rbinom(80, 1, 0.5), ncol = 4)
y <- matrix(rbinom(80, 1, 0.5), ncol = 4)

r1 <- odds(x, y)
r2 <- odds(rbind(x, y), ina = rep(1:2, each = nrow(x)))
stopifnot(isTRUE(all.equal(r1, r2)))

rejects <- function(expr) inherits(tryCatch(expr, error = function(e) e), "error")
x2 <- x; x2[1, 4] <- 2
x3 <- x; x3[1, 1] <- NA
y2 <- y; y2[2, 3] <- 5
stopifnot(rejects(odds(x2, y)), rejects(odds(x3, y)), rejects(odds(x, y2)))
stopifnot(rejects(odds(rbind(x2, y), ina = rep(1:2, each = nrow(x)))))
