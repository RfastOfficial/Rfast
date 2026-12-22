## Regression test -- Rfast
## Branch: fix/rowhameans-dimension
##
## WHAT WAS WRONG
##   The harmonic mean of a row is k / sum(1 / x) with k the number of values in
##   the row, i.e. ncol(x). rowhameans used dim(x)[1], the number of ROWS, so
##   every result was scaled by nrow(x) / ncol(x): on a 50 x 6 matrix each value
##   came out 8.33 times too large. Square matrices hid it.
##
## WHAT CHANGED
##   dim(x)[2].
##
## WHAT THIS TEST PINS
##   rowhameans equals the definition on a non-square matrix, and colhameans
##   (which was correct) still does.

library(Rfast)

set.seed(7)
x <- matrix(runif(50 * 6, 0.5, 4), 50, 6)
hm <- function(v) length(v) / sum(1 / v)
stopifnot(isTRUE(all.equal(as.numeric(rowhameans(x)), apply(x, 1, hm))))
stopifnot(isTRUE(all.equal(as.numeric(colhameans(x)), apply(x, 2, hm))))
