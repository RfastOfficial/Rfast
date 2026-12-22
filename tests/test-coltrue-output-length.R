## Regression test -- Rfast
## Branch: fix/coltrue-output-length
##
## WHAT WAS WRONG
##   col_true named the row count p and allocated its result with nrow(x)
##   entries instead of ncol(x). It stepped through the columns correctly, so
##   the first ncol entries were right -- and the rest were uninitialised
##   memory returned to the caller: colTrue on a 50 x 6 matrix returned 50
##   numbers, 6 counts followed by 44 arbitrary values. For a matrix with more
##   columns than rows the loop wrote past the end of the result.
##
## WHAT CHANGED
##   The result has ncol(x) entries.
##
## WHAT THIS TEST PINS
##   colTrue has one entry per column and equals colSums(x), for tall, wide and
##   square matrices.

library(Rfast)

set.seed(6)
for (d in list(c(50, 6), c(6, 50), c(7, 7))) {
  xl <- matrix(sample(c(TRUE, FALSE), prod(d), TRUE), d[1], d[2])
  r <- colTrue(xl)
  stopifnot(length(r) == ncol(xl), isTRUE(all.equal(as.numeric(r), as.numeric(colSums(xl)))))
}
for (i in 1:30) { z <- lapply(1:300, function(i) rnorm(i)); invisible(gc()) }
