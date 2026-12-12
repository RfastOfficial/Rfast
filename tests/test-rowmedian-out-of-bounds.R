## Regression test -- Rfast
## Branch: fix/rowmedian-out-of-bounds
##
## WHAT WAS WRONG
##   In Rfast::rowMedian(NumericMatrix) the local p is the ROW count:
##       const int p = x.nrow();
##   Both parallel branches then built the Armadillo view as
##       mat xx(x.begin(), x.nrow(), p, false);
##   passing the row count a second time where the column count belongs. The
##   view claimed nrow x nrow over a buffer holding nrow x ncol doubles, so for
##   any matrix with more rows than columns -- the common shape for data --
##   xx.row(i) read past the end of the allocation. With copy_aux_mem = false
##   there is no bounds check and no copy: it is a straight over-read of the R
##   object's memory, returning whatever follows it and risking a segfault at a
##   page boundary.
##
##   Only the parallel branches were affected; the serial ones index the
##   NumericMatrix directly. colMedian a few lines above uses the same
##   expression correctly, because there p IS the column count -- which is
##   presumably how the copy-paste survived review.
##
## WHAT CHANGED
##   Both parallel views are built with x.ncol() as the column count.
##
## WHAT THIS TEST PINS
##   Parallel row medians equal the serial result and base R's, on a matrix
##   deliberately taller than it is wide -- the shape that triggered the
##   over-read.

library(Rfast)

set.seed(1)
x <- matrix(rnorm(200 * 3), ncol = 3)   # 200 rows, 3 columns: nrow >> ncol
ref <- apply(x, 1, median)

stopifnot(isTRUE(all.equal(rowMedians(x), ref)))
stopifnot(isTRUE(all.equal(rowMedians(x, parallel = TRUE, cores = 2), ref)))

## A very wide matrix must keep working too (the case that was already correct).
y <- matrix(rnorm(3 * 200), nrow = 3)
stopifnot(isTRUE(all.equal(rowMedians(y, parallel = TRUE, cores = 2),
                           apply(y, 1, median))))

## Even and odd column counts take different paths through med_helper.
z <- matrix(rnorm(100 * 4), ncol = 4)
stopifnot(isTRUE(all.equal(rowMedians(z, parallel = TRUE, cores = 2),
                           apply(z, 1, median))))
