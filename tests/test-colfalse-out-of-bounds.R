## Regression test -- Rfast
## Branch: fix/colfalse-out-of-bounds
##
## WHAT WAS WRONG
##   col_false walked the column-major data in steps of p = ncol(x) instead of
##   n = nrow(x). It therefore treated every block of p values as a "column",
##   ran n times instead of p, and wrote n results into a vector allocated for
##   p. For any matrix taller than it is wide -- the usual shape -- that wrote
##   past the end of the result and corrupted R's heap: in testing, colFalse on
##   a 50 x 6 logical matrix made later, unrelated code fail with "invalid
##   sequence argument in for loop" and "segfault from C stack overflow". The
##   counts it returned were also wrong, since each "column" mixed values from
##   several real columns.
##
## WHAT CHANGED
##   The loop steps by n and counts n values per column.
##
## WHAT THIS TEST PINS
##   colFalse equals colSums(!x) for tall, wide and square matrices, and the
##   heap survives heavy allocation afterwards.

library(Rfast)

set.seed(5)
for (d in list(c(50, 6), c(6, 50), c(7, 7))) {
  xl <- matrix(sample(c(TRUE, FALSE), prod(d), TRUE), d[1], d[2])
  for (rep in 1:10) r <- colFalse(xl)
  stopifnot(length(r) == ncol(xl), isTRUE(all.equal(as.numeric(r), as.numeric(colSums(!xl)))))
}
## If colFalse had written outside its result, this is where it would surface.
for (i in 1:30) { z <- lapply(1:300, function(i) rnorm(i)); invisible(gc()) }
