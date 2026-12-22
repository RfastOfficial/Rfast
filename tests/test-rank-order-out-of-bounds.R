## Regression test -- Rfast
## Branch: fix/rank-order-out-of-bounds
##
## WHAT WAS WRONG
##   Order_rank(x, descend, stable, n, k) returns x.size() - k indices. k = 1 is
##   for callers that first append a sentinel to x (rank_mean, rank_max and
##   rank_min in templates.h do: x.resize(n + 1)). Two callers passed k = 1
##   WITHOUT appending one:
##     - Rank_min in src/Rank.cpp, behind Rank(x, method = "min") and the serial
##       colRanks / rowRanks(..., method = "min");
##     - the rank_first template, behind colRanks / rowRanks(..., method =
##       "first", parallel = TRUE).
##   Both then loop over all n positions, read ind[n - 1] past the end of the
##   index vector, and write f[] at whatever index they find there. The result
##   depended on memory contents: Rank(c(3, 1, 2, 3, 1), method = "min")
##   segfaulted in 5 of 5 runs, and elsewhere it silently corrupted R's heap,
##   so an unrelated later call crashed.
##
## WHAT CHANGED
##   Both pass k = 0.
##
## WHAT THIS TEST PINS
##   Agreement with base rank() for "min" (vector, serial and parallel column
##   ranks, with ties at the last position, which is the element the bug lost)
##   and for "first" on the parallel path. Repeated, since the old failure
##   depended on memory contents.

library(Rfast)

set.seed(3)
for (rep in 1:20) {
  v <- sample(1:6, 25, TRUE); v[25] <- v[1]           # a tie on the last element
  stopifnot(isTRUE(all.equal(Rank(v, method = "min"), rank(v, ties.method = "min"))))
}
xi <- matrix(sample(1:9, 300, TRUE), 50, 6)
ref_min <- apply(xi, 2, rank, ties.method = "min")
ref_first <- apply(xi, 2, rank, ties.method = "first")
stopifnot(isTRUE(all.equal(unname(colRanks(xi, method = "min")), ref_min, check.attributes = FALSE)))
stopifnot(isTRUE(all.equal(unname(colRanks(xi, method = "min", parallel = TRUE, cores = 2)), ref_min,
                           check.attributes = FALSE)))
stopifnot(isTRUE(all.equal(unname(rowRanks(t(xi), method = "min")), t(ref_min), check.attributes = FALSE)))
stopifnot(isTRUE(all.equal(unname(colRanks(xi, method = "first", stable = TRUE, parallel = TRUE, cores = 2)),
                           ref_first, check.attributes = FALSE)))
