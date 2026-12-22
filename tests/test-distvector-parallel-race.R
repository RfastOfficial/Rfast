## Regression test -- Rfast
## Branch: fix/distvector-parallel-race
##
## WHAT WAS WRONG
##   Dist(..., result = "vector", parallel = TRUE) shared one output index k
##   across all threads:
##       ff[k] = func(xv, y);
##       #pragma omp atomic
##       ++k;
##   The atomic covers the increment but not the read of k on the line above,
##   which is the part that has to be unique per element. Threads therefore
##   observed the same k and wrote the same slot, leaving other slots at
##   whatever the fresh NumericVector held, and the surviving pairs landed in an
##   order that depended on thread scheduling. Because ++k was shared rather
##   than per-row, the increments could also run past the end of the buffer
##   under nested parallelism.
##
## WHAT CHANGED
##   The shared counter is gone. Row i occupies a known contiguous slice of the
##   packed upper triangle, so each thread computes its own offset:
##       pair_offset(i, ncl) = i * (ncl - 1) - i * (i - 1) / 2
##   Threads then write disjoint slices with no synchronisation, in exactly the
##   order the serial path produces. DistVector::canberra had the same pattern
##   open-coded and got the same treatment.
##
## WHAT THIS TEST PINS
##   Parallel output must equal serial output, and both must equal stats::dist,
##   which uses the same (i < j, i-major) pair ordering and so is an independent
##   oracle for the ordering -- not just for the values.

library(Rfast)

## Size matters for a race test. At 40 x 6 the work per row is so small that
## one thread often finishes its static chunk before the other starts writing,
## and the shared counter then happens to produce serial order: on the unfixed
## package that size caught the bug in only 4 of 5 runs. At 200 x 10 it failed
## 5 of 5 runs, leaving on average ~290 output slots unwritten per call, and the
## whole test still runs in a few hundredths of a second. It is also repeated,
## so a lucky schedule on one call cannot hide the bug.
set.seed(1)
x <- matrix(rnorm(200 * 10), ncol = 10)   # 200 rows -> 19900 pairs
n <- nrow(x)

ser <- Dist(x, result = "vector")
ref <- as.vector(stats::dist(x))          # same ordering, independent implementation
stopifnot(length(ser) == n * (n - 1) / 2, all(is.finite(ser)))
stopifnot(isTRUE(all.equal(ref, ser)))

for (rep in 1:3) {
  par <- Dist(x, result = "vector", parallel = TRUE, cores = 2)
  stopifnot(length(par) == length(ser), all(is.finite(par)))
  stopifnot(isTRUE(all.equal(ser, par)), isTRUE(all.equal(ref, par)))
  ## No slot may be left unwritten: a missed slot shows up as an exact zero,
  ## which is impossible between distinct random rows.
  stopifnot(all(par > 0))
}
