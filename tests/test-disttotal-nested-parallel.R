## Regression test -- Rfast
## Branch: fix/disttotal-nested-parallel
##
## WHAT WAS WRONG
##   Dist(..., result = "sum", parallel = TRUE) ran its outer loop under
##   `omp parallel for` and the inner helper then opened a SECOND parallel
##   region:
##       #pragma omp parallel
##       { for (j = i+1; j < ncl; ++j) { ... a += tmp; } }
##   `omp parallel` without `for` does not distribute a loop, it replicates it.
##   Every thread of the inner team walked the whole j range and added to the
##   same accumulator, so the total came back multiplied by the inner team size.
##   The atomic made the additions safe; it did nothing about there being too
##   many of them.
##
##   Whether this fires depends on configuration, not on the data: with nested
##   parallelism disabled (the OpenMP default) the inner team has one thread and
##   the answer is right, which is why it survived testing. With OMP_NESTED=true
##   or OMP_MAX_ACTIVE_LEVELS>1 the result is silently a multiple of the truth.
##
## WHAT CHANGED
##   The inner loop is plainly serial, which is what the enclosing parallel for
##   already requires.
##
## WHAT THIS TEST PINS
##   Parallel total equals serial total equals sum(stats::dist). Note that on a
##   default OpenMP configuration this test passes before the fix too; to
##   exercise the bug, run it with OMP_NESTED=true in the environment.

library(Rfast)

set.seed(1)
x <- matrix(rnorm(40 * 6), ncol = 6)

ser <- Dist(x, result = "sum")
par <- Dist(x, result = "sum", parallel = TRUE, cores = 2)

stopifnot(is.finite(ser), is.finite(par))
stopifnot(isTRUE(all.equal(ser, par)))
stopifnot(isTRUE(all.equal(sum(stats::dist(x)), ser)))
