## Regression test -- Rfast
## Branch: fix/colmaxs-ignores-cores
##
## WHAT WAS WRONG
##   colMaxs(x, value = TRUE, parallel = TRUE, cores = n) did
##       .Call(Rfast_col_max, x, parallel, cores = 0)
##   .Call matches arguments by POSITION and ignores names, so `cores = 0` is
##   not a reference to the formal -- it is the literal 0 with a label on it.
##   The routine always received 0 ("maximum supported threads"), whatever the
##   caller asked for, so a caller limiting colMaxs to one or two threads got
##   every core instead. It was the only .Call in the package written this way.
##
## WHAT CHANGED
##   The wrapper forwards the `cores` formal.
##
## WHAT THIS TEST PINS
##   The thread count is not observable from the values returned -- results
##   were never wrong, the argument simply did nothing -- so the test checks the
##   call itself: the argument in the `cores` position must be the formal
##   `cores`, not a constant. The values are checked as well, but note that
##   part would also have passed before the fix.

library(Rfast)

calls <- list()
walk <- function(e) {
  if (is.call(e)) {
    if (identical(e[[1]], as.name(".Call")) && identical(e[[2]], as.name("Rfast_col_max")))
      calls[[length(calls) + 1L]] <<- e
    for (a in as.list(e)) if (!missing(a)) walk(a)
  }
}
walk(body(colMaxs))
stopifnot(length(calls) >= 1L)
for (cl in calls) {
  stopifnot(length(cl) == 5L)                 # .Call, routine, x, parallel, cores
  stopifnot(identical(cl[[5]], as.name("cores")))
}

set.seed(1)
m <- matrix(rnorm(40 * 6), ncol = 6)
stopifnot(isTRUE(all.equal(colMaxs(m, value = TRUE), apply(m, 2, max))))
stopifnot(isTRUE(all.equal(colMaxs(m, value = TRUE, parallel = TRUE, cores = 1),
                           apply(m, 2, max))))
stopifnot(isTRUE(all.equal(colMaxs(m, value = TRUE, parallel = TRUE, cores = 2),
                           apply(m, 2, max))))
