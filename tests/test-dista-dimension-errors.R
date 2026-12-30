## Regression test -- Rfast
## Branch: fix/dista-dimension-errors
##
## WHAT WAS WRONG (src/dista.cpp)
##   Six calls of dista always failed, because a column vector met a row vector
##   (or, for jensen_shannon, a matrix met a vector without each_col):
##     - kullback_leibler, itakura_saito : k > 0, result = "sum"
##     - jensen_shannon, soergel, kulczynski : k > 0, index = TRUE
##     - motyka : k = 0, result = "sum"
##   With parallel = TRUE the first three did not give an error but killed R:
##   an exception cannot leave an OpenMP parallel region.
##
## WHAT CHANGED
##   The column result is transposed with t(), and jensen_shannon uses each_col.
##
## WHAT THIS TEST PINS
##   Each call agrees with the full distance matrix of the same method. The
##   calls run in a child R process, so that a crash fails this test only.

library(Rfast)

f <- tempfile(fileext = ".R")
writeLines('
suppressMessages(library(Rfast))
set.seed(1)
x <- matrix(rexp(12 * 5) + 0.1, 12, 5); y <- matrix(rexp(4 * 5) + 0.1, 4, 5)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
for (p in c(FALSE, TRUE)) {
  for (m in c("kullback_leibler", "itakura_saito")) {
    A <- dista(y, x, m)
    stopifnot(same(dista(y, x, m, k = 3, result = "sum", parallel = p, cores = 2),
                   sum(apply(A, 1, function(v) sort(v)[1:3]))))
  }
  for (m in c("jensen_shannon", "soergel", "kulczynski")) {
    A <- dista(y, x, m)
    stopifnot(same(dista(y, x, m, k = 3, index = TRUE, parallel = p, cores = 2),
                   t(apply(A, 1, function(v) order(v)[1:3]))))
  }
  stopifnot(same(dista(y, x, "motyka", result = "sum", parallel = p, cores = 2),
                 sum(dista(y, x, "motyka"))))
}
', f)
stopifnot(system2(file.path(R.home("bin"), "Rscript"), f, stdout = FALSE, stderr = FALSE) == 0)
