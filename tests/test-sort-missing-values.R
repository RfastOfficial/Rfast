## Regression test -- Rfast
## Branch: fix/sort-missing-values
##
## WHAT WAS WRONG (inst/include/Rfast/helpers.hpp, matrix.hpp)
##   colSort / rowSort / sort_mat gave wrong results on columns with NA or NaN:
##     - data.frame: the NAs were dropped with std::remove_if, which leaves
##       leftover values in the tail. c(3, NA, 1, 2, 5, 4) came back as
##       1 2 3 4 5 4: the NA was gone and 4 appeared twice.
##     - matrix: NaN went straight into std::sort. NaN compares false with
##       everything, which breaks the ordering std::sort relies on (undefined
##       behaviour); the same column came back unsorted, 1 3 NA 2 4 5.
##
## WHAT CHANGED
##   A helper, nan_to_end, moves NA/NaN behind the other values, and only the
##   comparable part is sorted. This matches sort(x, na.last = TRUE). Without
##   missing values it costs one pass over the column.
##
## WHAT THIS TEST PINS
##   Agreement with base sort(na.last = TRUE) for matrix and data.frame,
##   ascending and descending, stable or not, serial and parallel.

library(Rfast)

set.seed(8)
x <- matrix(rnorm(60 * 5), 60, 5)
x[sample(length(x), 40)] <- NA
x[3, 2] <- NaN
x[, 5] <- NA                        # nothing to sort
df <- as.data.frame(x); df$i <- c(5L, NA, 3L, 1L, NA, 2L)
num <- sapply(df, as.numeric)
same <- function(a, b) isTRUE(all.equal(unname(as.matrix(a)), unname(b), check.attributes = FALSE))
for (d in c(FALSE, TRUE)) for (s in c(FALSE, TRUE)) for (p in c(FALSE, TRUE)) {
  srt <- function(v) sort(v, decreasing = d, na.last = TRUE)
  stopifnot(same(colSort(x, d, s, p, cores = 2), apply(x, 2, srt)))
  stopifnot(same(rowSort(t(x), d, s, p, cores = 2), t(apply(x, 2, srt))))
}
## data.frame path (serial descending is covered by fix/df-column-index)
for (s in c(FALSE, TRUE)) for (p in c(FALSE, TRUE))
  stopifnot(same(colSort(df, FALSE, s, p, cores = 2), apply(num, 2, sort, na.last = TRUE)))
for (s in c(FALSE, TRUE))
  stopifnot(same(colSort(df, TRUE, s, TRUE, cores = 2), apply(num, 2, sort, decreasing = TRUE, na.last = TRUE)))
