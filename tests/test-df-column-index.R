## Regression test -- Rfast
## Branch: fix/df-column-index
##
## WHAT WAS WRONG (inst/include/Rfast/matrix.hpp)
##   The serial loops of the data.frame versions of colSort and colShuffle keep
##   an output column counter `i`, starting at 0, and pass it to setResult(),
##   which takes it BY VALUE. The ascending colSort branches pass `i++`; the
##   two descending branches (stable and not) and colShuffle passed plain `i`.
##   So `i` stayed 0 and every column was written into output column 1:
##     - colSort(df, descend = TRUE) returned the LAST column, sorted, in
##       column 1 and zeros everywhere else;
##     - colShuffle(df) left columns 2..p NULL, so turning the result into a
##       data.frame failed for any data.frame with two or more columns
##       ("arguments imply differing number of rows").
##   (The parallel loops compute i = s - x.begin() and were correct.)
##
## WHAT CHANGED
##   Those calls pass `i++`, like the ascending branches.
##
## WHAT THIS TEST PINS
##   Serial descending colSort equals sort(decreasing = TRUE) per column, and
##   colShuffle returns a permutation of each column. Only double and integer
##   columns are used, so this test does not depend on fix/types-dispatch.

library(Rfast)

set.seed(2)
df <- data.frame(a = rnorm(12), b = sample(1:50, 12), c = runif(12))
num <- sapply(df, as.numeric)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))

stopifnot(same(colSort(df, descend = TRUE), apply(num, 2, sort, decreasing = TRUE)))
stopifnot(same(colSort(df, descend = TRUE, stable = TRUE), apply(num, 2, sort, decreasing = TRUE)))
stopifnot(same(colSort(df), apply(num, 2, sort)))           # was already right; keep it so

sh <- colShuffle(df)
stopifnot(length(sh) == 3)
for (j in 1:3) stopifnot(same(sort(as.numeric(sh[[j]])), sort(num[, j])))
