## Regression test -- Rfast
## Branch: fix/types-dispatch
##
## WHAT WAS WRONG (inst/include/Rfast/types.hpp, inst/include/Rfast/matrix.hpp)
##   The data.frame versions of colVars, colMedians, colMads, colSort and
##   colShuffle loop over the columns and dispatch on Type::type<SEXP>(column).
##   That classifier had three defects:
##     1. It tested Rf_isNewList() before anything else. That is TRUE for every
##        list and for NULL, so all of them were reported as DATAFRAME.
##     2. R::List was LISTSXP (a pairlist) where VECSXP (an R list) was meant.
##     3. matrix.hpp handled logical columns under `case Types::CHAR`. CHAR maps
##        to CHARSXP, the internal type of one string, which a data.frame column
##        never has. Logical columns (LGLSXP -> Types::LOGICAL) therefore hit
##        `default: break` and were skipped.
##   Skipping a column produced, with no warning:
##     - colVars / colMedians / colMads: 0 for every logical column;
##     - colSort (serial): the output column only advances when a case matches,
##       so every column after a logical one moved one place left and the last
##       column was left as zeros.
##   Character columns took the same `default` path: colVars returned 0 for
##   them.
##   In addition, the NA table in types.hpp was swapped: NA<double>::value()
##   returned NA_LOGICAL (the int -2147483648 converted to double) and
##   NA<bool> returned NA_REAL converted to int. colMads on a one-row matrix,
##   whose result is meant to be NA, returned -2147483648.
##
## WHAT CHANGED
##   - type<SEXP> returns DATAFRAME only for real data.frames (Rf_isFrame);
##     other lists are LIST, now that R::List is VECSXP.
##   - matrix.hpp: `case CHAR` -> `case LOGICAL` (21 places).
##   - A column type a function cannot handle (character, list; factor except
##     in colSort) is now an error naming the column, instead of a silent 0 or
##     a shifted result.
##   - NA<double> is NA_REAL and NA<bool> is NA_LOGICAL.
##
## WHAT THIS TEST PINS
##   Results on a data.frame with double, integer and logical columns equal
##   base R's on the same values; character columns raise an error; colMads of
##   a single value is NA. (Descending serial colSort and colShuffle on a
##   data.frame have a separate defect, fixed on fix/df-column-index.)

library(Rfast)

set.seed(1)
df <- data.frame(d = rnorm(10), i = sample(1:20, 10), l = sample(c(TRUE, FALSE), 10, TRUE))
num <- sapply(df, as.numeric)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))

stopifnot(same(colVars(df), apply(num, 2, var)))
stopifnot(same(colVars(df, parallel = TRUE, cores = 2), apply(num, 2, var)))
stopifnot(same(colVars(df, std = TRUE), apply(num, 2, sd)))
stopifnot(same(colMedians(df), apply(num, 2, median)))
stopifnot(same(colMads(df), apply(num, 2, mad)))
stopifnot(same(colSort(df), apply(num, 2, sort)))
stopifnot(same(colSort(df, parallel = TRUE, cores = 2), apply(num, 2, sort)))
stopifnot(same(colSort(df, descend = TRUE, parallel = TRUE, cores = 2), apply(num, 2, sort, decreasing = TRUE)))
## a logical column first: before the fix every later column shifted left
df2 <- df[, c("l", "d", "i")]
stopifnot(same(colSort(df2), apply(num[, c("l", "d", "i")], 2, sort)))

dfc <- data.frame(d = rnorm(4), s = letters[1:4])
for (f in list(colVars, colMedians, colMads, colSort))
  stopifnot(inherits(try(f(dfc), silent = TRUE), "try-error"))

stopifnot(all(is.na(colMads(matrix(c(1, 2, 3), 1)))))
