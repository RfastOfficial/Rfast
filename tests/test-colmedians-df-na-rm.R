## Regression test -- Rfast
## Branch: fix/colmedians-df-na-rm
##
## WHAT WAS WRONG (inst/include/Rfast/helpers.hpp, templates.h)
##   setResult / setResultParallelSection, which colMedians uses for each
##   data.frame column, had the two branches of na_rm swapped: na.rm = FALSE
##   removed the NAs and na.rm = TRUE kept them. The matrix version was right,
##   so colMedians(x) and colMedians(as.data.frame(x)) disagreed; with
##   na.rm = TRUE the data.frame gave 3.5 instead of 3 on c(3, NA, 1, 2, 5, 4).
##   Also, med_helper read one element before the start of an empty range,
##   which happens when every value of a column is NA and na.rm = TRUE.
##
## WHAT CHANGED
##   The branches are swapped back, and an empty range returns NA.
##
## WHAT THIS TEST PINS
##   data.frame == matrix == base R with na.rm = TRUE, serial and parallel, and
##   NA for an all-NA column.
##
## NOT CHANGED: with na.rm = FALSE and NAs present colMedians returns some
##   number rather than NA, for matrices as for data.frames.

library(Rfast)

x <- cbind(a = c(3, NA, 1, 2, 5, 4), b = c(9, 7, NA, NA, 8, 6), c = c(1, 2, 3, 4, 5, 7))
df <- as.data.frame(x)
ref <- as.numeric(apply(x, 2, median, na.rm = TRUE))
same <- function(a, b) isTRUE(all.equal(as.numeric(a), b))
stopifnot(same(colMedians(x, na.rm = TRUE), ref))
stopifnot(same(colMedians(df, na.rm = TRUE), ref))
stopifnot(same(colMedians(df, na.rm = TRUE, parallel = TRUE, cores = 2), ref))
stopifnot(same(colMedians(df["c"]), 3.5))
e <- cbind(rep(NA_real_, 4), 1:4)
stopifnot(identical(is.na(as.numeric(colMedians(e, na.rm = TRUE))), c(TRUE, FALSE)))
stopifnot(identical(is.na(as.numeric(colMedians(as.data.frame(e), na.rm = TRUE))), c(TRUE, FALSE)))
