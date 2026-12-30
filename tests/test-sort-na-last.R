## Regression test -- Rfast
## Branch: fix/sort-na-last
##
## WHAT WAS WRONG (src/Sort.cpp)
##   Sort with na.last:
##     - na.last = FALSE filled as many places with NA as there were numbers,
##       not as there were NAs: c(3, NA, 1, 2) gave NA NA NA 3.
##     - na.last = TRUE and NA ignored `descending`.
##     - With no NAs at all and na.last = FALSE, everything became NA.
##
## WHAT CHANGED
##   The missing values are moved to one side and the rest is sorted in the
##   order asked for.
##
## WHAT THIS TEST PINS
##   Agreement with sort() for every na.last and direction.

library(Rfast)

set.seed(1)
cases <- list(c(3, NA, 1, 2), c(NA, NA, 5), c(3, 1, 2), c(NA_real_, NA), 7,
              replace(rnorm(500), sample(500, 90), NA), c(2L, NA, 1L))
for (x in cases) for (d in c(FALSE, TRUE)) for (na in c(TRUE, FALSE, NA))
  stopifnot(isTRUE(all.equal(Sort(x, descending = d, na.last = na),
                             as.numeric(sort(x, decreasing = d, na.last = na)))))
stopifnot(identical(is.na(Sort(c(2, NaN, 1), na.last = TRUE)), c(FALSE, FALSE, TRUE)))
