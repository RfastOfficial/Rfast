## Regression test -- Rfast
## Branch: fix/vartest-statistic
##
## WHAT WAS WRONG
##   vartest tests each column's variance against sigma with
##   (n - 1) * var / sigma ~ chi-square(n - 1). Its variable s is already the
##   sum of squares, sum(x^2) - n * mean^2 = (n - 1) * var, but the statistic
##   was (n - 1) * s / sigma, i.e. (n - 1) times too large. With n = 50 a
##   statistic of 67 was reported as 3299, so practically every column was
##   rejected with p = 0. The confidence intervals use s and were right.
##
## WHAT CHANGED
##   stat <- s / sigma
##
## WHAT THIS TEST PINS
##   Statistic, p-value (three alternatives) and interval against the textbook
##   formulas.

library(Rfast)

set.seed(10)
n <- 50
x <- matrix(rnorm(n * 4, 1, 2), n, 4)
sg <- c(4, 3, 5, 6)
st <- (n - 1) * apply(x, 2, var) / sg
pl <- pchisq(st, n - 1)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
stopifnot(same(vartest(x, sg)[, 1], st), same(vartest(x, sg)[, 2], 2 * pmin(pl, 1 - pl)))
stopifnot(same(vartest(x, sg, "less")[, 2], pl), same(vartest(x, sg, "greater")[, 2], 1 - pl))
ci <- vartest(x, sg, conf = 0.95)[, 3:4]
stopifnot(same(ci, cbind(st * sg / qchisq(0.975, n - 1), st * sg / qchisq(0.025, n - 1))))
