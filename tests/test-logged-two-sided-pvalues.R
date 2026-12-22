## Regression test -- Rfast
## Branch: fix/logged-two-sided-pvalues
##
## WHAT WAS WRONG
##   Two-sided p-values with logged = TRUE, in two forms:
##     - pois.test, colpois.tests and rm.lines computed 2 * log(p) where
##       log(2 * p) = log(2) + log(p) was meant. pois.test on data with
##       p = 0.446 returned log(0.0498): a clear non-rejection looked
##       significant at 5%.
##     - var2test, var2tests and vartest took a = log(P) and used 1 - a as the
##       other tail. 1 - log(P) is at least 1, so min(a, 1 - a) was always a:
##       a large statistic gave log(2), i.e. a "p-value" of 2.
##
## WHAT CHANGED
##   log(2) is added, and the other tail is computed with lower.tail = FALSE.
##
## WHAT THIS TEST PINS
##   logged = TRUE equals log() of logged = FALSE for all six functions, with
##   statistics on both sides of the centre.

library(Rfast)

set.seed(9)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
y <- matrix(rpois(200 * 6, 4), 200, 6)
stopifnot(same(pois.test(y[, 1], TRUE)[2], log(pois.test(y[, 1])[2])))
stopifnot(same(colpois.tests(y, TRUE)[, 2], log(colpois.tests(y)[, 2])))
tim <- 1:4
r <- matrix(rnorm(4 * 20 * 5), 80, 5)
stopifnot(same(rm.lines(r, tim, TRUE)[, 2], log(rm.lines(r, tim)[, 2])))
a <- matrix(rnorm(40 * 4), 40, 4) %*% diag(c(1, 2, 1, 0.5)); b <- matrix(rnorm(30 * 4), 30, 4)
stopifnot(same(var2tests(a, b, logged = TRUE)[, 2], log(var2tests(a, b)[, 2])))
for (j in 1:4) {
  stopifnot(same(var2test(a[, j], b[, j], logged = TRUE)[2], log(var2test(a[, j], b[, j])[2])))
  stopifnot(same(var2test(a[, j], b[, j], logged = TRUE)[2], log(var.test(a[, j], b[, j])$p.value)))
}
## sigma on both sides of the sample variance. (The scale of vartest's statistic
## has its own fix, fix/vartest-statistic; this identity holds either way.)
for (f in c(1, 39)) {
  v <- f * apply(a, 2, var) * c(0.8, 1.2, 0.9, 1.1)
  stopifnot(same(exp(vartest(a, v, logged = TRUE)[, 2]), vartest(a, v)[, 2]))
}
