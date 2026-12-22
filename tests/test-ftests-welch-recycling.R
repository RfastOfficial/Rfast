## Regression test -- Rfast
## Branch: fix/ftests-welch-recycling
##
## WHAT WAS WRONG
##   ftests computes Welch's heteroscedastic one-way ANOVA for every column of
##   x at once. Inside, w is a groups x variables matrix and W = colsums(w) has
##   one entry per variable, but the correction term was written
##       hi <- ( 1 - w/W )^2 / (ni - 1)
##   R recycles W down the COLUMNS of w, so w[i, j] was divided by some other
##   variable's W, not W[j]. That corrupted H, and through it the F statistic,
##   the p-value and the denominator degrees of freedom -- by about 0.6% in the
##   audit (4.22032 instead of 4.19599). With a single variable there is only
##   one W, which is why ftest, and ftests on one column, were right.
##
## WHAT CHANGED
##   Each column of w is divided by its own W: t(t(w) / W).
##
## WHAT THIS TEST PINS
##   Statistic and p-value equal stats::oneway.test(var.equal = FALSE) column by
##   column, for more variables than groups, as many, and fewer.

library(Rfast)

set.seed(21)
n <- 40
ina <- rep(1:3, length.out = n)
for (p in c(4, 3, 2)) {
  x <- matrix(rnorm(n * p, 1, 2), n, p) * rep(c(1, 2, 0.5), length.out = n)
  r <- ftests(x, ina)
  ref <- sapply(1:p, function(j) { o <- oneway.test(x[, j] ~ factor(ina)); c(o$statistic, o$p.value) })
  stopifnot(isTRUE(all.equal(as.numeric(r[, 1]), as.numeric(ref[1, ]))))
  stopifnot(isTRUE(all.equal(as.numeric(r[, 2]), as.numeric(ref[2, ]))))
}
