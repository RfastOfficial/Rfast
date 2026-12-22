## Regression test -- Rfast
## Branch: fix/vartests-levene
##
## WHAT WAS WRONG
##   vartests is Levene's test (type = "levene") or Brown-Forsythe's ("bf"): a
##   one-way ANOVA on |x - centre of the group|. Three separate mistakes:
##     - The centres were subtracted as xina - colmeans(xina). R recycles that
##       vector down the rows, so values were centred with other variables'
##       means.
##     - The absolute value was missing. Signed deviations from the mean
##       average to zero in every group, so there was nothing left to test.
##     - The p-value was the LOWER tail of F, so strongly different variances
##       gave p near 1.
##
## WHAT CHANGED
##   abs( t(xina) - centre ), and lower.tail = FALSE.
##
## WHAT THIS TEST PINS
##   F and p equal anova(lm(|x - centre| ~ group)) for both types, and the
##   logged p-value is its logarithm.

library(Rfast)

set.seed(11)
ina <- rep(1:3, c(20, 30, 40))
x <- matrix(rnorm(90 * 5, 3), 90, 5)
x[, 1:2] <- x[, 1:2] * c(1, 2, 1.5)[ina]
ref <- function(cen) t(apply(x, 2, function(v) {
  a <- anova(lm(abs(v - ave(v, ina, FUN = cen)) ~ factor(ina)))
  c(a[1, "F value"], a[1, "Pr(>F)"])
}))
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
stopifnot(same(vartests(x, ina), ref(mean)))
stopifnot(same(vartests(x, ina, type = "bf"), ref(median)))
stopifnot(same(vartests(x, ina, logged = TRUE)[, 2], log(ref(mean)[, 2])))
