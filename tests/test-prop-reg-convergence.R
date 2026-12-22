## Regression test -- Rfast
## Branch: fix/prop-reg-convergence
##
## WHAT WAS WRONG (src/prop.cpp)
##   prop.reg and prop.regs fit a logistic model to proportions by
##   Newton-Raphson and stop when the log-likelihood no longer increases. They
##   measured it with calcDevRes, which is written for 0/1 data: any y other
##   than exactly 1 is scored as a 0. For proportions that quantity fell after
##   the first step, so the iteration always stopped there:
##     - prop.reg returned the first Newton step as the estimate: an intercept
##       of 0.225 where glm gives 0.240, with a score of 1.36 instead of 0;
##     - prop.regs never entered its loop, where the variance terms are first
##       computed, and returned Inf / p = 0 for every variable.
##   Binary y worked. Separately, prop.regs kept the previous variable's
##   variance terms whenever a variable converged at once.
##
## WHAT CHANGED
##   The criterion is sum(y * eta - log(1 + exp(eta))), valid for any y in
##   [0, 1], and the variance terms are computed at the final estimate.
##
## WHAT THIS TEST PINS
##   Coefficients, both kinds of standard error and phi against glm; prop.regs
##   against prop.reg one variable at a time, for proportions and binary y.

library(Rfast)

set.seed(12)
n <- 300
x <- matrix(rnorm(n * 3), n, 3)
y <- as.vector(plogis(0.3 + x %*% c(0.5, -0.4, 0) + rnorm(n)))
same <- function(a, b, tol = 1e-6) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol))

g <- glm(y ~ x, family = quasibinomial, control = list(epsilon = 1e-13))
r <- prop.reg(y, x, varb = "glm")
stopifnot(same(r$info[, 1], coef(g)), same(r$info[, 2], summary(g)$coefficients[, 2]))
stopifnot(same(r$phi, summary(g)$dispersion))
q <- prop.reg(y, x)
D <- cbind(1, x); mu <- fitted(g)
A <- solve(crossprod(D, D * (mu * (1 - mu))))
stopifnot(same(q$varb, A %*% crossprod(D * (y - mu)) %*% A))

yb <- rbinom(n, 1, plogis(0.3 + x[, 1]))
for (v in c("quasi", "glm")) for (z in list(y, yb)) {
  one <- t(sapply(1:3, function(j) prop.reg(z, x[, j], varb = v)$info[2, 3:4]))
  stopifnot(same(prop.regs(z, x, varb = v), one))
}
gb <- glm(yb ~ x, family = binomial, control = list(epsilon = 1e-13))
stopifnot(same(prop.reg(yb, x)$info[, 1], coef(gb)))
## a variable that converges at once must not inherit the previous one's terms
z0 <- rep(c(-1, 1), n / 2); y0 <- rep(y[1:(n / 2)], each = 2)
stopifnot(prop.regs(y0, cbind(x[, 1], z0))[2, 1] < 1e-10)
