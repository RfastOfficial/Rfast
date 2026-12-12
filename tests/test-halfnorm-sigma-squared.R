## Regression test -- Rfast
## Branch: fix/halfnorm-sigma-squared
##
## WHAT WAS WRONG
##   The MLE of the half-normal scale parameter is sigma^2 = sum(x^2)/n. The
##   function took a square root of it:
##       s <- sqrt( sum(x^2) / n )
##       loglik <- n / 2 * log(2 / s / pi) - n / 2
##       list(loglik = loglik, sigma.squared = s)
##   so s was sigma, and both outputs were wrong: the returned value was
##   mislabelled sigma.squared, and the log-likelihood -- whose formula is
##   written in terms of sigma^2 -- was evaluated at sigma. That is not a
##   monotone relabelling: for sigma^2 = 9 it reported the likelihood of
##   sigma^2 = 3, so comparisons across fits were wrong too.
##
## WHAT CHANGED
##   The sqrt is dropped, which fixes the estimate and the likelihood together.
##
## WHAT THIS TEST PINS
##   sigma.squared equals sum(x^2)/n, and loglik equals the exact half-normal
##   log-likelihood computed independently from the normal density.

library(Rfast)

set.seed(1)
x <- abs(rnorm(500, 0, 3))
r <- halfnorm.mle(x)

stopifnot(isTRUE(all.equal(r$sigma.squared, sum(x^2) / length(x))))

## Independent evaluation: the half-normal density is 2 * dnorm(x, 0, sigma).
ref <- sum(dnorm(x, 0, sqrt(r$sigma.squared), log = TRUE) + log(2))
stopifnot(isTRUE(all.equal(r$loglik, ref)))

## Recovers the generating variance (9) rather than the standard deviation (3).
stopifnot(abs(r$sigma.squared - 9) < 1.5)
