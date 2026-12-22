## Regression test -- Rfast
## Branch: fix/rangen-new-seed-typo
##
## WHAT WAS WRONG
##   rvmf and rvonmises defaulted their seed argument to `rangen::new.Seed()`.
##   rangen exports no such function: the constructor is `new.seed`, with a
##   lower-case s. R is case sensitive, so the default expression referred to
##   an object that has never existed in any version of rangen. (rangen had the
##   identical typo in its own sources and corrected it on 2026-09-10.)
##
##   Default arguments are evaluated lazily, which is what hid this: the
##   expression is only forced when the argument is used. Both functions always
##   use it -- they pass it straight to .Call -- so every call that did not
##   supply a seed explicitly failed with
##
##       Error in rvmf(...) :
##         'new.Seed' is not an exported object from 'namespace:rangen'
##
##   while rvmf(n, mu, k, seed = s) worked. In other words the ordinary
##   documented call was broken and only the unusual one succeeded, which is
##   why it survived: the examples in the Rd files are commented out.
##
## WHAT CHANGED
##   Both defaults now name rangen::new.seed(). The seed argument is documented
##   in man/rvmf.Rd and man/rvonmises.Rd at the same time, because \usage must
##   match the formals it documents -- which is why the earlier doc-only change
##   is folded in here rather than standing as its own branch.
##
## WHAT THIS TEST PINS
##   That both functions can be called the ordinary way, with no seed.

library(Rfast)

mu <- c(1, 0, 0)
x <- rvmf(5, mu, 5)
stopifnot(is.matrix(x), dim(x) == c(5L, 3L), all(is.finite(x)))

u <- rvonmises(5, 2, 10)
stopifnot(length(u) == 5L, all(is.finite(u)))

## The formals must name the function rangen actually exports.
stopifnot(identical(deparse(formals(rvmf)$seed), "rangen::new.seed()"),
          identical(deparse(formals(rvonmises)$seed), "rangen::new.seed()"))
