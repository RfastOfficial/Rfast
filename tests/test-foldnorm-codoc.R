## Regression test -- Rfast
## Branch: fix/foldnorm-codoc
##
## WHAT WAS WRONG
##   foldnorm.mle is defined as function(x, tol = 1e-07), but man/gammamle.Rd
##   documented it as foldnorm.mle(x, tol = 1e-09), and the shared \item{tol}
##   said every function on that page defaults to 1e-09. R CMD check reported it
##   as the package's only WARNING:
##       Codoc mismatches from documentation object 'MLE of continuous
##       univariate distributions defined on the positive line':
##       foldnorm.mle
##         Mismatches in argument default values:
##           Name: 'tol' Code: 1e-07 Docs: 1e-09
##
## WHAT CHANGED
##   The documentation, not the code: \usage now shows tol = 1e-07 and
##   \item{tol} names foldnorm.mle as the exception. Changing the code to 1e-09
##   would also have silenced the warning, but would change the iterations and
##   the results of every existing call; the documentation was the part that was
##   wrong about the package's actual behaviour.
##
## WHAT THIS TEST PINS
##   The same check R CMD check runs -- tools::codoc() on the installed package
##   -- reports nothing for foldnorm.mle, and the code default is still 1e-07.
##   It looks at foldnorm.mle only, so mismatches elsewhere are left to their
##   own tests.

library(Rfast)

stopifnot(identical(formals(foldnorm.mle)$tol, 1e-07))

cd <- tools::codoc(package = "Rfast")
hits <- unlist(lapply(cd, names))
stopifnot(!("foldnorm.mle" %in% hits))
