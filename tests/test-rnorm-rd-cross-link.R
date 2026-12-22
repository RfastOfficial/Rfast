## Regression test -- Rfast
## Branch: fix/rnorm-rd-cross-link
##
## WHAT WAS WRONG
##   man/Rnorm.Rd contained \link{rangen::Rnorm.mat}, which asks for a help
##   topic literally named "rangen::Rnorm.mat". No such topic exists; the
##   cross-package form is \link[pkg]{topic}. The link resolved to nothing and
##   R CMD check reported it.
##
## WHAT CHANGED
##   \link[rangen]{Rnorm.mat}.
##
## NO RUNTIME ASSERTION IS POSSIBLE
##   Link resolution is checked when the documentation is built, not from an
##   installed package. `R CMD check` reports it under "checking Rd
##   cross-references"; tools::checkRd() on the file reports it directly.

cat("tests/test-rnorm-rd-cross-link.R: documentation change, checked by R CMD check\n")
