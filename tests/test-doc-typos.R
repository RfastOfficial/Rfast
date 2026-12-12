## Regression test -- Rfast
## Branch: fix/doc-typos
##
## WHAT WAS WRONG
##   DESCRIPTION reference (c) read "Extremely Efficient Permutation and
##   Bootstrap Hypothesis Tests Using Hypothesis Tests Using R"; the cited
##   paper's title contains "Hypothesis Tests Using" once. This text is
##   published verbatim on the CRAN package page.
##
##   NEWS.md told readers to add "Rfast" to LinkingTo in their NAMESPACE file.
##   LinkingTo is a DESCRIPTION field; putting it in NAMESPACE is a parse error.
##   The Rcpp attribute beside it was also misspelt (//[[Rcppdepends(Rfast)]]),
##   which as written is an inert comment rather than an attribute.
##
## WHAT CHANGED
##   The duplicated phrase is removed; the NEWS.md sentence names DESCRIPTION
##   and spells the attribute `// [[Rcpp::depends(Rfast)]]`.
##
## WHAT THIS TEST PINS
##   The DESCRIPTION half, which is installed and therefore observable. NEWS.md
##   is not installed in a form worth asserting on.

d <- packageDescription("Rfast")$Description
stopifnot(!is.na(d))
stopifnot(!grepl("Hypothesis Tests Using Hypothesis Tests Using", d, fixed = TRUE))
stopifnot(grepl("Bootstrap Hypothesis Tests Using R", d, fixed = TRUE))
