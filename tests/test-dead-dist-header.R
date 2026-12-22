## Regression test -- Rfast
## Branch: fix/dead-dist-header
##
## WHAT WAS WRONG
##   src/Dist.h was unused and unusable. Every `#include "Dist.h"` in the tree
##   resolves to inst/include/Rfast/Dist.h, a different and complete header.
##   src/Dist.h declared `inline double manhattan(colvec, colvec)` while
##   including only <Rcpp.h> and <string>, so colvec, sum and abs were
##   undeclared -- it compiled only because no translation unit pulled it in.
##   Two headers with the same name, one of them broken, invites including the
##   wrong one.
##
## WHAT CHANGED
##   src/Dist.h is deleted. Nothing else moves.
##
## NO RUNTIME ASSERTION IS POSSIBLE
##   Removing an uncompiled file leaves no trace in the installed package. The
##   evidence is that the package still builds, which is a precondition for this
##   script running at all.

cat("tests/test-dead-dist-header.R: removal of an unused header, nothing to assert\n")
