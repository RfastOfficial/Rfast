## Regression test -- Rfast
## Branch: fix/rangen-imports
##
## WHAT WAS WRONG
##   rangen was listed only under LinkingTo, which covers compile-time headers.
##   The R sources call it at run time via `::` (rangen::new.seed,
##   rangen::Rnorm.mat), so R CMD check reported an undeclared `::` import and
##   the calls failed at run time wherever rangen was not installed.
##
## WHAT CHANGED
##   DESCRIPTION gained `Imports: rangen (>= 0.0.1)`. The floor is there because
##   the code depends on the Seed API, not merely on the package existing.
##
## WHAT THIS TEST PINS
##   That the declaration is still present. It is a cheap guard against someone
##   tidying DESCRIPTION and dropping it again; the real enforcement is
##   R CMD check.

## When the Imports field is absent, $Imports is NULL rather than NA, and both
## !is.na(NULL) and grepl(..., NULL) are logical(0) -- which stopifnot() accepts
## silently. So the type and length are checked explicitly first; without that
## this test passed on the unfixed package.
imp <- packageDescription("Rfast")$Imports
stopifnot(is.character(imp), length(imp) == 1L)
stopifnot(grepl("rangen", imp, fixed = TRUE))
