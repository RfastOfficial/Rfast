## Regression test -- Rfast
## Branch: fix/eachcol-apply-missing-cores
##
## WHAT WAS WRONG
##   Rfast_eachcol_apply is registered with 7 parameters and reads 7 (x, y, ind,
##   oper, method, parallel, cores), but the R wrapper passed only 6:
##       .Call(Rfast_eachcol_apply, x, y, indices, oper, apply, parallel)
##   It accepted `cores` as a formal and never forwarded it. The C++ side then
##   read a seventh argument that was never supplied -- in practice a length-0
##   object -- and every call stopped with
##       Expecting a single value: [extent=0].
##   So eachcol.apply could not be called successfully with any input, and the
##   16 exported functions built on it failed with it: allbetas, bic.corfsreg,
##   cor.fbed, cor.fsreg, gammareg, ginis, mvbetas, omp, ompr and the eight
##   score.*regs. They are all 11 of the failing Rd examples.
##
## WHAT CHANGED
##   The wrapper forwards `cores`. Nothing in the C++ changes.
##
## WHAT THIS TEST PINS
##   1. Structurally: the wrapper passes as many arguments as the routine is
##      registered with. This is checked first so that a regression reports a
##      clear message rather than an Rcpp conversion error.
##   2. eachcol.apply returns the right values, serially and in parallel.
##   3. A dependent function works end to end: allbetas must match lm().

## Arguments passed to .Call(<routine>, ...) inside a wrapper's body.
call_arities <- function(f, routine) {
  out <- integer()
  walk <- function(e) {
    if (is.call(e)) {
      if (identical(e[[1]], as.name(".Call")) && identical(e[[2]], as.name(routine)))
        out <<- c(out, length(e) - 2L)
      for (a in as.list(e)) if (!missing(a)) walk(a)
    }
  }
  walk(body(f))
  out
}
registered <- function(routine) getNativeSymbolInfo(routine, "Rfast")$numParameters

library(Rfast)

n <- call_arities(eachcol.apply, "Rfast_eachcol_apply")
stopifnot(length(n) >= 1L, all(n == registered("Rfast_eachcol_apply")))

set.seed(1)
x <- matrix(rnorm(50 * 4), ncol = 4)
y <- rnorm(50)

stopifnot(isTRUE(all.equal(eachcol.apply(x, y), colSums(x * y))))
stopifnot(isTRUE(all.equal(eachcol.apply(x, y, parallel = TRUE, cores = 2),
                           colSums(x * y))))
## A subset of columns, through the `indices` argument.
stopifnot(isTRUE(all.equal(eachcol.apply(x, y, indices = c(2L, 4L)),
                           colSums(x[, c(2, 4)] * y))))

## allbetas regresses y on each column of x separately; compare with lm().
b <- allbetas(y, x)
ref <- t(sapply(1:ncol(x), function(j) coef(lm(y ~ x[, j]))))
stopifnot(isTRUE(all.equal(unname(b), unname(ref))))
