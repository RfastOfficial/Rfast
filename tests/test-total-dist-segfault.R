## Regression test -- Rfast
## Branch: fix/total-dist-segfault
##
## WHAT WAS WRONG
##   Rfast_total_dists is registered with 6 parameters and reads 6 (x, method,
##   sqr, p, parallel, cores). The deprecated wrapper total.dist passed only 5:
##       .Call(Rfast_total_dists, x, method, square, p, FALSE)
##   The C++ side read a sixth argument that was never supplied. Here that read
##   hit an invalid pointer and total.dist(x) killed the R process:
##        *** caught segfault ***
##       address 0x180, cause 'memory not mapped'
##   Reading a missing argument has no defined result -- the same mistake in
##   eachcol.apply surfaced as an error instead -- and in this case it crashed.
##
## WHAT CHANGED
##   The wrapper passes cores = 0 (the package's documented "maximum supported"
##   value; unused here because total.dist runs with parallel = FALSE).
##   total.dist stays deprecated: Dist(x, result = "sum") is the replacement,
##   and its call was already correct.
##
## WHAT THIS TEST PINS
##   The arity is checked BEFORE calling total.dist, deliberately: on the unfixed
##   package the call segfaults, and a crash tells a reader much less than a
##   failed assertion naming the mismatch. Then the result must equal
##   sum(stats::dist(x)) and the replacement function's result.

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

n <- call_arities(total.dist, "Rfast_total_dists")
stopifnot(length(n) >= 1L, all(n == registered("Rfast_total_dists")))

set.seed(1)
x <- matrix(rnorm(10 * 3), ncol = 3)

td <- suppressWarnings(total.dist(x))        # deprecated: silence that warning only
stopifnot(is.numeric(td), length(td) == 1L, is.finite(td))
stopifnot(isTRUE(all.equal(td, sum(stats::dist(x)))))
stopifnot(isTRUE(all.equal(td, Dist(x, result = "sum"))))
