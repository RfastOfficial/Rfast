## Regression test -- Rfast
## Branch: fix/total-dista-missing-cores
##
## WHAT WAS WRONG
##   Rfast_total_dista is registered with 8 parameters and reads 8 (Xnew, X,
##   method, sqr, p, k, parallel, cores). The deprecated wrapper total.dista
##   passed only 7:
##       .Call(Rfast_total_dista, xnew, x, type, square, p, k, parallel)
##   The C++ side read an eighth argument that was never supplied, and every
##   call stopped with
##       Expecting a single value: [extent=0].
##   total.dista could not be called successfully with any input.
##
## WHAT CHANGED
##   The wrapper passes cores = 0. total.dista has no `cores` formal, and adding
##   one would change its documented signature; 0 is the package's documented
##   "maximum supported" value and dista()'s own default. It stays deprecated in
##   favour of dista(xnew, x, result = "sum"), whose call was already correct.
##
## WHAT THIS TEST PINS
##   The arity, then the values: with k = 0 the sum of every distance from a row
##   of xnew to a row of x; with k = 2 the sum of the two nearest per row of
##   xnew. Both are computed independently here, and k = 0 is also compared with
##   the replacement function.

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

n <- call_arities(total.dista, "Rfast_total_dista")
stopifnot(length(n) >= 1L, all(n == registered("Rfast_total_dista")))

set.seed(1)
x  <- matrix(rnorm(10 * 3), ncol = 3)
xn <- matrix(rnorm(4 * 3), ncol = 3)

## Euclidean distances from each row of xn (rows) to each row of x (columns).
D <- sqrt(pmax(outer(rowSums(xn^2), rowSums(x^2), "+") - 2 * xn %*% t(x), 0))

all_k <- suppressWarnings(total.dista(xn, x))        # k = 0: every distance
stopifnot(is.numeric(all_k), length(all_k) == 1L, is.finite(all_k))
stopifnot(isTRUE(all.equal(all_k, sum(D))))
stopifnot(isTRUE(all.equal(all_k, dista(xn, x, result = "sum"))))

near2 <- suppressWarnings(total.dista(xn, x, k = 2))  # two nearest per row of xn
stopifnot(isTRUE(all.equal(near2, sum(apply(D, 1, function(r) sum(sort(r)[1:2]))))))
