## Regression test -- Rfast
## Branch: fix/dist-itakura-saito-deprecated  (on top of
## fix/jensen-shannon-topsoe, which edits the lines next to it)
##
## WHAT WAS WRONG
##   Itakura-Saito is not symmetric: d(x, y) != d(y, x). Dist computes each pair
##   once and writes the value in both halves of the matrix, so half of the
##   result was wrong.
##
## WHAT CHANGED
##   The method is removed from the C++ code of Dist. In R, Dist and total.dist
##   warn with .Deprecated and take the values from dista, which is unchanged.
##   The vector and the sum are the same as before; the matrix now has both
##   directions.
##
## WHAT THIS TEST PINS
##   The deprecation warning, and the values against dista and the formula.

library(Rfast)

set.seed(1)
x <- matrix(rexp(12 * 5) + 0.05, 12, 5); x <- x / rowSums(x)
y <- matrix(rexp(4 * 5) + 0.05, 4, 5);   y <- y / rowSums(y)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
ref <- function(a, b, f) outer(seq_len(nrow(a)), seq_len(nrow(b)), Vectorize(function(i, j) f(a[i, ], b[j, ])))

m <- "itakura_saito"
A <- ref(x, x, function(a, b) sum(b / a - log(b / a) - 1)); low <- lower.tri(A)
w <- tryCatch(Dist(x, m), warning = function(w) w)
stopifnot(inherits(w, "deprecatedWarning"), grepl("dista", conditionMessage(w)))
q <- suppressWarnings
stopifnot(same(dista(x, x, m), A), same(q(Dist(x, m)), A))
stopifnot(same(q(Dist(x, m, result = "vector")), A[low]))
stopifnot(same(q(Dist(x, m, result = "sum")), sum(A[low])))
stopifnot(same(q(total.dist(x, m)), sum(A[low])))
