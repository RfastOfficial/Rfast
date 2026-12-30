## Regression test -- Rfast
## Branch: fix/itakura-saito-sum
##
## WHAT WAS WRONG
##   dista(..., "itakura_saito", result = "sum") used the Kullback-Leibler
##   formula when k = 0, so it did not equal the sum of the matrix that the same
##   call returns.
##
## WHAT CHANGED
##   x / xnew - log(x / xnew) - 1, as in the other forms.
##
## WHAT THIS TEST PINS
##   The sum equals the sum of the matrix and the formula, serial and parallel.
##   (The measure is not symmetric; dista divides x by xnew.)
##
## NOT COVERED: result = "sum" with k > 0 has a separate defect (it fails).

library(Rfast)

set.seed(1)
x <- matrix(rexp(12 * 5) + 0.05, 12, 5); x <- x / rowSums(x)
y <- matrix(rexp(4 * 5) + 0.05, 4, 5);   y <- y / rowSums(y)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
ref <- function(a, b, f) outer(seq_len(nrow(a)), seq_len(nrow(b)), Vectorize(function(i, j) f(a[i, ], b[j, ])))
small <- function(m, k) t(apply(m, 1, function(v) sort(v)[1:k]))
index <- function(m, k) t(apply(m, 1, function(v) order(v)[1:k]))
m <- "itakura_saito"
A <- ref(y, x, function(a, b) sum(b / a - log(b / a) - 1))
for (p in c(FALSE, TRUE)) {
  stopifnot(same(dista(y, x, m, parallel = p, cores = 2), A))
  stopifnot(same(dista(y, x, m, result = "sum", parallel = p, cores = 2), sum(A)))
}
