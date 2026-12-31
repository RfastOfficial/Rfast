## Regression test -- Rfast
## Branch: fix/coeff-similarities  (on top of fix/dist-itakura-saito-deprecated
## and fix/harmonic-mean-formula)
##
## WHAT WAS WRONG
##   - "harmonic_mean" is a similarity: equal rows have the largest value. dista
##     with k kept the k smallest values, i.e. the least similar rows.
##   - coeff left 0 in the diagonal, as if a row were not similar to itself.
##
## WHAT CHANGED
##   - coeff is the function for similarities and Dist the one for distances.
##     coeff has two new methods, "cosine" and "harmonic_mean", and computes its
##     diagonal with the formula.
##   - "harmonic_mean" is deprecated in Dist, which takes the values from coeff.
##     It stays in dista, where k now keeps the k largest values.
##
## WHAT THIS TEST PINS
##   coeff against the formulas, the deprecation warning with the old results,
##   and the neighbours that dista returns.

library(Rfast)

set.seed(1)
x <- matrix(rexp(12 * 5) + 0.05, 12, 5)
y <- matrix(rexp(4 * 5) + 0.05, 4, 5)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
ref <- function(a, b, f) outer(seq_len(nrow(a)), seq_len(nrow(b)), Vectorize(function(i, j) f(a[i, ], b[j, ])))
f <- list(bhattacharyya = function(a, b) sum(sqrt(a * b)),
          cosine = function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2)),
          harmonic_mean = function(a, b) 2 * sum(a * b / (a + b)))
for (m in names(f)) {
  D <- ref(x, x, f[[m]])
  stopifnot(same(coeff(x, m), D), same(coeff(x, m, vector = TRUE), D[lower.tri(D)]))
}
stopifnot(same(diag(coeff(x, "cosine")), rep(1, 12)))
stopifnot(same(diag(coeff(x, "harmonic_mean")), rowSums(x)))

m <- "harmonic_mean"
w <- tryCatch(Dist(x, m), warning = function(w) w)
stopifnot(inherits(w, "deprecatedWarning"), grepl("coeff", conditionMessage(w)))
D <- ref(x, x, f[[m]]); diag(D) <- 0; low <- lower.tri(D)
q <- suppressWarnings
stopifnot(same(q(Dist(x, m)), D), same(q(Dist(x, m, result = "vector")), D[low]))
stopifnot(same(q(Dist(x, m, result = "sum")), sum(D[low])), same(q(total.dist(x, m)), sum(D[low])))

A <- ref(y, x, f[[m]])
top <- t(apply(A, 1, function(v) sort(v, decreasing = TRUE)[1:3]))
stopifnot(same(dista(y, x, m, k = 3), top), same(dista(y, x, m, k = 3, result = "sum"), sum(top)))
stopifnot(same(dista(y, x, m, k = 3, index = TRUE), t(apply(A, 1, function(v) order(-v)[1:3]))))
p <- x / rowSums(x)
stopifnot(same(dista(p, p, m, k = 1, index = TRUE), 1:12))   # each row is nearest to itself
