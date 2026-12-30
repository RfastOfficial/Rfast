## Regression test -- Rfast
## Branch: fix/jensen-shannon-topsoe  (on top of fix/dista-dimension-errors,
## which makes jensen_shannon with index = TRUE work)
##
## WHAT WAS WRONG
##   "jensen_shannon" in Dist and dista left out the factor 0.5 of its
##   definition (and of the documentation), so it returned twice the
##   Jensen-Shannon divergence. Without the factor the measure is the Topsoe
##   distance.
##
## WHAT CHANGED
##   "jensen_shannon" includes the 0.5, and the old values are available under
##   their own name, "topsoe". The Rd formulas had wrong denominators
##   (Q_i + Q_i instead of P_i + Q_i) and are corrected.
##
## WHAT THIS TEST PINS
##   Every output form of both methods against the formula.

library(Rfast)

set.seed(1)
x <- matrix(rexp(12 * 5) + 0.05, 12, 5); x <- x / rowSums(x)
y <- matrix(rexp(4 * 5) + 0.05, 4, 5);   y <- y / rowSums(y)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
ref <- function(a, b, f) outer(seq_len(nrow(a)), seq_len(nrow(b)), Vectorize(function(i, j) f(a[i, ], b[j, ])))

topsoe <- function(a, b) sum(a * log(2 * a / (a + b))) + sum(b * log(2 * b / (a + b)))
for (m in c("jensen_shannon", "topsoe")) {
  s <- if (m == "topsoe") 1 else 0.5
  D <- s * ref(x, x, topsoe); A <- s * ref(y, x, topsoe); low <- lower.tri(D)
  small <- t(apply(A, 1, function(v) sort(v)[1:3]))
  stopifnot(same(Dist(x, m), D), same(Dist(x, m, result = "vector"), D[low]))
  stopifnot(same(Dist(x, m, result = "sum"), sum(D[low])))
  for (p in c(FALSE, TRUE)) {
    d <- function(...) dista(y, x, m, parallel = p, cores = 2, ...)
    stopifnot(same(d(), A), same(d(result = "sum"), sum(A)))
    stopifnot(same(d(k = 3), small), same(d(k = 3, result = "sum"), sum(small)))
    stopifnot(same(d(k = 3, index = TRUE), t(apply(A, 1, function(v) order(v)[1:3]))))
  }
}
