## Regression test -- Rfast
## Branch: fix/harmonic-mean-formula
##
## WHAT WAS WRONG
##   The harmonic mean of two numbers is 2xy / (x + y), and the measure sums it
##   over the elements. The code divided after summing:
##   2 * sum(x * y) / sum(x + y). The two differ, because each element has its
##   own denominator. For (1, 2) and (3, 4): 2.2 instead of 4.17.
##
## WHAT CHANGED
##   2 * sum(x * y / (x + y)) everywhere.
##
## WHAT THIS TEST PINS
##   Every output form against the formula, and 1 for two equal distributions.

library(Rfast)

set.seed(1)
x <- matrix(rexp(12 * 5) + 0.05, 12, 5); x <- x / rowSums(x)
y <- matrix(rexp(4 * 5) + 0.05, 4, 5);   y <- y / rowSums(y)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
ref <- function(a, b, f) outer(seq_len(nrow(a)), seq_len(nrow(b)), Vectorize(function(i, j) f(a[i, ], b[j, ])))
small <- function(m, k) t(apply(m, 1, function(v) sort(v)[1:k]))
index <- function(m, k) t(apply(m, 1, function(v) order(v)[1:k]))
m <- "harmonic_mean"
f <- function(a, b) 2 * sum(a * b / (a + b))
D <- ref(x, x, f); A <- ref(y, x, f); low <- lower.tri(D)
for (p in c(FALSE, TRUE))
  stopifnot(same(Dist(x, m, parallel = p, cores = 2)[low], D[low]))
stopifnot(same(Dist(x, m, result = "vector"), D[low]))
stopifnot(same(Dist(x, m, result = "sum"), sum(D[low])))
stopifnot(same(dista(y, x, m), A), same(dista(y, x, m, result = "sum"), sum(A)))
stopifnot(same(dista(y, x, m, k = 3), small(A, 3)), same(dista(y, x, m, k = 3, index = TRUE), index(A, 3)))
stopifnot(same(dista(y, x, m, k = 3, result = "sum"), sum(small(A, 3))))

stopifnot(same(Dist(rbind(c(0.5, 0.5), c(0.5, 0.5)), m)[1, 2], 1))
