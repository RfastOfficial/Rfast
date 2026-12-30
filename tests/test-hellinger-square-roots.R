## Regression test -- Rfast
## Branch: fix/hellinger-square-roots
##
## WHAT WAS WRONG
##   The Hellinger distance is sqrt(sum((sqrt(x) - sqrt(y))^2)) / sqrt(2).
##     - dista computed sqrt_x and sqrt_xnew, then used x and xnew instead.
##     - dista with index = TRUE, and Dist, did not take square roots at all.
##     - Dist also had `square` inverted: TRUE took the outer root.
##   Only dista(..., result = "sum") was right.
##
## WHAT CHANGED
##   The square roots are used everywhere, and `square` does what it says.
##
## WHAT THIS TEST PINS
##   Every output form against the formula, and square = TRUE as its square.

library(Rfast)

set.seed(1)
x <- matrix(rexp(12 * 5) + 0.05, 12, 5); x <- x / rowSums(x)
y <- matrix(rexp(4 * 5) + 0.05, 4, 5);   y <- y / rowSums(y)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
ref <- function(a, b, f) outer(seq_len(nrow(a)), seq_len(nrow(b)), Vectorize(function(i, j) f(a[i, ], b[j, ])))
small <- function(m, k) t(apply(m, 1, function(v) sort(v)[1:k]))
index <- function(m, k) t(apply(m, 1, function(v) order(v)[1:k]))
m <- "hellinger"
f <- function(a, b) sqrt(sum((sqrt(a) - sqrt(b))^2) / 2)
D <- ref(x, x, f); A <- ref(y, x, f); low <- lower.tri(D)
for (p in c(FALSE, TRUE))
  stopifnot(same(Dist(x, m, parallel = p, cores = 2)[low], D[low]))
stopifnot(same(Dist(x, m, result = "vector"), D[low]))
stopifnot(same(Dist(x, m, result = "sum"), sum(D[low])))
stopifnot(same(dista(y, x, m), A), same(dista(y, x, m, result = "sum"), sum(A)))
stopifnot(same(dista(y, x, m, k = 3), small(A, 3)), same(dista(y, x, m, k = 3, index = TRUE), index(A, 3)))
stopifnot(same(dista(y, x, m, k = 3, result = "sum"), sum(small(A, 3))))

stopifnot(same(Dist(x, m, square = TRUE)[low], D[low]^2), same(dista(y, x, m, square = TRUE), A^2))
stopifnot(same(Dist(x, m, square = TRUE, result = "vector"), D[low]^2))
stopifnot(same(Dist(x, m, square = TRUE, result = "sum"), sum(D[low]^2)))
stopifnot(same(dista(y, x, m, k = 3, square = TRUE), small(A, 3)^2))
