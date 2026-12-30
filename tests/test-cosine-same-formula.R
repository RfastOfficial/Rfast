## Regression test -- Rfast
## Branch: fix/cosine-same-formula
##
## WHAT WAS WRONG
##   Dist(x, "cosine") returned 2 * (1 - cos) as a matrix or a sum, but cos with
##   result = "vector", like dista and the documentation.
##
## WHAT CHANGED
##   Always cos = sum(x * y) / (|x| * |y|). The diagonal of the matrix is 1, the
##   cosine of a row with itself (it was 0).
##
## WHAT THIS TEST PINS
##   All forms of Dist agree with the formula and with dista.

library(Rfast)

set.seed(1)
x <- matrix(rexp(12 * 5) + 0.05, 12, 5); x <- x / rowSums(x)
y <- matrix(rexp(4 * 5) + 0.05, 4, 5);   y <- y / rowSums(y)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
ref <- function(a, b, f) outer(seq_len(nrow(a)), seq_len(nrow(b)), Vectorize(function(i, j) f(a[i, ], b[j, ])))
small <- function(m, k) t(apply(m, 1, function(v) sort(v)[1:k]))
index <- function(m, k) t(apply(m, 1, function(v) order(v)[1:k]))
m <- "cosine"
f <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
D <- ref(x, x, f); A <- ref(y, x, f); low <- lower.tri(D)
for (p in c(FALSE, TRUE))
  stopifnot(same(Dist(x, m, parallel = p, cores = 2)[low], D[low]))
stopifnot(same(Dist(x, m, result = "vector"), D[low]))
stopifnot(same(Dist(x, m, result = "sum"), sum(D[low])))
stopifnot(same(dista(y, x, m), A), same(dista(y, x, m, result = "sum"), sum(A)))
stopifnot(same(dista(y, x, m, k = 3), small(A, 3)), same(dista(y, x, m, k = 3, index = TRUE), index(A, 3)))
stopifnot(same(dista(y, x, m, k = 3, result = "sum"), sum(small(A, 3))))

stopifnot(same(Dist(x, m), D), same(Dist(x, m), dista(x, x, m)))
