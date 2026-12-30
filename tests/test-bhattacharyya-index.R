## Regression test -- Rfast
## Branch: fix/bhattacharyya-index
##
## WHAT WAS WRONG
##   dista(..., "bhattacharyya", k, index = TRUE) computed sqrt_x and sqrt_xnew
##   and then used x and xnew, so it returned the wrong neighbours. The distances
##   themselves were right.
##
## WHAT CHANGED
##   The square roots are used, as in the other two forms.
##
## WHAT THIS TEST PINS
##   The indices point at the k smallest distances.

library(Rfast)

set.seed(1)
x <- matrix(rexp(12 * 5) + 0.05, 12, 5); x <- x / rowSums(x)
y <- matrix(rexp(4 * 5) + 0.05, 4, 5);   y <- y / rowSums(y)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
ref <- function(a, b, f) outer(seq_len(nrow(a)), seq_len(nrow(b)), Vectorize(function(i, j) f(a[i, ], b[j, ])))
small <- function(m, k) t(apply(m, 1, function(v) sort(v)[1:k]))
index <- function(m, k) t(apply(m, 1, function(v) order(v)[1:k]))
m <- "bhattacharyya"
f <- function(a, b) -log(sum(sqrt(a * b)))
D <- ref(x, x, f); A <- ref(y, x, f); low <- lower.tri(D)
for (p in c(FALSE, TRUE))
  stopifnot(same(Dist(x, m, parallel = p, cores = 2)[low], D[low]))
stopifnot(same(Dist(x, m, result = "vector"), D[low]))
stopifnot(same(Dist(x, m, result = "sum"), sum(D[low])))
stopifnot(same(dista(y, x, m), A), same(dista(y, x, m, result = "sum"), sum(A)))
stopifnot(same(dista(y, x, m, k = 3), small(A, 3)), same(dista(y, x, m, k = 3, index = TRUE), index(A, 3)))
stopifnot(same(dista(y, x, m, k = 3, result = "sum"), sum(small(A, 3))))
