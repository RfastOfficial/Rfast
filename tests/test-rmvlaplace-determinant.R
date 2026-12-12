## Regression test -- Rfast
## Branch: fix/rmvlaplace-determinant
##
## WHAT WAS WRONG
##   The guard rejected exactly the input it was meant to accept:
##       if (summary(det(G))[1] == 1) {
##         y <- paste("The determinant of the covariance matrix is not 1.")
##       } else {
##         ... simulate ...
##       }
##   The function documents that G must have determinant 1, so the condition
##   fired when the matrix was VALID and simulation happened when it was not. A
##   caller passing a correct G got the error text; a caller passing a wrong one
##   got silent output.
##
##   Two further problems in the same three lines:
##     - The failure was RETURNED as a character vector from a function
##       documented to return a numeric matrix, so it flowed into downstream
##       arithmetic as data instead of stopping the call.
##     - det() returns a double and summary(x)[1] on a length-1 double is just
##       the value, an expensive identity. Testing it with == 1 fails for
##       matrices that are unit-determinant up to rounding: a 3x3 scaled to
##       det 1 typically comes back as 0.9999999999999998.
##
## WHAT CHANGED
##   The condition is inverted, stop() signals the failure, and the comparison
##   goes through all.equal's tolerance.
##
## WHAT THIS TEST PINS
##   A valid G simulates; an invalid G raises a condition rather than returning
##   a string; and a G that is unit-determinant only up to floating point is
##   accepted.

library(Rfast)

n <- 20
mu <- c(0, 0, 0)

## det(diag(3)) is exactly 1.
m <- suppressWarnings(rmvlaplace(n, 1, mu, diag(3)))
stopifnot(is.matrix(m), dim(m) == c(n, 3L), all(is.finite(m)))

## Unit determinant only up to rounding must still be accepted.
A <- matrix(c(2, 0.3, 0, 0.3, 1.5, 0.2, 0, 0.2, 1), 3, 3)
G <- A / det(A)^(1/3)
stopifnot(abs(det(G) - 1) < 1e-8)
m2 <- suppressWarnings(rmvlaplace(n, 1, mu, G))
stopifnot(is.matrix(m2), all(is.finite(m2)))

## A determinant that is plainly not 1 must signal, not return text.
bad <- tryCatch({
  suppressWarnings(rmvlaplace(n, 1, mu, diag(3) * 2))
  "returned"
}, error = function(e) "signalled")
stopifnot(identical(bad, "signalled"))
