## Same arguments as Rfast::dista. simd = FALSE runs the same code without
## #pragma omp simd, to see what it gains.
dista <- function(xnew, x, type = "euclidean", k = 0, index = FALSE, trans = TRUE, square = FALSE,
                      result = "matrix", parallel = FALSE, cores = 0, simd = TRUE) {
  f <- dista_cpp(t(xnew), t(x), type, square, k, index, result == "sum", parallel, cores, simd)
  if (trans && result != "sum") t(f) else f
}
