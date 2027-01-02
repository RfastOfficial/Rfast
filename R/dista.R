## Same arguments as Rfast::dista. simd = FALSE runs the same code without
## #pragma omp simd, to see what it gains. avx = TRUE and
## avx2 = TRUE compute 4 numbers at a time instead of 2, if the processor can.
dista <- function(xnew, x, type = "euclidean", k = 0, index = FALSE, trans = TRUE, square = FALSE,
                      result = "matrix", parallel = FALSE, cores = 0, simd = TRUE, avx = FALSE, avx2 = FALSE) {
  f <- dista_cpp(t(xnew), t(x), type, square, k, index, result == "sum", parallel, cores, simd, avx, avx2)
  if (trans && result != "sum") t(f) else f
}
