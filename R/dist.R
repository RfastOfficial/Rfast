## Same arguments as Rfast::Dist, for the matrix of distances. old = TRUE runs the
## current code of Rfast. simd = FALSE runs the same code without #pragma omp simd.
Dist <- function(x, method = "euclidean", square = FALSE, parallel = FALSE, cores = 0,
                 simd = TRUE, old = FALSE) {
  dist_cpp(t(x), method, square, parallel, cores, simd, old)
}
