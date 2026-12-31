## Same arguments as Rfast::dista.
dista <- function(xnew, x, type = "euclidean", k = 0, index = FALSE, trans = TRUE, square = FALSE,
                      result = "matrix", parallel = FALSE, cores = 0) {
  f <- dista_cpp(t(xnew), t(x), type, square, k, index, result == "sum", parallel, cores)
  if (trans && result != "sum") t(f) else f
}
