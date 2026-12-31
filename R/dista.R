## Same arguments as Rfast::dista.
dista_new <- function(xnew, x, type = "euclidean", k = 0, index = FALSE, trans = TRUE, square = FALSE,
                      result = "matrix", parallel = FALSE, cores = 0) {
  f <- dista_cpp(t(xnew), t(x), type, square, k, index, result == "sum", parallel, cores)
  if (trans && result != "sum") t(f) else f
}

## Milliseconds of one call: the best of 3 rounds of at least 0.05 seconds each.
time_ms <- function(f) {
  f()
  times <- 1
  while ((s <- system.time(for (i in seq_len(times)) f())[[3]]) < 0.05) times <- times * 2
  for (r in 1:2) s <- min(s, system.time(for (i in seq_len(times)) f())[[3]])
  1000 * s / times
}

## Compares dista_new with the installed Rfast::dista.
compare <- function(nnew = 400, n = 1000, d = 30, k = 10, cores = parallel::detectCores(logical = FALSE)) {
  if (!requireNamespace("Rfast", quietly = TRUE)) stop("Install Rfast first.")
  if (is.na(cores)) cores <- 2
  x <- matrix(stats::runif(n * d, 0.01, 1), n, d)
  xnew <- matrix(stats::runif(nnew * d, 0.01, 1), nnew, d)
  has_cores <- "cores" %in% names(formals(Rfast::dista))
  old <- function(type, k, parallel) {
    a <- list(xnew, x, type, k = k, parallel = parallel)
    if (has_cores) a$cores <- cores
    do.call(Rfast::dista, a)
  }
  new <- function(type, k, parallel) dista_new(xnew, x, type, k = k, parallel = parallel, cores = cores)
  res <- NULL
  for (type in c("euclidean", "manhattan", "soergel", "itakura_saito", "jensen_shannon")) for (kk in c(0, k)) {
    a <- old(type, kk, FALSE)
    b <- new(type, kk, FALSE)
    same <- if (isTRUE(all.equal(a, b, check.attributes = FALSE, tolerance = 1e-10))) "yes"
            else if (isTRUE(all.equal(a, 2 * b, check.attributes = FALSE, tolerance = 1e-10))) "x2" else "NO"
    t <- c(time_ms(function() old(type, kk, FALSE)), time_ms(function() old(type, kk, TRUE)),
           time_ms(function() new(type, kk, FALSE)), time_ms(function() new(type, kk, TRUE)))
    res <- rbind(res, data.frame(method = type, k = kk, Rfast = t[1], Rfast_par = t[2], new = t[3], new_par = t[4],
                                 faster = t[1] / t[3], faster_par = t[2] / t[4], same = same))
  }
  cat("Rfast", as.character(utils::packageVersion("Rfast")), "| xnew", nnew, "x", d, "| x", n, "x", d,
      "| cores", cores, "| milliseconds\n")
  res[3:8] <- round(res[3:8], 1)
  res
}
