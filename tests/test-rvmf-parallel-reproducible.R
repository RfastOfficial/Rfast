## Regression test -- Rfast
## Branch: fix/rvmf-parallel-reproducible  (on top of fix/rvmf-seed-ignored,
## which is what makes rvmf pass the seed down to the sampler at all)
##
## WHAT WAS WRONG (src/rvmf.cpp, rvmf_h: the rejection sampler for the
## component of each sample along the mean direction)
##   With parallel = TRUE the result was not reproducible, and with
##   parallel = FALSE it disturbed the rest of the package:
##     - All threads called setSeed with the same Seed*. rangen's setSeed keeps
##       the pointer, so every thread advanced the same PCG state at once.
##     - rangen::BetaOne is BetaOneT<false>: it draws from the GLOBAL
##       rangen::norm and rangen::sunif. So the threads also raced on the
##       global Ziggurat, and each thread's setSeed rebuilt it while the others
##       were using it.
##     - The rejection loop takes a variable number of draws per sample, and
##       omp for deals samples out to threads, so the result depended on
##       `cores` even apart from the races.
##     - The serial path reseeded the global rangen::sunif / rangen::norm.
##
## WHAT CHANGED
##   The samples are split into blocks of a fixed size (1024). Each block gets
##   its own child Seed from seed->derive() and its own generators
##   (BetaOne_parallel, which owns its Norm and uniform, plus a local
##   rUniform). A sample's value depends only on the seed and its block, never
##   on the thread that ran it, and nothing global is touched. The block size
##   is a constant on purpose: tying it to `cores` would bring back the
##   dependence on `cores`. A block per sample would also be reproducible, but
##   costs one Ziggurat build per sample.
##
## WHAT THIS TEST PINS
##   1. Same seed -> identical result for parallel = FALSE and for parallel =
##      TRUE with cores = 1, 2, 3, 4, 8, with n spanning several blocks. The
##      mean direction is the reference axis (0, ..., 0, 1), where no rotation
##      is applied, so this compares the sampler alone.
##   2. With a general mean direction a rotation is applied: serially by
##      S %*% t(A), in parallel by Rfast::matrix_multiplication. Those can
##      differ in the last bits, so there the check is all.equal; different
##      core counts on the parallel path must still agree exactly.
##   3. The draws are still von Mises-Fisher: the mean resultant direction is
##      close to mu, and its length matches A_p(k) = I_{p/2}(k) / I_{p/2-1}(k).
##
## A fresh seed object is made for every call: the seed advances when used.

library(Rfast)

n <- 5000                    # 5 blocks, the last one partial
k <- 6
axis <- c(0, 0, 0, 1)
draw <- function(mu, parallel, cores = 1)
  rvmf(n, mu, k, parallel = parallel, cores = cores, seed = rangen::new.seed(20261223))

ref <- draw(axis, FALSE)
for (cr in c(1, 2, 3, 4, 8))
  stopifnot(identical(draw(axis, TRUE, cr), ref))
stopifnot(identical(draw(axis, TRUE, 4), draw(axis, TRUE, 4)))
stopifnot(!identical(rvmf(n, axis, k, seed = rangen::new.seed(1)),
                     rvmf(n, axis, k, seed = rangen::new.seed(2))))

mu <- c(1, -2, 0.5, 3); mu <- mu / sqrt(sum(mu^2))
ser <- draw(mu, FALSE)
par2 <- draw(mu, TRUE, 2)
stopifnot(isTRUE(all.equal(par2, ser, tolerance = 1e-12)))
for (cr in c(3, 4, 8)) stopifnot(identical(draw(mu, TRUE, cr), par2))

## distribution check
p <- length(mu)
m <- colMeans(ser)
R <- sqrt(sum(m^2))
Ap <- besselI(k, p / 2) / besselI(k, p / 2 - 1)
stopifnot(sum(m / R * mu) > 0.999)         # mean direction ~ mu
stopifnot(abs(R - Ap) < 0.01)               # mean resultant length ~ A_p(k)
stopifnot(isTRUE(all.equal(rowSums(ser^2), rep(1, n))))   # unit vectors
