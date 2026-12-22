## Regression test -- Rfast
## Branch: fix/rvmf-seed-ignored
##
## WHAT WAS WRONG
##   rvmf and rvonmises accepted a seed, unwrapped it from the external pointer
##   and passed it down to rvmf(), which then dropped it. Every call that
##   actually produced randomness ignored it:
##       rangen::fill::rnorm(S_h);                                  // no seed
##       S.col(d1) = rvmf_h(n, ca, d1, x0, m, k, b, parallel, cores); // no seed
##       rangen::fill::rnorm(out);                                  // no seed
##       rangen::fill::runif(u, 0.0, pi_2);                         // no seed
##   Each of those parameters defaults to new rangen::Seed(get_cur_nano()), so
##   the omission was invisible at the call site: the defaulted argument
##   silently reseeded from the clock. The documented way to make these
##   functions reproducible therefore had no effect at all, and each default
##   also heap-allocated a Seed per call and never freed it.
##
## WHAT CHANGED
##   The seed is forwarded to all four call sites.
##
##   NOT fixed here, deliberately: the parallel path. rangen's setSeed stores
##   the Seed POINTER rather than copying the state, so the per-thread
##   BetaOne/rUniform objects in rvmf_h all mutate one shared generator. The Rd
##   note says seeding is unsupported when parallel = TRUE, and this test only
##   exercises the serial path.
##
## WHAT THIS TEST PINS
##   Two fresh seeds with the same value produce identical draws, and different
##   values produce different draws. Per rangen's documentation, reproducing a
##   result means passing new.seed(x) with the same x -- not reusing one seed
##   object, whose state advances as it is consumed.

library(Rfast)

mu <- c(1, 1, 1) / sqrt(3)

a <- rvmf(8, mu, 5, seed = rangen::new.seed(42))
b <- rvmf(8, mu, 5, seed = rangen::new.seed(42))
stopifnot(isTRUE(all.equal(a, b)))

c3 <- rvmf(8, mu, 5, seed = rangen::new.seed(43))
stopifnot(!isTRUE(all.equal(a, c3)))

## Same for the von Mises wrapper (k > 0 path).
u1 <- rvonmises(8, 2, 25, seed = rangen::new.seed(7))
u2 <- rvonmises(8, 2, 25, seed = rangen::new.seed(7))
stopifnot(isTRUE(all.equal(u1, u2)))
