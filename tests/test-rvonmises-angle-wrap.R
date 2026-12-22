## Regression test -- Rfast
## Branch: fix/rvonmises-angle-wrap
##
## WHAT WAS WRONG
##   The wrap of the sampled angles into [0, 2*pi) was written as
##       u = u.for_each([&](double &v) { return v - std::floor(v / pi_2) * pi_2; });
##   Armadillo's for_each hands the element to the functor BY REFERENCE and
##   ignores the return value -- it is a mutating visit, not a map. The computed
##   value was discarded and u was assigned from itself, unchanged.
##
##   What survived was the raw
##       atan(x1 / x0) + pi * (x0 < 0)
##   whose range is (-pi/2, 3*pi/2), so rvonmises returned negative angles for
##   roughly a quarter of the draws and the documented (0, 2*pi) range did not
##   hold. Code that bins or averages circular data, or calls vm.mle on the
##   result, then sees a distribution split across the branch cut.
##
## WHAT CHANGED
##   The functor mutates the referenced element instead of returning it.
##   (atan2(x1, x0) would avoid the quadrant correction altogether, but that is
##   a larger change than the bug requires.)
##
## WHAT THIS TEST PINS
##   Every draw lies in [0, 2*pi). A large n is used because the pre-fix failure
##   affects only the fraction of draws with x0 > 0 and x1 < 0.

library(Rfast)

u <- rvonmises(2000, 2, 25, seed = rangen::new.seed(1))
stopifnot(length(u) == 2000L, all(is.finite(u)))
stopifnot(all(u >= 0), all(u < 2 * pi))

## Also at low concentration, where the draws spread over the whole circle.
u0 <- rvonmises(2000, 2, 0.5, seed = rangen::new.seed(2))
stopifnot(all(u0 >= 0), all(u0 < 2 * pi))

## k <= 0 takes the uniform branch, which must also respect the range.
uu <- rvonmises(2000, 2, 0, seed = rangen::new.seed(3))
stopifnot(all(uu >= 0), all(uu < 2 * pi))
