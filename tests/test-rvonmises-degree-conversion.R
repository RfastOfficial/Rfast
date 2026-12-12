## Regression test -- Rfast
## Branch: fix/rvonmises-degree-conversion
##
## WHAT WAS WRONG
##   With rads = FALSE the mean angle arrives in degrees and the result is
##   documented to come back in degrees. The function converted correctly on the
##   way in and then repeated the SAME conversion on the way out:
##       if (!rads) m = m * pi_180;   // degrees -> radians, correct
##       ...
##       if (!rads) u *= pi_180;      // should be * 180/pi
##   Multiplying by pi/180 a second time scaled the sampled radians by 0.01745
##   instead of 57.3, so rvonmises(n, 90, k, rads = FALSE) returned values
##   around 0.027 rather than around 90 -- out by (180/pi)^2, roughly 3283.
##   The old R implementation preserved in the comment block above the function
##   has the same error, which is presumably its origin.
##
## WHAT CHANGED
##   The outward conversion multiplies by 180/pi.
##
## WHAT THIS TEST PINS
##   Degree output lands in [0, 360) and concentrates around the requested mean
##   angle. The circular mean is used rather than mean(), which would be wrong
##   for angles near the wrap point.

library(Rfast)

m <- 90
u <- rvonmises(2000, m, 50, rads = FALSE, seed = rangen::new.seed(1))

stopifnot(length(u) == 2000L, all(is.finite(u)))
stopifnot(all(u >= 0), all(u < 360))

## Circular mean of the sample, in degrees.
rad <- u * pi / 180
ang <- atan2(mean(sin(rad)), mean(cos(rad))) * 180 / pi
if (ang < 0) ang <- ang + 360
stopifnot(abs(ang - m) < 5)

## The pre-fix bug shrank everything towards zero; a spread this small could
## not occur if the output were still in radians scaled by pi/180.
stopifnot(diff(range(u)) > 1)

## Radian mode must be unaffected.
ur <- rvonmises(2000, 2, 50, rads = TRUE, seed = rangen::new.seed(2))
stopifnot(all(ur >= 0), all(ur < 2 * pi))
