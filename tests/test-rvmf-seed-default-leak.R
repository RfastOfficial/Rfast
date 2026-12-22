## Regression test -- Rfast
## Branch: fix/rvmf-seed-default-leak
##
## WHAT WAS WRONG (src/rvmf.cpp)
##   Four internal functions declared
##       rangen::Seed *seed = new rangen::Seed(rangen::get_cur_nano())
##   as a default argument. Nothing ever frees that object, so any C++ call
##   that left the argument out would leak one Seed.
##
##   Scope: no call leaves it out. R always creates the seed itself, in an
##   external pointer that R frees. So nothing leaked in practice; this removes
##   the trap.
##
## WHAT CHANGED
##   Those default arguments are gone, so forgetting the seed is now a compile
##   error. The unused defaults next to them (parallel, cores) went too, since
##   C++ does not allow a parameter without a default after one that has it.
##
## WHAT THIS TEST PINS
##   There is nothing to observe from R; it checks that rvmf and rvonmises
##   still work with and without a seed given by the user.

library(Rfast)

s <- function() rangen::new.seed(5)
stopifnot(identical(rvmf(100, c(1, 2, 3), 4, seed = s()), rvmf(100, c(1, 2, 3), 4, seed = s())))
stopifnot(identical(rvonmises(100, 1, 4, seed = s()), rvonmises(100, 1, 4, seed = s())))
stopifnot(identical(dim(rvmf(100, c(1, 2, 3), 4)), c(100L, 3L)), length(rvonmises(100, 1, 4)) == 100)
