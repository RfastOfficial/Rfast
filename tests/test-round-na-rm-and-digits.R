## Regression test -- Rfast
## Branch: fix/round-na-rm-and-digits
##
## WHAT WAS WRONG
##   Round() dispatched to one of two helpers, and both were faulty:
##
##   1. The dispatch was swapped: na.rm = TRUE selected the helper WITHOUT the
##      NA test, and the default na.rm = FALSE the one with it.
##   2. Even the "safe" helper tested only NA. NaN and +-Inf were cast to
##      long long -- undefined behaviour -- so Round(c(NaN, Inf), 2) came back
##      as numbers like -9.2e15. So did any value too large for x * 10^(dg+1)
##      to fit in a long long: Round(1000.123, 15) returned -922.3372.
##   3. digits was clamped at 15 above but not below. It indexes a 17-entry
##      table as powers[dg + 1], and powers[0] is 0, so Round(x, -1) divided by
##      zero, and lower values read outside the table.
##
## WHAT CHANGED
##   - Both helpers are NA-safe: NA, NaN, +-Inf and too-large values are
##     returned unchanged. na.rm no longer changes the result.
##   - Negative digits round to tens, hundreds, ... as base R's round() does:
##     Round(123.456, -1) is 120.
##   - man/Round.Rd says both, and documents that halves round away from zero
##     (Round(0.5) is 1), which differs from base round() (0). That rounding
##     rule is unchanged; it is only written down now.
##
## WHAT THIS TEST PINS
##   Each of the above, for both values of na.rm.

library(Rfast)

near <- function(a, b) isTRUE(all.equal(a, b))

for (rm in c(FALSE, TRUE)) {
  ## NA, NaN and Inf survive.
  r <- Round(c(1.234, NA, NaN, Inf, -Inf, 5.678), 2, na.rm = rm)
  stopifnot(is.na(r[2]), is.nan(r[3]), identical(r[4:5], c(Inf, -Inf)))
  stopifnot(near(r[c(1, 6)], c(1.23, 5.68)))
  ## Too large to round at that position: returned as is, not garbage.
  stopifnot(near(Round(1000.123, 15, na.rm = rm), 1000.123))
  stopifnot(near(Round(-1e17 - 0.25, 2, na.rm = rm), -1e17 - 0.25))
}

## Ordinary rounding is unchanged.
stopifnot(near(Round(c(1.234, 5.678, -1.235), 2), c(1.23, 5.68, -1.24)))

## Negative digits mean what they mean in base R.
stopifnot(near(Round(123.456, -1), 120))
stopifnot(near(Round(c(1234.5, -1234.5), -2), c(1200, -1200)))
stopifnot(near(Round(5678, -3), 6000))
stopifnot(near(Round(4.2, -5), 0))
stopifnot(is.na(Round(NA_real_, -1)))

## Halves go away from zero (documented; differs from base round()).
stopifnot(near(Round(c(0.5, 2.5, -0.5)), c(1, 3, -1)))

## The upper clamp still holds.
stopifnot(near(Round(1.123456789, 20), Round(1.123456789, 15)))
