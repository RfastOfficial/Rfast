## Regression test -- Rfast
## Branch: fix/sort-int-out-of-bounds
##
## WHAT WAS WRONG (src/Sort.cpp)
##   Sort.int counts how many times each value appears, in a table that starts
##   at the smallest value. The search for the smallest and the largest used
##   `else if`, so a value that raised the maximum was never considered for the
##   minimum. When the smallest value came first, e.g. c(2, 9, 5, 3), the table
##   was too short and was written out of bounds; for 1:5 it gave an error.
##   Vectors with only negative values used a negative index and also wrote out
##   of bounds. Both could kill R.
##
## WHAT CHANGED
##   Two separate tests for minimum and maximum, and the right index.
##
## WHAT THIS TEST PINS
##   Sort.int equals sort() for the cases that failed and for random ones. It
##   runs in a child R process, so that a crash fails this test only.

f <- tempfile(fileext = ".R")
writeLines('
suppressMessages(library(Rfast))
set.seed(1)
cases <- c(list(1:5, 5:1, 7L, 0L, -4L, c(2L, 9L, 5L, 3L), c(-3L, -5L, -4L), c(-5L, -3L, -9L),
                c(-2L, 4L, -7L, 1L), c(3L, 3L), c(0L, -1L)),
           lapply(1:200, function(i) sample(-20:20, sample(30, 1), TRUE)),
           lapply(1:200, function(i) sort(sample(5:60, sample(30, 1), TRUE))))
for (x in cases) stopifnot(identical(Sort.int(x), sort(x)))
', f)
stopifnot(system2(file.path(R.home("bin"), "Rscript"), f, stdout = FALSE, stderr = FALSE) == 0)
