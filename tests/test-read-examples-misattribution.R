## Regression test -- Rfast
## Branch: fix/read-examples-misattribution
##
## WHAT WAS WRONG
##   read.examples returns `examples` and `files`, documented as pairs: files[i]
##   is the Rd that examples[i] came from. But `files` received every readable
##   Rd while `examples` skipped those without an \\examples section, so one
##   example-less file shifted every later pairing by one. checkExamples pairs
##   them by index, so it reported an example's error against the wrong file --
##   with three Rd files a, b (no examples) and c (an example that errors), the
##   error was blamed on b.
##
## WHAT CHANGED
##   A file is recorded only together with an example, so the vectors stay
##   aligned. Rd files without examples no longer appear in `files`, which is
##   consistent with what `files` is documented to mean.
##
## WHAT THIS TEST PINS
##   Alignment in read.examples, and the user-visible effect: checkExamples
##   names the file whose example actually failed.

library(Rfast)

d <- tempfile(); dir.create(d)
mk <- function(n, ex) writeLines(c(sprintf("\\name{%s}", n), sprintf("\\alias{%s}", n), "\\title{t}",
                                   if (!is.null(ex)) c("\\examples{", ex, "}")),
                                 file.path(d, paste0(n, ".Rd")))
mk("a_one", "x <- 1")
mk("b_two", NULL)                          # no examples section
mk("c_three", "stop('error from c_three')")

r <- read.examples(paste0(d, "/"))
stopifnot(length(r$files) == length(r$examples))
stopifnot(identical(sub("\\.Rd$", "", basename(r$files)), c("a_one", "c_three")))
stopifnot(grepl("c_three", r$examples[2], fixed = TRUE))

res <- checkExamples(paste0(d, "/"), "Rfast")
stopifnot(identical(sub("\\.Rd$", "", basename(res$Errors)), "c_three"))
