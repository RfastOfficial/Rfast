## Regression test -- Rfast
## Branch: fix/parser-eof-hang
##
## WHAT WAS WRONG (src/system_files.cpp, behind checkAliases, checkUsage,
## AddToNamespace and checkNamespace)
##   Several reading loops waited for a marker without checking for end of
##   file. std::getline at EOF leaves the string unchanged, so these spun
##   forever and R had to be killed:
##     - read_aliases looped until \title. An Rd file without \title hung
##       checkAliases and checkUsage.
##     - read_usage looped until \usage. Rd files for a package or a dataset
##       often have no \usage, so checkUsage hung on them. Inside \usage it
##       also evaluated s[s.size() - 1] on empty lines (undefined behaviour).
##     - The signature reader for exported functions read lines until one
##       contained '{', then dropped the last character as if it were that
##       '{'. A function without braces,
##           f <- function(x) x + 1
##       swallowed every following line up to the next '{' in the file: the
##       functions defined there disappeared (checkUsage reported them as
##       "not in any R file") and f's signature was garbage, so it was reported
##       as a mismatch. With no later '{' in the file, it hung.
##       A one-line body, function(x){x}, also left "{x" in the signature.
##     - read_example indexed into an empty string when \examples{ was not
##       closed before EOF.
##
## WHAT CHANGED
##   Every loop also stops at EOF. A missing \usage gives an empty usage list.
##   The signature now ends at the ')' that closes the parameter list
##   (parentheses inside quoted strings are ignored), so functions with and
##   without braces, on one line or several, are all read correctly.
##
## WHAT THIS TEST PINS
##   checkAliases / checkUsage finish on Rd files without \title or \usage,
##   and a brace-less exported function neither hides the next function nor
##   reports a false mismatch. Each check runs in its own R process with a
##   time limit, so the old behaviour fails this test instead of hanging it.

library(Rfast)

d <- tempfile(); dir.create(file.path(d, "R"), recursive = TRUE); dir.create(file.path(d, "man"))
rf <- file.path(d, "R"); man <- file.path(d, "man")
writeLines(c("#[export]", "f <- function(x) x + 1",
             "",
             "#[export]", "g <- function(a, b = 2,",
             "              sep = \"(\") {", "  a + b", "}",
             "",
             "#[export]", "h <- function(y){y}"), file.path(rf, "a.R"))
writeLines(c("\\name{f}", "\\alias{f}", "\\alias{g}", "\\alias{h}", "\\title{T}",
             "\\usage{", "f(x)", "", "g(a, b = 2, sep = \"(\")", "h(y)", "}",
             "\\examples{", "f(1)", "}"), file.path(man, "f.Rd"))
writeLines(c("\\name{pkg}", "\\alias{pkg}", "\\title{Package}", "\\description{no usage here}"),
           file.path(man, "pkg.Rd"))                      # no \usage
writeLines(c("\\name{k}", "\\alias{k}", "\\description{no title here}"),
           file.path(man, "k.Rd"))                        # no \title

run <- function(expr) {
  out <- tempfile(fileext = ".rds")
  code <- sprintf("suppressMessages(library(Rfast)); saveRDS(%s, %s)", expr, deparse(out))
  rc <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(code)),
                                 stdout = FALSE, stderr = FALSE, timeout = 30))
  if (rc != 0 || !file.exists(out)) stop("did not finish: ", expr)
  readRDS(out)
}

u <- run(sprintf("checkUsage(%s, %s)", deparse(man), deparse(rf)))
## g and h must be found, and none of f, g, h may be reported as mismatching
stopifnot(!any(grepl("<g>|<h>", u[["missing functions"]])))
stopifnot(!any(grepl("<f>|<g>|<h>", u[["missmatch_functions"]])))

a <- run(sprintf("checkAliases(%s, %s)", deparse(man), deparse(rf)))
stopifnot(is.list(a))
