## Regression test -- Rfast
## Branch: fix/add-to-namespace
##
## WHAT WAS WRONG
##   Two defects, the second hidden behind the first.
##
##   1. read_functions_and_signatures() created the "special" and "functions"
##      keys of its result only when they were non-empty ("s3" always existed).
##      add_to_namespace reads "special" unconditionally, so for any package
##      without special exports -- the normal case -- AddToNamespace failed on
##      every call with
##          Index out of bounds: [index='special']
##
##   2. With that fixed, an empty special list wrote "export(" and then
##      overwrote its last character -- the "(" -- with ")", leaving a line
##      "export)" that R cannot parse.
##
## WHAT CHANGED
##   Every key is always created, and the second export() line is written only
##   when there are special exports.
##
## NOT CHANGED (separate problems)
##   A function written without braces, `f <- function(x) x`, still makes the
##   parser loop forever, so this test uses braces. And AddToNamespace still
##   discards every NAMESPACE line after the export line, by design: it
##   regenerates the S3method lines that follow.
##
## WHAT THIS TEST PINS
##   AddToNamespace completes, the NAMESPACE it writes parses with R's own
##   parser, and it exports exactly the tagged functions.

library(Rfast)

rdir <- tempfile(); dir.create(rdir)
writeLines(c("#[export]", "f <- function(x) {", "  x", "}", "",
             "#[export]", "g <- function(y) {", "  y", "}"), file.path(rdir, "fg.R"))

lib <- tempfile(); pkg <- file.path(lib, "tp"); dir.create(pkg, recursive = TRUE)
ns <- file.path(pkg, "NAMESPACE")
writeLines(c("useDynLib(tp)", "", "export(old)"), ns)

AddToNamespace(ns, paste0(rdir, "/"))
txt <- readLines(ns)

stopifnot(!any(grepl("export)", txt, fixed = TRUE)))
parsed <- parseNamespaceFile("tp", lib)            # errors if the file is malformed
stopifnot(setequal(parsed$exports, c("f", "g")))
