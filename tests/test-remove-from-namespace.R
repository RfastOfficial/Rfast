## Regression test -- Rfast
## Branch: fix/remove-from-namespace
##
## WHAT WAS WRONG
##   Three defects in RemoveFromNamespace:
##
##   1. man/AddToNamespace.Rd says it returns "the files that could not be
##      removed". It returned the ones it DID remove, so a caller checking for
##      failures saw a failure exactly when everything had worked.
##   2. NAMESPACE writes non-syntactic names quoted -- export("Elem<-", ...) --
##      while callers pass them bare. The comparison kept the quotes, so such a
##      name could never be removed, and point 1 then reported success.
##   3. Removing the only export left an empty list, and writing ')' at index
##      size() - 1 of an empty string was out of bounds: the call died with
##      std::bad_alloc.
##
## WHAT CHANGED
##   The code now does what the Rd says: it returns the requested names that
##   were not exported. Names are compared without surrounding quotes. An
##   emptied list is written as export(), which R accepts.
##
## WHAT THIS TEST PINS
##   The return value, quoted names, removing everything, and that every
##   NAMESPACE written parses with R's own parser.

library(Rfast)

mkns <- function(...) {
  lib <- tempfile(); pkg <- file.path(lib, "tp"); dir.create(pkg, recursive = TRUE)
  f <- file.path(pkg, "NAMESPACE"); writeLines(c("useDynLib(tp)", "", ...), f)
  list(file = f, lib = lib)
}
exports <- function(ns) parseNamespaceFile("tp", ns$lib)$exports

## 1. Returns what could NOT be removed.
ns <- mkns("export(a,b,c)")
r <- RemoveFromNamespace(ns$file, c("b", "zzz"))
stopifnot(identical(r, "zzz"))
stopifnot(setequal(exports(ns), c("a", "c")))

ns <- mkns("export(a,b,c)")
stopifnot(length(RemoveFromNamespace(ns$file, "b")) == 0L)

## 2. Quoted names can be removed by their bare name.
ns <- mkns('export("Elem<-",a)')
stopifnot(length(RemoveFromNamespace(ns$file, "Elem<-")) == 0L)
stopifnot(identical(exports(ns), "a"))

## 3. Removing everything leaves a valid, empty export().
ns <- mkns("export(a)")
stopifnot(length(RemoveFromNamespace(ns$file, "a")) == 0L)
stopifnot(length(exports(ns)) == 0L)
