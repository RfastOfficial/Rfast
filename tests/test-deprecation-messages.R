## Regression test -- Rfast
## Branch: fix/deprecation-messages
##
## WHAT WAS WRONG
##   R's .Deprecated(new, package, msg) uses `new` and `package` to BUILD the
##   message only when `msg` is missing. The calls in this package mixed the two
##   up, so the messages users saw were empty of the information they existed
##   to give, or actively wrong:
##
##   - The functions moved to rangen passed msg = "Just moved to another
##     package." -- so the user was never told WHICH package, nor the name of
##     the replacement, both of which sat unused in `new` and `package`.
##   - Rnorm() and matrnorm() said the seed "can be changed via `setSeed`".
##     rangen exports no setSeed().
##   - matrnorm()'s `new` read "Rnorm,mat(n, p)", a function that does not exist.
##   - Calls such as .Deprecated("Use Dist(x, result = \"sum\")", "Rfast") passed
##     the advice as `new`, producing
##         Use 'Use Dist(x, result = "sum")' instead.
##     and pointed to help("Rfast-deprecated"), a topic Rfast does not have.
##   - Dist()'s canberra message said "replacement type" for an argument that
##     is called `method`.
##
## WHAT CHANGED
##   Every call passes a complete `msg` naming the replacement, and `new` names
##   a function that exists. No message mentions a help topic or a function
##   that does not exist.
##
## NOTE
##   The `seed` argument of the deprecated rmvnorm, rmvt, racg and rmvlaplace
##   still has no effect -- it seeds zigg, while the normals come from
##   rangen::Rnorm.mat. That is a separate bug; the new message steers users to
##   rangen's own seed argument, which does work.
##
## WHAT THIS TEST PINS
##   Each message names a replacement that rangen or Rfast actually exports, and
##   none is mangled.

library(Rfast)

msg <- function(expr) tryCatch({ expr; NA_character_ },
                               warning = function(w) conditionMessage(w))

moved <- c(matrnorm = "Rnorm.mat", racg = "racg", rbing = "rbing",
           rbingham = "rbingham", rmvlaplace = "rmvlaplace", rmvnorm = "rmvnorm",
           rmvt = "rmvt", Rnorm = "Rnorm")
stopifnot(all(moved %in% getNamespaceExports("rangen")))

calls <- list(
  matrnorm   = quote(matrnorm(2, 2)),
  racg       = quote(racg(2, diag(2))),
  rbing      = quote(rbing(2, c(1, 0))),
  rbingham   = quote(rbingham(2, diag(2))),
  rmvlaplace = quote(rmvlaplace(2, 1, c(0, 0), diag(2))),
  rmvnorm    = quote(rmvnorm(2, c(0, 0), diag(2))),
  rmvt       = quote(rmvt(2, c(0, 0), diag(2), 3)),
  Rnorm      = quote(Rnorm(2)))
for (f in names(calls)) {
  m <- msg(eval(calls[[f]]))
  stopifnot(is.character(m), !is.na(m))
  stopifnot(grepl(paste0("rangen::", moved[[f]], "()"), m, fixed = TRUE))
  stopifnot(!grepl("setSeed", m, fixed = TRUE))
}

x <- matrix(c(1, 2, 4, 3, 5, 9), 3)
m <- msg(Dist(x, vector = TRUE))
stopifnot(grepl('result = "vector"', m, fixed = TRUE), !grepl("Use 'Use", m, fixed = TRUE))
m <- msg(Dist(x, method = "canberra1"))
stopifnot(grepl('method = "canberra"', m, fixed = TRUE))
m <- msg(total.dist(x))
stopifnot(grepl('Dist(x, result = "sum")', m, fixed = TRUE))
m <- msg(dista(x, x, type = "canberra2"))
stopifnot(grepl('type = "canberra"', m, fixed = TRUE))
m <- msg(total.dista(x, x))
stopifnot(grepl('dista(xnew, x, result = "sum")', m, fixed = TRUE))
m <- msg(bcdcor(x[, 1], x[, 2]))
stopifnot(grepl("dcor(x, y, bc = TRUE)", m, fixed = TRUE))
m <- msg(read.directory(tempdir()))
stopifnot(grepl("read.directory() is deprecated", m, fixed = TRUE))
stopifnot(!grepl("Rfast-deprecated", m, fixed = TRUE))
