## Regression test -- Rfast
## Branch: fix/env-copy-cycles (built on fix/env-copy-parent)
##
## WHAT WAS WRONG
##   env.copy copies nested environments by calling itself on them, and kept no
##   record of what it had already copied. An environment that contains itself
##   -- directly, e$self <- e, or through a chain, a$b <- b; b$a <- a -- was
##   therefore copied again on every visit, and the recursion ended only when
##   the C stack ran out:
##       Error: C stack usage 7976356 is too close to the limit
##   Environments that refer to themselves are an ordinary R idiom (objects
##   built on environments routinely keep a reference to `self`), so this made
##   env.copy unusable on exactly the kind of object it exists to copy.
##
## WHAT CHANGED
##   env.copy keeps a list of the environments it has copied, each paired with
##   its copy, and looks an environment up there before copying it. Each one is
##   copied exactly once:
##     - a cycle in the original becomes the same cycle among the copies, so the
##       copy's self points to the copy, not back to the original;
##     - two bindings that shared one environment still share one (one copy),
##       where they used to receive two unrelated copies.
##
## WHAT THIS TEST PINS
##   Self and mutual cycles terminate and close on the copies; shared
##   environments stay shared; the behaviour fixed on fix/env-copy-parent
##   (parent kept, deep copy, all.names) still holds.

library(Rfast)

## Direct self-reference.
e <- new.env(); e$a <- 1; e$self <- e
y <- env.copy(e)
stopifnot(!identical(y, e))
stopifnot(identical(y$self, y))          # the cycle closes on the copy
e$a <- 2
stopifnot(identical(y$a, 1))             # still an independent copy

## A cycle through two environments.
a <- new.env(); b <- new.env()
a$b <- b; b$a <- a; a$v <- "a"; b$v <- "b"
ya <- env.copy(a)
stopifnot(identical(ya$b$a, ya), identical(ya$b$v, "b"))
stopifnot(!identical(ya$b, b))

## An environment reached through two bindings is copied once and shared.
inner <- new.env(); inner$z <- 5
s <- new.env(); s$p <- inner; s$q <- inner
ys <- env.copy(s)
stopifnot(identical(ys$p, ys$q), !identical(ys$p, inner))

## What fix/env-copy-parent established still holds.
p <- new.env(); assign("w", 1, envir = p)
c1 <- new.env(parent = p); c1$.hidden <- 3
stopifnot(identical(parent.env(env.copy(c1)), p))
stopifnot(identical(get("w", envir = env.copy(c1)), 1))
stopifnot(!exists(".hidden", envir = env.copy(c1), inherits = FALSE))
stopifnot(identical(env.copy(c1, all.names = TRUE)$.hidden, 3))
