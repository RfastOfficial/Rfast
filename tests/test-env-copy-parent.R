## Regression test -- Rfast
## Branch: fix/env-copy-parent
##
## WHAT WAS WRONG
##   env.copy built the copy with new.env(), whose parent defaults to the frame
##   new.env() is called from -- here env.copy's own evaluation frame -- instead
##   of x's parent. Every binding x inherits through its parent was lost, so a
##   lookup that worked on x failed on its copy:
##       p <- new.env(); p$z <- 1; e <- new.env(parent = p)
##       get("z", envir = e)            # 1
##       get("z", envir = env.copy(e))  # Error: object 'z' not found
##   The Rd example also claimed `x$real == y$real` prints FALSE; comparing 10
##   with NULL gives logical(0).
##
## WHAT CHANGED
##   The copy is created with parent = parent.env(x). The example uses
##   identical(), which does return FALSE.
##
## LIMITS (unchanged by this branch)
##   A nested environment whose parent is x itself is copied with x -- not the
##   copy -- as its parent; and an environment that contains itself still
##   recurses without end. Fixing either needs a map from originals to copies.
##
## WHAT THIS TEST PINS
##   The parent is preserved and inherited lookups work; it is still a copy
##   (deep, for nested environments); all.names is still honoured.

library(Rfast)

p <- new.env(); assign("z", 1, envir = p)
e <- new.env(parent = p); e$a <- 1

y <- env.copy(e)
stopifnot(identical(parent.env(y), parent.env(e)))
stopifnot(identical(get("z", envir = y), 1))

## Still an independent copy.
e$a <- 2
stopifnot(identical(y$a, 1))

## Nested environments are copied, not shared.
e$inner <- new.env(); e$inner$v <- 5
y2 <- env.copy(e); e$inner$v <- 6
stopifnot(identical(y2$inner$v, 5))

## all.names still controls hidden bindings.
e$.hidden <- 3
stopifnot(!exists(".hidden", envir = env.copy(e), inherits = FALSE))
stopifnot(identical(env.copy(e, all.names = TRUE)$.hidden, 3))
