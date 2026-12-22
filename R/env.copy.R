
#[export]
env.copy<-function(x,all.names=FALSE){
    # Every environment copied so far, paired with its copy. Without this, an
    # environment that contains itself -- directly (e$self <- e) or through a
    # chain (a$b <- b; b$a <- a) -- was copied again on every visit, and the
    # recursion only ended when the C stack overflowed. Looking an environment
    # up here first makes each one be copied exactly once: cycles close on the
    # copies, and two bindings that shared an environment still share one.
    # identical() on environments compares identity, which is what is wanted.
    originals <- list()
    copies <- list()
    copy <- function(e){
        for(i in seq_along(originals)){
            if(identical(originals[[i]], e)) return(copies[[i]])
        }
        # Keep the original's enclosing environment. new.env() defaulted to the
        # calling frame, so the copy lost every binding e inherits through its
        # parent and lookups that worked on e failed on the copy.
        y<-new.env(parent = parent.env(e))
        originals[[length(originals) + 1L]] <<- e
        copies[[length(copies) + 1L]] <<- y
        for(var in ls(e,all.names = all.names)){
            val<-e[[var]]
            y[[var]] <- if(is.environment(val)) copy(val) else val
        }
        y
    }
    copy(x)
}
