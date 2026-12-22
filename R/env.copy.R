
#[export]
env.copy<-function(x,all.names=FALSE){
    # Keep the original's enclosing environment. new.env() defaulted to the
    # calling frame, so the copy lost every binding x inherits through its
    # parent and lookups that worked on x failed on the copy.
    y<-new.env(parent = parent.env(x))
    all.vars<-ls(x,all.names = all.names)
    for(var in all.vars){
        val<-x[[var]]
        y[[var]] <- if(is.environment(val)) env.copy(val,all.names) else x[[var]]
    }
    y
}