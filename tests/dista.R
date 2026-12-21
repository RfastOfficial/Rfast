xnew <- rbind(c(0, 0), c(10, 10))
x <- cbind(seq_len(9L), 19:11)

# The result crosses Armadillo's 16-element inline storage limit.
expected <- unname(as.matrix(stats::dist(rbind(xnew, x)))[1:2, 3:11])
observed <- Rfast::dista(xnew, x)
stopifnot(isTRUE(all.equal(observed, expected)))
