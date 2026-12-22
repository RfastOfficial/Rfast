#[export]
pois.test <- function(y, logged = FALSE) {
  stat <- ( Rfast::Var(y)/mean(y) - 1) * sqrt( 0.5 * (length(y) - 1) )
  ## On the log scale the factor 2 is an added log(2), not a multiplication.
  pval <- pnorm(abs(stat), lower.tail = FALSE, log.p = logged)
  pval <- if ( logged ) log(2) + pval else 2 * pval
  c(stat, pval)
}