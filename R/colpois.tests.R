#[export]
colpois.tests <- function(y, logged = FALSE) {
  m <- Rfast::colmeans(y)
  n <- dim(y)[1]
  y2 <- Rfast::colsums(y^2)
  s <- (y2 - n * m^2)/(n - 1)
  stat <- ( s/m - 1) * sqrt( 0.5 *(n - 1) )
  ## On the log scale the factor 2 is an added log(2), not a multiplication.
  pval <- pnorm(abs(stat), lower.tail = FALSE, log.p = logged)
  pval <- if ( logged ) log(2) + pval else 2 * pval
  cbind(stat, pval)
}