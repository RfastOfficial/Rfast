#[export]
odds <- function(x, y = NULL, ina, logged = FALSE) {
  ## The C++ helper indexes a 4-slot table by abs(3 * x - y), so it is only
  ## defined for 0/1 data: a 2, or an NA, wrote outside the table and the
  ## result came back silently wrong. Enforce what the Rd already requires.
  if ( !all(x %in% c(0, 1)) || ( !is.null(y) && !all(y %in% c(0, 1)) ) )
    stop("x and y must contain 0s and 1s only.")
  
  if ( is.null(y) ) {
    difa <- 3 * x[ina == 1, ] - x[ina == 2, ]
  } else {
    difa <- 3*x - y
  }
  f <- .Call(Rfast_odds_helper,difa)
  f10 <- f[4,]
  f01 <- f[2,]
  f11 <- f[3,]
  f00 <- f[1,]
  
  ro <- f11 * f00 / (f10 * f01)
  
  stat <- log(ro)^2 / (1/f11 + 1/f10 + 1/f01 + 1/f00 )   
  pvalue <- pchisq(stat, 1, lower.tail = FALSE, log.p = logged)
  cbind(stat, pvalue)
  
}