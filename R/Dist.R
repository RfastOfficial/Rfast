

#[export]
Dist <- function(x,method = "euclidean", square = FALSE,p=0, result = "matrix" ,vector = FALSE, parallel = FALSE, cores = 0) {
	if (vector) {
        .Deprecated(msg = "Argument 'vector' of Dist() is deprecated; use result = \"vector\" instead.")
    }
	if (method == "canberra1" || method == "canberra2") {
        .Deprecated(msg = "Methods \"canberra1\" and \"canberra2\" are deprecated; use method = \"canberra\" instead.")
    }
	if (method == "itakura_saito")
		return(dist_itakura_saito(x, result))
	if (method == "harmonic_mean")
		return(dist_harmonic_mean(x, result))
	if(method != "haversine")
  		x <- t(x)
	if(result == "vector"){
		.Call(Rfast_dist_vec,x,method,square,p, parallel, cores)
	}else if(result == "matrix"){
		.Call(Rfast_dist,x,method,square,p, parallel, cores)
	}else if(result == "sum"){
  		.Call(Rfast_total_dists,x,method,square,p, parallel, cores)
	}
}

## Itakura-Saito is not symmetric: d(x, y) != d(y, x). Dist computes each pair
## once, so only dista supports it. This keeps old calls working for now.
dist_itakura_saito <- function(x, result) {
	.Deprecated(new = "dista", msg = "Method \"itakura_saito\" of Dist() is deprecated, because it is not symmetric; use dista(x, x, \"itakura_saito\") instead.")
	d <- dista(x, x, "itakura_saito")
	if (result == "matrix") return(d)
	d <- d[lower.tri(d)]
	if (result == "sum") sum(d) else d
}

## The harmonic mean is a similarity, not a distance: equal rows have the
## largest value. It belongs in coeff. Old calls get the same results as before,
## with 0 in the diagonal.
dist_harmonic_mean <- function(x, result) {
	.Deprecated(new = "coeff", msg = "Method \"harmonic_mean\" of Dist() is deprecated, because it is a similarity and not a distance; use coeff(x, \"harmonic_mean\") instead.")
	d <- coeff(x, "harmonic_mean", vector = result != "matrix")
	if (result == "sum") return(sum(d))
	if (result == "matrix") diag(d) <- 0
	d
}

#[export]
edist <- function(x, y = NULL){
	if(is.list(x)){
		## x is a list
	  p <- length(x)
	  dii <- numeric(p)
	  dis <- matrix(0, p, p)
	  ni <- numeric(p)
	   for ( i in 1:p ) {
            dii[i] <- 2 * Rfast::Dist( x[[ i ]], result = "sum" )
            ni[i] <- dim( x[[ i ]] )[1]
        }
        for ( i in 1:(p - 1) ) {
            for ( j in (i + 1):p ) {
                mij <- Rfast::dista( x[[ i ]], x[[ j ]], result = "sum" )
                dis[i, j] <- ( 2 * mij - ni[j] * dii[i] / ni[i] - 
                  ni[i] * dii[j] / ni[j] ) / (ni[i] + ni[j])
                dis[j, i] <- dis[i, j]
            }
        }
	  dis
	}else{
    	.Call(Rfast_edist, t(x), t(y))
    }
}

#[export]
total.dist <- function(x,method = "euclidean", square = FALSE,p=0) {
  .Deprecated(new = "Dist", msg = "total.dist() is deprecated; use Dist(x, result = \"sum\") instead.")
  if (method == "canberra1" || method == "canberra2") {
        .Deprecated(msg = "Methods \"canberra1\" and \"canberra2\" are deprecated; use method = \"canberra\" instead.")
    }
  if (method == "itakura_saito")
	return(dist_itakura_saito(x, "sum"))
  if (method == "harmonic_mean")
	return(dist_harmonic_mean(x, "sum"))
  if(method != "haversine")
	x <- t(x)
  .Call(Rfast_total_dists,x,method,square,p,FALSE,0)
}

#[export]
vecdist <- function(x) {
  	.Call(Rfast_vecdist,x)
}

#[export]
coeff <- function(x,method,vector = FALSE) {
	if(vector){
		.Call(Rfast_coeff_vec,t(x),method)
	}else{
		.Call(Rfast_coeff,t(x),method)
	}
}