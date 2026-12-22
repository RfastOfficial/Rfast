#[export]
dista <- function(xnew, x, type = "euclidean", k = 0, index = FALSE, trans = TRUE, square = FALSE, p = 0, result = "matrix", parallel = FALSE, cores = 0) {
    if (type == "canberra1" || type == "canberra2") {
        .Deprecated(msg = "Types \"canberra1\" and \"canberra2\" are deprecated; use type = \"canberra\" instead.")
    }
    if(type != "haversine"){
        xnew <- t(xnew)
        x <- t(x)
    }
    if(result == "matrix"){
		x <- .Call(Rfast_dista, xnew, x, type, square, p, k, index, parallel, cores)
        if (trans) x <- t(x)
        x
	}else if(result == "sum"){
  		.Call(Rfast_total_dista, xnew, x, type, square, p, k, parallel, cores)
	}
}

#[export]
total.dista <- function(xnew, x, type = "euclidean", k = 0, square = FALSE, p = 0, parallel = FALSE) {
    .Deprecated(new = "dista", msg = "total.dista() is deprecated; use dista(xnew, x, result = \"sum\") instead.")
    if(type != "haversine"){
        xnew <- t(xnew)
        x <- t(x)
    }
    .Call(Rfast_total_dista, xnew, x, type, square, p, k, parallel, 0)
}