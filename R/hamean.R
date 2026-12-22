#[export]
colhameans <- function(x, parallel = FALSE)  {
	dim(x)[1]/ Rfast::colsums(1/x, parallel = parallel)
}

#[export]
rowhameans <- function(x)  {
	## The harmonic mean of a row is (number of values in the row) / sum(1/x),
	## i.e. ncol(x). dim(x)[1] -- the number of rows -- scaled every result by
	## nrow(x) / ncol(x).
	dim(x)[2] / Rfast::rowsums(1/x)
}