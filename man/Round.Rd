\name{Round each element of a matrix/vector}
\alias{Round}
\title{
Round each element of a matrix/vector
}

\description{
Round each element of a matrix/vector.
}

\usage{
Round(x,digit=0,na.rm = FALSE)
}

\arguments{
\item{x}{
A numeric matrix/vector with data or NA. NOT integer values. 
}
\item{digit}{
An integer, by default 0: the number of decimal places to keep. Negative values round to tens,
hundreds and so on, as in \code{\link{round}}: \code{Round(123.456, -1)} is 120. Values above
15 are treated as 15.
}
\item{na.rm}{
Kept for compatibility. NA, NaN and Inf are always returned unchanged, whatever its value.
}
}

\details{
Round is a very fast C++ implementation. Especially for large data. It handles NA.

Halves are rounded away from zero: \code{Round(0.5)} is 1 and \code{Round(2.5)} is 3. Base
\code{\link{round}} follows IEC 60559 instead and gives 0 and 2.

Values too large to have any digit left at position \code{digit} -- for example
\code{Round(1000.123, 15)} -- are returned unchanged.
}

\value{
A vector/matrix where each element is been rounded in the given digit.
}


\author{
Manos Papadakis

R implementation and documentation: Manos Papadakis <papadakm95@gmail.com>.
}


\seealso{
\code{\link{Lchoose}, \link{Log}, \link{Choose}
}
}

\examples{
x <-matrix( rnorm( 50 * 10), ncol = 10 )
a <- Round(x,5)
b <- round(x,5)
all.equal(a,b) #true
x <-rnorm( 1000)
a <- Round(x,5)
b <- round(x,5)
all.equal(a,b) # true
}

\keyword{ Round vector/matrix }