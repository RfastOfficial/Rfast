\name{Coefficient matrices}
\alias{coeff}
\title{
Coefficient matrices
}

\description{
Matrices with the similarity of all pairs of rows. For distances see \code{\link{Dist}}.
}

\usage{
coeff(x, method,vector = FALSE)
}

\arguments{
\item{x}{
A matrix with data. The coefficients will be calculated between pairs of rows.
}
\item{method}{
See details for the available methods.
}
\item{vector}{
If TRUE, a vector with the value of each pair once is returned instead of a matrix.
}
}

\details{
The larger the value, the more similar the two rows. Available methods:
\itemize{
\item bhattacharyya : \eqn{ \sum \sqrt{P_i * Q_i}}
\item cosine : \eqn{ \frac{\sum P_i * Q_i}{\sqrt{\sum P_i^2} * \sqrt{\sum Q_i^2}}}
\item harmonic_mean : \eqn{ 2 * \sum \frac{P_i * Q_i}{P_i + Q_i}}
}
}

\value{
A square matrix with the pairwise coefficients. The diagonal has the coefficient of each row with itself: 1 for "cosine"
and the sum of the row for the other two methods.
}

\author{
Manos Papadakis.

R implementation and documentation: Manos Papadakis <papadakm95@gmail.com>.
}


\seealso{
\code{\link{dista}, \link{Dist}
}
}

\examples{
x <- matrix(runif(50 * 10), ncol = 10)
a1 <- coeff(x,"bhattacharyya")
a2 <- coeff(x,"cosine")
a3 <- coeff(x,"harmonic_mean")
x<-a1<-a2<-a3<-NULL
}

\keyword{ Coefficient matrices }