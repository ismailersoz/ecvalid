\name{method_spread}
\alias{method_spread}
\alias{print.ecv_spread}
\title{Spread of Estimates Across Construction Methods}
\description{
For each comparison, the range of hazard ratios across pre-specified methods,
compared with the error of the best method.
}
\usage{
method_spread(x, methods = NULL, threshold = 0.10)
}
\arguments{
\item{x}{the result of \code{\link{loto_null}} or \code{\link{twoarm_validate}}.}
\item{methods}{methods to include; by default all except \code{"none"}.}
\item{threshold}{spread on the log scale above which a comparison is flagged.}
}
\value{
A data frame of class \code{ecv_spread} with, for each comparison, the number of
methods, the smallest and largest hazard ratio, the spread of the log hazard
ratios, the smallest absolute deviation and a flag.
}
\details{
When methods disagree, an analyst could select among them. Fixing methods before
outcomes are seen, and reporting the spread across all of them as part of the
uncertainty, guards against this.
}
\examples{
x <- loto_null(ecv_trials, "trial", "time", "event",
               c("age", "ecog", "hgb", "liver", "log_alp"),
               methods = c("ps", "ebal", "cox"), horizon = 18)
method_spread(x)
}
