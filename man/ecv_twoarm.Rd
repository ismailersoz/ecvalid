\name{ecv_twoarm}
\alias{ecv_twoarm}
\docType{data}
\title{Simulated Two-Arm Trial With an External Control}
\description{
Simulated control and treated arms of one trial (true conditional hazard ratio
0.75) and an external control arm with a different covariate mix. No real patient
data are included.
}
\usage{ecv_twoarm}
\format{A data frame with 900 rows and 8 columns: \code{group} (control, treated or
external), \code{time} (months), \code{event} (0/1), \code{age}, \code{ecog},
\code{hgb}, \code{liver} and \code{log_alp}, as in \code{\link{ecv_trials}}.}
\source{Simulated; see \code{data-raw/make_data.R} in the package sources.}
\keyword{datasets}
