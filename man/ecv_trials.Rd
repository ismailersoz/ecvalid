\name{ecv_trials}
\alias{ecv_trials}
\docType{data}
\title{Simulated Control Arms From Four Trials}
\description{
Simulated patient-level data for four control arms (trials A to D) given the same
treatment. Survival depends on the covariates only; in trial D, \code{log_alp} is
shifted by 0.4 to mimic a laboratory variable measured differently. No real
patient data are included.
}
\usage{ecv_trials}
\format{A data frame with 1,250 rows and 8 columns:
\describe{
\item{trial}{trial identifier (A to D).}
\item{time}{follow-up in months.}
\item{event}{death (1) or censoring (0).}
\item{age}{age in years.}
\item{ecog}{ECOG performance status 1 (vs 0).}
\item{hgb}{haemoglobin, g/L; 40 values missing.}
\item{liver}{liver metastases (1/0).}
\item{log_alp}{log alkaline phosphatase.}
}}
\source{Simulated; see \code{data-raw/make_data.R} in the package sources.}
\keyword{datasets}
