\name{ecvalid-package}
\alias{ecvalid-package}
\alias{ecvalid}
\docType{package}
\title{Validation of External Control Arms Against Randomised Benchmarks}
\description{
Tools to test how accurately external control arms built from earlier clinical
trials reproduce randomised results, using patient-level time-to-event data.

A typical workflow is: \code{\link{comparability_check}} to find covariates that
appear to be measured differently across trials; \code{\link{ess_check}} to judge
overlap before outcomes are used; \code{\link{loto_null}} and
\code{\link{joint_boot}} for leave-one-trial-out null tests among several control
arms; \code{\link{twoarm_validate}} when a trial has released both arms; and
\code{\link{method_spread}} to report how much estimates depend on the
construction method.
}
\details{
Construction methods (argument \code{methods}):
\describe{
\item{\code{"none"}}{external patients pooled without adjustment.}
\item{\code{"ps"}}{propensity-score weighting with ATT odds weights (scores truncated to 0.01-0.99).}
\item{\code{"prog"}}{weighting on a prognostic score, the linear predictor of a Cox model
fitted in the external patients only (stratified by trial in \code{loto_null}).}
\item{\code{"ebal"}}{entropy balancing of covariate means (ATT), via \pkg{WeightIt}.}
\item{\code{"cox"}}{covariate-adjusted Cox model; its hazard ratio is conditional.}
\item{\code{"ps_cox"}}{propensity-score weights plus covariate adjustment.}
}
Hazard ratios compare the target arm with the external control and use robust
standard errors. Weighted methods are not estimated when the effective sample
size of the external patients is below \code{min_ess}.
}
\author{Ismail Ersoz \email{ismaelersoz@gmail.com}}
\keyword{package}
