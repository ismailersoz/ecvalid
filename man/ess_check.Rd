\name{ess_check}
\alias{ess_check}
\alias{print.ecv_ess}
\title{Effective Sample Size of the External Control Before Outcomes Are Used}
\description{
Estimates outcome-free weights of external patients towards a target arm and
reports their effective sample size and remaining covariate imbalance.
}
\usage{
ess_check(data, target, covariates, methods = c("ps", "ebal"), source = NULL,
          min_ess = 30, impute = TRUE)
}
\arguments{
\item{data}{a data frame with the target and external patients.}
\item{target}{name of a 0/1 or logical column, or a vector with one value per row, that is 1 for the target arm and 0 for external patients.}
\item{covariates}{character vector of covariate names.}
\item{methods}{any of \code{"ps"} and \code{"ebal"}.}
\item{source}{optional column within which missing covariate values are imputed by the median; by default the target/external split is used.}
\item{min_ess}{effective sample size below which a method is flagged.}
\item{impute}{if \code{TRUE}, missing covariate values are replaced by the median within source.}
}
\value{
A data frame of class \code{ecv_ess} with, for each method, the number of external
patients, the effective sample size (\eqn{(\sum w)^2 / \sum w^2}), its fraction of
the external sample, the largest absolute standardised mean difference after
weighting and a flag.
}
\details{
In the validation study that motivated this package, a low effective sample size
marked the settings in which construction methods disagreed. Run this check
before any outcome comparison.
}
\examples{
d <- ecv_twoarm[ecv_twoarm$group != "treated", ]
ess_check(d, d$group == "control", c("age", "ecog", "hgb", "liver", "log_alp"))
}
