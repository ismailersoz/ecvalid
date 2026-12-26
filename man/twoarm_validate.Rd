\name{twoarm_validate}
\alias{twoarm_validate}
\alias{print.ecv_twoarm}
\title{Two-Arm Validation Against the Randomised Benchmark}
\description{
For a trial that has released both arms, compares its control arm with an
external control (null test, expected hazard ratio 1) and its treated arm with
the same external control (effect test), and compares the effect test with the
randomised hazard ratio of treated against control.
}
\usage{
twoarm_validate(data, group, time, event, covariates,
                levels = c(control = "control", treated = "treated",
                           external = "external"),
                methods = c("none", "ps", "ebal", "cox", "ps_cox"),
                horizon = NULL, impute = TRUE, min_ess = 30, B = 200, seed = NULL,
                verbose = TRUE)
}
\arguments{
\item{data}{a data frame with the control, treated and external patients.}
\item{group}{name of the column identifying the three groups.}
\item{time, event}{names of the follow-up time and event (0/1) columns.}
\item{covariates}{character vector of covariate names.}
\item{levels}{named character vector giving the values of \code{group} for control, treated and external patients.}
\item{methods}{construction methods; \code{"prog"} is not available here.}
\item{horizon}{optional time of administrative censoring.}
\item{impute}{if \code{TRUE}, missing covariate values are replaced by the median within the target trial and within the external patients.}
\item{min_ess}{effective sample size below which weighted methods are not estimated.}
\item{B}{number of bootstrap resamples (within each group) for the standard errors of the deviations and their gap; 0 for none.}
\item{seed}{optional random seed.}
\item{verbose}{if \code{TRUE}, progress messages are printed.}
}
\value{
An object of class \code{ecv_twoarm}. Its \code{results} data frame has, for each
method, the null-test, effect-test and benchmark hazard ratios with 95\% CIs; the
null deviation (log HR of control against external), the effect deviation (log
effect HR minus log benchmark), their gap and bootstrap standard errors; estimate
agreement (effect HR inside the benchmark CI); and significance agreement (both
significant in the same direction, or both not significant).
}
\details{
Because one external arm enters both comparisons, the null and effect deviations
estimate the same difference between concurrent and external control hazards when
there is no effect modification, so their agreement is largely structural. Their
gap reflects effect modification, non-collapsibility of the hazard ratio and the
different weights for the two target arms, and is the informative quantity. A null
test that finds no difference fails to detect a violation of exchangeability; it
does not establish exchangeability.
}
\examples{
y <- twoarm_validate(ecv_twoarm, "group", "time", "event",
                     c("age", "ecog", "hgb", "liver", "log_alp"),
                     methods = c("none", "ebal", "cox"), horizon = 18,
                     B = 20, seed = 1, verbose = FALSE)
y
}
