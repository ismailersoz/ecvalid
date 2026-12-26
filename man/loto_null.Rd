\name{loto_null}
\alias{loto_null}
\alias{print.ecv_loto}
\alias{summary.ecv_loto}
\title{Leave-One-Trial-Out Null Tests}
\description{
Each trial's control arm in turn is compared with the pooled control arms of the
other trials, for every construction method. All arms received the same
treatment, so the expected hazard ratio is 1 and any departure measures the error
of the external control.
}
\usage{
loto_null(data, trial, time, event, covariates,
          methods = c("none", "ps", "prog", "ebal", "cox", "ps_cox"),
          horizon = NULL, impute = TRUE, min_ess = 30)
\method{summary}{ecv_loto}(object, ...)
}
\arguments{
\item{data}{a data frame with one row per patient from at least three trials that used the same control treatment.}
\item{trial}{name of the trial column.}
\item{time, event}{names of the follow-up time and event (0/1) columns.}
\item{covariates}{character vector of covariate names.}
\item{methods}{construction methods; see \code{\link{ecvalid-package}}.}
\item{horizon}{optional time at which follow-up is administratively censored, in the units of \code{time}.}
\item{impute}{if \code{TRUE}, missing covariate values are replaced by the median within trial.}
\item{min_ess}{effective sample size below which weighted methods are not estimated.}
\item{object}{an \code{ecv_loto} object.}
\item{...}{not used.}
}
\value{
An object of class \code{ecv_loto}: a list with \code{estimates} (one row per
target trial and method: hazard ratio, robust 95\% CI, log HR, standard error,
effective sample size, largest absolute standardised mean difference), the
weighted share of each trial in each pool (\code{shares}) and the prepared data,
used by \code{\link{joint_boot}}. \code{summary} gives across-fold summaries of the
log-HR deviation: mean absolute, root mean square, mean and largest absolute.
}
\details{
The folds share data (each trial is the target once and part of the pool in the
others), so their estimates are dependent. Use \code{\link{joint_boot}} for
intervals and heterogeneity estimates that account for this.
}
\examples{
x <- loto_null(ecv_trials, "trial", "time", "event",
               c("age", "ecog", "hgb", "liver", "log_alp"),
               methods = c("none", "ebal", "cox"), horizon = 18)
x
summary(x)
}
