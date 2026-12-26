\name{joint_boot}
\alias{joint_boot}
\alias{print.ecv_boot}
\title{Joint Bootstrap Across Leave-One-Trial-Out Folds}
\description{
Resamples patients within each trial, re-estimates the weights and refits every
fold on each resample, so that the dependence between folds is kept. Returns the
covariance of the fold estimates, percentile intervals for the across-fold
summaries and the posterior of residual between-trial heterogeneity under a model
that allows for the dependence.
}
\usage{
joint_boot(x, B = 200, tau_scales = c(0.1, 0.25), seed = NULL, verbose = TRUE)
}
\arguments{
\item{x}{the result of \code{\link{loto_null}}.}
\item{B}{number of bootstrap resamples.}
\item{tau_scales}{scales of the half-normal priors for \eqn{\tau}.}
\item{seed}{optional random seed.}
\item{verbose}{if \code{TRUE}, progress messages are printed.}
}
\value{
An object of class \code{ecv_boot}: a list with \code{summaries} (estimate and
95\% percentile interval of the mean absolute, root mean square, mean and largest
absolute log-HR deviation), \code{tau} (posterior median and 95\% limits of
\eqn{\tau} under independent folds and under fold dependence), and the bootstrap
\code{covariance}, \code{correlation} and \code{draws}.
}
\details{
With \eqn{\delta_j} the bias of trial \eqn{j}'s arm, \eqn{\tau^2} its variance and
\eqn{W_{kj}} the weighted share of trial \eqn{j} in the pool of fold \eqn{k}, the
fold log hazard ratios follow
\eqn{\hat\beta \sim MVN(0, S + \tau^2 (I - W)(I - W)^T)}, where \eqn{S} is the
bootstrap covariance. The posterior is computed on a grid. With few trials the
upper limit is driven by the prior; report it with that caveat.
}
\examples{
x <- loto_null(ecv_trials, "trial", "time", "event",
               c("age", "ecog", "hgb", "liver", "log_alp"),
               methods = c("ebal", "cox"), horizon = 18)
b <- joint_boot(x, B = 20, seed = 1, verbose = FALSE)
b
}
