\name{comparability_check}
\alias{comparability_check}
\alias{print.ecv_comparability}
\title{Check Covariate Comparability Across Trials}
\description{
Summarises each covariate by source (trial or arm) and flags covariates whose
distribution or missingness differs enough to suggest a different definition or
measurement. Uses no outcomes.
}
\usage{
comparability_check(data, source, covariates, smd_flag = 0.25, miss_flag = 0.20)
}
\arguments{
\item{data}{a data frame with one row per patient.}
\item{source}{name of the column identifying the trial or arm.}
\item{covariates}{character vector of numeric covariate names (binary covariates coded 0/1).}
\item{smd_flag}{largest pairwise standardised mean difference above which a covariate is flagged.}
\item{miss_flag}{range of missingness proportions across sources above which a covariate is flagged.}
}
\value{
A data frame of class \code{ecv_comparability} with the mean and percentage
missing by source, the largest pairwise standardised mean difference and a flag.
}
\details{
A large difference can reflect a real difference between populations, which
adjustment is meant to handle, or a different definition of the variable, which
adjustment cannot repair and can make worse. Flags are prompts to check
definitions, not decisions.
}
\examples{
comparability_check(ecv_trials, "trial", c("age", "ecog", "hgb", "liver", "log_alp"))
}
