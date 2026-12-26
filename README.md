# ecvalid

Validation of external control arms against randomised benchmarks, using
patient-level time-to-event data from earlier clinical trials.

## Installation

```r
# install.packages("remotes")
remotes::install_github("ismailersoz/ecvalid")
```

## Example

```r
library(ecvalid)
cv <- c("age", "ecog", "hgb", "liver", "log_alp")

comparability_check(ecv_trials, "trial", cv)          # covariates that may be measured differently
ess_check(ecv_trials, ecv_trials$trial == "A", cv)    # overlap, before outcomes are used

x <- loto_null(ecv_trials, "trial", "time", "event", cv, horizon = 18)
joint_boot(x, B = 200)                                # dependence between folds
method_spread(x)                                      # spread across pre-specified methods

y <- twoarm_validate(ecv_twoarm, "group", "time", "event", cv, horizon = 18)
y                                                     # null test, effect test, benchmark, gap
```

The example data are simulated. The package does not include patient-level data.

## Licence

MIT. See LICENSE.md.
