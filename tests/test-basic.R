library(ecvalid)
cv <- c("age", "ecog", "hgb", "liver", "log_alp")
cc <- comparability_check(ecv_trials, "trial", cv)
stopifnot(nrow(cc) == length(cv), "max_smd" %in% names(cc))
ec <- ess_check(ecv_trials, ecv_trials$trial == "A", cv)
stopifnot(all(ec$ess > 0), all(ec$ess <= ec$n_external))
x <- loto_null(ecv_trials, "trial", "time", "event", cv, methods = c("none", "ebal", "cox"), horizon = 18)
stopifnot(nrow(x$estimates) == 12, all(is.finite(x$estimates$log_hr)))
s <- summary(x); stopifnot(all(s$mean_abs >= 0))
# shares sum to 1 over the pool in every fold
stopifnot(all(abs(rowSums(x$shares$ebal) - 1) < 1e-8))
b <- joint_boot(x, B = 15, seed = 2, verbose = FALSE)
stopifnot(all(b$tau$dep_upper >= b$tau$dep_median))
y <- twoarm_validate(ecv_twoarm, "group", "time", "event", cv, methods = c("none", "ebal"), horizon = 18, B = 10, seed = 3, verbose = FALSE)
r <- y$results
stopifnot(nrow(r) == 2, all(abs(r$gap - (r$dev_effect - r$dev_null)) < 1e-12))
# unadjusted: effect deviation equals null deviation exactly up to non-collapsibility; check the identity of definitions
stopifnot(all(abs(r$dev_effect - (log(r$effect_hr) - log(r$bench_hr))) < 1e-12))
sp <- method_spread(x); stopifnot(nrow(sp) == 4, all(sp$spread_log >= 0))
# input checks
stopifnot(inherits(try(loto_null(ecv_trials, "trial", "time", "event", "nope"), silent = TRUE), "try-error"))
stopifnot(inherits(try(twoarm_validate(ecv_twoarm, "group", "time", "event", cv, methods = "prog", B = 0), silent = TRUE), "try-error"))
