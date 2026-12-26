# ecvalid 0.1.0 - leave-one-trial-out null tests and joint bootstrap

.loto_fit <- function(d, trials, covariates, methods, min_ess) {
  est <- list(); shares <- list()
  for (k in trials) {
    d$.z <- as.integer(d$.trial == k)
    for (m in methods) {
      r <- .fit_one(d, covariates, m, min_ess, strata = d$.trial)
      est[[length(est) + 1]] <- data.frame(target = k, method = m, log_hr = r$log_hr, se = r$se,
                                           ess = r$ess, max_smd = r$max_smd, note = r$note,
                                           stringsAsFactors = FALSE)
      sh <- if (is.null(r$shares)) stats::setNames(rep(NA_real_, length(trials)), trials) else r$shares[trials]
      sh[k] <- 0
      shares[[m]] <- rbind(shares[[m]], sh)
    }
  }
  for (m in methods) rownames(shares[[m]]) <- trials
  list(est = do.call(rbind, est), shares = shares)
}

loto_null <- function(data, trial, time, event, covariates,
                      methods = c("none", "ps", "prog", "ebal", "cox", "ps_cox"),
                      horizon = NULL, impute = TRUE, min_ess = 30) {
  d <- as.data.frame(data)
  .check_cols(d, c(trial, time, event, covariates))
  methods <- .check_methods(methods)
  d$.trial <- as.character(d[[trial]])
  trials <- unique(d$.trial)
  if (length(trials) < 3) stop("leave-one-trial-out needs at least three trials", call. = FALSE)
  d <- .prep_outcome(d, time, event, horizon)
  if (impute) d <- .impute(d, covariates, d$.trial)
  else if (anyNA(d[, covariates])) stop("covariates contain missing values; set impute = TRUE or impute beforehand", call. = FALSE)
  f <- .loto_fit(d, trials, covariates, methods, min_ess)
  e <- f$est
  e$hr <- exp(e$log_hr); e$lower <- exp(e$log_hr - stats::qnorm(0.975) * e$se); e$upper <- exp(e$log_hr + stats::qnorm(0.975) * e$se)
  e <- e[, c("target", "method", "hr", "lower", "upper", "log_hr", "se", "ess", "max_smd", "note")]
  structure(list(estimates = e, shares = f$shares, trials = trials, methods = methods,
                 data = d, covariates = covariates, min_ess = min_ess, horizon = horizon),
            class = "ecv_loto")
}

.loto_summ <- function(e) {
  do.call(rbind, lapply(split(e, factor(e$method, levels = unique(e$method))), function(s) {
    b <- s$log_hr
    data.frame(method = s$method[1], n_folds = sum(!is.na(b)),
               mean_abs = mean(abs(b), na.rm = TRUE), rmse = sqrt(mean(b^2, na.rm = TRUE)),
               mean = mean(b, na.rm = TRUE), max_abs = if (all(is.na(b))) NA else max(abs(b), na.rm = TRUE))
  }))
}

summary.ecv_loto <- function(object, ...) {
  s <- .loto_summ(object$estimates); rownames(s) <- NULL
  s
}

print.ecv_loto <- function(x, ...) {
  cat("Leave-one-trial-out null tests: each trial's arm against the pooled arms of the others (expected HR 1)\n")
  if (!is.null(x$horizon)) cat("Follow-up censored at", x$horizon, "\n")
  e <- x$estimates
  out <- data.frame(target = e$target, method = e$method, `HR (95% CI)` = .fmt_ci(e$hr, e$lower, e$upper),
                    ess = round(e$ess, 1), max_smd = round(e$max_smd, 3), note = e$note, check.names = FALSE)
  print(out, row.names = FALSE)
  cat("\nDeviation from HR 1 on the log scale, across folds (robust SEs assume independent folds; see joint_boot()):\n")
  s <- summary(x); s[, 3:6] <- round(s[, 3:6], 3)
  print(s, row.names = FALSE)
  invisible(x)
}

joint_boot <- function(x, B = 200, tau_scales = c(0.1, 0.25), seed = NULL, verbose = TRUE) {
  if (!inherits(x, "ecv_loto")) stop("x must be the result of loto_null()", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  d <- x$data; trials <- x$trials; methods <- x$methods
  idx <- split(seq_len(nrow(d)), d$.trial)
  arr <- array(NA_real_, c(B, length(trials), length(methods)), dimnames = list(NULL, trials, methods))
  for (b in seq_len(B)) {
    ii <- unlist(lapply(idx, function(v) v[sample.int(length(v), length(v), replace = TRUE)]))
    e <- tryCatch(.loto_fit(d[ii, ], trials, x$covariates, methods, x$min_ess)$est, error = function(err) NULL)
    if (!is.null(e)) for (m in methods) arr[b, , m] <- e$log_hr[e$method == m][match(trials, e$target[e$method == m])]
    if (verbose && b %% max(1, B %/% 10) == 0) message("joint bootstrap ", b, "/", B)
  }
  est <- x$estimates
  res_cov <- list(); res_sum <- list(); res_tau <- list(); res_cor <- list()
  for (m in methods) {
    M <- arr[, , m, drop = FALSE][, , 1]
    ok <- stats::complete.cases(M)
    beta <- est$log_hr[est$method == m][match(trials, est$target[est$method == m])]
    if (sum(ok) < 10 || anyNA(beta)) next
    S <- stats::cov(M[ok, , drop = FALSE]); dimnames(S) <- list(trials, trials)
    res_cov[[m]] <- S; res_cor[[m]] <- stats::cov2cor(S)
    bs <- apply(M[ok, , drop = FALSE], 1, function(v) c(mean_abs = mean(abs(v)), rmse = sqrt(mean(v^2)), mean = mean(v), max_abs = max(abs(v))))
    pt <- c(mean_abs = mean(abs(beta)), rmse = sqrt(mean(beta^2)), mean = mean(beta), max_abs = max(abs(beta)))
    res_sum[[m]] <- data.frame(method = m, statistic = names(pt), estimate = pt,
                               lower = apply(bs, 1, stats::quantile, 0.025), upper = apply(bs, 1, stats::quantile, 0.975),
                               resamples = sum(ok), row.names = NULL)
    W <- x$shares[[m]][trials, trials]; W[is.na(W)] <- 0
    A <- (diag(length(trials)) - W) %*% t(diag(length(trials)) - W)
    res_tau[[m]] <- do.call(rbind, lapply(tau_scales, function(sc) {
      i <- .tau_post(beta, S, NULL, sc); dp <- .tau_post(beta, S, A, sc)
      data.frame(method = m, prior_scale = sc, indep_median = i[1], indep_upper = i[3],
                 dep_median = dp[1], dep_lower = dp[2], dep_upper = dp[3], row.names = NULL)
    }))
  }
  structure(list(summaries = do.call(rbind, res_sum), tau = do.call(rbind, res_tau),
                 covariance = res_cov, correlation = res_cor, draws = arr, B = B),
            class = "ecv_boot")
}

print.ecv_boot <- function(x, ...) {
  cat("Joint bootstrap across folds (", x$B, " resamples within trials, weights re-estimated each time)\n\n", sep = "")
  cat("Across-fold summaries of log-HR deviation, 95% percentile intervals.\n")
  cat("The bootstrap distribution of absolute deviations is shifted upward by sampling noise: read the interval as spread.\n")
  s <- x$summaries; s[, 3:5] <- round(s[, 3:5], 3)
  print(s, row.names = FALSE)
  cat("\nResidual between-trial heterogeneity tau: posterior under independent folds and under fold dependence\n")
  t <- x$tau; t[, 3:7] <- round(t[, 3:7], 3)
  print(t, row.names = FALSE)
  invisible(x)
}
