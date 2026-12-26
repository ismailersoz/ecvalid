# ecvalid 0.1.0 - two-arm validation and spread across methods

.twoarm_fit <- function(ct, tr, ex, covariates, methods, min_ess) {
  dn <- rbind(transform(ct, .z = 1L), transform(ex, .z = 0L))
  de <- rbind(transform(tr, .z = 1L), transform(ex, .z = 0L))
  bm <- .bench(tr, ct)
  do.call(rbind, lapply(methods, function(m) {
    a <- .fit_one(dn, covariates, m, min_ess); b <- .fit_one(de, covariates, m, min_ess)
    data.frame(method = m, null_log_hr = a$log_hr, null_se = a$se, null_ess = a$ess,
               effect_log_hr = b$log_hr, effect_se = b$se, effect_ess = b$ess,
               bench_log_hr = bm[["log_hr"]], bench_se = bm[["se"]],
               note = paste(unique(c(a$note, b$note)[c(a$note, b$note) != ""]), collapse = "; "),
               stringsAsFactors = FALSE)
  }))
}

twoarm_validate <- function(data, group, time, event, covariates,
                            levels = c(control = "control", treated = "treated", external = "external"),
                            methods = c("none", "ps", "ebal", "cox", "ps_cox"),
                            horizon = NULL, impute = TRUE, min_ess = 30, B = 200, seed = NULL, verbose = TRUE) {
  d <- as.data.frame(data)
  .check_cols(d, c(group, time, event, covariates))
  methods <- .check_methods(methods)
  if ("prog" %in% methods) stop("method 'prog' is available in loto_null() only", call. = FALSE)
  if (!all(c("control", "treated", "external") %in% names(levels))) stop("levels must name control, treated and external", call. = FALSE)
  g <- as.character(d[[group]])
  if (!all(levels %in% g)) stop("not all of the levels (", paste(levels, collapse = ", "), ") occur in ", group, call. = FALSE)
  d <- d[g %in% levels, , drop = FALSE]; g <- g[g %in% levels]
  d <- .prep_outcome(d, time, event, horizon)
  src <- ifelse(g == levels[["external"]], "external", "target")
  if (impute) d <- .impute(d, covariates, src)
  else if (anyNA(d[, covariates])) stop("covariates contain missing values; set impute = TRUE or impute beforehand", call. = FALSE)
  ct <- d[g == levels[["control"]], , drop = FALSE]; tr <- d[g == levels[["treated"]], , drop = FALSE]
  ex <- d[g == levels[["external"]], , drop = FALSE]
  pt <- .twoarm_fit(ct, tr, ex, covariates, methods, min_ess)
  dev_null <- pt$null_log_hr; dev_eff <- pt$effect_log_hr - pt$bench_log_hr; gap <- dev_eff - dev_null
  se_dn <- se_de <- se_gap <- rep(NA_real_, nrow(pt))
  if (B > 0) {
    if (!is.null(seed)) set.seed(seed)
    draws <- array(NA_real_, c(B, length(methods), 3), dimnames = list(NULL, methods, c("null", "effect", "bench")))
    rs <- function(x) x[sample.int(nrow(x), nrow(x), replace = TRUE), , drop = FALSE]
    for (b in seq_len(B)) {
      r <- tryCatch(.twoarm_fit(rs(ct), rs(tr), rs(ex), covariates, methods, min_ess), error = function(e) NULL)
      if (!is.null(r)) draws[b, , ] <- cbind(r$null_log_hr, r$effect_log_hr, r$bench_log_hr)
      if (verbose && b %% max(1, B %/% 10) == 0) message("bootstrap ", b, "/", B)
    }
    for (i in seq_along(methods)) {
      x <- draws[, i, ]; ok <- stats::complete.cases(x)
      if (sum(ok) < 10) next
      se_dn[i] <- stats::sd(x[ok, "null"]); se_de[i] <- stats::sd(x[ok, "effect"] - x[ok, "bench"])
      se_gap[i] <- stats::sd((x[ok, "effect"] - x[ok, "bench"]) - x[ok, "null"])
    }
  }
  q <- stats::qnorm(0.975)
  lo <- function(b, s) exp(b - q * s); hi <- function(b, s) exp(b + q * s)
  bl <- lo(pt$bench_log_hr, pt$bench_se); bh <- hi(pt$bench_log_hr, pt$bench_se)
  el <- lo(pt$effect_log_hr, pt$effect_se); eh <- hi(pt$effect_log_hr, pt$effect_se)
  res <- data.frame(method = pt$method,
                    null_hr = exp(pt$null_log_hr), null_lower = lo(pt$null_log_hr, pt$null_se), null_upper = hi(pt$null_log_hr, pt$null_se),
                    effect_hr = exp(pt$effect_log_hr), effect_lower = el, effect_upper = eh,
                    bench_hr = exp(pt$bench_log_hr), bench_lower = bl, bench_upper = bh,
                    dev_null = dev_null, se_dev_null = se_dn, dev_effect = dev_eff, se_dev_effect = se_de,
                    gap = gap, se_gap = se_gap,
                    estimate_agreement = as.integer(exp(pt$effect_log_hr) >= bl & exp(pt$effect_log_hr) <= bh),
                    significance_agreement = as.integer(.sig_class(el, eh) == .sig_class(bl, bh)),
                    null_ess = pt$null_ess, effect_ess = pt$effect_ess, note = pt$note, stringsAsFactors = FALSE)
  structure(list(results = res, n = c(control = nrow(ct), treated = nrow(tr), external = nrow(ex)),
                 B = B, horizon = horizon), class = "ecv_twoarm")
}

print.ecv_twoarm <- function(x, ...) {
  r <- x$results
  cat("Two-arm validation: control vs external (null test, expected HR 1) and treated vs external (effect test)\n")
  cat("against the randomised benchmark (treated vs control). n:", paste(names(x$n), x$n, sep = " = ", collapse = ", "), "\n")
  cat(sprintf("Randomised benchmark HR %s\n\n", .fmt_ci(r$bench_hr[1], r$bench_lower[1], r$bench_upper[1])))
  out <- data.frame(method = r$method, `null HR` = .fmt_ci(r$null_hr, r$null_lower, r$null_upper),
                    `effect HR` = .fmt_ci(r$effect_hr, r$effect_lower, r$effect_upper),
                    dev_null = round(r$dev_null, 3), dev_effect = round(r$dev_effect, 3),
                    gap = round(r$gap, 3), se_gap = round(r$se_gap, 3),
                    est_agree = r$estimate_agreement, sig_agree = r$significance_agreement,
                    note = r$note, check.names = FALSE)
  print(out, row.names = FALSE)
  cat("\nWith one external arm in both comparisons, dev_null and dev_effect agree by construction when there is no\n")
  cat("effect modification; the gap between them is the informative quantity.\n")
  invisible(x)
}

method_spread <- function(x, methods = NULL, threshold = 0.10) {
  if (inherits(x, "ecv_loto")) {
    e <- x$estimates
    if (is.null(methods)) methods <- setdiff(unique(e$method), "none")
    e <- e[e$method %in% methods & !is.na(e$log_hr), ]
    out <- do.call(rbind, lapply(split(e, e$target), function(s) data.frame(
      comparison = s$target[1], n_methods = nrow(s), min_hr = min(s$hr), max_hr = max(s$hr),
      spread_log = diff(range(s$log_hr)), best_abs_dev = min(abs(s$log_hr)))))
  } else if (inherits(x, "ecv_twoarm")) {
    r <- x$results
    if (is.null(methods)) methods <- setdiff(r$method, "none")
    r <- r[r$method %in% methods, ]
    f <- function(lab, b, dev) { k <- !is.na(b); data.frame(comparison = lab, n_methods = sum(k),
      min_hr = min(exp(b[k])), max_hr = max(exp(b[k])), spread_log = diff(range(b[k])), best_abs_dev = min(abs(dev[k]))) }
    out <- rbind(f("null test", log(r$null_hr), r$dev_null), f("effect test", log(r$effect_hr), r$dev_effect))
  } else stop("x must be the result of loto_null() or twoarm_validate()", call. = FALSE)
  out$flag <- ifelse(out$spread_log > threshold, ifelse(out$spread_log > out$best_abs_dev, "spread exceeds best-method error", "spread above threshold"), "")
  rownames(out) <- NULL
  structure(out, class = c("ecv_spread", "data.frame"), threshold = threshold, methods = methods)
}

print.ecv_spread <- function(x, ...) {
  cat("Spread of estimates across pre-specified methods (", paste(attr(x, "methods"), collapse = ", "), ")\n", sep = "")
  cat("Report the spread as part of the uncertainty of an external-control estimate.\n\n")
  y <- x; y[, 3:6] <- round(y[, 3:6], 3)
  print.data.frame(y, row.names = FALSE)
  invisible(x)
}
