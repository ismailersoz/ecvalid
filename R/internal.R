# ecvalid 0.1.0 - internal helpers

.all_methods <- c("none", "ps", "prog", "ebal", "cox", "ps_cox")
.weighted_methods <- c("ps", "prog", "ebal", "ps_cox")

.check_cols <- function(d, cols) {
  miss <- setdiff(cols, names(d))
  if (length(miss)) stop("columns not found in data: ", paste(miss, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}

.check_methods <- function(methods) {
  bad <- setdiff(methods, .all_methods)
  if (length(bad)) stop("unknown method(s): ", paste(bad, collapse = ", "),
                        ". Use any of: ", paste(.all_methods, collapse = ", "), call. = FALSE)
  methods
}

.prep_outcome <- function(d, time, event, horizon) {
  t <- as.numeric(d[[time]]); e <- as.numeric(d[[event]])
  if (anyNA(t) || anyNA(e)) stop("time and event must not contain missing values", call. = FALSE)
  if (any(t <= 0)) stop("time must be positive", call. = FALSE)
  if (!all(e %in% c(0, 1))) stop("event must be coded 0/1", call. = FALSE)
  if (!is.null(horizon)) { e <- as.numeric(e == 1 & t <= horizon); t <- pmin(t, horizon) }
  d$.t <- t; d$.e <- e
  d
}

# median imputation within each level of `by`; a covariate missing in a whole level is an error
.impute <- function(d, covariates, by) {
  for (v in covariates) {
    for (s in unique(by)) {
      k <- by == s
      if (all(is.na(d[[v]][k]))) stop("covariate '", v, "' is missing for every patient in source '", s,
                                       "'; remove it or supply values", call. = FALSE)
      m <- k & is.na(d[[v]])
      if (any(m)) d[[v]][m] <- stats::median(d[[v]][k], na.rm = TRUE)
    }
  }
  d
}

.usable <- function(d, covariates) covariates[vapply(covariates, function(v) stats::var(d[[v]]) > 0, logical(1))]

.fml <- function(lhs, rhs) {
  f <- stats::as.formula(paste(lhs, "~", paste(rhs, collapse = " + ")))
  environment(f) <- parent.frame()
  f
}

.ess <- function(w) sum(w)^2 / sum(w^2)

.odds_w <- function(p, z) { p <- pmin(pmax(p, 0.01), 0.99); ifelse(z == 1, 1, p / (1 - p)) }

.wsmd <- function(d, w, covariates) {
  vapply(covariates, function(v) {
    a <- d[[v]][d$.z == 1]; b <- d[[v]][d$.z == 0]
    s <- sqrt((stats::var(a) + stats::var(b)) / 2)
    if (!is.finite(s) || s == 0) return(0)
    (mean(a) - stats::weighted.mean(b, w[d$.z == 0])) / s
  }, numeric(1))
}

# weights for the external patients (z == 0) towards the target (z == 1), ATT
.weights <- function(d, covariates, method, strata = NULL) {
  x <- .usable(d, covariates)
  if (method %in% c("none", "cox")) return(rep(1, nrow(d)))
  if (method %in% c("ps", "ps_cox")) {
    p <- tryCatch(stats::fitted(stats::glm(.fml(".z", x), data = d, family = stats::binomial())),
                  error = function(e) NULL)
    return(if (is.null(p)) NULL else .odds_w(p, d$.z))
  }
  if (method == "prog") {
    ext <- d[d$.z == 0, , drop = FALSE]
    rhs <- if (!is.null(strata) && length(unique(strata[d$.z == 0])) > 1) {
      ext$.s <- strata[d$.z == 0]; c(x, "strata(.s)") } else x
    cx <- tryCatch(survival::coxph(.fml("survival::Surv(.t, .e)", rhs), data = ext), error = function(e) NULL)
    if (is.null(cx)) return(NULL)
    b <- stats::coef(cx); b <- b[!is.na(b)]
    d$.lp <- drop(as.matrix(d[, names(b), drop = FALSE]) %*% b)
    p <- tryCatch(stats::fitted(stats::glm(.z ~ .lp, data = d, family = stats::binomial())), error = function(e) NULL)
    return(if (is.null(p)) NULL else .odds_w(p, d$.z))
  }
  if (method == "ebal") {
    w <- tryCatch(suppressWarnings(WeightIt::weightit(.fml(".z", x), data = d, method = "ebal", estimand = "ATT")$weights),
                  error = function(e) NULL)
    if (is.null(w) || any(!is.finite(w)) || any(w < 0)) return(NULL)
    return(w)
  }
}

# one comparison, one method: log HR (target vs external), robust SE, ESS, max |SMD|, pool shares by strata
.fit_one <- function(d, covariates, method, min_ess = 30, strata = NULL) {
  out <- list(log_hr = NA_real_, se = NA_real_, ess = NA_real_, max_smd = NA_real_, shares = NULL, note = "")
  w <- .weights(d, covariates, method, strata)
  if (is.null(w)) { out$note <- "weights not estimable"; return(out) }
  x <- .usable(d, covariates)
  out$ess <- .ess(w[d$.z == 0])
  if (method != "cox") out$max_smd <- max(abs(.wsmd(d, w, x)))
  if (!is.null(strata)) {
    lv <- unique(strata)
    out$shares <- stats::setNames(vapply(lv, function(s) sum(w[d$.z == 0 & strata == s]) / sum(w[d$.z == 0]), numeric(1)), lv)
  }
  if (method %in% .weighted_methods && out$ess < min_ess) { out$note <- "effective sample size below minimum"; return(out) }
  d$.w <- w
  rhs <- if (method %in% c("cox", "ps_cox")) c(".z", x) else ".z"
  f <- tryCatch(survival::coxph(.fml("survival::Surv(.t, .e)", rhs), data = d, weights = .w, robust = TRUE),
                error = function(e) NULL)
  if (is.null(f)) { out$note <- "Cox model failed"; return(out) }
  out$log_hr <- unname(stats::coef(f)[".z"])
  out$se <- sqrt(f$var[1, 1])
  out
}

.bench <- function(tr, ct) {
  d <- rbind(transform(tr, .z = 1), transform(ct, .z = 0))
  f <- survival::coxph(survival::Surv(.t, .e) ~ .z, data = d, robust = TRUE)
  c(log_hr = unname(stats::coef(f)[".z"]), se = sqrt(f$var[1, 1]))
}

.sig_class <- function(lo, hi) ifelse(hi < 1, "benefit", ifelse(lo > 1, "harm", "ns"))

# grid posterior of tau under beta ~ MVN(0, S + tau^2 A) (A = NULL: independent folds), half-normal prior
.tau_post <- function(beta, S, A = NULL, scale) {
  g <- seq(0, 1, by = 0.001)
  ll <- vapply(g, function(tt) {
    V <- if (is.null(A)) diag(diag(S) + tt^2, nrow = length(beta)) else S + tt^2 * A
    ch <- tryCatch(chol(V), error = function(e) NULL)
    if (is.null(ch)) return(-Inf)
    z <- backsolve(ch, beta, transpose = TRUE)
    -sum(log(diag(ch))) - 0.5 * sum(z^2)
  }, numeric(1)) + stats::dnorm(g, 0, scale, log = TRUE)
  p <- exp(ll - max(ll)); p <- p / sum(p); cp <- cumsum(p)
  c(median = g[which(cp >= 0.5)[1]], lower = g[which(cp >= 0.025)[1]], upper = g[which(cp >= 0.975)[1]])
}

.fmt_ci <- function(h, l, u) ifelse(is.na(h), "not estimable", sprintf("%.2f (%.2f-%.2f)", h, l, u))
