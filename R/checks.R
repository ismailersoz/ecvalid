# ecvalid 0.1.0 - checks that use no outcomes

comparability_check <- function(data, source, covariates, smd_flag = 0.25, miss_flag = 0.20) {
  d <- as.data.frame(data)
  .check_cols(d, c(source, covariates))
  s <- as.character(d[[source]]); lv <- unique(s)
  if (length(lv) < 2) stop("source must have at least two levels", call. = FALSE)
  rows <- lapply(covariates, function(v) {
    x <- suppressWarnings(as.numeric(d[[v]]))
    if (all(is.na(x)) && any(!is.na(d[[v]]))) stop("covariate '", v, "' is not numeric", call. = FALSE)
    mi <- vapply(lv, function(l) mean(is.na(x[s == l])), numeric(1))
    mu <- vapply(lv, function(l) if (all(is.na(x[s == l]))) NA_real_ else mean(x[s == l], na.rm = TRUE), numeric(1))
    sdv <- vapply(lv, function(l) if (sum(!is.na(x[s == l])) < 2) NA_real_ else stats::sd(x[s == l], na.rm = TRUE), numeric(1))
    pairs <- utils::combn(length(lv), 2)
    smd <- apply(pairs, 2, function(p) {
      den <- sqrt((sdv[p[1]]^2 + sdv[p[2]]^2) / 2)
      if (is.na(den) || den == 0) NA_real_ else abs(mu[p[1]] - mu[p[2]]) / den })
    flags <- character(0)
    if (any(mi == 1)) flags <- c(flags, paste0("absent in ", paste(lv[mi == 1], collapse = ", ")))
    if (all(is.na(smd))) mx <- NA_real_ else mx <- max(smd, na.rm = TRUE)
    if (!is.na(mx) && mx > smd_flag) flags <- c(flags, sprintf("max SMD %.2f", mx))
    if (diff(range(mi)) > miss_flag) flags <- c(flags, sprintf("missingness range %.0f%%", 100 * diff(range(mi))))
    data.frame(covariate = v, t(stats::setNames(round(mu, 3), paste0("mean_", lv))),
               t(stats::setNames(round(100 * mi, 1), paste0("missing%_", lv))),
               max_smd = round(mx, 3), flag = paste(flags, collapse = "; "),
               check.names = FALSE, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL
  structure(out, class = c("ecv_comparability", "data.frame"), smd_flag = smd_flag, miss_flag = miss_flag)
}

print.ecv_comparability <- function(x, ...) {
  cat("Covariate comparability across sources (no outcomes used)\n")
  cat(sprintf("Flags: max pairwise SMD > %.2f, missingness range > %.0f%%, or covariate absent in a source.\n",
              attr(x, "smd_flag"), 100 * attr(x, "miss_flag")))
  cat("A flagged covariate may be measured or defined differently: check its definition before adjusting for it.\n\n")
  print.data.frame(x, row.names = FALSE)
  invisible(x)
}

ess_check <- function(data, target, covariates, methods = c("ps", "ebal"), source = NULL,
                      min_ess = 30, impute = TRUE) {
  d <- as.data.frame(data)
  .check_cols(d, covariates)
  z <- if (is.character(target) && length(target) == 1) { .check_cols(d, target); d[[target]] } else target
  if (length(z) != nrow(d)) stop("target must be a column name or a vector with one value per row", call. = FALSE)
  z <- as.integer(as.logical(z))
  if (anyNA(z) || length(unique(z)) != 2) stop("target must split the rows into target (1) and external (0)", call. = FALSE)
  bad <- setdiff(methods, c("ps", "ebal"))
  if (length(bad)) stop("ess_check uses only 'ps' and 'ebal' (outcome-free methods)", call. = FALSE)
  d$.z <- z
  if (impute) d <- .impute(d, covariates, if (is.null(source)) z else d[[source]])
  x <- .usable(d, covariates)
  n_ext <- sum(z == 0)
  res <- lapply(methods, function(m) {
    w <- .weights(d, x, m)
    if (is.null(w)) return(data.frame(method = m, n_external = n_ext, ess = NA, ess_fraction = NA,
                                      max_smd = NA, flag = "weights not estimable"))
    e <- .ess(w[z == 0])
    data.frame(method = m, n_external = n_ext, ess = round(e, 1), ess_fraction = round(e / n_ext, 3),
               max_smd = round(max(abs(.wsmd(d, w, x))), 3),
               flag = if (e < min_ess) "below minimum" else if (e / n_ext < 0.25) "under 25% of external n" else "")
  })
  out <- do.call(rbind, res)
  unadj <- max(abs(.wsmd(d, rep(1, nrow(d)), x)))
  structure(out, class = c("ecv_ess", "data.frame"), unadjusted_max_smd = unadj, min_ess = min_ess)
}

print.ecv_ess <- function(x, ...) {
  cat("Effective sample size of the external patients after weighting (no outcomes used)\n")
  cat(sprintf("Unadjusted max |SMD| = %.3f; minimum ESS = %g\n", attr(x, "unadjusted_max_smd"), attr(x, "min_ess")))
  cat("A low ESS marks poor overlap: estimates from different methods are then likely to disagree.\n\n")
  print.data.frame(x, row.names = FALSE)
  invisible(x)
}
