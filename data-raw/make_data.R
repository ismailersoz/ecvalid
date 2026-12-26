# ecvalid 0.1.0 - simulated example data (no real patient data)
set.seed(20261226)
sim_arm <- function(n, mu_age, p_ecog, mu_hgb, p_liver, base = 0.06, hr = 1, alp_shift = 0) {
  age <- round(rnorm(n, mu_age, 9)); ecog <- rbinom(n, 1, p_ecog)
  hgb <- round(rnorm(n, mu_hgb, 14)); liver <- rbinom(n, 1, p_liver)
  log_alp <- rnorm(n, 5 + 0.4 * liver, 0.5)
  lp <- 0.02 * (age - 65) + 0.45 * ecog - 0.015 * (hgb - 125) + 0.5 * (log_alp - 5)
  t <- rexp(n, base * hr * exp(lp)); c <- runif(n, 6, 36)
  data.frame(age = age, ecog = ecog, hgb = hgb, liver = liver,
             log_alp = round(log_alp + alp_shift, 3),
             time = round(pmin(t, c), 2), event = as.integer(t <= c))
}
a <- sim_arm(300, 66, 0.35, 124, 0.30); a$trial <- "A"
b <- sim_arm(350, 69, 0.50, 120, 0.40); b$trial <- "B"
c <- sim_arm(280, 63, 0.30, 128, 0.25); c$trial <- "C"
d <- sim_arm(320, 67, 0.45, 122, 0.35, alp_shift = 0.4); d$trial <- "D"
ecv_trials <- rbind(a, b, c, d)[, c("trial", "time", "event", "age", "ecog", "hgb", "liver", "log_alp")]
ecv_trials$hgb[sample(nrow(ecv_trials), 40)] <- NA
ct <- sim_arm(250, 64, 0.35, 126, 0.30); ct$group <- "control"
tr <- sim_arm(250, 64, 0.35, 126, 0.30, hr = 0.75); tr$group <- "treated"
ex <- sim_arm(400, 68, 0.50, 121, 0.40); ex$group <- "external"
ecv_twoarm <- rbind(ct, tr, ex)[, c("group", "time", "event", "age", "ecog", "hgb", "liver", "log_alp")]
save(ecv_trials, file = "data/ecv_trials.rda", compress = "xz")
save(ecv_twoarm, file = "data/ecv_twoarm.rda", compress = "xz")
