# Validation of estimate_2in1() by patient-level simulation:
#   - overall bias of the naive estimate against equation (4) of Li et al.
#     (2021) (same endpoint);
#   - overall mean bias of the mean unbiased estimate (zero);
#   - overall median bias of the median unbiased estimate (zero);
#   - coverage of the 95% intervals of the median unbiased estimate
#     (overall) and of the conditional bias adjusted estimates (conditional
#     on each path), which should be close to 0.95.
# Verdict PASS when the difference is within 4 Monte Carlo standard errors
# (for coverage, of a proportion with p = 0.95; for the median, of the
# sample median of a normal variable).
#
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_estimators.R")   # about 2 minutes

TAMPER <- FALSE  # TRUE adds 0.02 to the simulated summaries (must FAIL)
NSIM <- 20000
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

run <- function(des, label, seed) {
  sim <- simulate_2in1(des, nsim = NSIM, seed = seed)
  th <- des$y$theta
  est <- t(vapply(seq_len(nrow(sim)), function(i) {
    s <- sim[i, ]
    k <- if (s$expand) 3L else 2L
    fin <- if (s$expand) s$theta_z else s$theta_y
    xf <- if (s$expand) s$theta_x3 else s$theta_x2
    xs2 <- (des$n[k] * xf - des$n[1] * s$theta_x) / (des$n[k] - des$n[1])
    e <- estimate_2in1(des, theta_x = s$theta_x, theta_final = fin,
                       theta_u = s$theta_u, theta_x_final = xf,
                       theta_x_stage2 = xs2)
    c(e$estimate, e$lower, e$upper)
  }, numeric(15)))
  colnames(est) <- paste(rep(c("est", "lo", "up"), each = 5),
                         c("naive", "mean", "median", "cba_all", "cba_s2"),
                         sep = "_")
  cover <- function(m, idx) {
    mean(est[idx, paste0("lo_", m)] <= th & est[idx, paste0("up_", m)] >= th)
  }
  bump <- if (TAMPER) 0.02 else 0
  sd_n <- stats::sd(est[, "est_naive"])
  out <- list()
  addrow <- function(item, target, value, se) {
    value <- value + bump
    out[[length(out) + 1L]] <<- data.frame(
      design = label, item = item, target = target, simulation = value,
      mc_se = se, difference = value - target,
      verdict = if (abs(value - target) <= 4 * se) "PASS" else "FAIL")
  }
  if (des$same[["xy"]]) {
    i1 <- des$info[["x"]]
    n_k <- .info(des$y, des$n[2:3], des$allocation)
    li4 <- (1 / n_k[2] - 1 / n_k[1]) * sqrt(i1) *
      stats::dnorm(des$cutpoint_z - sqrt(i1) * th)
    addrow("naive: overall bias vs Li et al. (2021) eq. (4)", li4,
           mean(est[, "est_naive"]) - th, sd_n / sqrt(NSIM))
  }
  addrow("mean_unbiased: overall bias", 0, mean(est[, "est_mean"]) - th,
         stats::sd(est[, "est_mean"]) / sqrt(NSIM))
  addrow("median_unbiased: overall median bias", 0,
         stats::median(est[, "est_median"]) - th,
         1.2533 * stats::sd(est[, "est_median"]) / sqrt(NSIM))
  se_p <- function(m) sqrt(0.95 * 0.05 / m)
  addrow("median_unbiased: overall coverage", 0.95,
         cover("median", seq_len(NSIM)), se_p(NSIM))
  for (path in c("phase2", "phase3")) {
    idx <- which(if (path == "phase3") sim$expand else !sim$expand)
    for (m in c("cba_all", "cba_s2")) {
      addrow(sprintf("%s: coverage given %s", m, path), 0.95,
             cover(m, idx), se_p(length(idx)))
    }
  }
  do.call(rbind, out)
}
res <- rbind(
  run(design_2in1(y = endpoint_continuous(delta = 0.3),
                  n = c(100, 200, 600), cutpoint = 1.5), "same endpoint", 11),
  run(design_2in1(y = endpoint_continuous(delta = 0.4),
                  x = endpoint_continuous(delta = 0.5),
                  n = c(100, 200, 600), cutpoint = 1.645,
                  endpoint_corr = c(xy = 0.5)), "different X", 12)
)
utils::write.csv(res, file.path(out_dir, "validate_estimators.csv"),
                 row.names = FALSE)
print(res[c("design", "item", "verdict")])
