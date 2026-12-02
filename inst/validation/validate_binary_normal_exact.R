# Validation: operating characteristics for a binary endpoint by three
# routes, the exact calculation (oc_2in1(method = "exact"), unpooled Wald
# test), patient-level simulation (simulate_2in1()) and the normal
# approximation (oc_2in1(method = "normal")).
#
# Exact against simulation: the simulated trials are classified with the
# rules of the exact calculation (expansion when the observed difference in
# proportions on the interim patients is at least the cutpoint on the effect
# scale; unpooled Wald statistics at the final analyses). PASS when the
# difference is within 4 Monte Carlo standard errors. The simulation sets the
# statistic to zero when the unpooled variance is zero, whereas the exact
# calculation rejects when all treated patients respond and no control
# patient does; the probability of such tables is below 1e-15 here.
#
# Normal approximation against exact: the normal approximation treats the
# variances as known, so it is not expected to agree exactly; the
# differences are reported (INFO) for sample sizes n and 4n.
#
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_binary_normal_exact.R")   # under 1 minute

TAMPER <- FALSE  # TRUE adds 0.02 to the exact values (the check must FAIL)
NSIM <- 20000
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

scen <- data.frame(
  name = c("null_n", "alt_n", "null_4n", "alt_4n", "alt_unbalanced"),
  p_trt = c(0.25, 0.40, 0.25, 0.40, 0.40),
  mult = c(1, 1, 4, 4, 1),
  allocation = c(0.5, 0.5, 0.5, 0.5, 2 / 3))
rows <- list()
quantities <- c("prob_expand", "power_phase2", "power_phase3", "power")
for (k in seq_len(nrow(scen))) {
  s <- scen[k, ]
  base_n <- if (s$allocation == 0.5) c(80, 160, 400) else c(90, 180, 450)
  des <- design_2in1(y = endpoint_binary(p_trt = s$p_trt, p_ctl = 0.25),
                     n = base_n * s$mult, cutpoint = 0.05,
                     cutpoint_scale = "effect", alpha = 0.025,
                     allocation = s$allocation)
  ex <- unlist(oc_2in1(des, method = "exact", test = "wald")[quantities])
  nr <- unlist(oc_2in1(des)[quantities])
  sim <- simulate_2in1(des, nsim = NSIM, seed = 100 + k)
  expand <- sim$theta_x >= des$cutpoint_effect - sqrt(.Machine$double.eps)
  reject <- ifelse(expand, sim$z_z > des$crit[2], sim$z_y > des$crit[1])
  sm <- c(prob_expand = mean(expand), power_phase2 = mean(!expand & reject),
          power_phase3 = mean(expand & reject), power = mean(reject))
  if (TAMPER) ex <- ex + 0.02
  for (q in quantities) {
    se <- sqrt(max(ex[[q]] * (1 - ex[[q]]), 1 / NSIM) / NSIM)
    rows[[length(rows) + 1L]] <- data.frame(
      scenario = s$name, n3 = des$n[3], quantity = q,
      comparison = "simulation - exact", exact = ex[[q]], other = sm[[q]],
      difference = sm[[q]] - ex[[q]], mc_se = se,
      verdict = if (abs(sm[[q]] - ex[[q]]) <= 4 * se) "PASS" else "FAIL")
    rows[[length(rows) + 1L]] <- data.frame(
      scenario = s$name, n3 = des$n[3], quantity = q,
      comparison = "normal - exact", exact = ex[[q]], other = nr[[q]],
      difference = nr[[q]] - ex[[q]], mc_se = NA_real_, verdict = "INFO")
  }
}
res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "validate_binary_normal_exact.csv"),
                 row.names = FALSE)
print(table(res$verdict))
