# Validation: exact calculation for binary endpoints (oc_2in1 and type1_2in1
# with method = "exact") against the original implementation,
# adaptive2in1binary::power.2in1.binary() and test.size.2in1.binary()
# (Homma and Yoshida, 2026). The port keeps the rejection regions and the
# summation of the original, so the values must agree to rounding error.
# Verdict PASS when the absolute difference is at most 1e-10.
#
# Requires the adaptive2in1binary package (Rpackage/adaptive2in1binary):
#   devtools::install("../adaptive2in1binary")   # once
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_binary_exact.R")   # about 1 minute

TAMPER <- FALSE  # TRUE adds 1e-6 to the package values (the check must FAIL)
if (!requireNamespace("adaptive2in1binary", quietly = TRUE)) {
  stop("Install adaptive2in1binary first (see the header of this script).")
}
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

tests <- c(chisq = "Chisq", fisher = "Fisher", fisher_midp = "Fisher-midP",
           zpool = "Z-pool", boschloo = "Boschloo")
# Scenarios: Table 2 of Homma and Yoshida (2026) and an unbalanced design
# (r = 2) with different levels at the two final analyses
scen <- data.frame(
  name = c(sprintf("table2_pi1_%.1f_C_%.2f", rep(c(0.1, 0.2, 0.3), each = 3),
                   rep(c(0.15, 0.30, 0.45), 3)), "r2_alpha_0.05_0.025"),
  p1 = c(rep(0.35, 9), 0.5), p2 = c(rep(0.05, 9), 0.3),
  N11 = c(rep(c(7, 13, 19), each = 3), 24),
  N21 = c(rep(c(7, 13, 19), each = 3), 12),
  N12 = c(rep(19, 9), 24), N22 = c(rep(19, 9), 12),
  N13 = c(rep(c(56, 50, 44), each = 3), 56),
  N23 = c(rep(c(56, 50, 44), each = 3), 28),
  cutpoint = c(rep(c(0.15, 0.30, 0.45), 3), 0.1),
  alpha2 = c(rep(0.025, 9), 0.05), alpha3 = 0.025)

rows <- list()
for (k in seq_len(nrow(scen))) {
  s <- scen[k, ]
  n <- c(s$N11 + s$N21, s$N11 + s$N21 + s$N12 + s$N22,
         s$N11 + s$N21 + s$N13 + s$N23)
  des <- design_2in1(y = endpoint_binary(p_trt = s$p1, p_ctl = s$p2),
                     n = n, cutpoint = s$cutpoint, cutpoint_scale = "effect",
                     allocation = s$N11 / (s$N11 + s$N21),
                     alpha = c(s$alpha2, s$alpha3))
  orig <- as.data.frame(adaptive2in1binary::power.2in1.binary(
    s$p1, s$p2, s$N11, s$N21, s$N12, s$N22, s$N13, s$N23, s$cutpoint,
    s$alpha2, s$alpha3))
  orig_size <- as.data.frame(adaptive2in1binary::test.size.2in1.binary(
    s$N11, s$N21, s$N12, s$N22, s$N13, s$N23, s$cutpoint, s$alpha2,
    s$alpha3))
  for (tst in names(tests)) {
    o <- orig[as.character(orig$Test) == tests[[tst]], ]
    oc <- oc_2in1(des, method = "exact", test = tst)
    t1 <- type1_2in1(des, method = "exact", test = tst)
    pkg <- c(prob_expand = oc[["prob_expand"]],
             power_phase2 = oc[["power_phase2"]],
             power_phase3 = oc[["power_phase3"]], power = oc[["power"]],
             expected_n = oc[["expected_n"]], test_size = t1[["max_type1"]])
    ref <- c(o$Go.prob, o$Power.2, o$Power.3, o$Power.Total, o$ESS,
             orig_size$Test.size[as.character(orig_size$Test) ==
                                    tests[[tst]]])
    if (TAMPER) pkg <- pkg + 1e-6
    d <- pkg - ref
    rows[[length(rows) + 1L]] <- data.frame(
      scenario = s$name, test = tst, quantity = names(pkg),
      adaptive2in1binary = ref, package = unname(pkg),
      difference = unname(d),
      verdict = ifelse(abs(d) <= 1e-10, "PASS", "FAIL"))
  }
}
res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "validate_binary_exact.csv"),
                 row.names = FALSE)
print(table(res$verdict))
