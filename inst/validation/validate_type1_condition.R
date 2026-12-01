# Validation of the type I error statement of Chen et al. (2018): with the
# same level for both final analyses, the overall type I error rate does not
# exceed alpha for any standardized cutpoint when rho_XY >= rho_XZ, and can
# exceed alpha when rho_XY < rho_XZ. Checked on a grid of correlations and
# standardized cutpoints with type1_2in1().
#
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_type1_condition.R")

TAMPER <- FALSE  # TRUE adds 0.001 to the type I error rates (must FAIL)
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

grid <- expand.grid(rho_xy = seq(0.1, 0.9, by = 0.2),
                    rho_xz = seq(0.1, 0.9, by = 0.2))
rows <- lapply(seq_len(nrow(grid)), function(i) {
  rxy <- grid$rho_xy[i]
  rxz <- grid$rho_xz[i]
  des <- design_2in1(y = endpoint_continuous(delta = 0),
                     x = endpoint_continuous(delta = 0),
                     n = c(100, 200, 400), cutpoint = 0,
                     stat_corr = c(xy = rxy, xz = rxz))
  m <- type1_2in1(des, shift = seq(-4, 4, by = 0.05))$max_type1
  if (TAMPER) m <- m + 0.001
  expected_ok <- rxy >= rxz
  observed_ok <- m <= 0.025 + 1e-9
  data.frame(rho_xy = rxy, rho_xz = rxz, max_type1 = m,
             verdict = if (!expected_ok) "INFO" else
               if (observed_ok) "PASS" else "FAIL")
})
res <- do.call(rbind, rows)
# When rho_XY < rho_XZ, the maximum is reported as INFO: the statement makes
# no claim there. The inflation itself is checked as one more row.
viol <- res[res$verdict == "INFO", ]
res <- rbind(res, data.frame(
  rho_xy = NA, rho_xz = NA, max_type1 = max(viol$max_type1),
  verdict = if (max(viol$max_type1) > 0.025) "PASS" else "FAIL"))
utils::write.csv(res, file.path(out_dir, "validate_type1_condition.csv"),
                 row.names = FALSE)
print(table(res$verdict))
