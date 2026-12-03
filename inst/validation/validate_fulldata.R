# Validation of fulldata_2in1() (full data strategy of Bai and Deng (2023),
# Statistics in Biopharmaceutical Research, doi:10.1080/19466315.2022.2108134):
#   (a) against an independent Python simulation of the whole trial
#       (400,000 trials; per-arm least squares on the 30 patients per arm
#       with both endpoints, fitted final endpoint for the other 15, final
#       tests with the known standard deviation) for the setting of Section
#       3 of the article: probability of expansion and of rejection on each
#       path, PASS within 4 standard errors of the difference;
#   (b) with n_final = n[1] there are no "pipeline" patients and the
#       decision statistic is the observed effect of the final endpoint, so
#       the probabilities must equal the normal theory of oc_2in1() for the
#       design with X the same endpoint as Y (PASS within 4 Monte Carlo
#       standard errors).
#
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_fulldata.R")   # a few seconds

TAMPER <- FALSE  # TRUE moves each package value across its tolerance (the
                 # checks must FAIL)
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rows <- list()
add_eq <- function(source, item, reference, package, tol) {
  if (TAMPER) package <- package + 10 * tol
  rows[[length(rows) + 1L]] <<- data.frame(
    source = source, item = item, reference = reference, package = package,
    difference = package - reference, tolerance = tol,
    verdict = if (abs(package - reference) <= tol) "PASS" else "FAIL")
}
se <- function(p, n) sqrt(p * (1 - p) / n)
bai <- function(delta_y, delta_x) {
  design_2in1(y = endpoint_continuous(delta = delta_y),
              x = endpoint_continuous(delta = delta_x),
              n = c(90, 120, 200), cutpoint = 0.3, alpha = c(0.15, 0.05),
              endpoint_corr = c(xy = 0.6), cutpoint_scale = "effect")
}

# (a) Against an independent Python simulation ----------------------------
# Columns: probability of expansion, rejection on the Phase 2 path,
# rejection on the Phase 3 path (400,000 trials, seed 20261203)
py <- list(
  alt = rbind("0.28" = c(0.6897375, 0.20538, 0.655675),
              "0.3" = c(0.6595775, 0.2323425, 0.6294825)),
  null = rbind("0.28" = c(0.1243975, 0.0750025, 0.0258275),
               "0.3" = c(0.108475, 0.0814075, 0.024)))
nsim <- 2e5
cols <- c("prob_expand", "power_phase2", "power_phase3")
for (h in names(py)) {
  des <- if (h == "alt") bai(0.4, 0.3) else bai(0, 0)
  fd <- fulldata_2in1(des, n_final = 60, cutpoint = c(0.28, 0.3),
                      nsim = nsim, seed = if (h == "alt") 11 else 12)
  for (j in 1:2) {
    for (k in seq_along(cols)) {
      ref <- py[[h]][j, k]
      pkg <- fd$results[[cols[k]]][j]
      add_eq("Against an independent Python simulation",
             sprintf("%s, cutoff %s, %s", h, rownames(py[[h]])[j], cols[k]),
             ref, pkg, 4 * sqrt(se(ref, 4e5)^2 + se(pkg, nsim)^2))
    }
  }
}

# (b) No pipeline patients: normal theory of the design with X = Y -------
for (dl in c(0, 0.4)) {
  same <- design_2in1(y = endpoint_continuous(delta = dl),
                      n = c(90, 120, 200), cutpoint = 0.3,
                      alpha = c(0.15, 0.05), cutpoint_scale = "effect")
  on <- oc_2in1(same)
  fd <- fulldata_2in1(bai(dl, 0.3), n_final = 90, cutpoint = 0.3,
                      nsim = nsim, seed = 20 + 10 * dl)
  for (k in seq_along(cols)) {
    ref <- on[[cols[k]]]
    add_eq("No pipeline patients against the normal theory",
           sprintf("effect %s, %s", format(dl), cols[k]), ref,
           fd$results[[cols[k]]], 4 * se(ref, nsim))
  }
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "validate_fulldata.csv"),
                 row.names = FALSE)
print(table(res$verdict))
