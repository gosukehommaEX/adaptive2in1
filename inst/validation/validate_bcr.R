# Validation of bcr_2in1() (benefit-cost ratio of Sun, Li, Chen and Zhao
# (2020), Statistics in Biopharmaceutical Research,
# doi:10.1080/19466315.2019.1665578, Section 4) against an independent
# Python implementation (bivariate normal probabilities by adaptive
# quadrature with scipy.integrate.quad, maximization with
# scipy.optimize.minimize_scalar):
#   (a) the benefit-cost ratio and the probability of a negative Phase 3
#       result at five cutpoints, with corr(X, Z) = 0 and 0.3: PASS within
#       1e-9 (relative 1e-6 for the ratio);
#   (b) the optimal cutpoint and the maximal ratio for the six settings of
#       Table 2 (corr(X, Z) = 0): PASS within 1e-5 (cutpoint) and relative
#       1e-8 (ratio).
#
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_bcr.R")   # a few seconds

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
sun <- function(p_trt, hr, rxz) {
  design_2in1(y = endpoint_binary(p_trt = p_trt, p_ctl = 0.3),
              z = endpoint_tte(hr = hr), n = c(80, 240, 460),
              cutpoint = 0.1, cutpoint_scale = "effect",
              stat_corr = c(xy = sqrt(80 / 240), xz = rxz))
}

# (a) Ratio and probability of a negative Phase 3 ------------------------
cuts <- c(0, 0.05, 0.1, 0.15, 0.2)
py_u <- list(
  "0" = c(0.0006504572077761075, 0.0006831669781525797,
          0.0007002320395871632, 0.0006914426855245069,
          0.0006562832130903563),
  "0.3" = c(0.0006542966799559627, 0.0006915040396716061,
            0.0007148673479482508, 0.0007121780974647507,
            0.0006799633361143288))
py_neg <- list(
  "0" = c(0.3993012481186743, 0.3238338621684538, 0.2474328770072689,
          0.18543554843941135, 0.14453744715092887),
  "0.3" = c(0.3912314868258754, 0.3099175009885933, 0.2253079332303023,
            0.15309720672127047, 0.10096279841936096))
for (rxz in names(py_u)) {
  r <- as.numeric(rxz)
  b <- bcr_2in1(list(sun(0.5, 0.74, r), sun(0.3, 1, r)),
                prior = c(0.5, 0.5), cutpoint = cuts)
  for (j in seq_along(cuts)) {
    lab <- sprintf("corr(X, Z) = %s, cutpoint %.2f", rxz, cuts[j])
    add_eq("Ratio against Python", lab, py_u[[rxz]][j],
           b$results$bcr[j], 1e-6 * py_u[[rxz]][j])
    add_eq("Probability of a negative Phase 3 against Python", lab,
           py_neg[[rxz]][j], b$results$prob_negative_phase3[j], 1e-9)
  }
}

# (b) Optimal cutpoints of Table 2 -----------------------------------------
py_opt <- data.frame(
  pi = rep(c(1 / 3, 1 / 2, 2 / 3), each = 2), v3 = rep(c(3, 5), 3),
  cutpoint = c(0.11651117409460908, 0.09934524025391203,
               0.10940926762726154, 0.08828795521255355,
               0.09657699918161804, 0.07093127595424334),
  bcr = c(0.0005172378162447059, 0.0005611072724262376,
          0.0007007174123573794, 0.0007629796195784939,
          0.0008529119084459502, 0.0009334684410871028))
scen <- list(sun(0.5, 0.74, 0), sun(0.3, 1, 0))
for (i in seq_len(nrow(py_opt))) {
  b <- bcr_2in1(scen, prior = c(py_opt$pi[i], 1 - py_opt$pi[i]),
                cutpoint = seq(-0.1, 0.3, by = 0.005),
                value = c(phase2 = 1, phase3 = py_opt$v3[i]))
  lab <- sprintf("P(HR = 0.74) = %.3f, relative value 1:%d", py_opt$pi[i],
                 py_opt$v3[i])
  add_eq("Optimal cutpoint against Python", lab, py_opt$cutpoint[i],
         b$optimum$cutpoint, 1e-5)
  add_eq("Maximal ratio against Python", lab, py_opt$bcr[i],
         b$optimum$bcr, 1e-8 * py_opt$bcr[i])
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "validate_bcr.csv"),
                 row.names = FALSE)
print(table(res$verdict))
