# Validation of designs with subgroup enrichment (paths_enrich()) and of the
# biomarker adaptive design of Chen, Sun and Zhang (2023):
#   (a) the correlation matrix from corr_2in1() (with corr(XF, ZS) given)
#       against equations (2) to (4) of Wu and Lin (2024), Journal of
#       Biopharmaceutical Statistics (An adaptive seamless 2-in-1 design
#       with biomarker-driven subgroup enrichment,
#       doi:10.1080/10543406.2024.2341683), written out in this script;
#   (b) the probabilities of the paths and of rejection from
#       oc_2in1(method = "normal") against simulation of the statistics
#       (oc_2in1(method = "simulation"), 200,000 draws per path), PASS
#       within 4 Monte Carlo standard errors;
#   (c) the statement of Wu and Lin (2024, Appendix): when rho_XY sqrt(tau)
#       >= rho_XZ sqrt(t) and d = c, the type I error rate is at most 0.025
#       for every c (on the parameters of Table 1 and c from -3 to 3);
#   (d) the statement of Chen, Sun and Zhang (2023), Contemporary Clinical
#       Trials Communications (A promising biomarker adaptive Phase 2/3
#       design - Explained and expanded, doi:10.1016/j.conctc.2023.101229):
#       with rho_XY >= rho_XZ >= 0, the design that stays in Phase 2 (Y at
#       alpha) when X < C1, expands to Phase 3 in the biomarker population
#       (Z1 at alpha) when C1 <= X < C2, and expands to the broader
#       population (Z1+ at alpha1 or Z2 at alpha2, Bonferroni alpha1 +
#       alpha2 = alpha) when X >= C2, has a type I error rate (maximized
#       over the mean of X) of at most alpha = 0.025.
#
# In (d) the article gives no sample sizes; the check uses 100 Phase 2
# patients (X and Y), 300 patients for Z1, 400 for Z1+ (including the
# Phase 2 patients) and 800 for Z2 (excluding the Phase 2 patients, as in
# the article), so that corr(X, Z2) = 0 and corr(Z1+, Z2) = 300 /
# sqrt(400 * 800). The statement is also checked with alpha1 and alpha2
# such that Pr(Z1+ >= z(alpha1) or Z2 >= z(alpha2)) = alpha (alpha1 =
# alpha2, using the correlation; the article says the bound "generally
# holds" in this case).
#
# A value is at most a bound within LE_TOL = 1e-9.
#
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_enrich.R")   # about a minute

TAMPER <- FALSE  # TRUE moves each package value across its bound (the
                 # checks must FAIL)
LE_TOL <- 1e-9
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
za <- stats::qnorm(0.975)
rows <- list()
row <- function(source, item, reference, package, tol, verdict) {
  rows[[length(rows) + 1L]] <<- data.frame(
    source = source, item = item, reference = reference, package = package,
    difference = package - reference, tolerance = tol, verdict = verdict)
}
add_eq <- function(source, item, reference, package, tol) {
  if (TAMPER) package <- package + 10 * tol
  row(source, item, reference, package, tol,
      if (abs(package - reference) <= tol) "PASS" else "FAIL")
}
add_le <- function(source, item, bound, package) {
  if (TAMPER) package <- max(package, bound) + 0.01
  row(source, item, bound, package, LE_TOL,
      if (package <= bound + LE_TOL) "PASS" else "FAIL")
}

wu_design <- function(tau, t, rho_xz, rho_xy, c = 0, d = c) {
  R <- corr_2in1(data.frame(name = c("XF", "XS", "YF", "YS", "ZF", "ZS"),
                            endpoint = rep(c("X", "Y", "Z"), each = 2),
                            info = c(t, t * tau, t, t * tau, 1, tau)),
                 endpoint_corr = c(X.Y = rho_xy, X.Z = rho_xz),
                 given = c(XF.ZS = rho_xz * sqrt(tau * t)))
  design_kin1(R, paths_enrich(c, d, tests = list(
    phase2_full = c(YF = za), phase2_sub = c(YS = za),
    phase3_full = c(ZF = za), phase3_sub = c(ZS = za))))
}

# (a) Correlation matrix ------------------------------------------------
wu_corr <- function(tau, t, rho_xz, rho_xy) {
  s <- c("XF", "XS", "YF", "YS", "ZF", "ZS")
  R <- diag(6)
  dimnames(R) <- list(s, s)
  set <- function(a, b, v) R[a, b] <<- R[b, a] <<- v
  set("XS", "XF", sqrt(tau))
  set("YS", "YF", sqrt(tau))
  set("ZS", "ZF", sqrt(tau))
  set("XS", "YS", rho_xy)
  set("XF", "YF", rho_xy)
  set("XS", "YF", sqrt(tau) * rho_xy)
  set("XF", "YS", sqrt(tau) * rho_xy)
  set("XS", "ZS", rho_xz * sqrt(t))
  set("XF", "ZF", rho_xz * sqrt(t))
  set("XS", "ZF", rho_xz * sqrt(tau * t))
  set("XF", "ZS", rho_xz * sqrt(tau * t))
  R
}
pairs <- rbind(c("XS", "XF"), c("XS", "YS"), c("XF", "YF"), c("XS", "YF"),
               c("XF", "YS"), c("XS", "ZS"), c("XF", "ZF"), c("XS", "ZF"),
               c("XF", "ZS"))
for (p in list(c(0.3, 0.5, 0.4, 0.7), c(0.5, 0.7, 0.5, 0.7),
               c(0.5, 0.5, 0.8, 0.9))) {
  Rp <- wu_design(p[1], p[2], p[3], p[4])$corr
  Rw <- wu_corr(p[1], p[2], p[3], p[4])
  for (k in seq_len(nrow(pairs))) {
    add_eq("Wu and Lin (2024), equations (2)-(4)",
           sprintf("tau = %.1f, t = %.1f, rho_XZ = %.1f, rho_XY = %.1f, %s",
                   p[1], p[2], p[3], p[4],
                   paste(pairs[k, ], collapse = "-")),
           Rw[pairs[k, 1], pairs[k, 2]], Rp[pairs[k, 1], pairs[k, 2]],
           1e-12)
  }
}

# (b) Normal approximation against simulation ---------------------------
cases <- list(
  list(p = c(0.5, 0.7, 0.5, 0.7), c = 0.03, d = 0.05,
       theta = c(XF = 0, XS = 0, YF = 0, YS = 0, ZF = 0, ZS = 0)),
  list(p = c(0.3, 0.5, 0.4, 0.9), c = 0.5, d = c(1, 1.5),
       theta = c(XF = 1, XS = 1.5, YF = 1.5, YS = 2, ZF = 2.5, ZS = 3)),
  list(p = c(0.5, 0.5, 0.6, 0.7), c = -0.5, d = Inf,
       theta = c(XF = 0.5, XS = 0, YF = 1, YS = 0, ZF = 2, ZS = 1)))
for (i in seq_along(cases)) {
  cs <- cases[[i]]
  des <- wu_design(cs$p[1], cs$p[2], cs$p[3], cs$p[4], c = cs$c, d = cs$d)
  on <- oc_2in1(des, theta = cs$theta)
  os <- oc_2in1(des, theta = cs$theta, method = "simulation", nsim = 2e5,
                seed = 2024 + i)
  for (k in seq_len(nrow(on$paths))) {
    for (v in c("prob", "reject")) {
      se <- os$mc_se$paths[[v]][k]
      add_eq("Normal approximation against simulation",
             sprintf("case %d, %s, %s", i, on$paths$path[k], v),
             os$paths[[v]][k], on$paths[[v]][k], max(4 * se, 1e-6))
    }
  }
}

# (c) Wu and Lin (2024): d = c controls the type I error rate -------------
grid_c <- seq(-3, 3, by = 0.5)
for (p in list(c(0.3, 0.5, 0.2), c(0.3, 0.5, 0.4), c(0.5, 0.5, 0.5),
               c(0.5, 0.7, 0.4), c(0.5, 0.7, 0.8))) {
  for (rxy in c(0.5, 0.7, 0.9)) {
    if (rxy * sqrt(p[1]) < p[3] * sqrt(p[2]) - 1e-12) next
    des <- wu_design(p[1], p[2], p[3], rxy)
    type1 <- .cmin_kin1(des)
    vals <- vapply(grid_c, type1, numeric(1))
    add_le("Wu and Lin (2024), Appendix (d = c)",
           sprintf(paste0("tau = %.1f, t = %.1f, rho_XZ = %.1f, ",
                          "rho_XY = %.1f, max over c"),
                   p[1], p[2], p[3], rxy), 0.025, max(vals))
  }
}

# (d) Chen, Sun and Zhang (2023) ------------------------------------------
chen_design <- function(rxy, rxz, c1, c2, a1, a2) {
  R <- corr_2in1(data.frame(name = c("X", "Y", "Z1", "Z1p", "Z2"),
                            endpoint = c("X", "Y", "Z", "Z", "Z"),
                            info = c(100, 100, 300, 400, 800)),
                 endpoint_corr = c(X.Y = rxy, X.Z = rxz),
                 given = c(X.Z2 = 0, Z1p.Z2 = 300 / sqrt(400 * 800)))
  design_kin1(R, list(
    phase2 = path_kin1(list(X = c(-Inf, c1)), tests = c(Y = za)),
    phase3 = path_kin1(list(X = c(c1, c2)), tests = c(Z1 = za)),
    broader = path_kin1(list(X = c(c2, Inf)),
                        tests = c(Z1p = stats::qnorm(1 - a1),
                                  Z2 = stats::qnorm(1 - a2)))))
}
# alpha1 = alpha2 with Pr(Z1+ >= z(alpha1) or Z2 >= z(alpha2)) = 0.025
r12 <- 300 / sqrt(400 * 800)
a_eq <- stats::uniroot(function(a) {
  b <- stats::qnorm(1 - a)
  1 - .kin1_orthant(c(b, b), matrix(c(1, r12, r12, 1), 2)) - 0.025
}, c(0.0125, 0.025), tol = 1e-12)$root
for (rxy in c(0.3, 0.6, 0.9)) {
  for (rxz in c(0, 0.3, 0.6, 0.9)) {
    if (rxz > rxy) next
    for (cc in list(c(0, 1), c(0.5, 2), c(1, 1.5))) {
      for (a in list(c(0.0125, 0.0125), c(0.02, 0.005))) {
        des <- chen_design(rxy, rxz, cc[1], cc[2], a[1], a[2])
        add_le("Chen, Sun and Zhang (2023), Bonferroni",
               sprintf(paste0("rho_XY = %.1f, rho_XZ = %.1f, C1 = %.1f, ",
                              "C2 = %.1f, alpha1 = %s, alpha2 = %s"),
                       rxy, rxz, cc[1], cc[2], format(a[1]), format(a[2])),
               0.025, type1_2in1(des)$max_type1)
      }
      des <- chen_design(rxy, rxz, cc[1], cc[2], a_eq, a_eq)
      add_le("Chen, Sun and Zhang (2023), alpha shared with correlation",
               sprintf(paste0("rho_XY = %.1f, rho_XZ = %.1f, C1 = %.1f, ",
                              "C2 = %.1f, alpha1 = alpha2 = %.5f"),
                       rxy, rxz, cc[1], cc[2], a_eq),
               0.025, type1_2in1(des)$max_type1)
    }
  }
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "validate_enrich.csv"),
                 row.names = FALSE)
print(table(res$verdict))
