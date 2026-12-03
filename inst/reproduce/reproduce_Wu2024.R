# Reproduction of Wu and Lin (2024), Journal of Biopharmaceutical
# Statistics (An adaptive seamless 2-in-1 design with biomarker-driven
# subgroup enrichment, doi:10.1080/10543406.2024.2341683): Table 1 (Cmin),
# the numerical example of Section 3 and Table 3 (null scenario).
#
# The design has four paths (paths_enrich()): Phase 2 in the full
# population (YF) or in the subgroup (YS) when XF < c, and Phase 3 in the
# full population (ZF) or in the subgroup (ZS) when XF >= c, the subgroup
# being chosen when XS >= d. Each path tests its statistic at
# qnorm(0.975). The correlations are those of equations (2) to (4) with
# subgroup fraction tau, interim information fraction t and patient-level
# correlations rho_XY and rho_XZ; corr_2in1() gives them from the numbers
# of patients except corr(XF, ZS) = rho_XZ sqrt(tau t), which is given.
#
# Table 1: Cmin of equation (8), the smallest c at which the type I error
# rate maximized over d >= c does not exceed 0.025 (cmin_2in1() with
# free = "XS"). The article does not state how Cmin was searched; the
# computed values differ from the published ones by up to 0.006 after
# rounding, so a value is PASS when it differs from the published one by
# at most 0.01 (one unit of the last published digit). A cell is "-" in
# the article when condition (8), rho_XY sqrt(tau) >= rho_XZ sqrt(t), does
# not hold; such a cell is PASS when the condition fails and the type I
# error rate maximized over d >= c is above 0.025 at c = 4 (no Cmin). Two
# cells are "-" although the condition holds with equality; there the
# maximum equals 0.025 for all large c and Cmin exists (EXPLAINED).
#
# Section 3: the example rho_XY = 0.5, rho_XZ = 0.4, t = 0.5, tau = 0.5
# gives Cmin = -0.49 (the cell of Table 1), and an ORR of 0.4 versus 0.2
# with 200 interim patients gives c = 3.16 (unpooled variance).
#
# Table 3: 100,000 simulated trials with binary X and time-to-event Y and
# Z; tau = 0.5, rho_XY = 0.7, rho_XZ = 0.5 and Cmin = 0.03. The
# information fraction is not stated; t = 0.7 is the column of Table 1
# with Cmin = 0.03 (back-solved). The probabilities of the four decisions
# depend on tau only. The package gives the normal approximation, and the
# values are given for information (INFO), except the row (3.16, 3.16):
# its published probabilities 0.67%, 0.69% and 0.10% are ten times the
# simulated ones (the row adds up to 101.31%), which is EXPLAINED.
#
# Values registered in inst/validation/explained.csv are EXPLAINED when the
# package agrees with the independent reference value given there (within
# 'tol' below) and the published numbers satisfy the condition of the
# explanation (checked below); otherwise they FAIL.
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Wu2024.R")   # about 4 minutes

TAMPER <- FALSE  # TRUE moves every value across its tolerance (must FAIL)
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"))
explained <- explained[explained$script == "reproduce_Wu2024.R", ]
rows <- list()
# 'tol' is the tolerance for PASS; 'ref_tol' the tolerance for agreement
# with the reference value of an explanation; 'why' is TRUE when the
# published numbers satisfy the condition of the explanation
add <- function(item, published, package, tol, ref_tol = 1e-10,
                why = FALSE) {
  if (TAMPER) package <- package + 2 * max(tol, 0, na.rm = TRUE) +
    2 * ref_tol
  d <- package - published
  verdict <- if (!is.na(d) && !is.na(tol) && abs(d) <= tol + 1e-9) "PASS" else
    "FAIL"
  if (item %in% explained$item) {
    ref <- explained$reference[explained$item == item]
    verdict <- if (abs(package - ref) <= ref_tol && why) "EXPLAINED" else
      "FAIL"
  }
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = published, package = package,
    difference = d, tolerance = tol, verdict = verdict)
}
add_info <- function(item, published, package) {
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = published, package = package,
    difference = package - published, tolerance = NA_real_,
    verdict = "INFO")
}
# A cell published as "-": PASS when there is no Cmin (condition fails and
# the maximized type I error rate exceeds 0.025 at c = 4)
add_none <- function(item, cond, max_type1_at_4) {
  ok <- !cond && max_type1_at_4 > 0.025
  if (TAMPER) ok <- !ok
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = NA_real_, package = max_type1_at_4,
    difference = NA_real_, tolerance = NA_real_,
    verdict = if (ok) "PASS" else "FAIL")
}

b <- qnorm(0.975)
wu_design <- function(tau, t, rho_xz, rho_xy, c = 0, d = c) {
  R <- corr_2in1(data.frame(name = c("XF", "XS", "YF", "YS", "ZF", "ZS"),
                            endpoint = rep(c("X", "Y", "Z"), each = 2),
                            info = c(t, t * tau, t, t * tau, 1, tau)),
                 endpoint_corr = c(X.Y = rho_xy, X.Z = rho_xz),
                 given = c(XF.ZS = rho_xz * sqrt(tau * t)))
  design_kin1(R, paths_enrich(c, d, tests = list(
    phase2_full = c(YF = b), phase2_sub = c(YS = b),
    phase3_full = c(ZF = b), phase3_sub = c(ZS = b))))
}

# Table 1 ---------------------------------------------------------------
settings <- list(c(tau = 0.3, t = 0.5), c(tau = 0.5, t = 0.5),
                 c(tau = 0.5, t = 0.7))
rho_xz <- c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8)
rho_xy <- c(0.5, 0.7, 0.9)
# Rows rho_XZ, columns rho_XY; NA for "-"
tab1 <- list(
  rbind(c(-1.11, -1.18, -1.23), c(-0.57, -0.75, -0.83), c(NA, -0.32, -0.45),
        c(NA, 0.19, -0.05), c(NA, NA, 0.42), c(NA, NA, NA), c(NA, NA, NA)),
  rbind(c(-1.39, -1.42, -1.42), c(-0.96, -1.04, -1.05),
        c(-0.49, -0.68, -0.72), c(NA, -0.33, -0.41), c(NA, -0.06, -0.09),
        c(NA, NA, 0.26), c(NA, NA, 0.65)),
  rbind(c(-1.23, -1.27, -1.28), c(-0.71, -0.84, -0.87),
        c(-0.01, -0.43, -0.49), c(NA, 0.03, -0.11), c(NA, NA, 0.29),
        c(NA, NA, 0.77), c(NA, NA, NA)))
# Cells published as "-" although condition (8) holds with equality
explain_none <- c("tau = 0.5, t = 0.5, rho_XZ = 0.5, rho_XY = 0.5",
                  "tau = 0.5, t = 0.5, rho_XZ = 0.7, rho_XY = 0.7")
for (s in seq_along(settings)) {
  tau <- settings[[s]][["tau"]]
  t <- settings[[s]][["t"]]
  for (i in seq_along(rho_xz)) {
    for (j in seq_along(rho_xy)) {
      lab <- sprintf("tau = %.1f, t = %.1f, rho_XZ = %.1f, rho_XY = %.1f",
                     tau, t, rho_xz[i], rho_xy[j])
      item <- paste0("Table 1, ", lab)
      des <- wu_design(tau, t, rho_xz[i], rho_xy[j])
      cond <- rho_xy[j] * sqrt(tau) >= rho_xz[i] * sqrt(t) - 1e-12
      pub <- tab1[[s]][i, j]
      cm <- tryCatch(cmin_2in1(des, interval = c(-3, 4), free = "XS"),
                     error = function(e) NA_real_)
      if (!is.na(pub) && item %in% explained$item) {
        # Explained when the type I error rate maximized over d >= c
        # exceeds 0.025 at the published value and the published value is
        # the computed one with the opposite sign (to rounding)
        h_pub <- .cmin_kin1(des, free = "XS")(pub)
        add(item, pub, cm, 0.01, ref_tol = 1e-4,
            why = h_pub > 0.025 + 1e-4 && abs(-pub - cm) <= 0.01)
      } else if (!is.na(pub)) {
        add(item, pub, cm, 0.01)
      } else if (lab %in% explain_none) {
        # Explained when the condition holds with equality (to rounding)
        add(item, NA_real_, cm, 0.01, ref_tol = 1e-4,
            why = abs(rho_xy[j] * sqrt(tau) - rho_xz[i] * sqrt(t)) < 1e-12)
      } else {
        h4 <- .cmin_kin1(des, free = "XS")(4)
        add_none(item, cond, h4)
      }
    }
  }
}

# Section 3 ---------------------------------------------------------------
des <- wu_design(0.5, 0.5, 0.4, 0.5)
add("Section 3, Cmin for rho_XY = 0.5, rho_XZ = 0.4, t = 0.5, tau = 0.5",
    -0.49, cmin_2in1(des, interval = c(-3, 4), free = "XS"), 0.01)
p_t <- 0.4
p_c <- 0.2
add("Section 3, c = 3.16 (ORR 0.4 versus 0.2, 100 patients per arm)", 3.16,
    (p_t - p_c) / sqrt(p_t * (1 - p_t) / 100 + p_c * (1 - p_c) / 100),
    0.005)

# Table 3 ---------------------------------------------------------------
tab3 <- rbind(c(0.03, 0.05, 0.3908, 0.1219, 0.1291, 0.3583, 0.0251),
              c(0.9, 0.9, 0.7374, 0.0802, 0.0814, 0.1010, 0.0241),
              c(3.16, 3.16, 0.9985, 0.0067, 0.0069, 0.0010, 0.0246))
colnames(tab3) <- c("c", "d", "phase2_full", "phase2_sub", "phase3_full",
                    "phase3_sub", "type1")
for (r in seq_len(nrow(tab3))) {
  des <- wu_design(0.5, 0.7, 0.5, 0.7, c = tab3[r, "c"], d = tab3[r, "d"])
  oc <- oc_2in1(des, theta = c(XF = 0, XS = 0, YF = 0, YS = 0, ZF = 0,
                               ZS = 0))
  lab <- sprintf("Table 3, (c, d) = (%s, %s)", format(tab3[r, "c"]),
                 format(tab3[r, "d"]))
  row_sum <- sum(tab3[r, 3:6])
  for (k in c("phase2_full", "phase2_sub", "phase3_full", "phase3_sub")) {
    pk <- oc$paths$prob[oc$paths$path == k]
    item <- paste0(lab, ", ", k)
    if (item %in% explained$item) {
      # The published value divided by 10 agrees with the package within 4
      # simulation standard errors, and the published row exceeds 100%
      se <- sqrt(pk * (1 - pk) / 1e5)
      add(item, tab3[r, k], pk, NA_real_, ref_tol = 1e-10,
          why = abs(tab3[r, k] / 10 - pk) <= 4 * se + 5e-6 &&
            row_sum > 1.005)
    } else {
      add_info(item, tab3[r, k], pk)
    }
  }
  add_info(paste0(lab, ", type I error rate"), tab3[r, "type1"],
           type1_2in1(des)$type1)
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "reproduce_Wu2024.csv"),
                 row.names = FALSE)
print(table(res$verdict))
