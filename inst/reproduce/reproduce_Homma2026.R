# Reproduction of Homma and Yoshida (2026), Statistics in Medicine 45:e70349,
# Table 2: power (test size), Go probability and expected sample size (ESS)
# of the 2-in-1 design for mitapivat in pyruvate kinase deficiency, by the
# exact calculation for binary endpoints.
#
# Design of Table 2: p1 = 0.35, p2 = 0.05, N*_{j,3} = 63 per group, r = 1,
# pi2 = 0.3, alpha2 = alpha3 = 0.025, N_{j,1} = ceiling(pi1 * 63),
# N_{j,2} = ceiling(0.3 * 63) = 19 and N_{j,3} = 63 - N_{j,1}. In the
# package, n = c(2 * N_{j,1}, 2 * (N_{j,1} + 19), 126) in total. The test
# size is the maximum of the type I error rate over the common response
# probability seq(0, 1, length.out = 100).
#
# Values registered in inst/validation/explained.csv are EXPLAINED when the
# package agrees with the independent reference value given there (within
# 1e-10), and FAIL otherwise. These are the test sizes of the Z-pooled and
# Boschloo tests that change because the package counts tied tables as
# equally extreme, as in the formula of the article (Appendix A), whereas
# the published values were computed with adaptive2in1binary, which
# accumulates tied tables in their order.
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Homma2026.R")   # a few seconds

TAMPER <- FALSE  # TRUE adds 10 units of the last published digit (must FAIL)
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Values transcribed from Table 2 of the article
pi1 <- c(0.1, 0.1, 0.1, 0.2, 0.2, 0.2, 0.3, 0.3, 0.3)
C <- c(0.15, 0.30, 0.45, 0.15, 0.30, 0.45, 0.15, 0.30, 0.45)
go <- c(0.66, 0.38, 0.15, 0.90, 0.58, 0.20, 0.92, 0.53, 0.11)
ess <- c(101.1, 80.1, 63.4, 119.9, 100.0, 76.2, 122.1, 102.6, 81.5)
power <- list(
  chisq = c(0.896, 0.860, 0.847, 0.957, 0.915, 0.903, 0.971, 0.948, 0.945),
  fisher = c(0.838, 0.770, 0.739, 0.938, 0.859, 0.830, 0.957, 0.912, 0.906),
  fisher_midp = c(0.869, 0.820, 0.800, 0.954, 0.907, 0.893, 0.968, 0.939,
                  0.935),
  zpool = c(0.873, 0.824, 0.804, 0.954, 0.907, 0.893, 0.965, 0.931, 0.928),
  boschloo = c(0.869, 0.820, 0.800, 0.948, 0.891, 0.873, 0.964, 0.930,
               0.927))
size <- list(
  chisq = c(0.0221, 0.0252, 0.0271, 0.0241, 0.0262, 0.0280, 0.0234, 0.0289,
            0.0292),
  fisher = c(0.0134, 0.0124, 0.0128, 0.0160, 0.0140, 0.0150, 0.0159, 0.0130,
             0.0146),
  fisher_midp = c(0.0182, 0.0186, 0.0201, 0.0203, 0.0201, 0.0231, 0.0201,
                  0.0210, 0.0245),
  zpool = c(0.0182, 0.0190, 0.0201, 0.0203, 0.0201, 0.0231, 0.0199, 0.0197,
            0.0229),
  boschloo = c(0.0195, 0.0204, 0.0223, 0.0203, 0.0201, 0.0231, 0.0198,
               0.0197, 0.0229))

explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"))
explained <- explained[explained$script == "reproduce_Homma2026.R", ]
rows <- list()
add <- function(item, published, package, digits) {
  if (TAMPER) package <- package + 10^(1 - digits)
  d <- package - published
  verdict <- if (abs(d) <= 0.5 * 10^(-digits) + 1e-9) "PASS" else "FAIL"
  if (item %in% explained$item) {
    ref <- explained$reference[explained$item == item]
    verdict <- if (abs(package - ref) <= 1e-10) "EXPLAINED" else "FAIL"
  }
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = published, package = package, difference = d,
    verdict = verdict)
}
for (k in seq_along(pi1)) {
  N1 <- ceiling(pi1[k] * 63)
  des <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
                     n = c(2 * N1, 2 * (N1 + 19), 126), cutpoint = C[k],
                     cutpoint_scale = "effect", alpha = 0.025)
  lab <- sprintf("pi1 = %.1f, C = %.2f", pi1[k], C[k])
  for (tst in names(power)) {
    oc <- oc_2in1(des, method = "exact", test = tst)
    t1 <- type1_2in1(des, method = "exact", test = tst)
    add(sprintf("%s, %s, power", lab, tst), power[[tst]][k],
        oc[["power"]], 3)
    add(sprintf("%s, %s, test size", lab, tst), size[[tst]][k],
        t1[["max_type1"]], 4)
    if (tst == "chisq") {
      add(sprintf("%s, Go probability", lab), go[k], oc[["prob_expand"]], 2)
      add(sprintf("%s, ESS", lab), ess[k], oc[["expected_n"]], 1)
    }
  }
}
res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "reproduce_Homma2026.csv"),
                 row.names = FALSE)
print(table(res$verdict))
