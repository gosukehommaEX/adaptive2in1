# Reproduction of Homma and Yoshida (2026), Statistics in Medicine 45:e70349,
# by the exact calculation for binary endpoints:
#
# Table 1: total maximum sample size and its ESS for each test, and the range
# of the Go probability over the five tests, with p1 = 0.6, p2 = 0.2 (Case
# A), 0.3 (Case B) or 0.4 (Case C), r = 1 or 2, pi1 = pi2 = 0.3, target
# power 0.8 and alpha2 = alpha3 = 0.025. The maximum sample size is found by
# size_2in1(method = "exact") from a design with n = c(30, 60, 100), which
# gives pi1 = pi2 = 0.3, and the ESS and Go probability by oc_2in1() at the
# maximum sample size found.
#
# Table 2: power (test size), Go probability and expected sample size (ESS)
# of the 2-in-1 design for mitapivat in pyruvate kinase deficiency. Design:
# p1 = 0.35, p2 = 0.05, N*_{j,3} = 63 per group, r = 1, pi2 = 0.3,
# alpha2 = alpha3 = 0.025, N_{j,1} = ceiling(pi1 * 63),
# N_{j,2} = ceiling(0.3 * 63) = 19 and N_{j,3} = 63 - N_{j,1}. In the
# package, n = c(2 * N_{j,1}, 2 * (N_{j,1} + 19), 126) in total. The test
# size is the maximum of the type I error rate over the common response
# probability seq(0, 1, length.out = 100).
#
# Values registered in inst/validation/explained.csv are EXPLAINED when the
# package agrees with the independent reference value given there (within
# 1e-10), and FAIL otherwise. These are the test sizes of the Z-pooled and
# Boschloo tests in Table 2 that change because the package counts tied
# tables as equally extreme, as in the formula of the article (Appendix A),
# whereas the published values were computed with adaptive2in1binary, which
# accumulates tied tables in their order.
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Homma2026.R")   # about 2 minutes

TAMPER <- FALSE  # TRUE adds 10 units of the last published digit (must FAIL)
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Values transcribed from Table 1 of the article: total maximum sample size
# and ESS (in parentheses in the article) for each test, and the range of
# the Go probability over the five tests
tab1 <- data.frame(
  case = rep(c("A", "B", "C"), each = 6),
  p2 = rep(c(0.2, 0.3, 0.4), each = 6),
  r = rep(rep(c(1, 2), each = 3), 3),
  C = c(0.20, 0.40, 0.60, 0.20, 0.40, 0.60, 0.15, 0.30, 0.45,
        0.15, 0.30, 0.45, 0.10, 0.20, 0.30, 0.10, 0.20, 0.30),
  go_lo = c(0.87, 0.46, 0.11, 0.86, 0.48, 0.08, 0.81, 0.52, 0.15,
            0.82, 0.52, 0.11, 0.81, 0.49, 0.14, 0.81, 0.50, 0.15),
  go_hi = c(0.89, 0.49, 0.16, 0.86, 0.57, 0.15, 0.85, 0.57, 0.18,
            0.85, 0.55, 0.14, 0.84, 0.54, 0.15, 0.83, 0.53, 0.16))
tab1_n <- list(
  chisq = c(54, 68, 74, 63, 72, 81, 102, 128, 134, 114, 147, 153,
            234, 308, 314, 273, 336, 363),
  fisher = c(62, 82, 82, 69, 93, 102, 116, 150, 154, 135, 171, 171,
             256, 328, 334, 288, 381, 393),
  fisher_midp = c(54, 70, 74, 63, 72, 81, 108, 128, 142, 123, 153, 153,
                  246, 308, 314, 282, 336, 363),
  zpool = c(54, 70, 74, 63, 81, 81, 108, 142, 142, 129, 177, 183,
            248, 308, 334, 309, 393, 402),
  boschloo = c(54, 68, 74, 63, 81, 81, 108, 142, 142, 123, 153, 153,
               248, 308, 334, 282, 351, 363))
tab1_ess <- list(
  chisq = c(51.6, 55.8, 50.7, 60.1, 60.1, 58.0, 94.6, 107.5, 91.4,
            106.6, 121.5, 104.2, 217.2, 247.3, 210.7, 253.6, 271.2, 242.6),
  fisher = c(59.6, 65.7, 56.7, 65.3, 78.9, 69.0, 109.2, 124.2, 105.1,
             125.7, 141.5, 115.6, 240.0, 269.5, 222.4, 268.3, 308.7,
             264.8),
  fisher_midp = c(51.6, 56.8, 50.7, 60.1, 60.1, 58.0, 101.1, 107.5, 97.7,
                  116.2, 125.5, 104.2, 228.6, 247.3, 210.7, 263.3, 271.2,
                  242.6),
  zpool = c(51.6, 56.8, 50.7, 60.1, 66.9, 58.0, 101.1, 116.0, 97.7,
            121.3, 144.7, 121.6, 231.8, 247.3, 222.4, 285.8, 321.0, 268.8),
  boschloo = c(51.6, 55.8, 50.7, 60.1, 66.9, 58.0, 101.1, 116.0, 97.7,
               116.2, 125.5, 104.2, 231.8, 247.3, 222.4, 263.3, 283.2,
               242.6))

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
# Table 1
for (k in seq_len(nrow(tab1))) {
  des <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = tab1$p2[k]),
                     n = c(30, 60, 100), cutpoint = tab1$C[k],
                     cutpoint_scale = "effect", alpha = 0.025,
                     allocation = tab1$r[k] / (1 + tab1$r[k]))
  lab <- sprintf("Table 1, Case %s, r = %d, C = %.2f", tab1$case[k],
                 tab1$r[k], tab1$C[k])
  go_k <- numeric(0)
  for (tst in names(tab1_n)) {
    sz <- size_2in1(des, power = 0.8, method = "exact", test = tst)
    oc <- oc_2in1(sz[["design"]], method = "exact", test = tst)
    add(sprintf("%s, %s, total maximum sample size", lab, tst),
        tab1_n[[tst]][k], sz[["n"]][3], 0)
    add(sprintf("%s, %s, ESS", lab, tst), tab1_ess[[tst]][k],
        oc[["expected_n"]], 1)
    go_k <- c(go_k, oc[["prob_expand"]])
  }
  add(sprintf("%s, Go probability, lowest", lab), tab1$go_lo[k], min(go_k),
      2)
  add(sprintf("%s, Go probability, highest", lab), tab1$go_hi[k],
      max(go_k), 2)
}
# Table 2
for (k in seq_along(pi1)) {
  N1 <- ceiling(pi1[k] * 63)
  des <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
                     n = c(2 * N1, 2 * (N1 + 19), 126), cutpoint = C[k],
                     cutpoint_scale = "effect", alpha = 0.025)
  lab <- sprintf("Table 2, pi1 = %.1f, C = %.2f", pi1[k], C[k])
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
