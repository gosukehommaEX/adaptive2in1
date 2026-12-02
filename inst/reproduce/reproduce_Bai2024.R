# Reproduction of Bai, Deng and Li (2024), Journal of Biopharmaceutical
# Statistics, Table 1: the five estimates and the test statistics in the
# hypothetical example of Section 2.3.
#
# Setting: 50 patients per arm at the interim analysis, 100 per arm for
# Phase 2 and 300 per arm for Phase 3 (n = c(100, 200, 600) in total; with
# unit variance the informations are 25, 50 and 150, the n1, n2 and n3 of
# the article), cutpoint 1.5 on the interim statistic, and X a different
# endpoint from Y and Z with the sample correlation used for the
# conditional bias adjustment.
#
# The article gives the interim statistic, the five estimates and the test
# statistics, but not the estimate on Y from the interim patients
# (theta_u), the estimate on X from all patients of the path
# (theta_x_final) or the sample correlation (r). They are back-solved here:
# theta_final from the naive test statistic, theta_u from the mean unbiased
# estimate (on the Phase 2 path the mean and median unbiased estimates equal
# theta_final for any theta_u, which is then set to theta_final), and
# theta_x_final and r from the two conditional bias adjusted estimates
# (theta_x_stage2 follows from theta_x and theta_x_final). The values used
# for back-solving agree by construction (role "back-solved"); the median
# unbiased estimate on the Phase 3 path and the conditional bias adjusted
# test statistics are predictions (role "predicted"). The test statistics
# use the covariance rule of Appendices I and II of the article
# (cba_se = "bai"); those with the default of estimate_2in1()
# (cba_se = "exact") are given for information (INFO).
#
# Values registered in inst/validation/explained.csv are EXPLAINED when the
# package agrees with the independent reference value given there (within
# 1e-10), and FAIL otherwise.
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Bai2024.R")   # a few seconds

TAMPER <- FALSE  # TRUE adds 10 units of the last published digit (must FAIL)
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Values transcribed from Table 1 of the article (the conditional bias
# adjusted estimates of Scenario 1 from the footnote)
tab <- list(
  scenario1 = list(z_x = 2.11, naive = 0.30, median = 0.34, mean = 0.39,
                   cba_all = 0.2714, cba_s2 = 0.2678, t_naive = 3.65,
                   t_all = 3.30, t_s2 = 3.27, digits_cba = 4),
  scenario2 = list(z_x = 0.73, naive = 0.35, median = 0.35, mean = 0.35,
                   cba_all = 0.41, cba_s2 = 0.44, t_naive = 2.48,
                   t_all = 2.30, t_s2 = 2.63, digits_cba = 2))
n_tot <- c(100, 200, 600)
i_n <- n_tot / 4  # informations n1, n2 and n3 with unit variance
c_z <- 1.5

explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"))
explained <- explained[explained$script == "reproduce_Bai2024.R", ]
rows <- list()
add <- function(item, role, published, package, digits) {
  if (TAMPER) package <- package + 10^(1 - digits)
  d <- package - published
  verdict <- if (abs(d) <= 0.5 * 10^(-digits) + 1e-9) "PASS" else "FAIL"
  if (item %in% explained$item) {
    ref <- explained$reference[explained$item == item]
    verdict <- if (abs(package - ref) <= 1e-10) "EXPLAINED" else "FAIL"
  }
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, role = role, published = published, package = package,
    difference = d, verdict = verdict)
}
info <- function(item, package) {
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, role = "input or other rule", published = NA_real_,
    package = package, difference = NA_real_, verdict = "INFO")
}

estimates <- function(s, theta_x_final, r, cba_se = "bai") {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     x = endpoint_continuous(delta = 0.3), n = n_tot,
                     cutpoint = c_z, endpoint_corr = c(xy = r))
  theta_x_stage2 <- (s$i_k * theta_x_final - i_n[1] * s$theta_x) /
    (s$i_k - i_n[1])
  estimate_2in1(des, theta_x = s$theta_x, theta_final = s$theta_final,
                theta_u = s$theta_u, theta_x_final = theta_x_final,
                theta_x_stage2 = theta_x_stage2, cba_se = cba_se)
}

for (sc in names(tab)) {
  p <- tab[[sc]]
  s <- list(theta_x = p$z_x / sqrt(i_n[1]))
  expand <- p$z_x >= c_z
  s$i_k <- if (expand) i_n[3] else i_n[2]
  s$theta_final <- p$t_naive / sqrt(s$i_k)
  # theta_u from the mean unbiased estimate with weights n1 / n2 and
  # 1 - n1 / n2, where theta_s2 = (i_k * theta_final - n1 * theta_u) /
  # (i_k - n1)
  w1 <- i_n[1] / i_n[2]
  s$theta_u <- if (expand) {
    (p$mean - (1 - w1) * s$i_k * s$theta_final / (s$i_k - i_n[1])) /
      (w1 - (1 - w1) * i_n[1] / (s$i_k - i_n[1]))
  } else {
    s$theta_final
  }
  # theta_x_final and r from the two conditional bias adjusted estimates:
  # for a given r, theta_x_final solves the equation of cba_all; r then
  # solves the equation of cba_s2
  u_all <- function(r) {
    stats::uniroot(function(u) estimates(s, u, r)$estimate[4] - p$cba_all,
                   c(-1, 1), tol = 1e-14)$root
  }
  r_hat <- stats::uniroot(function(r) {
    estimates(s, u_all(r), r)$estimate[5] - p$cba_s2
  }, c(0.5, 1), tol = 1e-14)$root
  u_hat <- u_all(r_hat)
  e <- estimates(s, u_hat, r_hat)
  ex <- estimates(s, u_hat, r_hat, cba_se = "exact")
  t_stat <- e$estimate / e$se
  lab <- function(x) sprintf("%s, %s", sub("scenario", "Scenario ", sc), x)
  info(lab("input theta_u"), s$theta_u)
  info(lab("input theta_x_final"), u_hat)
  info(lab("input r"), r_hat)
  add(lab("naive estimate"), "back-solved", p$naive, e$estimate[1], 2)
  add(lab("median unbiased estimate"),
      if (expand) "predicted" else "back-solved", p$median, e$estimate[3],
      2)
  add(lab("mean unbiased estimate"), "back-solved", p$mean, e$estimate[2],
      2)
  add(lab("cba_all estimate"), "back-solved", p$cba_all, e$estimate[4],
      p$digits_cba)
  add(lab("cba_s2 estimate"), "back-solved", p$cba_s2, e$estimate[5],
      p$digits_cba)
  add(lab("naive test statistic"), "back-solved", p$t_naive, t_stat[1], 2)
  add(lab("cba_all test statistic"), "predicted", p$t_all, t_stat[4], 2)
  add(lab("cba_s2 test statistic"), "predicted", p$t_s2, t_stat[5], 2)
  info(lab("cba_all test statistic, cba_se = \"exact\""),
       ex$estimate[4] / ex$se[4])
  info(lab("cba_s2 test statistic, cba_se = \"exact\""),
       ex$estimate[5] / ex$se[5])
}
res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "reproduce_Bai2024.csv"),
                 row.names = FALSE)
print(table(res$verdict))
