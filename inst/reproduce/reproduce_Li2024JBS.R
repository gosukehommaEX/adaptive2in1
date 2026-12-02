# Reproduction of Li, Wu, Liu and Lin (2024), Journal of Biopharmaceutical
# Statistics (Flexible seamless 2-in-1 design with sample size adaptation,
# doi:10.1080/10543406.2024.2330211): Table 1 (Cmin), the value of Cmin in
# Section 4.2, Table 2 (null hypothesis) and Tables 3 and 4 (alternative
# hypotheses).
#
# Table 1: Cmin of equation (5) for rho_XY in {0.5, 0.7}, rho_XZ in {0.5,
# 0.4, 0.3} and nmax / n in {Inf, 8, 4, 2, 1.5}, alpha = 0.025 and target
# conditional power 0.9. The article does not state the information
# fraction t = n1 / n of the table; t = 0.5 reproduces it (back-solved). In
# the package: n = c(100, 200, 400), n_interim = 200, n_max = 400 * nmax /
# n, stat_corr["xz"] = rho_XZ * sqrt(200 / 400) (rho_XZ is the correlation
# of X with the interim statistic Z1 of Z) and cmin_2in1(). The theoretical
# values are compared to four decimals; the simulation values (grid search
# with 1,000,000 simulated trials) are given for information (INFO).
#
# Sections 4.1 and 4.2, Tables 2 to 4: X is the ORR statistic on 60
# patients per arm (unpooled variance), Y the PFS log-rank statistic at 118
# events, Z the OS log-rank statistic: interim Z1 at 60 events, planned 180
# events, at most 330 (F2in1). The S2in1 designs have 180 or 330 OS events
# without re-estimation. rho_XY = 0.7 and rho_XZ = 0.5 (with Z1), so
# stat_corr["xz"] = 0.5 * sqrt(60 / n3). The cutpoint is c = 2.206 (the mean
# of X at ORR 0.1 versus 0.25) or c = -0.596 (Cmin). F2in1 w/CHW uses
# final_test = "chw" with the weight 60 / 180 of Section 3.2. The study
# durations need the enrollment model, which the article does not give,
# and are not reproduced.
#
# Tables 2 to 4 report simulations (100,000 replications for Table 2 and
# 10,000 for Tables 3 and 4); the package gives the normal approximation. A
# value is PASS when it differs from the published one by at most half a
# unit of the last published digit plus 4 Monte Carlo standard errors
# (computed from the package values; for the expected numbers of events
# from their variance by numerical integration). Values published with
# fewer decimals (0.6 and 0.18 in Table 4) are compared as 0.600 and 0.180.
#
# Values registered in inst/validation/explained.csv are EXPLAINED when the
# package agrees with the independent reference value given there (within
# 1e-10) and the published numbers satisfy the condition of the
# explanation (checked below); otherwise they FAIL.
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Li2024JBS.R")   # under a minute

TAMPER <- FALSE  # TRUE adds 10 units of the last published digit (must FAIL)
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"))
explained <- explained[explained$script == "reproduce_Li2024JBS.R", ]
rows <- list()
# 'se' is the Monte Carlo standard error of the published value (0 for an
# exact value); 'why' is TRUE when the published numbers satisfy the
# condition of the explanation registered in explained.csv
add <- function(item, published, package, digits, se = 0, why = FALSE) {
  if (TAMPER) package <- package + 10^(1 - digits) + 8 * se
  d <- package - published
  tol <- 0.5 * 10^(-digits) + 4 * se
  verdict <- if (abs(d) <= tol + 1e-9) "PASS" else "FAIL"
  if (item %in% explained$item) {
    ref <- explained$reference[explained$item == item]
    verdict <- if (abs(package - ref) <= 1e-10 && why) "EXPLAINED" else
      "FAIL"
  }
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = published, package = package,
    difference = d, mc_se = se, tolerance = tol, verdict = verdict)
}
add_info <- function(item, published, package) {
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = published, package = package,
    difference = package - published, mc_se = NA_real_,
    tolerance = NA_real_, verdict = "INFO")
}
add_bound <- function(item, bound, package) {
  if (TAMPER) package <- package - 1
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = bound, package = package,
    difference = package - bound, mc_se = NA_real_, tolerance = NA_real_,
    verdict = if (package >= bound - 1e-12) "PASS" else "FAIL")
}
# A published Cmin is explained when the type I error rate at the published
# value differs from 0.025 by at most 2e-5 (the accuracy of the numerical
# integration of the article)
near_level <- function(des, c_pub) {
  abs(type1_2in1(des, shift = c_pub)$curve$type1 - 0.025) <= 2e-5
}

# Table 1 --------------------------------------------------------------
rho <- rbind(c(0.5, 0.5), c(0.5, 0.4), c(0.5, 0.3), c(0.7, 0.5),
             c(0.7, 0.4), c(0.7, 0.3))
ratios <- c(Inf, 8, 4, 2, 1.5)
tab1_theory <- rbind(
  c(0.3442, 0.2665, 0.1683, -0.0603, -0.2737),
  c(0.1634, 0.0755, -0.0396, -0.2963, -0.5240),
  c(0.0100, -0.0862, -0.2148, -0.4946, -0.7309),
  c(0.0516, -0.0140, -0.0989, -0.2947, -0.4764),
  c(-0.0481, -0.1223, -0.2209, -0.4423, -0.6412),
  c(-0.1475, -0.2296, -0.3411, -0.5877, -0.8005))
tab1_sim <- rbind(
  c(0.3618, 0.2182, 0.1681, -0.0709, -0.2263),
  c(0.1523, 0.0557, -0.0165, -0.2596, -0.5197),
  c(0.0260, -0.0870, -0.2018, -0.4928, -0.7677),
  c(0.0590, 0.0088, -0.0863, -0.2817, -0.4828),
  c(-0.0838, -0.1274, -0.2399, -0.4780, -0.6134),
  c(-0.1647, -0.2386, -0.3413, -0.6129, -0.7431))
for (i in seq_len(nrow(rho))) {
  for (j in seq_along(ratios)) {
    des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       x = endpoint_continuous(delta = 0.3),
                       n = c(100, 200, 400), cutpoint = 0,
                       stat_corr = c(xy = rho[i, 1],
                                     xz = rho[i, 2] * sqrt(200 / 400)),
                       ssr = ssr_2in1("li2024", n_max = 400 * ratios[j],
                                      n_interim = 200))
    cm <- cmin_2in1(des)
    lab <- sprintf("Table 1, rho_XY = %.1f, rho_XZ = %.1f, nmax/n = %s",
                   rho[i, 1], rho[i, 2], format(ratios[j]))
    add(paste0(lab, ", theoretical"), tab1_theory[i, j], cm, 4,
        why = near_level(des, tab1_theory[i, j]))
    add_info(paste0(lab, ", simulation"), tab1_sim[i, j], cm)
  }
}

# Designs of Sections 4.1 and 4.2 ----------------------------------------
design_li <- function(hr_os, hr_pfs, orr_t, cutpoint, n3 = 180,
                      ssr = TRUE, chw = FALSE) {
  design_2in1(y = endpoint_tte(hr = hr_pfs), z = endpoint_tte(hr = hr_os),
              x = endpoint_binary(p_trt = orr_t, p_ctl = 0.1),
              n = c(120, 118, n3), cutpoint = cutpoint,
              stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(60 / n3)),
              final_test = if (chw) "chw" else "standard",
              ssr = if (ssr) ssr_2in1("li2024", n_max = 330,
                                      n_interim = 60))
}
des_c <- design_li(0.7, 0.7, 0.25, 2.206)
add("Section 4.2, c = 2.206 (mean of X at ORR 0.1 versus 0.25)", 2.206,
    des_c$mean[["x"]], 3)
des_cmin <- design_li(0.617, 0.55, 0.25, 2.206)
c_min <- cmin_2in1(des_cmin)
add("Section 4.2, Cmin", -0.596, c_min, 3,
    why = near_level(des_cmin, -0.596))

# Operating characteristics of one design with Monte Carlo standard errors
# for 'nrep' replications: probabilities of the paths, power (overall and
# given each path) and expected numbers of events (overall and given each
# path)
oc_li <- function(des, nrep, theta = NULL) {
  o <- if (is.null(theta)) oc_2in1(des) else oc_2in1(des, theta = theta)
  p3 <- o$prob_expand
  p2 <- 1 - p3
  n2 <- des$n[2]
  if (is.null(des$ssr)) {
    m1 <- p3 * des$n[3]
    m2 <- p3 * des$n[3]^2
  } else {
    # Moments of the final number of events on the Phase 3 path: integral
    # over Z1 of n*(z1)^k P(X >= c | z1) dnorm(z1 - mu1)
    s <- des$ssr
    rho_1 <- s$corr_xz1
    mx <- if (is.null(theta)) des$mean[["x"]] else
      theta[["x"]] * sqrt(des$info[["x"]])
    mz <- if (is.null(theta)) des$mean[["z"]] else
      theta[["z"]] * sqrt(des$info[["z"]])
    mu1 <- mz * sqrt(s$n_interim / des$n[3])
    a <- des$cutpoint_z - mx
    moment <- function(k) {
      stats::integrate(function(z) {
        ns <- vapply(z, function(v) {
          analyze_2in1(des, z_x = des$cutpoint_z + 1, z_interim = v)$n_final
        }, numeric(1))
        ns^k * stats::pnorm((a - rho_1 * (z - mu1)) / sqrt(1 - rho_1^2),
                            lower.tail = FALSE) * stats::dnorm(z - mu1)
      }, mu1 - 12, mu1 + 12, subdivisions = 1000L, rel.tol = 1e-10)$value
    }
    m1 <- moment(1)
    m2 <- moment(2)
  }
  q2 <- o$power_phase2 / p2
  q3 <- o$power_phase3 / p3
  var3 <- max(0, m2 / p3 - (m1 / p3)^2)
  var_all <- max(0, p2 * n2^2 + m2 - (p2 * n2 + m1)^2)
  list(prob = c(p2, p3), prob_se = rep(sqrt(p2 * p3 / nrep), 2),
       power = c(o$power, q2, q3),
       power_se = c(sqrt(o$power * (1 - o$power) / nrep),
                    sqrt(q2 * (1 - q2) / (nrep * p2)),
                    sqrt(q3 * (1 - q3) / (nrep * p3))),
       events = c(o$expected_n, n2, o$expected_n_phase3),
       events_se = c(sqrt(var_all / nrep), 0, sqrt(var3 / (nrep * p3))))
}
outcomes <- c("overall", "Phase 2", "Phase 3")

# Table 2: null hypothesis (100,000 replications) -------------------------
tab2 <- list(
  "-0.596" = list(prob = c(27.60, 72.40),
                  power = rbind(S180 = c(0.0231, 0.0001, 0.0318),
                                S330 = c(0.0211, 0.0001, 0.0291),
                                F2in1 = c(0.0250, 0.0001, 0.0345))),
  "2.206" = list(prob = c(98.59, 1.41),
                 power = rbind(S180 = c(0.0209, 0.0197, 0.0994),
                               S330 = c(0.0206, 0.0197, 0.0788),
                               F2in1 = c(0.0208, 0.0197, 0.0987))))
null <- c(x = 0, y = 0, z = 0)
for (cc in names(tab2)) {
  pub <- tab2[[cc]]
  des <- list(S180 = design_li(0.7, 0.7, 0.25, as.numeric(cc), ssr = FALSE),
              S330 = design_li(0.7, 0.7, 0.25, as.numeric(cc), n3 = 330,
                               ssr = FALSE),
              F2in1 = design_li(0.7, 0.7, 0.25, as.numeric(cc)))
  res_c <- lapply(des, oc_li, nrep = 1e5, theta = null)
  for (k in 1:2) {
    add(sprintf("Table 2, c = %s, probability of the %s path, %%", cc,
                outcomes[k + 1]),
        pub$prob[k], 100 * res_c$F2in1$prob[k], 2,
        100 * res_c$F2in1$prob_se[k])
  }
  for (d in names(des)) {
    for (k in 1:3) {
      add(sprintf("Table 2, c = %s, %s, type I error rate, %s", cc, d,
                  outcomes[k]),
          pub$power[d, k], res_c[[d]]$power[k], 4, res_c[[d]]$power_se[k])
    }
  }
}
add_bound(paste("Section 4.2, c = 2.206, probability of the Phase 2 path",
                "under the null hypothesis (more than 98%)"),
          0.98, oc_li(design_li(0.7, 0.7, 0.25, 2.206), 1e5,
                      theta = null)$prob[1])

# Tables 3 and 4: alternative hypotheses (10,000 replications) ------------
# One entry per scenario: HR of OS, HR of PFS, ORR of the treatment group,
# probabilities of the paths (%), power (rows S2in1 with 180 events, S2in1
# with 330 events, F2in1; columns overall, Phase 2, Phase 3), power of
# F2in1 w/CHW given Phase 3 and expected numbers of events (rows as power)
scen <- list(
  list(tab = "Table 3", hr = c(0.55, 0.55), orr = 0.3, prob = c(27.5, 72.5),
       power = rbind(c(0.909, 0.711, 0.984), c(0.920, 0.711, 1.000),
                     c(0.917, 0.711, 0.995)), chw = 0.995,
       events = rbind(c(163, 118, 180), c(272, 118, 330),
                      c(178, 118, 201))),
  list(tab = "Table 3", hr = c(0.7, 0.7), orr = 0.25, prob = c(50.5, 49.5),
       power = rbind(c(0.492, 0.245, 0.743), c(0.584, 0.245, 0.930),
                     c(0.555, 0.245, 0.870)), chw = 0.868,
       events = rbind(c(149, 118, 180), c(223, 118, 330),
                      c(177, 118, 238))),
  list(tab = "Table 3", hr = c(0.8, 0.8), orr = 0.18, prob = c(82.2, 17.8),
       power = rbind(c(0.204, 0.143, 0.486), c(0.231, 0.143, 0.640),
                     c(0.221, 0.143, 0.580)), chw = 0.576,
       events = rbind(c(129, 118, 180), c(156, 118, 330),
                      c(141, 118, 247))),
  list(tab = "Table 3", hr = c(0.9, 0.9), orr = 0.15, prob = c(91.7, 8.3),
       power = rbind(c(0.062, 0.047, 0.231), c(0.067, 0.047, 0.290),
                     c(0.066, 0.047, 0.279)), chw = 0.277,
       events = rbind(c(123, 118, 180), c(136, 118, 330),
                      c(130, 118, 265))),
  list(tab = "Table 4", hr = c(0.7, 0.55), orr = 0.3, prob = c(27.3, 72.7),
       power = rbind(c(0.709, 0.702, 0.711), c(0.852, 0.702, 0.908),
                     c(0.816, 0.702, 0.858)), chw = 0.852,
       events = rbind(c(163, 118, 180), c(272, 118, 330),
                      c(213, 118, 248))),
  list(tab = "Table 4", hr = c(0.8, 0.55), orr = 0.3, prob = c(26.5, 73.5),
       power = rbind(c(0.451, 0.695, 0.364), c(0.600, 0.695, 0.566),
                     c(0.572, 0.695, 0.528)), chw = 0.508,
       events = rbind(c(164, 118, 180), c(274, 118, 330),
                      c(237, 118, 280))),
  list(tab = "Table 4", hr = c(0.9, 0.55), orr = 0.3, prob = c(26.6, 73.4),
       power = rbind(c(0.281, 0.705, 0.126), c(0.321, 0.705, 0.181),
                     c(0.320, 0.705, 0.180)), chw = 0.166,
       events = rbind(c(163, 118, 180), c(274, 118, 330),
                      c(253, 118, 302))))
labels <- c("S2in1 (180)", "S2in1 (330)", "F2in1")
for (sc in scen) {
  des <- list(design_li(sc$hr[1], sc$hr[2], sc$orr, 2.206, ssr = FALSE),
              design_li(sc$hr[1], sc$hr[2], sc$orr, 2.206, n3 = 330,
                        ssr = FALSE),
              design_li(sc$hr[1], sc$hr[2], sc$orr, 2.206))
  res_s <- lapply(des, oc_li, nrep = 1e4)
  lab <- sprintf("%s, HR_OS = %s, HR_PFS = %s, ORR = (0.1, %s)", sc$tab,
                 sc$hr[1], sc$hr[2], sc$orr)
  for (k in 1:2) {
    add(sprintf("%s, probability of the %s path, %%", lab, outcomes[k + 1]),
        sc$prob[k], 100 * res_s[[3]]$prob[k], 1,
        100 * res_s[[3]]$prob_se[k])
  }
  for (d in 1:3) {
    for (k in 1:3) {
      add(sprintf("%s, %s, power, %s", lab, labels[d], outcomes[k]),
          sc$power[d, k], res_s[[d]]$power[k], 3, res_s[[d]]$power_se[k])
      add(sprintf("%s, %s, expected events, %s", lab, labels[d],
                  outcomes[k]),
          sc$events[d, k], res_s[[d]]$events[k], 0,
          res_s[[d]]$events_se[k])
    }
  }
  chw <- oc_li(design_li(sc$hr[1], sc$hr[2], sc$orr, 2.206, chw = TRUE),
               nrep = 1e4)
  add(sprintf("%s, F2in1 w/CHW, power, Phase 3", lab), sc$chw,
      chw$power[3], 3, chw$power_se[3])
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "reproduce_Li2024JBS.csv"),
                 row.names = FALSE)
mc <- res[!is.na(res$mc_se) & res$mc_se > 0, ]
cat(sprintf("Largest |difference| beyond half a unit, in MC SEs: %.2f\n",
            max(pmax(abs(mc$difference) - (mc$tolerance - 4 * mc$mc_se), 0) /
                  mc$mc_se)))
print(table(res$verdict))
print(res[!res$verdict %in% c("PASS", "INFO"), ], row.names = FALSE)
