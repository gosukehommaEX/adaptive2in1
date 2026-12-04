# Data of the figures of the articles reproduced by the package. The curves
# are written to inst/reproduce/results/figures/ and drawn by the article
# "Reproduction" of the package website (vignettes/articles/
# reproduction.Rmd), which only reads these files.
#
# Figures reproduced (the settings follow the reproduce_*.R script of each
# article, which also compares the numbers given in the text and tables):
#   Chen et al. (2018), Figure 1: type I error rate against the
#     standardized cutpoint for rho_XY = 0.5, 0.7 and rho_XZ = 0.2, 0.3,
#     0.4 (read from the legend of the figure), w = 1.96.
#   Deng et al. (2018), Figures 4 and 5: probabilities of the paths and
#     expected sample sizes (ESS1, ESS2) against the cutoff on the observed
#     standardized effect (0 to 0.5) under Ho (effect 0) and Ha (0.4);
#     Figure 6: ESS2 with 20, 30 and 40 patients per arm at the interim
#     analysis.
#   Bai and Deng (2019), Figure 2: rejection probability of the weighted
#     (CHW) and the conventional test against the cutpoint (0.5 to 2.5) for
#     the effects 0 (null), 0.2, 0.25, 0.3, 0.35 and 0.4.
#   Fan et al. (2020), Figures 1, 2, 3, 5 and 6: type I error rate (and the
#     power in Figure 6) of the motivating example, the counterexample, its
#     remedy and the case study against the cutpoint (-3 to 3), with the
#     boundaries of bound_2in1() for the case study (see
#     reproduce_Fan2020.R).
#   Homma and Yoshida (2026), Figures 2 and 3: Go probability, expected
#     sample size, test size and power of the five tests against the
#     cutpoint for Cases A, B and C with balanced (r = 1) and imbalanced
#     (r = 2) allocation, at all values of the observed difference in
#     proportions at the interim analysis.
#   Bai and Deng (2023), Figure 1: ROC curves of the "interim only",
#     "final only" and "full data" strategies of the numerical example
#     (null hypothesis: no effect on either endpoint); the full data
#     strategy is simulated with the trials of reproduce_Bai2023.R.
#   Bai et al. (2024), Figures 1 and 2: overall bias, RMSE and conditional
#     biases of the five estimates for the cutpoint 0.5 to 2 and the true
#     effects 0.3, 0.4 and 0.5 (X, Y and Z the same endpoint), with 10,000
#     simulated trials as in the article. The first four estimates are
#     those of Figures 4 and 5 of Li et al. (2021), in the same setting.
#
# Figures not reproduced: Figure 3 of Jin and Zhang (2022) needs the
# correlations between the statistics of the two arms, which the article
# does not give; the other figures of the articles are diagrams or show
# simulations whose settings are not fully given.
#
# The file figures_read.csv compares values read from the figures by eye
# with the package (for information only).
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_figures.R")   # a few minutes

out_dir <- file.path("inst", "reproduce", "results", "figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write_fig <- function(d, name) {
  utils::write.csv(d, file.path(out_dir, paste0(name, ".csv")),
                   row.names = FALSE)
}
za <- stats::qnorm(0.975)
read_rows <- list()

# Chen et al. (2018), Figure 1 -------------------------------------------
chen <- function(xy, xz) {
  design_2in1(y = endpoint_continuous(delta = 0),
              x = endpoint_continuous(delta = 0),
              n = c(100, 200, 400), cutpoint = 0,
              stat_corr = c(xy = xy, xz = xz))
}
shift <- seq(-3.5, 3.5, by = 0.05)
grid <- expand.grid(rho_xz = c(0.2, 0.3, 0.4), rho_xy = c(0.5, 0.7))
fig <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  t1 <- type1_2in1(chen(grid$rho_xy[i], grid$rho_xz[i]), shift = shift)
  data.frame(rho_xy = grid$rho_xy[i], rho_xz = grid$rho_xz[i],
             shift = t1$curve$shift, type1 = t1$curve$type1)
}))
write_fig(fig, "Chen2018_fig1")
# Minima read from Figure 1
chen_read <- data.frame(rho_xy = rep(c(0.5, 0.7), each = 3),
                        rho_xz = rep(c(0.2, 0.3, 0.4), 2),
                        read = c(0.0177, 0.0200, 0.0225, 0.0124, 0.0145,
                                 0.0168))
for (i in seq_len(nrow(chen_read))) {
  v <- fig$type1[fig$rho_xy == chen_read$rho_xy[i] &
                   fig$rho_xz == chen_read$rho_xz[i]]
  read_rows[[length(read_rows) + 1L]] <- data.frame(
    figure = "Chen2018_fig1",
    item = sprintf("Minimum, rho_XY = %.1f, rho_XZ = %.1f",
                   chen_read$rho_xy[i], chen_read$rho_xz[i]),
    read = chen_read$read[i], package = min(v))
}

# Deng et al. (2018), Figures 4, 5 and 6 -----------------------------------
# Go Slow is the Phase 2 path (60 patients per arm in total, alpha 0.15) and
# Go Fast the Phase 3 path (100 per arm, alpha 0.05, plus 3 lower doses of
# 50 patients); see reproduce_Deng2018.R
deng <- function(delta, n1 = 30) {
  cuts <- seq(0, 0.5, by = 0.01)
  s <- scan_2in1(design_2in1(y = endpoint_continuous(delta = delta),
                             n = c(2 * n1, 120, 200), cutpoint = 0.3,
                             alpha = c(0.15, 0.05),
                             cutpoint_scale = "effect"),
                 cutpoint = cuts)$results
  ess1 <- s$expected_n + s$prob_expand * 3 * 50
  data.frame(n1 = n1, delta = delta, cutoff = cuts,
             cutoff_z = cuts * sqrt(n1 / 2),
             prob_go_fast = s$prob_expand,
             prob_go_fast_succeed = s$power_phase3,
             prob_go_slow = 1 - s$prob_expand,
             prob_go_slow_succeed = s$power_phase2,
             prob_continue = s$power, ess1 = ess1,
             ess2 = ess1 + s$power_phase2 * (2 * 100 + 3 * 50))
}
write_fig(rbind(deng(0), deng(0.4)), "Deng2018_fig4_5")
write_fig(do.call(rbind, lapply(c(20, 30, 40), function(n1) {
  rbind(deng(0, n1), deng(0.4, n1))
}))[c("n1", "delta", "cutoff", "ess2")], "Deng2018_fig6")

# Bai and Deng (2019), Figure 2 -------------------------------------------
bai19 <- function(delta, final_test) {
  s <- scan_2in1(design_2in1(y = endpoint_continuous(delta = delta),
                             n = c(100, 200, 600), cutpoint = 1,
                             final_test = final_test),
                 cutpoint = seq(0.5, 2.5, by = 0.01))$results
  data.frame(delta = delta, test = final_test, cutpoint = s$cutpoint,
             power = s$power)
}
write_fig(do.call(rbind, lapply(c(0, 0.2, 0.25, 0.3, 0.35, 0.4), function(d) {
  rbind(bai19(d, "chw"), bai19(d, "standard"))
})), "Bai2019_fig2")

# Fan et al. (2020), Figures 1, 2, 3, 5 and 6 -----------------------------
# Helpers and settings of reproduce_Fan2020.R
grid_c <- seq(-3, 3, by = 0.05)
corr_pairs <- function(stats, pairs) {
  r <- diag(length(stats))
  dimnames(r) <- list(stats, stats)
  r[upper.tri(r) | lower.tri(r)] <- NA
  for (nm in names(pairs)) {
    ab <- strsplit(nm, ".", fixed = TRUE)[[1]]
    r[ab[1], ab[2]] <- r[ab[2], ab[1]] <- pairs[[nm]]
  }
  r
}
two_paths <- function(r, c, w, tests, mean = 0) {
  design_kin1(r, list(phase2 = path_kin1(list(X = c(-Inf, c)),
                                         tests = c(Y = w)),
                      phase3 = path_kin1(list(X = c(c, Inf)),
                                         tests = tests)),
              mean = mean)
}
type1_curve <- function(r, w, tests) {
  vapply(grid_c, function(cc) {
    type1_2in1(two_paths(r, cc, w, tests), shift = 0)$type1
  }, numeric(1))
}
r_pfs <- corr_2in1(data.frame(name = c("X", "Y", "Z1"), endpoint = "PFS",
                              info = c(60, 120, 570)))
w12 <- c(Z1 = stats::qnorm(0.98), Z2 = stats::qnorm(0.995))
fig1 <- list(high = c(0.7, 0.8), medium = c(0.5, 0.6), low = c(0.2, 0.3),
             low_high = c(0.2, 0.8))
write_fig(do.call(rbind, lapply(names(fig1), function(s) {
  r <- corr_pairs(c("X", "Y", "Z1", "Z2"),
                  c(X.Y = r_pfs["X", "Y"], X.Z1 = r_pfs["X", "Z1"],
                    X.Z2 = fig1[[s]][1], Z1.Z2 = fig1[[s]][2]))
  data.frame(scenario = s, rho_xz2 = fig1[[s]][1], rho_z1z2 = fig1[[s]][2],
             cutpoint = grid_c, type1 = type1_curve(r, za, w12))
})), "Fan2020_fig1")
r_ce <- corr_pairs(c("X", "Y", "Z1", "Z2"),
                   c(X.Y = 0.86, X.Z1 = 0.86, X.Z2 = 0.86, Z1.Z2 = 0.74))
w2_joint <- bound_2in1(c(0.74^2, 1), spending = c(0.02, 0.025))[2]
splits <- list(Bonferroni = c(Z1 = stats::qnorm(0.98),
                              Z2 = stats::qnorm(0.995)),
               joint = c(Z1 = stats::qnorm(0.98), Z2 = w2_joint))
write_fig(do.call(rbind, lapply(names(splits), function(s) {
  data.frame(split = s, cutpoint = grid_c,
             type1 = type1_curve(r_ce, za, splits[[s]]))
})), "Fan2020_fig2")
write_fig(do.call(rbind, lapply(names(splits), function(s) {
  data.frame(split = s, cutpoint = grid_c,
             type1 = type1_curve(r_ce, min(splits[[s]]), splits[[s]]))
})), "Fan2020_fig3")
b_pfs <- bound_2in1(c(300, 530), alpha = 0.002)
b_os <- bound_2in1(c(280, 350), alpha = 0.023)
b_pkg <- c(Z11 = b_pfs[1], Z12 = b_pfs[2], Z22 = b_os[1], Z23 = b_os[2])
corr_case <- function(gm) {
  corr_pairs(c("X", "Y", "Z11", "Z12", "Z22", "Z23"),
             c(X.Y = 0.7, X.Z11 = 0.4, X.Z12 = 0.3, X.Z22 = 0.3 / gm,
               X.Z23 = 0.2 / gm, Z11.Z12 = 0.8, Z11.Z22 = 0.4 / gm,
               Z11.Z23 = 0.3 / gm, Z12.Z22 = 0.5 / gm, Z12.Z23 = 0.4 / gm,
               Z22.Z23 = 0.9))
}
mu1 <- c(X = -log(0.6) * sqrt(60 / 4), Y = -log(0.6) * sqrt(120 / 4),
         Z11 = -log(0.6) * sqrt(300 / 4), Z12 = -log(0.6) * sqrt(530 / 4),
         Z22 = -log(0.7) * sqrt(280 / 4), Z23 = -log(0.7) * sqrt(350 / 4))
fig56 <- do.call(rbind, lapply(c(1.2, 2, 10), function(gm) {
  r <- corr_case(gm)
  data.frame(gamma = gm, cutpoint = grid_c,
             type1 = type1_curve(r, za, b_pkg),
             power = vapply(grid_c, function(cc) {
               oc_2in1(two_paths(r, cc, za, b_pkg, mean = mu1))$power
             }, numeric(1)))
}))
write_fig(fig56, "Fan2020_fig5_6")

# Homma and Yoshida (2026), Figures 2 and 3 --------------------------------
cases <- data.frame(case = c("A", "B", "C"), p_trt = 0.6,
                    p_ctl = c(0.2, 0.3, 0.4), n3 = c(60, 120, 300))
tests <- c("chisq", "fisher", "fisher_midp", "zpool", "boschloo")
fig <- do.call(rbind, lapply(seq_len(nrow(cases)), function(i) {
  do.call(rbind, lapply(c(1, 2), function(r) {
    n3 <- cases$n3[i]
    des <- design_2in1(y = endpoint_binary(p_trt = cases$p_trt[i],
                                           p_ctl = cases$p_ctl[i]),
                       n = c(0.3 * n3, 0.6 * n3, n3), cutpoint = 0,
                       cutpoint_scale = "effect", allocation = r / (r + 1))
    s <- scan_2in1(des, method = "exact", test = tests)$results
    data.frame(case = cases$case[i], r = r,
               s[c("test", "cutpoint", "prob_expand", "expected_n",
                   "type1", "power")])
  }))
}))
write_fig(fig, "Homma2026_fig2_3")

# Bai and Deng (2023), Figure 1 -------------------------------------------
alpha <- c(0.15, 0.05)
primary <- function(delta) {
  design_2in1(y = endpoint_continuous(delta = delta), n = c(60, 120, 200),
              cutpoint = 0.3, alpha = alpha, cutpoint_scale = "effect")
}
intermediate <- function(delta_y, delta_x, cutpoint = 0.2) {
  design_2in1(y = endpoint_continuous(delta = delta_y),
              x = endpoint_continuous(delta = delta_x),
              n = c(90, 120, 200), cutpoint = cutpoint, alpha = alpha,
              endpoint_corr = c(xy = 0.6), cutpoint_scale = "effect")
}
cuts <- sort(unique(round(c(seq(-0.6, 1.2, by = 0.02), 0.25), 10)))
pe <- function(des) scan_2in1(des, cutpoint = cuts)$results$prob_expand
# Full data strategy with the simulated trials of reproduce_Bai2023.R
fd_alt <- fulldata_2in1(intermediate(0.4, 0.3), n_final = 60,
                        cutpoint = cuts, nsim = 2e5, seed = 2023)
fd_null <- fulldata_2in1(intermediate(0, 0), n_final = 60,
                         cutpoint = cuts, nsim = 2e5, seed = 2024)
write_fig(rbind(
  data.frame(strategy = "interim only", cutpoint = cuts,
             prob_expand_null = pe(intermediate(0, 0)),
             prob_expand_alt = pe(intermediate(0.4, 0.3))),
  data.frame(strategy = "final only", cutpoint = cuts,
             prob_expand_null = pe(primary(0)),
             prob_expand_alt = pe(primary(0.4))),
  data.frame(strategy = "full data", cutpoint = cuts,
             prob_expand_null = fd_null$results$prob_expand,
             prob_expand_alt = fd_alt$results$prob_expand)),
  "Bai2023_fig1")

# Bai et al. (2024), Figures 1 and 2 --------------------------------------
methods <- c("naive", "mean_unbiased", "median_unbiased", "cba_all",
             "cba_s2")
cut_b <- seq(0.5, 2, by = 0.1)
fig <- do.call(rbind, lapply(c(0.3, 0.4, 0.5), function(theta) {
  base <- design_2in1(y = endpoint_continuous(delta = theta),
                      n = c(100, 200, 600), cutpoint = 1)
  sim <- simulate_2in1(base, nsim = 10000, seed = round(2024 + 10 * theta))
  do.call(rbind, lapply(cut_b, function(cc) {
    des <- design_2in1(y = endpoint_continuous(delta = theta),
                       n = c(100, 200, 600), cutpoint = cc)
    up <- sim$z_x >= des$cutpoint_z
    est <- t(vapply(seq_len(nrow(sim)), function(i) {
      estimate_2in1(des, theta_x = sim$theta_x[i],
                    theta_final = if (up[i]) sim$theta_z[i] else
                      sim$theta_y[i])$estimate
    }, numeric(5)))
    err <- est - theta
    data.frame(theta = theta, cutpoint = cc, method = methods,
               bias = colMeans(err), rmse = sqrt(colMeans(err^2)),
               bias_phase2 = colMeans(err[!up, , drop = FALSE]),
               bias_phase3 = colMeans(err[up, , drop = FALSE]),
               se_bias = apply(err, 2, stats::sd) / sqrt(nrow(sim)),
               se_phase2 = apply(err[!up, , drop = FALSE], 2, stats::sd) /
                 sqrt(sum(!up)),
               se_phase3 = apply(err[up, , drop = FALSE], 2, stats::sd) /
                 sqrt(sum(up)),
               prob_phase2 = mean(!up), nsim = nrow(sim))
  }))
}))
write_fig(fig, "Bai2024_fig1_2")

write_fig(do.call(rbind, read_rows), "figures_read")
message("Figure data written to ", out_dir)
