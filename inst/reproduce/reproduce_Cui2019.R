# Reproduction of Cui, Hung and Wang (2019), Journal of Biopharmaceutical
# Statistics 29:722-727 (Commentary on "Applying CHW method to 2-in-1
# design: gain or lose"): Table 1 (simple 2-in-1 design, S2in1), Table 2
# (CHW 2-in-1 design with sample size re-estimation, CHW2in1) and the type I
# error rates in the text of Section 3.
#
# Table 1: the same continuous endpoint (sigma = 1), n1 = 50, n2 = 100 and
# n3 = 300 patients per arm, cutpoint c = 0.5 on the z scale, conventional
# test: design_2in1(n = c(100, 200, 600), cutpoint = 0.5).
#
# Table 2: n1 = 80 patients per arm, Phase 2 path with 100 per arm, weight
# w = 0.6, nmax1 = 525 and nmax2 = 135 per arm, p1 = 0.4 and p2 = 0.5,
# target conditional power 0.9. The trial expands when CP(X; nmax1) >= p1,
# which is X >= c with c the root of CP(c; nmax1) = p1 (formula of Section
# 2 of the article). In the package: n = c(160, 200, 1050) in total,
# final_test = "chw", chw_weight = 0.6 and
# ssr = ssr_2in1("cui2019", p_switch = 0.5, n_switch = 270).
#
# The article reports simulations with 100,000 replications; the package
# gives the normal approximation (numerical integration over X, with the
# re-estimated sample size not rounded). A value is PASS when it differs
# from the published one by at most half a unit of the last published digit
# plus 4 Monte Carlo standard errors of 100,000 replications (computed from
# the package values; for the average sample sizes from the variance of the
# sample size by numerical integration). The sample sizes are per arm.
#
# Values registered in inst/validation/explained.csv are EXPLAINED when the
# package agrees with the independent reference value given there (within
# 1e-10) and the published numbers satisfy the condition of the
# explanation; otherwise they FAIL.
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Cui2019.R")   # a few seconds

TAMPER <- FALSE  # TRUE adds 10 units of the last published digit (must FAIL)
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
NREP <- 100000

deltas <- c(0, 0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5)
cols <- c("Phase2, %", "Power2, %", "ASN2", "Phase3, %", "Power3, %", "ASN3",
          "Power, %", "ASN")
digits <- c(1, 1, 0, 1, 1, 0, 1, 0)
# Tables transcribed from the article: one row per delta
tab1 <- rbind(
  c(69.1, 0.2, 100, 30.9, 5.4, 300, 1.8, 162),
  c(50.3, 1.1, 100, 49.7, 33.5, 300, 17.2, 199),
  c(30.9, 4.2, 100, 69.1, 76.7, 300, 54.3, 238),
  c(22.7, 6.9, 100, 77.3, 90.4, 300, 71.7, 255),
  c(15.8, 12.1, 100, 84.2, 97.2, 300, 83.7, 268),
  c(10.9, 17.4, 100, 89.1, 99.3, 300, 90.4, 278),
  c(6.7, 25.6, 100, 93.3, 99.9, 300, 94.9, 286),
  c(2.3, 46.4, 100, 97.7, 100.0, 300, 98.8, 295))
tab2 <- rbind(
  c(78.7, 0.2, 100, 21.3, 11.0, 425, 2.5, 169),
  c(56.6, 0.8, 100, 43.4, 46.2, 373, 20.5, 218),
  c(31.9, 2.3, 100, 68.1, 82.3, 310, 56.8, 243),
  c(21.7, 3.5, 100, 78.3, 89.4, 272, 70.8, 235),
  c(13.5, 4.9, 100, 86.5, 93.0, 235, 81.1, 217),
  c(7.7, 7.4, 100, 92.3, 95.2, 202, 88.4, 194),
  c(4.0, 10.7, 100, 96.0, 96.9, 171, 93.4, 168),
  c(0.9, 18.5, 100, 99.1, 98.8, 128, 98.1, 128))

explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"))
explained <- explained[explained$script == "reproduce_Cui2019.R", ]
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

# Package values of one row of a table, with their Monte Carlo standard
# errors for NREP replications. 'n_fun' gives the final sample size (total)
# of each value of X and 'brk' the points where it jumps.
row_values <- function(des, n_fun, brk) {
  o <- oc_2in1(des)
  p3 <- o$prob_expand
  p2 <- 1 - p3
  q2 <- o$power_phase2 / p2
  q3 <- o$power_phase3 / p3
  mx <- des$mean[["x"]]
  lims <- sort(unique(c(des$cutpoint_z, brk[brk > des$cutpoint_z],
                        mx + 12)))
  moment <- function(k) {
    sum(vapply(seq_len(length(lims) - 1L), function(i) {
      stats::integrate(function(x) (n_fun(x) / 2)^k * stats::dnorm(x - mx),
                       lims[i], lims[i + 1L], rel.tol = 1e-10)$value
    }, numeric(1)))
  }
  m1 <- moment(1)
  m2 <- moment(2)
  n2 <- des$n[2] / 2
  var3 <- max(0, m2 / p3 - (m1 / p3)^2)
  var_all <- max(0, p2 * n2^2 + m2 - (p2 * n2 + m1)^2)
  vals <- c(100 * p2, 100 * q2, n2, 100 * p3, 100 * q3,
            o$expected_n_phase3 / 2, 100 * o$power, o$expected_n / 2)
  ses <- c(100 * sqrt(p2 * p3 / NREP), 100 * sqrt(q2 * (1 - q2) / (NREP * p2)),
           0, 100 * sqrt(p2 * p3 / NREP),
           100 * sqrt(q3 * (1 - q3) / (NREP * p3)), sqrt(var3 / (NREP * p3)),
           100 * sqrt(o$power * (1 - o$power) / NREP), sqrt(var_all / NREP))
  list(vals = vals, ses = ses, m1 = m1)
}

# Table 1: S2in1
for (i in seq_along(deltas)) {
  des <- design_2in1(y = endpoint_continuous(delta = deltas[i]),
                     n = c(100, 200, 600), cutpoint = 0.5)
  r <- row_values(des, function(x) rep(600, length(x)), numeric(0))
  for (j in seq_along(cols)) {
    add(sprintf("Table 1, delta = %.2f, %s", deltas[i], cols[j]),
        tab1[i, j], r$vals[j], digits[j], r$ses[j])
  }
}

# Table 2: CHW2in1. Cutpoint and switch point from the conditional power
# of Section 2 of the article (per-arm sizes; the ratios are the same in
# total)
n1 <- 80
w <- 0.6
za <- stats::qnorm(0.975)
cp <- function(x, m) {
  stats::pnorm((za - sqrt(w) * x) / sqrt(1 - w) - x * sqrt((m - n1) / n1),
               lower.tail = FALSE)
}
c_x <- stats::uniroot(function(x) cp(x, 525) - 0.4, c(0.01, 5),
                      tol = 1e-12)$root
x_switch <- stats::uniroot(function(x) cp(x, 135) - 0.5, c(0.01, 10),
                           tol = 1e-12)$root
for (i in seq_along(deltas)) {
  des <- design_2in1(y = endpoint_continuous(delta = deltas[i]),
                     n = c(160, 200, 1050), cutpoint = c_x,
                     final_test = "chw", chw_weight = 0.6,
                     ssr = ssr_2in1("cui2019", p_switch = 0.5,
                                    n_switch = 270))
  n_fun <- function(x) {
    vapply(x, function(v) analyze_2in1(des, z_x = v)$n_final, numeric(1))
  }
  r <- row_values(des, n_fun, x_switch)
  for (j in seq_along(cols)) {
    add(sprintf("Table 2, delta = %.2f, %s", deltas[i], cols[j]),
        tab2[i, j], r$vals[j], digits[j], r$ses[j])
  }
}

# Text of Section 3: type I error rates ("the CHW2in1 design keeps the Type
# I error rate at the 0.025 level while the S2in1 design is more
# conservative with the Type I error rate 0.018")
t1_s <- type1_2in1(design_2in1(y = endpoint_continuous(delta = 0.3),
                               n = c(100, 200, 600), cutpoint = 0.5))$type1
add("Section 3, S2in1, type I error rate", 0.018, t1_s, 3,
    sqrt(t1_s * (1 - t1_s) / NREP))
t1_c <- type1_2in1(design_2in1(y = endpoint_continuous(delta = 0.3),
                               n = c(160, 200, 1050), cutpoint = c_x,
                               final_test = "chw", chw_weight = 0.6,
                               ssr = ssr_2in1("cui2019", p_switch = 0.5,
                                              n_switch = 270)))$type1
add("Section 3, CHW2in1, type I error rate (exactly alpha)", 0.025, t1_c, 6)

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "reproduce_Cui2019.csv"),
                 row.names = FALSE)
cat(sprintf("Cutpoint of CHW2in1 on the z scale: %.4f\n", c_x))
cat(sprintf("Largest |difference| beyond half a unit, in MC SEs: %.2f\n",
            max(with(res[res$mc_se > 0, ],
                     pmax(abs(difference) - (tolerance - 4 * mc_se), 0) /
                       mc_se))))
print(table(res$verdict))
print(res[res$verdict != "PASS", ], row.names = FALSE)
