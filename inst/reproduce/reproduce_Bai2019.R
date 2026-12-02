# Reproduction of Bai and Deng (2019), Journal of Biopharmaceutical
# Statistics 29:714-721 (Applying CHW method to 2-in-1 design: gain or
# lose?): the numbers in the text of Sections 3 and 4.
#
# Setting (Section 2): the same continuous endpoint throughout, n1 = 50
# patients per arm at the interim analysis, 100 per arm at the end of the
# Phase 2 path and 300 per arm at the end of the Phase 3 path, one-sided
# alpha = 0.025. In design_2in1() this is n = c(100, 200, 600) in total and
# final_test = "chw" with the default weight n1 / n2 = 0.5 (the weights of
# equation (3) of the article). The time-to-event setting of Section 4 uses
# 50, 100 and 300 events.
#
# Section 3: on the Phase 3 path the weighted test rejects when the
# conventional statistic exceeds a line in X (published 2.53 - 0.5 X); the
# line is computed from analyze_2in1(), which is linear in z_final. The
# crossing c* of the line with z_alpha is published as 1.14.
#
# Section 4 and Figure 2 (continuous endpoint, numerical integration): the
# type I error rate of the weighted test is alpha for every cutpoint; that
# of the conventional test ranges from 0.016 to 0.023 for c in [0.5, 2.5];
# the gain in power of the weighted test is nonnegative for c > 1.14 and at
# most 3% for the effects of Figure 2 (delta = 0.2, 0.25, 0.3, 0.35, 0.4).
# The gains for the time-to-event endpoint come from a simulation with an
# unstated number of trials and are given for information (INFO) with the
# normal approximation.
#
# Values registered in inst/validation/explained.csv are EXPLAINED when the
# package agrees with the independent reference value given there (within
# 1e-10) and the published numbers satisfy the condition of the
# explanation (checked below); otherwise they FAIL.
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Bai2019.R")   # a few seconds

TAMPER <- FALSE  # TRUE adds 10 units of the last published digit (must FAIL)
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

n_tot <- c(100, 200, 600)
c_grid <- seq(0.5, 2.5, by = 0.01)
deltas <- c(0.2, 0.25, 0.3, 0.35, 0.4)

explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"))
explained <- explained[explained$script == "reproduce_Bai2019.R", ]
rows <- list()
# 'why' is TRUE when the published numbers satisfy the condition of the
# explanation registered in explained.csv
add <- function(item, published, package, digits, why = FALSE) {
  if (TAMPER) package <- package + 10^(1 - digits)
  d <- package - published
  verdict <- if (abs(d) <= 0.5 * 10^(-digits) + 1e-9) "PASS" else "FAIL"
  if (item %in% explained$item) {
    ref <- explained$reference[explained$item == item]
    verdict <- if (abs(package - ref) <= 1e-10 && why) "EXPLAINED" else
      "FAIL"
  }
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = published, package = package,
    difference = d, verdict = verdict)
}
# A published bound: 'upper' TRUE means the package value must not exceed
# it, FALSE that it must not fall below it
add_bound <- function(item, bound, package, upper = TRUE) {
  if (TAMPER) package <- package + if (upper) 1 else -1
  ok <- if (upper) package <= bound + 1e-12 else package >= bound - 1e-12
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = bound, package = package,
    difference = package - bound, verdict = if (ok) "PASS" else "FAIL")
}
add_info <- function(item, published, package) {
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = published, package = package,
    difference = package - published, verdict = "INFO")
}

design_bai <- function(y, cutpoint, final_test = "standard", n = n_tot) {
  design_2in1(y = y, n = n, cutpoint = cutpoint, final_test = final_test)
}

# Section 3: the rejection line of the weighted test on the Phase 3 path
des_line <- design_bai(endpoint_continuous(delta = 0.3), -Inf, "chw")
threshold <- function(x) {
  s0 <- analyze_2in1(des_line, z_x = x, z_final = 0)$statistic
  s1 <- analyze_2in1(des_line, z_x = x, z_final = 1)$statistic
  (des_line$crit[2] - s0) / (s1 - s0)
}
intercept <- threshold(0)
slope <- threshold(1) - threshold(0)
c_star <- (intercept - des_line$crit[2]) / (-slope)
add("Section 3, intercept of the rejection line of the weighted test", 2.53,
    intercept, 2)
add("Section 3, slope of the rejection line (absolute value)", 0.5,
    -slope, 1)
add("Section 3, c* (crossing of the line with z_alpha)", 1.14, c_star, 2,
    # the published c* follows from the rounded coefficients 2.53 and 0.5
    why = abs((2.53 - 1.96) / 0.5 - 1.14) < 1e-9)

# Section 4: type I error rates for c in [0.5, 2.5]
t1_conv <- vapply(c_grid, function(cc) {
  type1_2in1(design_bai(endpoint_continuous(delta = 0.3), cc))$type1
}, numeric(1))
t1_chw <- vapply(c_grid, function(cc) {
  type1_2in1(design_bai(endpoint_continuous(delta = 0.3), cc, "chw"))$type1
}, numeric(1))
add("Section 4, weighted test, largest |type I error rate - 0.025|", 0,
    max(abs(t1_chw - 0.025)), 6)
add("Section 4, conventional test, smallest type I error rate", 0.016,
    min(t1_conv), 3,
    # the published lower end is the minimum rounded down
    why = abs(floor(min(t1_conv) * 1000) / 1000 - 0.016) < 1e-12)
add("Section 4, conventional test, largest type I error rate", 0.023,
    max(t1_conv), 3)

# Section 4: gain in power of the weighted test, continuous endpoint
gain <- function(y, cc, n = n_tot) {
  oc_2in1(design_bai(y, cc, "chw", n))$power -
    oc_2in1(design_bai(y, cc, "standard", n))$power
}
gains <- sapply(deltas, function(d) {
  vapply(c_grid, function(cc) gain(endpoint_continuous(delta = d), cc),
         numeric(1))
})
add_bound(paste("Section 4, largest gain in power of the weighted test",
                "(delta in Figure 2, c in [0.5, 2.5]; at most 0.03)"),
          0.03, max(gains))
add_bound(paste("Section 4, smallest gain in power for c > 1.14",
                "(delta in Figure 2; at least 0)"),
          0, min(gains[c_grid > 1.14, ]), upper = FALSE)
# "the difference in power tends to decrease as delta increases"
add_bound(paste("Section 4, largest increase of the maximum gain from one",
                "delta of Figure 2 to the next (at most 0)"),
          0, max(diff(apply(gains, 2, max))))

# Section 4: time-to-event endpoint (simulation in the article; INFO)
for (hr in c(0.75, 0.7)) {
  g <- vapply(c_grid, function(cc) {
    gain(endpoint_tte(hr = hr), cc, n = c(50, 100, 300))
  }, numeric(1))
  pub <- if (hr == 0.75) c(0.005, 0.028) else c(0.002, 0.016)
  add_info(sprintf("Section 4, time-to-event, HR = %s, smallest gain", hr),
           pub[1], min(g))
  add_info(sprintf("Section 4, time-to-event, HR = %s, largest gain", hr),
           pub[2], max(g))
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "reproduce_Bai2019.csv"),
                 row.names = FALSE)
print(table(res$verdict))
print(res[res$verdict != "PASS", ], row.names = FALSE)
