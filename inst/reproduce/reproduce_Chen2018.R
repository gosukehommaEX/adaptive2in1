# Reproduction of the hypothetical example of Chen et al. (2018),
# Contemporary Clinical Trials 64:238-242, Section 3.
#
# Published values (text of Section 3):
#   - Phase 2 trial: 0.55 hazard ratio in PFS, one-sided 0.05, 80% power,
#     about 70 PFS events; an empirical hazard ratio of about 0.67 is
#     positive.
#   - Phase 3 trial: 0.70 hazard ratio in OS, one-sided 0.025, 90% power,
#     about 330 deaths; an empirical hazard ratio of about 0.81 is positive.
#   - Type I error rate at w = 1.96 tends to 0.025 when the standardized
#     cutpoint is very large or very small (Figure 1).
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Chen2018.R")

TAMPER <- FALSE  # TRUE adds 0.05 to the package values (the check must FAIL)
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

rows <- list()
add <- function(item, published, value, tol) {
  if (TAMPER) value <- value + 0.05
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = published, package = value,
    difference = value - published,
    verdict = if (abs(value - published) <= tol) "PASS" else "FAIL")
}

# A design that always takes the Phase 3 path (cutpoint far below) or the
# Phase 2 path (cutpoint far above) is a fixed design.
phase2 <- design_2in1(y = endpoint_tte(hr = 0.55), n = c(70, 70, 71),
                      cutpoint = 50, alpha = 0.05)
phase3 <- design_2in1(y = endpoint_tte(hr = 0.70), n = c(330, 330, 331),
                      cutpoint = -50)
# Empirical hazard ratios at the critical values (rounded to 2 decimals in
# the article)
add("Phase 2 critical hazard ratio (70 events)", 0.67,
    exp(-phase2$crit[1] / sqrt(phase2$info[["y"]])), 0.01)
add("Phase 3 critical hazard ratio (330 deaths)", 0.81,
    exp(-phase3$crit[2] / sqrt(phase3$info[["z"]])), 0.01)
# Power (the article rounds the numbers of events)
add("Phase 2 power with 70 events", 0.80, oc_2in1(phase2)$power, 0.01)
add("Phase 3 power with 330 deaths", 0.90, oc_2in1(phase3)$power, 0.01)

# Figure 1: limits of the type I error rate
lim <- design_2in1(y = endpoint_continuous(delta = 0),
                   x = endpoint_continuous(delta = 0),
                   n = c(100, 200, 400), cutpoint = 0,
                   stat_corr = c(xy = 0.5, xz = 0.3))
t1 <- type1_2in1(lim, shift = c(-10, 10))
add("Figure 1: type I error rate, standardized cutpoint -10", 0.025,
    t1$curve$type1[1], 1e-6)
add("Figure 1: type I error rate, standardized cutpoint 10", 0.025,
    t1$curve$type1[2], 1e-6)

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "reproduce_Chen2018.csv"),
                 row.names = FALSE)
print(res)
