# Reproduction of Deng, Bai and Ting (2018), Statistics in Medicine
# 37:3244-3253 (Dynamic development paths for expanding a proof-of-concept
# study to explore dose range, doi:10.1002/sim.7840): Table 1, Table 2 and
# the numbers in the text of Sections 2.2 and 3.
#
# Setting (Section 3): standardized effect 0.4 at the highest dose, unit
# variance. The early signal of efficacy (ESOE) analysis uses n1 = 30
# patients per arm. "Go Fast" (observed effect above delta_c) adds n2 = 70
# patients per arm (100 in total, one-sided alpha = 0.05) and k = 3 lower
# doses with n3 = 50 patients each; "Go Slow" adds 30 patients per arm (60
# in total, one-sided alpha = 0.15). In design_2in1() the Go Slow path is
# the Phase 2 path and the Go Fast path the Phase 3 path:
# n = c(60, 120, 200) in total over the two arms, alpha = c(0.15, 0.05) and
# the cutpoint delta_c on the effect scale. Prob(Go Fast and succeed) is
# power_phase3 and Prob(Go Slow and succeed) is power_phase2 of
# oc_2in1(). The expected sample sizes of Section 2.3 add the lower-dose
# arms of the Go Fast path to expected_n of oc_2in1():
#   ESS1 = expected_n + Prob(Go Fast) * k * n3,
#   ESS2 = ESS1 + Prob(Go Slow and succeed) * (2 * (n1 + n2) + k * n3).
# Figures 4 to 6 show the same quantities as curves; their data are
# written by reproduce_figures.R.
#
# Values registered in inst/validation/explained.csv are EXPLAINED when the
# package agrees with the independent reference value given there (within
# 1e-10) and the published numbers satisfy the condition of the
# explanation (checked below); otherwise they FAIL.
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Deng2018.R")   # a few seconds

TAMPER <- FALSE  # TRUE adds 10 units of the last published digit (must FAIL)
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

n1 <- 30
n2 <- 70
n2_slow <- 30
k <- 3
n3 <- 50
n_tot <- 2 * c(n1, n1 + n2_slow, n1 + n2)
alpha <- c(0.15, 0.05)

# Table 2 transcribed from the article: one row per item, one column per
# cutoff delta_c = -Inf, 0, 0.2, 0.3, 0.4, 0.5, Inf
cutoffs <- c(-Inf, 0, 0.2, 0.3, 0.4, 0.5, Inf)
items <- c("Prob(Go Fast)", "Prob(Go Fast and succeed)", "Prob(Go Slow)",
           "Prob(Go Slow and succeed)", "Prob(continue development)",
           "ESS1", "ESS2")
tab2 <- list(
  "0" = rbind(
    c(1, 0.5, 0.219, 0.123, 0.061, 0.026, 0),
    c(0.05, 0.045, 0.033, 0.024, 0.016, 0.009, 0),
    c(0, 0.5, 0.781, 0.877, 0.939, 0.974, 1),
    c(0, 0.011, 0.051, 0.081, 0.109, 0.129, 0.15),
    c(0.05, 0.056, 0.084, 0.105, 0.125, 0.138, 0.15),
    c(350, 235, 170, 148, 134, 126, 120),
    c(350, 239, 188, 176, 172, 171, 173)),
  "0.3" = rbind(
    c(1, 0.877, 0.651, 0.5, 0.349, 0.219, 0),
    c(0.683, 0.645, 0.524, 0.423, 0.309, 0.201, 0),
    c(0, 0.123, 0.349, 0.5, 0.651, 0.781, 1),
    c(0, 0.028, 0.153, 0.265, 0.393, 0.513, 0.728),
    c(0.683, 0.673, 0.676, 0.688, 0.702, 0.715, 0.728),
    c(350, 322, 270, 235, 200, 170, 120),
    c(350, 332, 323, 328, 338, 350, 375)),
  "0.4" = rbind(
    c(1, 0.939, 0.781, 0.651, 0.5, 0.349, 0),
    c(0.882, 0.849, 0.729, 0.619, 0.483, 0.341, 0),
    c(0, 0.061, 0.219, 0.349, 0.5, 0.651, 1),
    c(0, 0.023, 0.133, 0.244, 0.384, 0.529, 0.876),
    c(0.882, 0.871, 0.862, 0.863, 0.867, 0.870, 0.876),
    c(350, 336, 300, 270, 235, 200, 120),
    c(350, 344, 346, 355, 369, 385, 427)),
  "0.5" = rbind(
    c(1, 0.974, 0.877, 0.781, 0.651, 0.5, 0),
    c(0.971, 0.950, 0.864, 0.772, 0.646, 0.498, 0),
    c(0, 0.026, 0.123, 0.219, 0.349, 0.5, 1),
    c(0, 0.014, 0.093, 0.182, 0.308, 0.457, 0.956),
    c(0.971, 0.964, 0.957, 0.955, 0.954, 0.955, 0.956),
    c(350, 344, 322, 300, 267, 235, 120),
    c(350, 349, 354, 363, 377, 395, 454)))
digits2 <- c(3, 3, 3, 3, 3, 0, 0)

explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"))
explained <- explained[explained$script == "reproduce_Deng2018.R", ]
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
add_bound <- function(item, bound, package, digits) {
  if (TAMPER) package <- package + 10^(1 - digits)
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = bound, package = package,
    difference = package - bound,
    verdict = if (package <= bound + 1e-12) "PASS" else "FAIL")
}

design_deng <- function(delta, cutoff) {
  design_2in1(y = endpoint_continuous(delta = delta), n = n_tot,
              cutpoint = cutoff, alpha = alpha, cutpoint_scale = "effect")
}
oc_deng <- function(delta, cutoff) {
  o <- oc_2in1(design_deng(delta, cutoff))
  ess1 <- o$expected_n + o$prob_expand * k * n3
  c(o$prob_expand, o$power_phase3, 1 - o$prob_expand, o$power_phase2,
    o$power, ess1, ess1 + o$power_phase2 * (2 * (n1 + n2) + k * n3))
}

# Table 1: patients per arm for 88% power with a two-arm trial at one-sided
# alpha = 0.05 (a design that always takes the Phase 3 path), and the
# totals of the five-arm and six-arm trials with equal allocation or with
# half as many patients in each lower dose
fixed_power <- function(m, a) {
  oc_2in1(design_2in1(y = endpoint_continuous(delta = 0.4),
                      n = c(m, m, 2 * m), cutpoint = -Inf, alpha = a,
                      cutpoint_scale = "effect"))$power
}
m_req <- which(vapply(1:300, fixed_power, numeric(1), a = 0.05) >= 0.88)[1]
add("Table 1, two-arm, patients per arm for 88% power", 100, m_req, 0)
add("Table 1, two-arm, power with 100 per arm", 0.88,
    fixed_power(100, 0.05), 2)
add("Table 1, two-arm, total", 200, 2 * m_req, 0)
add("Table 1, five-arm, equal allocation, total", 500, 5 * m_req, 0)
add("Table 1, five-arm, 2:1 allocation, total", 350,
    2 * m_req + 3 * m_req / 2, 0)
add("Table 1, six-arm, equal allocation, total", 600, 6 * m_req, 0)
add("Table 1, six-arm, 2:1 allocation, total", 400,
    2 * m_req + 4 * m_req / 2, 0)
add("Section 3, two-arm, power with 60 per arm at alpha = 0.15", 0.88,
    fixed_power(60, 0.15), 2)

# Section 3: correlations of the interim statistic with the final ones
des <- design_deng(0.4, 0.4)
add("Section 3, correlation of X and Z (Go Fast), sqrt(30 / 100)",
    sqrt(30 / 100), des$corr[["xz"]], 6)
add("Section 3, correlation of X and Z tilde (Go Slow), sqrt(30 / 60)",
    sqrt(30 / 60), des$corr[["xy"]], 6)

# Table 2
for (dl in names(tab2)) {
  pub <- tab2[[dl]]
  for (j in seq_along(cutoffs)) {
    val <- oc_deng(as.numeric(dl), cutoffs[j])
    why <- c(rep(FALSE, 4),
             # the published total is the sum of the rounded parts
             abs(pub[5, j] - (pub[2, j] + pub[4, j])) < 1e-9,
             # the published ESS1 does not follow from the published
             # Prob(Go Fast) of the same column (rounding allows 0.5 +
             # 0.0005 * (2 * n2 + k * n3 - 2 * n2_slow))
             abs(2 * n1 + pub[1, j] * (2 * n2 + k * n3) +
                   (1 - pub[1, j]) * 2 * n2_slow - pub[6, j]) >
               0.5 + 0.0005 * (2 * n2 + k * n3 - 2 * n2_slow),
             FALSE)
    for (i in seq_along(items)) {
      add(sprintf("Table 2, delta = %s, delta_c = %s, %s", dl,
                  format(cutoffs[j]), items[i]),
          pub[i, j], val[i], digits2[i], why[i])
    }
  }
}

# Text of Section 3 (percentages) and Section 2.2 (bound under the null
# hypothesis, checked over cutoffs from -1 to 2 by 0.01)
add("Section 3, Prob(Go Fast), delta = 0.4, delta_c = 0.4", 0.50,
    oc_deng(0.4, 0.4)[1], 2)
add("Section 3, Prob(Go Fast), delta = 0, delta_c = 0.4", 0.06,
    oc_deng(0, 0.4)[1], 2)
add("Section 3, Prob(Go Fast), delta = 0.5, delta_c = 0.4", 0.65,
    oc_deng(0.5, 0.4)[1], 2)
p_null <- vapply(seq(-1, 2, by = 0.01), function(cc) oc_deng(0, cc)[5],
                 numeric(1))
add_bound(paste("Section 2.2, maximum over delta_c of",
                "Prob(continue development) at delta = 0 (at most 0.15)"),
          0.15, max(p_null), 2)

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "reproduce_Deng2018.csv"),
                 row.names = FALSE)
print(table(res$verdict))
print(res[res$verdict != "PASS", ], row.names = FALSE)
