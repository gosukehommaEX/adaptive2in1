# Reproduction of Bai and Deng (2023), Statistics in Biopharmaceutical
# Research 15:510-518 (Incorporating intermediate endpoint in two-stage
# design decision making, doi:10.1080/19466315.2022.2108134): the
# numerical example of Section 3.
#
# Setting: the design of Deng, Bai and Ting (2018) with standardized effect
# 0.4 of the final endpoint. "Go Slow" (the Phase 2 path of design_2in1())
# has 60 patients per arm at one-sided alpha = 0.15, "Go Fast" (the Phase 3
# path) 100 patients per arm at alpha = 0.05 and 3 lower doses of 50
# patients. Prob(Go Fast and succeed) is power_phase3, Prob(Go Slow and
# succeed) power_phase2 and the expected sample size of Phase 2
# development is ESS2 = 350 Prob(Go Fast) + 120 Prob(Go Slow) +
# 350 Prob(Go Slow and succeed), as in the article.
#   - Primary endpoint strategy: the final endpoint of 30 patients per arm,
#     cutoff 0.3 on the effect scale; null expansion with effect 0.
#   - Intermediate endpoint strategy: the intermediate endpoint (effect 0.3,
#     correlation 0.6 with the final endpoint) of 45 patients per arm,
#     cutoff 0.2; null expansion with both effects 0.
#   - Full data strategy (fulldata_2in1()): 45 patients per arm with the
#     intermediate endpoint, 30 of them with the final endpoint, cutoffs
#     0.3 and 0.28; null with both effects 0. The article and the package
#     simulate (the number of trials of the article is not stated), so these
#     values are given for information (INFO) with 200,000 trials.
#
# Values are PASS within half a unit of the last published digit. Values
# registered in inst/validation/explained.csv are EXPLAINED when the
# package agrees with the independent reference value given there (within
# 1e-10) and the published numbers satisfy the condition of the
# explanation (checked below); otherwise they FAIL.
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Bai2023.R")   # a few seconds

TAMPER <- FALSE  # TRUE adds 10 units of the last published digit (must FAIL)
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"))
explained <- explained[explained$script == "reproduce_Bai2023.R", ]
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
add_info <- function(item, published, package) {
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = published, package = package,
    difference = package - published, verdict = "INFO")
}

alpha <- c(0.15, 0.05)
# Primary endpoint strategy: X is the final endpoint of 30 patients per arm
primary <- function(delta) {
  design_2in1(y = endpoint_continuous(delta = delta), n = c(60, 120, 200),
              cutpoint = 0.3, alpha = alpha, cutpoint_scale = "effect")
}
# Intermediate endpoint strategy: X is the intermediate endpoint of 45
# patients per arm
intermediate <- function(delta_y, delta_x, cutpoint = 0.2) {
  design_2in1(y = endpoint_continuous(delta = delta_y),
              x = endpoint_continuous(delta = delta_x),
              n = c(90, 120, 200), cutpoint = cutpoint, alpha = alpha,
              endpoint_corr = c(xy = 0.6), cutpoint_scale = "effect")
}
values <- function(des, des_null) {
  o <- oc_2in1(des)
  c(o$prob_expand, o$power_phase3, o$power_phase2, o$power,
    350 * o$prob_expand + 120 * (1 - o$prob_expand) + 350 * o$power_phase2,
    oc_2in1(des_null)$prob_expand)
}
items <- c("Prob(Go Fast)", "Prob(Go Fast and succeed)",
           "Prob(Go Slow and succeed)", "Prob(continue development)",
           "ESS2", "Prob(Go Fast) under the null hypothesis")
digits <- c(3, 3, 3, 3, 0, 3)
pub <- list(primary = c(0.651, 0.619, 0.244, 0.863, 355, 0.123),
            intermediate = c(0.682, 0.632, 0.235, 0.868, 359, 0.171))
val <- list(primary = values(primary(0.4), primary(0)),
            intermediate = values(intermediate(0.4, 0.3),
                                  intermediate(0, 0)))
for (k in names(pub)) {
  # The published Prob(continue development) and the Go Slow probability
  # of the package (PASS) imply Prob(Go Fast and succeed) of at least
  # 0.8675 - Prob(Go Slow and succeed), which rounds above the published
  # value
  why <- c(FALSE,
           pub[[k]][4] - 0.0005 - val[[k]][3] > pub[[k]][2] + 0.0005,
           rep(FALSE, 4))
  for (i in seq_along(items)) {
    add(sprintf("Section 3, %s endpoint strategy, %s", k, items[i]),
        pub[[k]][i], val[[k]][i], digits[i], why[i])
  }
}

# Full data strategy (INFO)
cuts <- c(0.3, 0.28)
fd_alt <- fulldata_2in1(intermediate(0.4, 0.3), n_final = 60,
                        cutpoint = cuts, nsim = 2e5, seed = 2023)
fd_null <- fulldata_2in1(intermediate(0, 0), n_final = 60,
                         cutpoint = cuts, nsim = 2e5, seed = 2024)
pub_fd <- rbind(alt = c(0.659, 0.690), null = c(0.105, 0.120))
for (j in seq_along(cuts)) {
  add_info(sprintf("Section 3, full data strategy, cutoff %.2f, %s", cuts[j],
                   "Prob(Go Fast)"),
           pub_fd["alt", j], fd_alt$results$prob_expand[j])
  add_info(sprintf("Section 3, full data strategy, cutoff %.2f, %s", cuts[j],
                   "Prob(Go Fast) under the null hypothesis"),
           pub_fd["null", j], fd_null$results$prob_expand[j])
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "reproduce_Bai2023.csv"),
                 row.names = FALSE)
print(table(res$verdict))
print(res[res$verdict != "PASS", ], row.names = FALSE)
