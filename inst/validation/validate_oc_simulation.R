# Validation: operating characteristics from the normal approximation
# (oc_2in1(method = "normal")) against patient-level simulation
# (simulate_2in1()), under the null and the alternative hypotheses.
# Verdict PASS when the difference is within 4 Monte Carlo standard errors.
# Items registered in explained.csv get EXPLAINED when the simulation agrees
# with the independent reference value given there (within 4 Monte Carlo
# standard errors), and FAIL otherwise.
#
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_oc_simulation.R")   # about 1 minute

TAMPER <- FALSE  # TRUE adds 0.02 to the normal values (the check must FAIL)
NSIM <- 20000
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

scenarios <- list(
  continuous_same = function(d) design_2in1(
    y = endpoint_continuous(delta = d), n = c(100, 200, 600), cutpoint = 1.5),
  continuous_diff_x = function(d) design_2in1(
    y = endpoint_continuous(delta = d),
    x = endpoint_continuous(delta = 2 * d, sd = 2), n = c(100, 200, 600),
    cutpoint = 1.5, endpoint_corr = c(xy = 0.6)),
  binary_same = function(d) design_2in1(
    y = endpoint_binary(p_trt = 0.25 + d / 2, p_ctl = 0.25),
    n = c(80, 160, 400), cutpoint = 1),
  tte_same = function(d) design_2in1(
    y = endpoint_tte(hr = exp(-d)), n = c(80, 160, 400), cutpoint = 1)
)
explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"))
explained <- explained[explained$script == "validate_oc_simulation.R", ]
rows <- list()
seed <- 1
for (nm in names(scenarios)) {
  for (d in c(0, 0.3)) {
    des <- scenarios[[nm]](d)
    nrm <- oc_2in1(des)
    sim <- oc_2in1(des, method = "simulation", nsim = NSIM, seed = seed)
    seed <- seed + 1
    for (q in c("prob_expand", "power_phase2", "power_phase3", "power")) {
      v <- nrm[[q]] + if (TAMPER) 0.02 else 0
      diff <- v - sim[[q]]
      se <- sim$mc_se[[q]]
      key <- paste(nm, d, q, sep = "|")
      verdict <- if (abs(diff) <= 4 * se) "PASS" else "FAIL"
      if (key %in% explained$item) {
        ref <- explained$reference[explained$item == key]
        verdict <- if (abs(sim[[q]] - ref) <= 4 * se) "EXPLAINED" else "FAIL"
      }
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = nm, effect = d, quantity = q, normal = v,
        simulation = sim[[q]], mc_se = se, difference = diff,
        verdict = verdict)
    }
  }
}
res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "validate_oc_simulation.csv"),
                 row.names = FALSE)
print(table(res$verdict))
