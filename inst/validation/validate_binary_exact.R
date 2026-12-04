# Validation: exact calculation for binary endpoints (oc_2in1, type1_2in1
# and size_2in1 with method = "exact") against the original implementation,
# adaptive2in1binary::power.2in1.binary(), test.size.2in1.binary(),
# RR.binary() and sample.size.2in1.binary() (Homma and Yoshida, 2026).
#
# The package keeps the summation of the original, so the values must agree
# to rounding error (PASS when the absolute difference is at most 1e-10),
# with one registered exception (explained.csv, item "tie_handling"): for the
# Z-pooled and Boschloo tests, the package counts tied tables as equally
# extreme, as in the formula of the article (Appendix A), whereas the
# original accumulates tied tables in their order. A difference for these
# tests is EXPLAINED only when the value of the package agrees (within
# 1e-10) with an independent calculation in this script: rejection regions
# from the definition of the p-value (brute force over all tables) and a
# loop over all numbers of responders. The rejection regions of the package
# are also compared with those of the definition (PASS when no cell
# differs), and the cells where the original differs are reported (INFO).
#
# scan_2in1(method = "exact") is compared at all cutpoints (all values of
# the observed risk difference) with power.2in1.binary() and
# test.size.2in1.binary() with cutpoint = NA, under the same rules.
#
# Requires the adaptive2in1binary package (Rpackage/adaptive2in1binary):
#   devtools::install("../adaptive2in1binary")   # once
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_binary_exact.R")   # several minutes

TAMPER <- FALSE  # TRUE perturbs the package values and one rejection
                 # region (the check must FAIL)
if (!requireNamespace("adaptive2in1binary", quietly = TRUE)) {
  stop("Install adaptive2in1binary first (see the header of this script).")
}
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"))
tie_registered <- any(explained$script == "validate_binary_exact.R" &
                        explained$item == "tie_handling")

# Rejection region from the definition of the p-value: the supremum over
# theta (the grid of the original) of the probability of all tables whose
# statistic is at least as extreme, ties included
rr_cache <- list()
rr_definition <- function(N1, N2, alpha, test) {
  key <- paste(N1, N2, alpha, test)
  if (!is.null(rr_cache[[key]])) return(rr_cache[[key]])
  i <- rep(0:N1, N2 + 1)
  j <- rep(0:N2, each = N1 + 1)
  theta <- seq(0, 1, length.out = 100)
  P <- outer(i, theta, function(a, t) stats::dbinom(a, N1, t)) *
    outer(j, theta, function(b, t) stats::dbinom(b, N2, t))
  if (test == "zpool") {
    pool <- (i + j) / (N1 + N2)
    stat <- (i / N1 - j / N2) / sqrt(pool * (1 - pool) * (1 / N1 + 1 / N2))
    stat[is.na(stat)] <- 0
    cand <- stat > 1e-8
    extreme <- function(m) stat >= stat[m] - 1e-10 * abs(stat[m])
  } else {
    stat <- stats::phyper(i - 1, N1, N2, i + j, lower.tail = FALSE)
    cand <- stat < min(stat[N2 * i - N1 * j <= 0]) * (1 - 1e-10)
    extreme <- function(m) stat <= stat[m] * (1 + 1e-10)
  }
  p <- rep(1, length(i))
  for (m in which(cand)) {
    p[m] <- max(colSums(P[cand & extreme(m), , drop = FALSE]))
  }
  rr <- matrix(p < alpha - sqrt(.Machine$double.eps), N1 + 1, N2 + 1)
  rr_cache[[key]] <<- rr
  rr
}

# Operating characteristics by a loop over all numbers of responders
oc_reference <- function(p1, p2, N11, N21, N12, N22, N13, N23, cutpoint,
                         R2, R3) {
  go <- 0
  pw2 <- 0
  pw3 <- 0
  f2 <- outer(stats::dbinom(0:N12, N12, p1), stats::dbinom(0:N22, N22, p2))
  f3 <- outer(stats::dbinom(0:N13, N13, p1), stats::dbinom(0:N23, N23, p2))
  for (x11 in 0:N11) {
    for (x21 in 0:N21) {
      pr <- stats::dbinom(x11, N11, p1) * stats::dbinom(x21, N21, p2)
      if (x11 / N11 - x21 / N21 >= cutpoint - sqrt(.Machine$double.eps)) {
        go <- go + pr
        pw3 <- pw3 + pr * sum(f3 * R3[x11 + 1:(N13 + 1), x21 + 1:(N23 + 1)])
      } else {
        pw2 <- pw2 + pr * sum(f2 * R2[x11 + 1:(N12 + 1), x21 + 1:(N22 + 1)])
      }
    }
  }
  c(prob_expand = go, power_phase2 = pw2, power_phase3 = pw3,
    power = pw2 + pw3,
    expected_n = N11 + N21 + (1 - go) * (N12 + N22) + go * (N13 + N23))
}

tests <- c(chisq = "Chisq", fisher = "Fisher", fisher_midp = "Fisher-midP",
           zpool = "Z-pool", boschloo = "Boschloo")
# Scenarios: Table 2 of Homma and Yoshida (2026) and an unbalanced design
# (r = 2) with different levels at the two final analyses
scen <- data.frame(
  name = c(sprintf("table2_pi1_%.1f_C_%.2f", rep(c(0.1, 0.2, 0.3), each = 3),
                   rep(c(0.15, 0.30, 0.45), 3)), "r2_alpha_0.05_0.025"),
  p1 = c(rep(0.35, 9), 0.5), p2 = c(rep(0.05, 9), 0.3),
  N11 = c(rep(c(7, 13, 19), each = 3), 24),
  N21 = c(rep(c(7, 13, 19), each = 3), 12),
  N12 = c(rep(19, 9), 24), N22 = c(rep(19, 9), 12),
  N13 = c(rep(c(56, 50, 44), each = 3), 56),
  N23 = c(rep(c(56, 50, 44), each = 3), 28),
  cutpoint = c(rep(c(0.15, 0.30, 0.45), 3), 0.1),
  alpha2 = c(rep(0.025, 9), 0.05), alpha3 = 0.025)

rows <- list()
add_row <- function(scenario, test, quantity, original, package, definition,
                    verdict) {
  rows[[length(rows) + 1L]] <<- data.frame(
    scenario = scenario, test = test, quantity = quantity,
    adaptive2in1binary = original, package = package,
    definition = definition, verdict = verdict)
}
for (k in seq_len(nrow(scen))) {
  s <- scen[k, ]
  n <- c(s$N11 + s$N21, s$N11 + s$N21 + s$N12 + s$N22,
         s$N11 + s$N21 + s$N13 + s$N23)
  des <- design_2in1(y = endpoint_binary(p_trt = s$p1, p_ctl = s$p2),
                     n = n, cutpoint = s$cutpoint, cutpoint_scale = "effect",
                     allocation = s$N11 / (s$N11 + s$N21),
                     alpha = c(s$alpha2, s$alpha3))
  orig <- as.data.frame(adaptive2in1binary::power.2in1.binary(
    s$p1, s$p2, s$N11, s$N21, s$N12, s$N22, s$N13, s$N23, s$cutpoint,
    s$alpha2, s$alpha3))
  orig_size <- as.data.frame(adaptive2in1binary::test.size.2in1.binary(
    s$N11, s$N21, s$N12, s$N22, s$N13, s$N23, s$cutpoint, s$alpha2,
    s$alpha3))
  for (tst in names(tests)) {
    o <- orig[as.character(orig$Test) == tests[[tst]], ]
    oc <- oc_2in1(des, method = "exact", test = tst)
    t1 <- type1_2in1(des, method = "exact", test = tst)
    pkg <- c(prob_expand = oc[["prob_expand"]],
             power_phase2 = oc[["power_phase2"]],
             power_phase3 = oc[["power_phase3"]], power = oc[["power"]],
             expected_n = oc[["expected_n"]], test_size = t1[["max_type1"]])
    ref <- c(o$Go.prob, o$Power.2, o$Power.3, o$Power.Total, o$ESS,
             orig_size$Test.size[as.character(orig_size$Test) ==
                                    tests[[tst]]])
    if (TAMPER) pkg <- pkg + 1e-6
    verdict <- ifelse(abs(pkg - ref) <= 1e-10, "PASS", "FAIL")
    def <- rep(NA_real_, length(pkg))
    if (tst %in% c("zpool", "boschloo") && any(verdict == "FAIL")) {
      R2 <- rr_definition(s$N11 + s$N12, s$N21 + s$N22, s$alpha2, tst)
      R3 <- rr_definition(s$N11 + s$N13, s$N21 + s$N23, s$alpha3, tst)
      args <- list(N11 = s$N11, N21 = s$N21, N12 = s$N12, N22 = s$N22,
                   N13 = s$N13, N23 = s$N23, cutpoint = s$cutpoint,
                   R2 = R2, R3 = R3)
      size <- max(vapply(seq(0, 1, length.out = 100), function(p) {
        do.call(oc_reference, c(list(p1 = p, p2 = p), args))[["power"]]
      }, numeric(1)))
      def <- c(do.call(oc_reference, c(list(p1 = s$p1, p2 = s$p2), args)),
               test_size = size)
      ok <- tie_registered & abs(pkg - def) <= 1e-10
      verdict <- ifelse(verdict == "FAIL" & ok, "EXPLAINED", verdict)
    }
    for (q in seq_along(pkg)) {
      add_row(s$name, tst, names(pkg)[q], ref[q], pkg[[q]], def[q],
              verdict[q])
    }
  }
}

# Rejection regions of the unconditional tests in all analyses
analyses <- unique(rbind(
  data.frame(N1 = scen$N11 + scen$N12, N2 = scen$N21 + scen$N22,
             alpha = scen$alpha2),
  data.frame(N1 = scen$N11 + scen$N13, N2 = scen$N21 + scen$N23,
             alpha = scen$alpha3)))
for (k in seq_len(nrow(analyses))) {
  a <- analyses[k, ]
  lab <- sprintf("N1 = %d, N2 = %d, alpha = %g", a$N1, a$N2, a$alpha)
  for (tst in c("zpool", "boschloo")) {
    def <- rr_definition(a$N1, a$N2, a$alpha, tst)
    pkg <- .rr_binary(a$N1, a$N2, a$alpha, tests[[tst]])
    if (TAMPER) pkg[1, 1] <- !pkg[1, 1]
    orig <- adaptive2in1binary::RR.binary(a$N1, a$N2, a$alpha, tests[[tst]])
    n_pkg <- sum(pkg != def)
    n_orig <- sum(orig != def)
    add_row(lab, tst, "rejection region: cells differing from definition",
            n_orig, n_pkg, 0, if (n_pkg == 0) "PASS" else "FAIL")
    if (n_orig > 0) {
      cells <- which(orig != def, arr.ind = TRUE) - 1
      add_row(lab, tst, paste("adaptive2in1binary differs at",
                              paste(sprintf("(%d,%d)", cells[, 1],
                                            cells[, 2]), collapse = " ")),
              n_orig, n_pkg, 0, "INFO")
    }
  }
}
# Maximum sample size: size_2in1(method = "exact") against
# adaptive2in1binary::sample.size.2in1.binary() for Cases A and B of Table 1
# of Homma and Yoshida (2026) (p1 = 0.6, pi1 = pi2 = 0.3, target power 0.8,
# alpha2 = alpha3 = 0.025). The package starts the search of each test from
# the traditional sample size of that test (Section 3.3.2 of the article),
# whereas the original starts from the smallest over the five tests, so the
# sample sizes must agree whenever the starting value does not matter. A
# difference in the probabilities at the same sample sizes is EXPLAINED for
# the Z-pooled and Boschloo tests under the same rule as above.
size_scen <- data.frame(
  p2 = rep(c(0.2, 0.3), each = 6), r = rep(rep(1:2, each = 3), 2),
  C = c(0.20, 0.40, 0.60, 0.20, 0.40, 0.60, 0.15, 0.30, 0.45, 0.15, 0.30,
        0.45))
for (k in seq_len(nrow(size_scen))) {
  s <- size_scen[k, ]
  lab <- sprintf("sample size: p2 = %.1f, r = %d, C = %.2f", s$p2, s$r, s$C)
  orig <- as.data.frame(adaptive2in1binary::sample.size.2in1.binary(
    0.6, s$p2, s$r, 0.3, 0.3, s$C, 0.025, 0.025, 0.8))
  des <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = s$p2),
                     n = c(30, 60, 100), cutpoint = s$C,
                     cutpoint_scale = "effect", alpha = 0.025,
                     allocation = s$r / (1 + s$r))
  for (tst in names(tests)) {
    o <- orig[as.character(orig$Test) == tests[[tst]], ]
    sz <- size_2in1(des, power = 0.8, method = "exact", test = tst)
    oc <- oc_2in1(sz[["design"]], method = "exact", test = tst)
    pkg <- c(n_traditional = sz[["n_traditional"]], n_max = sz[["n"]][3],
             prob_expand = oc[["prob_expand"]], power = oc[["power"]],
             expected_n = oc[["expected_n"]])
    ref <- c(o$N.trad, o$N.2in1, o$Go.prob, o$Power.Total, o$ESS)
    if (TAMPER) pkg <- pkg + 1e-6
    verdict <- ifelse(abs(pkg - ref) <= 1e-10, "PASS", "FAIL")
    def <- rep(NA_real_, length(pkg))
    if (tst %in% c("zpool", "boschloo") && all(verdict[1:2] == "PASS") &&
        any(verdict[3:5] == "FAIL")) {
      N <- .binary_stage_sizes(sz[["design"]])
      R2 <- rr_definition(N[["N11"]] + N[["N12"]], N[["N21"]] + N[["N22"]],
                          0.025, tst)
      R3 <- rr_definition(N[["N11"]] + N[["N13"]], N[["N21"]] + N[["N23"]],
                          0.025, tst)
      d <- oc_reference(0.6, s$p2, N[["N11"]], N[["N21"]], N[["N12"]],
                        N[["N22"]], N[["N13"]], N[["N23"]], s$C, R2, R3)
      def <- c(NA_real_, NA_real_, d[["prob_expand"]], d[["power"]],
               d[["expected_n"]])
      ok <- tie_registered & abs(pkg - def) <= 1e-10
      verdict <- ifelse(verdict == "FAIL" & ok %in% TRUE, "EXPLAINED",
                        verdict)
    }
    for (q in seq_along(pkg)) {
      add_row(lab, tst, names(pkg)[q], ref[q], pkg[[q]], def[q], verdict[q])
    }
  }
}

# All cutpoints: scan_2in1(method = "exact") against power.2in1.binary()
# and test.size.2in1.binary() with cutpoint = NA, for Case A of Homma and
# Yoshida (2026) (p1 = 0.6, p2 = 0.2, total maximum sample size 60,
# pi1 = pi2 = 0.3) with r = 1 and r = 2. One row per quantity and test,
# with the values at the cutpoint of the largest absolute difference.
scan_scen <- data.frame(name = c("scan_caseA_r1", "scan_caseA_r2"),
                        N11 = c(9, 12), N21 = c(9, 6), N12 = c(9, 12),
                        N22 = c(9, 6), N13 = c(21, 28), N23 = c(21, 14))
for (k in seq_len(nrow(scan_scen))) {
  s <- scan_scen[k, ]
  n1 <- c(s$N11, s$N11 + s$N12, s$N11 + s$N13)
  n2 <- c(s$N21, s$N21 + s$N22, s$N21 + s$N23)
  des <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
                     n = n1 + n2, cutpoint = 0.4, cutpoint_scale = "effect",
                     allocation = s$N11 / (s$N11 + s$N21))
  sc <- scan_2in1(des, method = "exact", test = names(tests))$results
  orig <- as.data.frame(adaptive2in1binary::power.2in1.binary(
    0.6, 0.2, s$N11, s$N21, s$N12, s$N22, s$N13, s$N23, NA, 0.025, 0.025))
  orig_size <- as.data.frame(adaptive2in1binary::test.size.2in1.binary(
    s$N11, s$N21, s$N12, s$N22, s$N13, s$N23, NA, 0.025, 0.025))
  key <- function(v) sprintf("%.10f", v)
  same_cut <- setequal(key(sc$cutpoint), key(orig$cutpoint))
  if (TAMPER) same_cut <- FALSE
  add_row(s$name, "all", "cutpoints: same set as cutpoint = NA",
          length(unique(key(orig$cutpoint))),
          length(unique(key(sc$cutpoint))), NA_real_,
          if (same_cut) "PASS" else "FAIL")
  for (tst in names(tests)) {
    p <- sc[sc$test == tst, ]
    o <- orig[as.character(orig$Test) == tests[[tst]], ]
    o <- o[match(key(p$cutpoint), key(o$cutpoint)), ]
    os <- orig_size[as.character(orig_size$Test) == tests[[tst]], ]
    os <- os[match(key(p$cutpoint), key(os$cutpoint)), ]
    pkg <- cbind(prob_expand = p$prob_expand,
                 power_phase2 = p$power_phase2,
                 power_phase3 = p$power_phase3, power = p$power,
                 expected_n = p$expected_n, test_size = p$type1)
    ref <- cbind(o$Go.prob, o$Power.2, o$Power.3, o$Power.Total, o$ESS,
                 os$Test.size)
    if (TAMPER) pkg <- pkg + 1e-6
    diff <- abs(pkg - ref)
    for (q in seq_len(ncol(pkg))) {
      verdict <- if (all(diff[, q] <= 1e-10)) "PASS" else "FAIL"
      i_max <- which.max(diff[, q])
      def <- NA_real_
      if (verdict == "FAIL" && tst %in% c("zpool", "boschloo")) {
        # Independent values at the cutpoints where the original differs
        R2 <- rr_definition(s$N11 + s$N12, s$N21 + s$N22, 0.025, tst)
        R3 <- rr_definition(s$N11 + s$N13, s$N21 + s$N23, 0.025, tst)
        bad <- which(diff[, q] > 1e-10)
        dv <- vapply(bad, function(i) {
          args <- list(N11 = s$N11, N21 = s$N21, N12 = s$N12, N22 = s$N22,
                       N13 = s$N13, N23 = s$N23, cutpoint = p$cutpoint[i],
                       R2 = R2, R3 = R3)
          if (q == 6) {
            max(vapply(seq(0, 1, length.out = 100), function(pp) {
              do.call(oc_reference,
                      c(list(p1 = pp, p2 = pp), args))[["power"]]
            }, numeric(1)))
          } else {
            do.call(oc_reference, c(list(p1 = 0.6, p2 = 0.2), args))[[q]]
          }
        }, numeric(1))
        def <- dv[bad == i_max]
        if (tie_registered && all(abs(pkg[bad, q] - dv) <= 1e-10)) {
          verdict <- "EXPLAINED"
        }
      }
      add_row(s$name, tst,
              sprintf("%s at cutpoint %.4f (largest difference of %d)",
                      colnames(pkg)[q], p$cutpoint[i_max], nrow(pkg)),
              ref[i_max, q], pkg[i_max, q], def, verdict)
    }
  }
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "validate_binary_exact.csv"),
                 row.names = FALSE)
print(table(res$verdict))
