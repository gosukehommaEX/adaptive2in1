# Validation of the weighted (CHW) test and of sample size re-estimation:
# the numerical integration of oc_2in1() (method = "normal") against
#   (1) patient-level simulation with simulate_2in1() (continuous
#       endpoints), and
#   (2) a statistic-level simulation written in this script from the
#       articles (Bai and Deng, 2019, equation (3); Cui et al., 2019,
#       Section 2; Li et al., 2024, equations (1) to (3)), which does not
#       call the package. It also covers the time-to-event setting of Li et
#       al. (2024, Section 4.1), for which patient-level simulation is not
#       available.
# Verdict PASS when the difference is within 4 Monte Carlo standard errors.
# The patient-level simulation rounds the re-estimated sample size up to an
# integer; the statistic-level simulation does not.
#
# Properties checked to 1e-8:
#   - rule "li2024" with n_max = n[3] gives the design without
#     re-estimation (numerical integration against the bivariate normal
#     probabilities of v0.1);
#   - the weighted test with the default weight n[1] / n[2] gives the
#     conventional Phase 2 path (Bai and Deng, 2019);
#   - with X, Y and Z the same endpoint and the same weight on both paths,
#     the type I error rate of the weighted test is alpha for any cutpoint,
#     with or without rule "cui2019";
#   - the re-estimated sample size attains the target conditional power
#     where it is not truncated (Li et al., 2024, equation (3); Cui et al.,
#     2019, Section 2).
#
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_ssr_chw.R")   # a few minutes

TAMPER <- FALSE  # TRUE adds 0.02 to the normal probabilities, 10% to the
                 # expected sample sizes and 1e-6 to the properties (the
                 # checks must FAIL)
NSIM_PATIENT <- 20000
NSIM_STAT <- 200000
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
za <- stats::qnorm(0.975)
zb <- stats::qnorm(0.9)

# Cutpoint of Cui et al. (2019), Table 2: CP(c; nmax1) = p1
cp_cui <- function(x, m, n1 = 80, w = 0.6) {
  stats::pnorm((za - sqrt(w) * x) / sqrt(1 - w) - x * sqrt((m - n1) / n1),
               lower.tail = FALSE)
}
c_cui <- stats::uniroot(function(x) cp_cui(x, 525) - 0.4, c(0.01, 5),
                        tol = 1e-12)$root

# Scenarios: the package design and the parameters of the statistic-level
# simulation, written from the articles. 'unit' is the mean of the
# statistic of the final endpoint per square root of the sample size (or
# number of events); 'mx' and 'my' are the means of X and of the
# conventional Phase 2 statistic; 'rho_xy' and 'rho_x1' are the
# correlations of X with Y and with the interim statistic Z1 of Z (on
# 'n_int'); 'w' is the weight (NA for the conventional test).
scenarios <- list(
  bai_chw = function(d) list(
    design = design_2in1(y = endpoint_continuous(delta = d),
                         n = c(100, 200, 600), cutpoint = 1.5,
                         final_test = "chw"),
    patient = TRUE,
    p = list(unit = d / 2, mx = d * sqrt(100 / 4), my = d * sqrt(200 / 4),
             rho_xy = sqrt(0.5), rho_x1 = 1, n = c(100, 200, 600),
             n_int = 100, cut = 1.5, w = 0.5, w2 = 0.5, rule = "none")),
  cui2019 = function(d) list(
    design = design_2in1(y = endpoint_continuous(delta = d),
                         n = c(160, 200, 1050), cutpoint = c_cui,
                         final_test = "chw", chw_weight = 0.6,
                         ssr = ssr_2in1("cui2019", p_switch = 0.5,
                                        n_switch = 270)),
    patient = TRUE,
    p = list(unit = d / 2, mx = d * sqrt(160 / 4), my = d * sqrt(200 / 4),
             rho_xy = sqrt(160 / 200), rho_x1 = 1, n = c(160, 200, 1050),
             n_int = 160, cut = c_cui, w = 0.6, w2 = 0.6, rule = "cui2019",
             p_switch = 0.5, n_switch = 270)),
  li_same = function(d) list(
    design = design_2in1(y = endpoint_continuous(delta = d),
                         n = c(100, 200, 400), cutpoint = 1,
                         ssr = ssr_2in1("li2024", n_max = 800)),
    patient = TRUE,
    p = list(unit = d / 2, mx = d * sqrt(100 / 4), my = d * sqrt(200 / 4),
             rho_xy = sqrt(0.5), rho_x1 = 1, n = c(100, 200, 400),
             n_int = 100, cut = 1, w = NA, w2 = NA, rule = "li2024",
             n_max = 800)),
  li_same_chw = function(d) list(
    design = design_2in1(y = endpoint_continuous(delta = d),
                         n = c(100, 200, 400), cutpoint = 1,
                         final_test = "chw",
                         ssr = ssr_2in1("li2024", n_max = 800)),
    patient = TRUE,
    p = list(unit = d / 2, mx = d * sqrt(100 / 4), my = d * sqrt(200 / 4),
             rho_xy = sqrt(0.5), rho_x1 = 1, n = c(100, 200, 400),
             n_int = 100, cut = 1, w = 0.25, w2 = 0.25, rule = "li2024",
             n_max = 800)),
  li_diff_x = function(d) list(
    design = design_2in1(y = endpoint_continuous(delta = d),
                         x = endpoint_continuous(delta = 1.2 * d),
                         n = c(100, 200, 400), cutpoint = 1,
                         endpoint_corr = c(xy = 0.6),
                         ssr = ssr_2in1("li2024", n_max = 800,
                                        n_interim = 150)),
    patient = TRUE,
    p = list(unit = d / 2, mx = 1.2 * d * sqrt(100 / 4),
             my = d * sqrt(200 / 4), rho_xy = 0.6 * sqrt(100 / 200),
             rho_x1 = 0.6 * sqrt(100 / 150), n = c(100, 200, 400),
             n_int = 150, cut = 1, w = NA, w2 = NA, rule = "li2024",
             n_max = 800)),
  li_tte = function(d) list(
    design = design_2in1(y = endpoint_tte(hr = exp(-d)),
                         z = endpoint_tte(hr = exp(-d)),
                         x = endpoint_binary(p_trt = 0.1 + d / 2.4,
                                             p_ctl = 0.1),
                         n = c(120, 118, 180), cutpoint = 2.206,
                         stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(60 / 180)),
                         ssr = ssr_2in1("li2024", n_max = 330,
                                        n_interim = 60)),
    patient = FALSE,
    p = list(unit = d / 2,
             mx = (d / 2.4) / sqrt((0.1 * 0.9 + (0.1 + d / 2.4) *
                                      (0.9 - d / 2.4)) / 60),
             my = d * sqrt(118 / 4), rho_xy = 0.7, rho_x1 = 0.5,
             n = c(120, 118, 180), n_int = 60, cut = 2.206, w = NA, w2 = NA,
             rule = "li2024", n_max = 330)),
  li_tte_chw = function(d) list(
    design = design_2in1(y = endpoint_tte(hr = exp(-d)),
                         z = endpoint_tte(hr = exp(-d)),
                         x = endpoint_binary(p_trt = 0.1 + d / 2.4,
                                             p_ctl = 0.1),
                         n = c(120, 118, 180), cutpoint = 2.206,
                         stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(60 / 180)),
                         final_test = "chw",
                         ssr = ssr_2in1("li2024", n_max = 330,
                                        n_interim = 60)),
    patient = FALSE,
    p = list(unit = d / 2,
             mx = (d / 2.4) / sqrt((0.1 * 0.9 + (0.1 + d / 2.4) *
                                      (0.9 - d / 2.4)) / 60),
             my = d * sqrt(118 / 4), rho_xy = 0.7, rho_x1 = 0.5,
             n = c(120, 118, 180), n_int = 60, cut = 2.206, w = 1 / 3,
             w2 = NA, rule = "li2024", n_max = 330))
)
# Effects: d is the standardized difference of the continuous endpoints or
# minus the log hazard ratio (li_tte: d = 0.357 is HR 0.7 with ORR 0.1
# versus 0.249)
effects <- list(bai_chw = c(0, 0.3), cui2019 = c(0, 0.3),
                li_same = c(0, 0.25), li_same_chw = c(0, 0.25),
                li_diff_x = c(0, 0.25), li_tte = c(0, -log(0.7)),
                li_tte_chw = c(0, -log(0.7)))

# Re-estimated sample size from the articles
n_star <- function(p, z1) {
  n3 <- p$n[3]
  if (p$rule == "none") return(rep(n3, length(z1)))
  if (p$rule == "li2024") {
    # Li et al. (2024), equation (3)
    ni <- p$n_int
    n2s <- ni / z1^2 * ((za * sqrt(n3) - z1 * sqrt(ni)) / sqrt(n3 - ni) +
                          zb)^2
    t <- ni / n3
    big <- z1 >= za * sqrt(t) + zb * sqrt(t * (1 - t))
    return(ifelse(big, n3, pmin(p$n_max, pmax(n3, ni + n2s))))
  }
  # Cui et al. (2019), Section 2 (CP and m with the interim size n[1])
  n1 <- p$n[1]
  w <- p$w
  cp <- stats::pnorm((za - sqrt(w) * z1) / sqrt(1 - w) -
                       z1 * sqrt((p$n_switch - n1) / n1), lower.tail = FALSE)
  m <- n1 + ((za - sqrt(w) * z1) / sqrt(1 - w) + zb)^2 * n1 / z1^2
  ifelse(cp > p$p_switch, pmax(p$n[2], pmin(m, n3)), n3)
}

# Statistic-level simulation: X, the conventional Phase 2 statistic Y (or
# the increment V2 of the Phase 2 path for the weighted test), the interim
# statistic Z1 of Z and the increment V of the Phase 3 path
sim_stat <- function(p, nsim) {
  x <- stats::rnorm(nsim)
  z1 <- if (p$rho_x1 >= 1) x else
    p$rho_x1 * x + sqrt(1 - p$rho_x1^2) * stats::rnorm(nsim)
  x <- x + p$mx
  z1 <- z1 + p$unit * sqrt(p$n_int)
  n <- p$n
  if (is.na(p$w2)) {
    y <- p$my + p$rho_xy * (x - p$mx) +
      sqrt(1 - p$rho_xy^2) * stats::rnorm(nsim)
  } else {
    # Weighted Phase 2 statistic (X is the interim statistic of Y)
    v2 <- stats::rnorm(nsim, p$unit * sqrt(n[2] - n[1]))
    y <- sqrt(p$w2) * x + sqrt(1 - p$w2) * v2
  }
  expand <- x >= p$cut
  ns <- n_star(p, if (p$rule == "cui2019") x else z1)
  v <- stats::rnorm(nsim, p$unit * sqrt(ns - p$n_int))
  z3 <- if (is.na(p$w)) {
    (sqrt(p$n_int) * z1 + sqrt(ns - p$n_int) * v) / sqrt(ns)
  } else {
    sqrt(p$w) * z1 + sqrt(1 - p$w) * v
  }
  reject <- ifelse(expand, z3 > za, y > za)
  n_final <- ifelse(expand, ns, n[2])
  data.frame(expand = expand, reject = reject, n_final = n_final)
}
# Quantities of oc_2in1() and their Monte Carlo standard errors
summarize <- function(expand, reject, n_final) {
  m <- length(expand)
  pe <- mean(expand)
  p2 <- mean(!expand & reject)
  p3 <- mean(expand & reject)
  pw <- mean(reject)
  se <- function(q) sqrt(q * (1 - q) / m)
  list(value = c(prob_expand = pe, power_phase2 = p2, power_phase3 = p3,
                 power = pw, expected_n = mean(n_final),
                 expected_n_phase3 = mean(n_final[expand])),
       se = c(se(pe), se(p2), se(p3), se(pw), stats::sd(n_final) / sqrt(m),
              stats::sd(n_final[expand]) / sqrt(sum(expand))))
}

rows <- list()
add_sim <- function(route, nm, d, nrm, s) {
  for (q in names(s$value)) {
    v <- nrm[[q]]
    if (TAMPER) v <- v + if (startsWith(q, "expected")) 0.1 * v else 0.02
    diff <- v - s$value[[q]]
    se <- s$se[match(q, names(s$value))]
    rows[[length(rows) + 1L]] <<- data.frame(
      check = route, scenario = nm, effect = d, quantity = q, normal = v,
      simulation = s$value[[q]], mc_se = se, difference = diff,
      verdict = if (abs(diff) <= 4 * se) "PASS" else "FAIL")
  }
}
add_prop <- function(nm, quantity, a, b, tol = 1e-8) {
  if (TAMPER) a <- a + 1e-6
  rows[[length(rows) + 1L]] <<- data.frame(
    check = "property", scenario = nm, effect = NA_real_,
    quantity = quantity, normal = a, simulation = b, mc_se = NA_real_,
    difference = a - b,
    verdict = if (abs(a - b) <= tol) "PASS" else "FAIL")
}

seed <- 1
for (nm in names(scenarios)) {
  for (d in effects[[nm]]) {
    sc <- scenarios[[nm]](d)
    nrm <- oc_2in1(sc$design)
    set.seed(seed)
    st <- sim_stat(sc$p, NSIM_STAT)
    add_sim("statistic-level", nm, d, nrm,
            summarize(st$expand, st$reject, st$n_final))
    if (sc$patient) {
      sim <- simulate_2in1(sc$design, nsim = NSIM_PATIENT, seed = seed)
      add_sim("patient-level", nm, d, nrm,
              summarize(sim$expand, sim$reject, sim$n_final))
    }
    seed <- seed + 1
  }
}

# Property: rule "li2024" with n_max = n[3] is the design without
# re-estimation
for (d in c(0, 0.25)) {
  args <- list(y = endpoint_continuous(delta = d),
               x = endpoint_continuous(delta = 1.2 * d),
               n = c(100, 200, 400), cutpoint = 1,
               endpoint_corr = c(xy = 0.6))
  plain <- oc_2in1(do.call(design_2in1, args))
  capped <- oc_2in1(do.call(design_2in1, c(args, list(
    ssr = ssr_2in1("li2024", n_max = 400, n_interim = 150)))))
  for (q in c("prob_expand", "power_phase2", "power_phase3", "expected_n")) {
    add_prop(sprintf("li2024 with n_max = n[3], effect %s", d), q,
             capped[[q]], plain[[q]])
  }
}
# Property: default weight n[1] / n[2] gives the conventional Phase 2 path
for (d in c(0, 0.3)) {
  conv <- oc_2in1(design_2in1(y = endpoint_continuous(delta = d),
                              n = c(100, 200, 600), cutpoint = 1.5))
  wtd <- oc_2in1(design_2in1(y = endpoint_continuous(delta = d),
                             n = c(100, 200, 600), cutpoint = 1.5,
                             final_test = "chw"))
  add_prop(sprintf("chw default weight, effect %s", d), "power_phase2",
           wtd$power_phase2, conv$power_phase2)
}
# Property: the weighted test has type I error rate alpha
for (cc in c(-1, 0.5, 1.5, 3)) {
  add_prop(sprintf("chw type I error rate, cutpoint %s", cc), "type1",
           type1_2in1(design_2in1(y = endpoint_continuous(delta = 0.3),
                                  n = c(100, 200, 600), cutpoint = cc,
                                  final_test = "chw",
                                  chw_weight = 0.4))$type1, 0.025)
  add_prop(sprintf("cui2019 type I error rate, cutpoint %s", cc), "type1",
           type1_2in1(design_2in1(y = endpoint_continuous(delta = 0.3),
                                  n = c(160, 200, 1050), cutpoint = cc,
                                  final_test = "chw", chw_weight = 0.6,
                                  ssr = ssr_2in1("cui2019", p_switch = 0.5,
                                                 n_switch = 270)))$type1,
           0.025)
}
# Property: conditional power at the re-estimated sample size (observed
# effect) equals the target where n* is not truncated. For rule "li2024"
# (equation (3)), n* - n_interim is the increment for which the weighted
# statistic with the planned weights t = n_interim / n[3] has conditional
# power 0.9 at the observed effect z1 / sqrt(n_interim).
des_l <- design_2in1(y = endpoint_continuous(delta = 0.25),
                     n = c(100, 200, 400), cutpoint = 1,
                     ssr = ssr_2in1("li2024", n_max = 800))
for (z1 in c(1.15, 1.3, 1.45)) {
  ns <- analyze_2in1(des_l, z_x = z1)$n_final
  ni <- 100
  cp <- stats::pnorm((za * sqrt(400) - z1 * sqrt(ni)) / sqrt(400 - ni) -
                       z1 / sqrt(ni) * sqrt(ns - ni), lower.tail = FALSE)
  add_prop(sprintf("li2024 conditional power at n* (z1 = %s, n* = %.1f)",
                   z1, ns), "conditional power", cp, 0.9)
}
des_c <- scenarios$cui2019(0.3)$design
for (x in c(1.9, 2.1, 2.4)) {
  ns <- analyze_2in1(des_c, z_x = x)$n_final
  add_prop(sprintf("cui2019 conditional power at n* (x = %s, n* = %.1f)",
                   x, ns), "conditional power", cp_cui(x, ns / 2), 0.9)
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "validate_ssr_chw.csv"),
                 row.names = FALSE)
print(table(res$check, res$verdict))
print(res[res$verdict != "PASS", ], row.names = FALSE)
