# Reproduction of Tian, Wu, Liu and Lin (2025), Pharmaceutical Statistics
# (A flexible seamless phase 2/3 design with biomarker-driven subgroup
# enrichment and sample size re-estimation, doi:10.1002/pst.70026): Table 1
# (null hypothesis).
#
# The design has the four paths of Wu and Lin (2024) (paths_enrich()) with
# d = c + Delta; on the Phase 3 paths the number of OS events is
# re-estimated from the interim statistic Z1 of OS by the rule of Li et al.
# (2024) (ssr_2in1("li2024")). tau = 0.5, rho_xy = 0.7 and rho_xz = 0.5,
# where rho_xz is the correlation of X with Z1 (equations (4) to (9)). The
# article does not give the information fractions and the maxima of the
# formula; Table 1 is reproduced with those of the population of each path
# (back-solved): in the full population 80 of 200 planned OS events at the
# interim analysis, at most 330, and in the subgroup 40 of 110 events, at
# most 170. With one fraction t = 0.4 and nmax / n = 1.65 for both
# populations, Cmin with Delta = 0 is about -0.40 instead of -0.528.
#
# The fixed-sample designs without re-estimation have 200 (110) events or
# the maxima 330 (170) events, with corr(X, Z) = rho_xz sqrt(80 / 200) and
# so on. Cmin is cmin_2in1() of the design with re-estimation (all
# cutpoints moved together, d = c + Delta).
#
# Cmin is compared to the published three decimals (PASS within half a unit
# of the last digit). The probabilities of the decisions and the type I
# error rates come from 100,000 simulated trials: PASS within half a unit
# of the last published digit plus 4 Monte Carlo standard errors (computed
# from the package values).
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Tian2025.R")   # about a minute

TAMPER <- FALSE  # TRUE moves every value across its tolerance (must FAIL)
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

rows <- list()
add <- function(item, published, package, digits, se = 0) {
  tol <- 0.5 * 10^(-digits) + 4 * se
  if (TAMPER) package <- package + 2 * tol
  d <- package - published
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = published, package = package, difference = d,
    mc_se = se, tolerance = tol,
    verdict = if (abs(d) <= tol + 1e-9) "PASS" else "FAIL")
}

b <- qnorm(0.975)
tian_design <- function(c, d, ssr = TRUE, events = c(200, 110)) {
  tau <- 0.5
  rxy <- 0.7
  rxz <- 0.5
  st <- sqrt(tau)
  s <- c("XF", "XS", "YF", "YS", "Z1F", "ZF", "Z1S", "ZS")
  R <- matrix(NA_real_, 8, 8, dimnames = list(s, s))
  diag(R) <- 1
  set <- function(a, bb, v) R[a, bb] <<- R[bb, a] <<- v
  set("XF", "XS", st)
  set("XF", "YF", rxy)
  set("XS", "YS", rxy)
  set("XS", "YF", st * rxy)
  set("XF", "YS", st * rxy)
  tests <- list(phase2_full = c(YF = b), phase2_sub = c(YS = b),
                phase3_full = c(ZF = b), phase3_sub = c(ZS = b))
  if (ssr) {
    set("XF", "Z1F", rxz)
    set("XS", "Z1F", st * rxz)
    set("XS", "Z1S", rxz)
    set("XF", "Z1S", st * rxz)
    p <- paths_enrich(c, d, tests = tests,
                      n = c(phase3_full = 200, phase3_sub = 110),
                      ssr = list(phase3_full = ssr_2in1("li2024", n_max = 330,
                                                        n_interim = 80),
                                 phase3_sub = ssr_2in1("li2024", n_max = 170,
                                                       n_interim = 40)),
                      interim = c(phase3_full = "Z1F", phase3_sub = "Z1S"))
  } else {
    tf <- sqrt(80 / events[1])
    ts <- sqrt(40 / events[2])
    set("XF", "ZF", rxz * tf)
    set("XS", "ZF", st * rxz * tf)
    set("XS", "ZS", rxz * ts)
    set("XF", "ZS", st * rxz * ts)
    p <- paths_enrich(c, d, tests = tests)
  }
  design_kin1(R, p)
}
null <- c(XF = 0, XS = 0, YF = 0, YS = 0, ZF = 0, ZS = 0)
nsim <- 1e5

# Rows of Table 1: Delta, c (NA: c = Cmin), published Cmin, decisions (%)
# and type I error rates (fixed 200 / 110 events, fixed maxima, SSR)
tab1 <- list(
  list(delta = 0, c = NA, cmin = -0.528,
       dec = c(19.07, 10.86, 10.68, 59.39),
       type1 = c(0.0234, 0.0230, 0.0254)),
  list(delta = 0.5, c = NA, cmin = -0.296,
       dec = c(33.35, 4.94, 24.61, 37.10),
       type1 = c(0.0233, 0.0230, 0.0252)),
  list(delta = 2.38, c = 1.867, cmin = -0.444,
       dec = c(96.83, 0.00, 3.17, 0.00),
       type1 = c(0.0192, 0.0185, 0.0192)))
paths <- c("phase2_full", "phase2_sub", "phase3_full", "phase3_sub")
for (r in tab1) {
  lab <- sprintf("Table 1, Delta = %s", format(r$delta))
  cm <- cmin_2in1(tian_design(0, r$delta), interval = c(-2, 2))
  add(paste0(lab, ", Cmin"), r$cmin, cm, 3)
  c0 <- if (is.na(r$c)) cm else r$c
  d0 <- c0 + r$delta
  des <- tian_design(c0, d0)
  oc <- oc_2in1(des, theta = null)
  for (k in seq_along(paths)) {
    pk <- oc$paths$prob[oc$paths$path == paths[k]]
    add(sprintf("%s, probability of %s (%%)", lab, paths[k]), r$dec[k],
        100 * pk, 2, 100 * sqrt(pk * (1 - pk) / nsim))
  }
  t_fix <- oc_2in1(tian_design(c0, d0, ssr = FALSE), theta = null)$power
  t_max <- oc_2in1(tian_design(c0, d0, ssr = FALSE, events = c(330, 170)),
                   theta = null)$power
  t_ssr <- oc$power
  vals <- c(t_fix, t_max, t_ssr)
  nm <- c("200 / 110 events without SSR", "330 / 170 events without SSR",
          "with SSR")
  for (k in 1:3) {
    add(sprintf("%s, type I error rate, %s", lab, nm[k]), r$type1[k],
        vals[k], 4, sqrt(vals[k] * (1 - vals[k]) / nsim))
  }
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "reproduce_Tian2025.csv"),
                 row.names = FALSE)
print(table(res$verdict))
