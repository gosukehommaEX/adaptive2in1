# Validation of paths with sample size re-estimation in designs created by
# design_kin1() (ssr of path_kin1(); Tian, Wu, Liu and Lin (2025),
# Pharmaceutical Statistics, doi:10.1002/pst.70026):
#   (a) a design with one decision statistic X, a Phase 2 path and a
#       Phase 3 path with re-estimation, against the same design created by
#       design_2in1() with ssr_2in1("li2024") (Li et al., 2024; a separate
#       implementation of v0.2): probability of expansion, power of each
#       path and expected sample size of the Phase 3 path, PASS within 1e-8;
#   (b) with n_max equal to the planned sample size the re-estimation never
#       changes the sample size, and the design must equal the design
#       without re-estimation, with corr(X, Z) = corr(X, Z1) sqrt(n_interim
#       / n): probabilities of the paths and of rejection, PASS within 1e-8;
#   (c) the normal-theory probabilities against simulation of the
#       statistics (oc_2in1(method = "simulation"), 200,000 draws per path;
#       the final statistic is drawn from the interim statistic, the
#       re-estimated sample size and an independent increment): PASS within
#       4 Monte Carlo standard errors (the expected sample size within 4
#       standard errors estimated from the draws);
#   (d) the type I error rate of the design of Tian et al. (2025, Table 1)
#       at c = 0, d = 0.5 and Cmin for Delta = 0, 0.5 and 2.38, against an
#       independent Python implementation (adaptive quadrature over Z1 with
#       scipy.integrate.quad split at the kinks of the re-estimated sample
#       size, bivariate normal probabilities by adaptive quadrature): PASS
#       within 1e-9 (type I error rate) and 1e-6 (Cmin).
#
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_kin1_ssr.R")   # about a minute

TAMPER <- FALSE  # TRUE moves each package value across its tolerance (the
                 # checks must FAIL)
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
za <- stats::qnorm(0.975)
rows <- list()
add_eq <- function(source, item, reference, package, tol) {
  if (TAMPER) package <- package + 10 * tol
  rows[[length(rows) + 1L]] <<- data.frame(
    source = source, item = item, reference = reference, package = package,
    difference = package - reference, tolerance = tol,
    verdict = if (abs(package - reference) <= tol) "PASS" else "FAIL")
}

# (a) Against design_2in1() with ssr_2in1("li2024") ----------------------
kin1_of <- function(des) {
  s <- c("X", "Y", "Z1", "Z")
  R <- matrix(NA_real_, 4, 4, dimnames = list(s, s))
  diag(R) <- 1
  R["X", "Y"] <- R["Y", "X"] <- des$corr[["xy"]]
  R["X", "Z1"] <- R["Z1", "X"] <- des$ssr$corr_xz1
  design_kin1(R, list(
    phase2 = path_kin1(list(X = c(-Inf, des$cutpoint_z)),
                       tests = c(Y = des$crit[1]), n = des$n[2]),
    phase3 = path_kin1(list(X = c(des$cutpoint_z, Inf)),
                       tests = c(Z = des$crit[2]), n = des$n[3],
                       ssr = des$ssr, interim = "Z1")),
    mean = c(X = des$mean[["x"]], Y = des$mean[["y"]], Z = des$mean[["z"]]))
}
li_cases <- list(
  list(hr = c(0.55, 0.617), cut = 2.206, nmax = 330),
  list(hr = c(0.7, 0.7), cut = -0.596, nmax = 330),
  list(hr = c(1, 1), cut = 0, nmax = 1600),
  list(hr = c(0.8, 0.75), cut = 1, nmax = 250))
for (i in seq_along(li_cases)) {
  cs <- li_cases[[i]]
  des <- design_2in1(y = endpoint_tte(hr = cs$hr[1]),
                     z = endpoint_tte(hr = cs$hr[2]),
                     x = endpoint_binary(p_trt = 0.25, p_ctl = 0.1),
                     n = c(120, 118, 180), cutpoint = cs$cut,
                     stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(60 / 180)),
                     ssr = ssr_2in1("li2024", n_max = cs$nmax,
                                    n_interim = 60))
  ref <- .oc_ssr(des, des$mean)
  ok <- oc_2in1(kin1_of(des))
  src <- "Against design_2in1() with ssr_2in1(\"li2024\")"
  lab <- sprintf("case %d", i)
  add_eq(src, paste(lab, "prob_expand"), ref[["prob_expand"]],
         ok$paths$prob[2], 1e-8)
  add_eq(src, paste(lab, "power_phase2"), ref[["power_phase2"]],
         ok$paths$reject[1], 1e-8)
  add_eq(src, paste(lab, "power_phase3"), ref[["power_phase3"]],
         ok$paths$reject[2], 1e-8)
  add_eq(src, paste(lab, "expected_n_phase3"), ref[["expected_n_phase3"]],
         ok$paths$n[2], 1e-6)
}

# (b) n_max equal to the planned sample size ------------------------------
tian_like <- function(c, d, ssr, nmax = c(200, 110)) {
  st <- sqrt(0.5)
  s <- c("XF", "XS", "YF", "YS", "Z1F", "ZF", "Z1S", "ZS")
  R <- matrix(NA_real_, 8, 8, dimnames = list(s, s))
  diag(R) <- 1
  set <- function(a, b, v) R[a, b] <<- R[b, a] <<- v
  set("XF", "XS", st)
  set("XF", "YF", 0.7)
  set("XS", "YS", 0.7)
  set("XS", "YF", st * 0.7)
  set("XF", "YS", st * 0.7)
  tests <- list(phase2_full = c(YF = za), phase2_sub = c(YS = za),
                phase3_full = c(ZF = za), phase3_sub = c(ZS = za))
  if (ssr) {
    set("XF", "Z1F", 0.5)
    set("XS", "Z1F", st * 0.5)
    set("XS", "Z1S", 0.5)
    set("XF", "Z1S", st * 0.5)
    p <- paths_enrich(c, d, tests = tests,
                      n = c(phase3_full = 200, phase3_sub = 110),
                      ssr = list(phase3_full = ssr_2in1("li2024",
                                                        n_max = nmax[1],
                                                        n_interim = 80),
                                 phase3_sub = ssr_2in1("li2024",
                                                       n_max = nmax[2],
                                                       n_interim = 40)),
                      interim = c(phase3_full = "Z1F", phase3_sub = "Z1S"))
  } else {
    tf <- sqrt(80 / 200)
    ts <- sqrt(40 / 110)
    set("XF", "ZF", 0.5 * tf)
    set("XS", "ZF", st * 0.5 * tf)
    set("XS", "ZS", 0.5 * ts)
    set("XF", "ZS", st * 0.5 * ts)
    p <- paths_enrich(c, d, tests = tests,
                      n = c(phase3_full = 200, phase3_sub = 110))
  }
  design_kin1(R, p)
}
for (th in list(c(XF = 0, XS = 0, YF = 0, YS = 0, ZF = 0, ZS = 0),
                c(XF = 1, XS = 1.5, YF = 1, YS = 1.5, ZF = 2.5, ZS = 3))) {
  o1 <- oc_2in1(tian_like(0.2, 0.7, TRUE), theta = th)
  o0 <- oc_2in1(tian_like(0.2, 0.7, FALSE), theta = th)
  for (k in seq_len(nrow(o1$paths))) {
    for (v in c("prob", "reject")) {
      add_eq("n_max equal to the planned sample size",
             sprintf("mean of XF %s, %s, %s", format(th[["XF"]]),
                     o1$paths$path[k], v),
             o0$paths[[v]][k], o1$paths[[v]][k], 1e-8)
    }
  }
}
# (the designs of (b) use n_max = 200 and 110 through the default 'nmax')

# (c) Against simulation of the statistics --------------------------------
sim_cases <- list(
  list(c = 0, d = 0.5, nmax = c(330, 170),
       th = c(XF = 0, XS = 0, YF = 0, YS = 0, ZF = 0, ZS = 0)),
  list(c = 0.5, d = 1, nmax = c(330, 170),
       th = c(XF = 1, XS = 1.5, YF = 1, YS = 1.5, ZF = 2, ZS = 2.5)),
  list(c = -0.5, d = 0, nmax = c(Inf, 400),
       th = c(XF = 0.5, XS = 0.5, YF = 0.5, YS = 0.5, ZF = 1, ZS = 1)))
for (i in seq_along(sim_cases)) {
  cs <- sim_cases[[i]]
  des <- tian_like(cs$c, cs$d, TRUE, cs$nmax)
  on <- oc_2in1(des, theta = cs$th)
  set.seed(500 + i)
  os <- oc_2in1(des, theta = cs$th, method = "simulation", nsim = 2e5)
  for (k in seq_len(nrow(on$paths))) {
    for (v in c("prob", "reject")) {
      se <- os$mc_se$paths[[v]][k]
      add_eq("Normal theory against simulation",
             sprintf("case %d, %s, %s", i, on$paths$path[k], v),
             os$paths[[v]][k], on$paths[[v]][k], max(4 * se, 1e-6))
    }
  }
}
# Expected sample size of the Phase 3 paths: simulation by hand to get the
# standard error from the draws
for (i in 1:2) {
  cs <- sim_cases[[i]]
  des <- tian_like(cs$c, cs$d, TRUE, cs$nmax)
  on <- oc_2in1(des, theta = cs$th)
  set.seed(600 + i)
  for (k in c("phase3_full", "phase3_sub")) {
    p <- des$paths[[k]]
    mu <- des$mean
    mu[names(cs$th)] <- cs$th
    nsim <- 2e5
    s <- c(names(p$region), p$interim)
    m <- mu[s]
    m[[p$interim]] <- mu[[names(p$tests)]] / sqrt(p$n) * sqrt(p$ssr$n_interim)
    z <- mvtnorm::rmvnorm(nsim, unname(m), unname(des$corr[s, s]))
    colnames(z) <- s
    inr <- rep(TRUE, nsim)
    for (v in names(p$region)) {
      inr <- inr & z[, v] >= p$region[[v]][1] & z[, v] < p$region[[v]][2]
    }
    ns <- .n_star(list(ssr = p$ssr, n = c(NA, NA, p$n),
                       crit = c(NA, p$tests[[1]])), z[inr, p$interim])
    add_eq("Normal theory against simulation",
           sprintf("case %d, %s, expected sample size", i, k), mean(ns),
           on$paths$n[on$paths$path == k],
           4 * stats::sd(ns) / sqrt(length(ns)))
  }
}

# (d) Against an independent Python implementation -------------------------
src <- "Tian et al. (2025) design against Python"
tian <- function(c, d) tian_like(c, d, TRUE, c(330, 170))
null <- c(XF = 0, XS = 0, YF = 0, YS = 0, ZF = 0, ZS = 0)
add_eq(src, "type I error rate at c = 0, d = 0.5", 0.02346413345439405,
       oc_2in1(tian(0, 0.5), theta = null)$power, 1e-9)
py_cmin <- c("0" = -0.5276073197299181, "0.5" = -0.2964158577708561,
             "2.38" = -0.4441874995967236)
for (dl in names(py_cmin)) {
  add_eq(src, sprintf("Cmin, Delta = %s", dl), py_cmin[[dl]],
         cmin_2in1(tian(0, as.numeric(dl)), interval = c(-2, 2)), 1e-6)
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "validate_kin1_ssr.csv"),
                 row.names = FALSE)
print(table(res$verdict))
