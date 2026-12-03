# Validation of the calculation engine of designs created by design_kin1():
# the multivariate normal probabilities of oc_2in1() and type1_2in1()
# against
#   (1) a statistic-level simulation written in this script, which draws the
#       statistics of each path from their multivariate normal distribution
#       (Cholesky factor of the correlation matrix of the path) and applies
#       the rules of the path without calling the package. The events of
#       different paths are disjoint, so each path is simulated separately
#       and the standard errors of sums add over the paths. Verdict PASS
#       when the difference is within 4 Monte Carlo standard errors.
#       With a graph, the hypotheses are rejected in this simulation by the
#       closed test written from its definition (the weights of every set
#       of hypotheses by the update of Bretz et al. (2009, Algorithm 1); a
#       set is rejected when one of its p-values is at most its weight times
#       alpha, and a hypothesis when every set containing it is rejected),
#       and the rejection probabilities of single hypotheses are compared
#       with oc_2in1(method = "simulation") (the package's sequentially
#       rejective procedure; standard error of the difference of the two
#       simulations). Scenarios: Jin and Zhang (2021) with graphs G1 and
#       G2, Jin and Zhang (2022) with two arms and three arms with Holm's
#       procedure (correlations of a shared control group assumed).
#
# Properties checked to 1e-8 unless stated:
#   - a design_kin1() design written from a design_2in1() design gives the
#     operating characteristics and type I error rates of v0.1;
#   - a region and its complement give the same probabilities as the two
#     intervals written out;
#   - the probabilities of paths that partition the decision space add to
#     one;
#   - a test with no alpha spent (boundary Inf) equals no test;
#   - the orthant probabilities of four to seven dimensions (Miwa's
#     algorithm with 4097 steps) agree with the algorithm of Genz and Bretz
#     (mvtnorm, up to 2e6 points) within 1e-5 plus three times its error
#     estimate (the largest difference is reported as INFO).
#
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_kin1_engine.R")   # a few minutes

TAMPER <- FALSE  # TRUE adds 0.02 to the probabilities of the package and
                 # ten times the tolerance to the properties (the checks
                 # must FAIL)
NSIM <- 1000000
SEED <- 20261202
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
za <- stats::qnorm(0.975)
rows <- list()
add_sim <- function(scenario, quantity, package, sim, se) {
  if (TAMPER) package <- package + 0.02
  d <- package - sim
  rows[[length(rows) + 1L]] <<- data.frame(
    check = "simulation", scenario = scenario, quantity = quantity,
    package = package, reference = sim, difference = d, mc_se = se,
    tolerance = 4 * se,
    verdict = if (abs(d) <= 4 * se + 1e-12) "PASS" else "FAIL")
}
add_prop <- function(scenario, quantity, package, reference, tol = 1e-8) {
  if (TAMPER) package <- package + 10 * tol
  d <- package - reference
  rows[[length(rows) + 1L]] <<- data.frame(
    check = "property", scenario = scenario, quantity = quantity,
    package = package, reference = reference, difference = d,
    mc_se = NA_real_, tolerance = tol,
    verdict = if (abs(d) <= tol) "PASS" else "FAIL")
}
corr_pairs <- function(stats, pairs) {
  r <- diag(length(stats))
  dimnames(r) <- list(stats, stats)
  r[upper.tri(r) | lower.tri(r)] <- NA
  for (nm in names(pairs)) {
    ab <- strsplit(nm, ".", fixed = TRUE)[[1]]
    r[ab[1], ab[2]] <- r[ab[2], ab[1]] <- pairs[[nm]]
  }
  r
}

# Statistic-level simulation of one path, written from the definition of a
# path: the path is taken when every decision statistic lies in its interval
# [lower, upper) (or, for a complement, when at least one does not), and a
# hypothesis is rejected when one of its statistics exceeds its boundary.
# 'region' is a list of c(lower, upper), 'tests' a named vector of
# boundaries and 'hyp' the hypothesis of each test statistic.
sim_path <- function(corr, mean, region, complement, tests, hyp, nsim,
                     graph = NULL) {
  st <- c(names(region), names(tests))
  r <- corr[st, st, drop = FALSE]
  z <- matrix(stats::rnorm(nsim * length(st)), nsim) %*% chol(r)
  z <- sweep(z, 2, mean[st], "+")
  colnames(z) <- st
  inside <- rep(TRUE, nsim)
  for (v in names(region)) {
    inside <- inside & z[, v] >= region[[v]][1] & z[, v] < region[[v]][2]
  }
  taken <- if (complement) !inside else inside
  if (!is.null(graph)) {
    hs <- names(graph$weights)
    p <- matrix(1, nsim, length(hs), dimnames = list(NULL, hs))
    p[, hyp] <- stats::pnorm(z[, names(tests), drop = FALSE],
                             lower.tail = FALSE)
    rej <- graph_closed(graph, p)
    out <- c(prob = mean(taken), reject = mean(taken & rowSums(rej) > 0))
    for (h in unique(hyp)) out[[h]] <- mean(taken & rej[, h])
    return(out)
  }
  above <- sweep(z[, names(tests), drop = FALSE], 2, tests, ">")
  out <- c(prob = mean(taken),
           reject = mean(taken & rowSums(above) > 0))
  for (h in unique(hyp)) {
    out[[h]] <- mean(taken & rowSums(above[, hyp == h, drop = FALSE]) > 0)
  }
  out
}

# Closed test of a graph for a matrix of p-values (one column per
# hypothesis): returns a logical matrix of rejections.
graph_closed <- function(graph, p) {
  w0 <- unname(graph$weights)
  g0 <- unname(graph$transitions)
  m <- length(w0)
  masks <- 1:(2^m - 1)
  member <- sapply(masks, function(mask) bitwAnd(mask, 2^(0:(m - 1))) > 0)
  set_rej <- sapply(masks, function(k) {
    keep <- member[, k]
    w <- w0
    g <- g0
    act <- rep(TRUE, m)
    for (j in which(!keep)) {
      act[j] <- FALSE
      gn <- matrix(0, m, m)
      for (a in which(act)) {
        w[a] <- w[a] + w[j] * g[j, a]
        for (b in which(act)) {
          den <- 1 - g[a, j] * g[j, a]
          if (a != b && den > 0) {
            gn[a, b] <- (g[a, b] + g[a, j] * g[j, b]) / den
          }
        }
      }
      w[j] <- 0
      g <- gn
    }
    hit <- rep(FALSE, nrow(p))
    for (i in which(keep & w > 0)) hit <- hit | p[, i] <= w[i] * graph$alpha
    hit
  })
  rej <- sapply(seq_len(m), function(j) {
    rowSums(!set_rej[, member[j, ], drop = FALSE]) == 0
  })
  colnames(rej) <- names(graph$weights)
  rej
}

# Compare oc_2in1() with the simulation for a design and means 'mu'
check_design <- function(scenario, corr, paths, mu, graph = NULL) {
  des <- design_kin1(corr, paths, mean = mu, graph = graph)
  oc <- oc_2in1(des)
  sims <- lapply(des$paths, function(p) {
    sim_path(des$corr, des$mean, p$region, p$complement, p$tests,
             unname(p$hypothesis), NSIM, graph)
  })
  for (k in seq_along(sims)) {
    nm <- names(des$paths)[k]
    for (q in c("prob", "reject")) {
      s <- sims[[k]][[q]]
      add_sim(scenario, sprintf("%s, path %s", q, nm),
              oc$paths[[q]][k], s, sqrt(s * (1 - s) / NSIM))
    }
  }
  pw <- sum(vapply(sims, function(s) s[["reject"]], numeric(1)))
  se <- sqrt(sum(vapply(sims, function(s) {
    s[["reject"]] * (1 - s[["reject"]])
  }, numeric(1))) / NSIM)
  add_sim(scenario, "power", oc$power, pw, se)
  if (nrow(oc$hypotheses) > 1L) {
    if (!is.null(graph)) {
      oc <- oc_2in1(des, method = "simulation", nsim = NSIM,
                    seed = SEED + 1)
    }
    for (h in oc$hypotheses$hypothesis) {
      v <- vapply(sims, function(s) if (h %in% names(s)) s[[h]] else 0,
                  numeric(1))
      se <- sqrt(sum(v * (1 - v)) / NSIM)
      if (!is.null(graph)) {
        se <- sqrt(se^2 + oc$mc_se$hypotheses$reject[
          oc$hypotheses$hypothesis == h]^2)
      }
      add_sim(scenario, sprintf("reject %s", h),
              oc$hypotheses$reject[oc$hypotheses$hypothesis == h], sum(v),
              se)
    }
  }
  invisible(des)
}

set.seed(SEED)
# Two paths, one statistic each
check_design("two paths",
             corr_pairs(c("X", "Y", "Z"), c(X.Y = 0.4, X.Z = 0.3)),
             list(phase2 = path_kin1(list(X = c(-Inf, 1.5)), tests = c(Y = za)),
                  phase3 = path_kin1(list(X = c(1.5, Inf)), tests = c(Z = za))),
             c(X = 1.2, Y = 1.8, Z = 2.9))
# Fan et al. (2020), case study (gamma = 2), power and null
gm <- 2
r_fan <- corr_pairs(c("X", "Y", "Z11", "Z12", "Z22", "Z23"),
                    c(X.Y = 0.7, X.Z11 = 0.4, X.Z12 = 0.3, X.Z22 = 0.3 / gm,
                      X.Z23 = 0.2 / gm, Z11.Z12 = 0.8, Z11.Z22 = 0.4 / gm,
                      Z11.Z23 = 0.3 / gm, Z12.Z22 = 0.5 / gm,
                      Z12.Z23 = 0.4 / gm, Z22.Z23 = 0.9))
p_fan <- list(phase2 = path_kin1(list(X = c(-Inf, 0.86)), tests = c(Y = za),
                                 hypothesis = "PFS"),
              phase3 = path_kin1(list(X = c(0.86, Inf)),
                                 tests = c(Z11 = 3.7, Z12 = 2.9, Z22 = 2.3,
                                           Z23 = 2.0),
                                 hypothesis = c("PFS", "PFS", "OS", "OS")))
check_design("Fan case study, alternative", r_fan, p_fan,
             c(X = -log(0.6) * sqrt(60 / 4), Y = -log(0.6) * sqrt(120 / 4),
               Z11 = -log(0.6) * sqrt(300 / 4),
               Z12 = -log(0.6) * sqrt(530 / 4),
               Z22 = -log(0.7) * sqrt(280 / 4),
               Z23 = -log(0.7) * sqrt(350 / 4)))
check_design("Fan case study, null", r_fan, p_fan, 0)
# Three paths with a middle interval
check_design("middle interval",
             corr_pairs(c("X", "Y1", "Y2", "Z"),
                        c(X.Y1 = 0.7, X.Y2 = 0.6, X.Z = 0.4)),
             list(p1 = path_kin1(list(X = c(-Inf, 0.5)), tests = c(Y1 = za)),
                  p2 = path_kin1(list(X = c(0.5, 1.5)), tests = c(Y2 = za)),
                  p3 = path_kin1(list(X = c(1.5, Inf)), tests = c(Z = za))),
             c(X = 0.8, Y1 = 1, Y2 = 1.5, Z = 2.5))
# Two decision statistics, a rectangle and its complement
reg <- list(X1 = c(0.3, Inf), X2 = c(0.1, Inf))
check_design("rectangle and complement",
             corr_pairs(c("X1", "X2", "Y", "Z"),
                        c(X1.X2 = 0.4, X1.Y = 0.6, X2.Y = 0.5, X1.Z = 0.3,
                          X2.Z = 0.25)),
             list(stop = path_kin1(reg, complement = TRUE, tests = c(Y = za)),
                  expand = path_kin1(reg, tests = c(Z = za))),
             c(X1 = 0.5, X2 = -0.2, Y = 0.3, Z = 0.8))
# Decisions over time, K = 4 (Chen et al., 2020, Section 2.1)
K <- 4
xs <- paste0("X", 1:(K - 1))
ys <- paste0("Y", 1:K)
st <- c(xs, ys)
r_t <- matrix(NA_real_, length(st), length(st), dimnames = list(st, st))
diag(r_t) <- 1
for (i in 1:K) for (j in 1:K) {
  if (i < j) {
    r_t[ys[i], ys[j]] <- r_t[ys[j], ys[i]] <- sqrt(i / j)
    if (j < K) r_t[xs[i], xs[j]] <- r_t[xs[j], xs[i]] <- sqrt(i / j)
  }
  if (i <= j && i < K) r_t[xs[i], ys[j]] <- r_t[ys[j], xs[i]] <- 0.6 * sqrt(i / j)
}
p_t <- lapply(1:K, function(k) {
  rg <- list()
  for (i in seq_len(k - 1)) rg[[xs[i]]] <- c(0.2 * i, Inf)
  if (k < K) rg[[xs[k]]] <- c(-Inf, 0.2 * k)
  path_kin1(rg, tests = stats::setNames(za, ys[k]))
})
check_design("decisions over time", r_t, p_t,
             stats::setNames(0.4 * sqrt(c(1:(K - 1), 1:K)), st))
# Group sequential tests on both paths (Chen et al., 2020, Section 3)
by <- bound_2in1(c(150, 200))
bz <- bound_2in1(c(200, 300, 400))
r_gs <- matrix(NA_real_, 6, 6, dimnames = list(
  c("X", "Y1", "Y2", "Z1", "Z2", "Z3"), c("X", "Y1", "Y2", "Z1", "Z2", "Z3")))
diag(r_gs) <- 1
r_gs["Y1", "Y2"] <- r_gs["Y2", "Y1"] <- sqrt(150 / 200)
for (i in 1:2) for (j in (i + 1):3) {
  zi <- paste0("Z", i)
  zj <- paste0("Z", j)
  r_gs[zi, zj] <- r_gs[zj, zi] <- sqrt(c(200, 300, 400)[i] /
                                         c(200, 300, 400)[j])
}
r_gs["X", c("Y1", "Y2")] <- r_gs[c("Y1", "Y2"), "X"] <- 0.8 * sqrt(100 / c(150, 200))
r_gs["X", c("Z1", "Z2", "Z3")] <- r_gs[c("Z1", "Z2", "Z3"), "X"] <-
  0.5 * sqrt(100 / c(200, 300, 400))
check_design("group sequential", r_gs,
             list(path_kin1(list(X = c(-Inf, 0.5)),
                            tests = c(Y1 = by[1], Y2 = by[2])),
                  path_kin1(list(X = c(0.5, Inf)),
                            tests = c(Z1 = bz[1], Z2 = bz[2], Z3 = bz[3]))),
             0.15 * sqrt(c(X = 100, Y1 = 150, Y2 = 200, Z1 = 200, Z2 = 300,
                           Z3 = 400) / 4))
# Graphs G1 and G2 for two endpoints (Jin and Zhang, 2021, scenario 1 with
# corr(X, Z) = (0.6, 0.1)) under an alternative
g1 <- graph_2in1(c(H1 = 0.5, H2 = 0.5), rbind(c(0, 1), c(1, 0)))
g2 <- graph_2in1(c(H1 = 1, H2 = 0), rbind(c(0, 1), c(1, 0)))
r_j21 <- corr_pairs(c("X", "Y1", "Y2", "Z1", "Z2"),
                    c(Y1.Y2 = 0.3, Z1.Z2 = 0.3, Y1.Z1 = 0.2, Y2.Z2 = 0.2,
                      Y1.Z2 = 0.1, Y2.Z1 = 0.1, X.Y1 = 0.8, X.Y2 = 0.2,
                      X.Z1 = 0.6, X.Z2 = 0.1))
p_j21 <- paths_select(c(H1 = "X", H2 = "X"), cutpoint = 1.5,
                      phase2 = c("Y1", "Y2"), phase3 = c("Z1", "Z2"))
mu_j21 <- c(X = 1, Y1 = 2, Y2 = 1.5, Z1 = 3, Z2 = 2.5)
check_design("Jin and Zhang (2021), G1", r_j21, p_j21, mu_j21, g1)
check_design("Jin and Zhang (2021), G2", r_j21, p_j21, mu_j21, g2)
# Two and three arms with a shared control group: correlations within an
# arm b and half of them between arms (assumed)
b_arm <- matrix(c(1, 0.5, 0.3, 0.5, 1, sqrt(120 / 358), 0.3,
                  sqrt(120 / 358), 1), 3)
arms_corr <- function(k) {
  r <- kronecker(matrix(0.5, k, k) + diag(0.5, k), b_arm)
  s <- paste0(c("X", "Y", "Z"), rep(seq_len(k), each = 3))
  dimnames(r) <- list(s, s)
  r
}
p_j22 <- paths_select(c(H1 = "X1", H2 = "X2"), cutpoint = c(1, 0.5),
                      phase2 = c("Y1", "Y2"), phase3 = c("Z1", "Z2"))
check_design("Jin and Zhang (2022), G1, alternative", arms_corr(2), p_j22,
             c(X1 = 1.2, Y1 = 1.8, Z1 = 3, X2 = 0.4, Y2 = 0.6, Z2 = 1), g1)
check_design("Jin and Zhang (2022), G1, null", arms_corr(2), p_j22, 0, g1)
check_design("three arms, Holm", arms_corr(3),
             paths_select(c(H1 = "X1", H2 = "X2", H3 = "X3"),
                          cutpoint = c(1, 0.5, 0),
                          phase2 = c("Y1", "Y2", "Y3"),
                          phase3 = c("Z1", "Z2", "Z3")),
             c(X1 = 1.2, Y1 = 1.8, Z1 = 3, X2 = 0.8, Y2 = 1.2, Z2 = 2,
               X3 = 0.2, Y3 = 0.3, Z3 = 0.5),
             graph_2in1(rep(1 / 3, 3), (1 - diag(3)) / 2))

# Property: v0.1 designs written with design_kin1() -----------------------
v01 <- list(
  same = design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5),
  different = design_2in1(y = endpoint_tte(hr = 0.7), n = c(100, 200, 400),
                          x = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
                          cutpoint = 1.5, stat_corr = c(xy = 0.4, xz = 0.3)),
  alpha = design_2in1(y = endpoint_tte(hr = 0.7), n = c(80, 160, 400),
                      cutpoint = 1, alpha = c(0.025, 0.0125)))
for (nm in names(v01)) {
  d1 <- v01[[nm]]
  dk <- design_kin1(
    corr_pairs(c("X", "Y", "Z"),
               c(X.Y = d1$corr[["xy"]], X.Z = d1$corr[["xz"]])),
    list(path_kin1(list(X = c(-Inf, d1$cutpoint_z)),
                   tests = c(Y = d1$crit[1]), n = d1$n[2]),
         path_kin1(list(X = c(d1$cutpoint_z, Inf)),
                   tests = c(Z = d1$crit[2]), n = d1$n[3])),
    mean = c(X = d1$mean[["x"]], Y = d1$mean[["y"]], Z = d1$mean[["z"]]))
  o1 <- oc_2in1(d1)
  ok <- oc_2in1(dk)
  add_prop(nm, "v0.1 prob_expand", ok$paths$prob[2], o1$prob_expand)
  add_prop(nm, "v0.1 power_phase2", ok$paths$reject[1], o1$power_phase2)
  add_prop(nm, "v0.1 power_phase3", ok$paths$reject[2], o1$power_phase3)
  add_prop(nm, "v0.1 expected_n", ok$expected_n, o1$expected_n, 1e-6)
  # v0.1 takes standardized cutpoints (cutpoint minus the mean of X), the
  # general design the mean of X; with X the same endpoint as Y and Z, v0.1
  # gives the single value at mean zero
  t1 <- type1_2in1(d1, shift = c(-1, 0, 1, 2))
  sh <- if (is.null(t1$curve)) 0 else c(-1, 0, 1, 2)
  mx <- if (is.null(t1$curve)) 0 else d1$cutpoint_z - sh
  t1 <- if (is.null(t1$curve)) t1$type1 else t1$curve$type1
  tk <- type1_2in1(dk, shift = mx)$curve$type1
  for (i in seq_along(sh)) {
    add_prop(nm, sprintf("v0.1 type I error rate, shift %s", sh[i]),
             tk[i], t1[i])
  }
}

# Property: a complement equals the intervals written out ----------------
r3 <- corr_pairs(c("X", "Y", "Z"), c(X.Y = 0.6, X.Z = 0.35))
mu3 <- c(X = 0.4, Y = 1.1, Z = 2.2)
d_c <- design_kin1(r3, list(
  path_kin1(list(X = c(1, Inf)), complement = TRUE, tests = c(Y = za)),
  path_kin1(list(X = c(1, Inf)), tests = c(Z = za))), mean = mu3)
d_i <- design_kin1(r3, list(
  path_kin1(list(X = c(-Inf, 1)), tests = c(Y = za)),
  path_kin1(list(X = c(1, Inf)), tests = c(Z = za))), mean = mu3)
add_prop("complement", "rejection, path 1", oc_2in1(d_c)$paths$reject[1],
         oc_2in1(d_i)$paths$reject[1])
add_prop("complement", "probability, path 1", oc_2in1(d_c)$paths$prob[1],
         oc_2in1(d_i)$paths$prob[1])

# Property: paths that partition the decision space ----------------------
d_m <- design_kin1(
  corr_pairs(c("X", "Y1", "Y2", "Z"), c(X.Y1 = 0.7, X.Y2 = 0.6, X.Z = 0.4)),
  list(path_kin1(list(X = c(-Inf, 0.5)), tests = c(Y1 = za)),
       path_kin1(list(X = c(0.5, 1.5)), tests = c(Y2 = za)),
       path_kin1(list(X = c(1.5, Inf)), tests = c(Z = za))),
  mean = c(X = 0.8))
add_prop("middle interval", "sum of path probabilities",
         sum(oc_2in1(d_m)$paths$prob), 1)
d_t <- design_kin1(r_t, p_t, mean = stats::setNames(0.4 * sqrt(c(1:(K - 1), 1:K)), st))
add_prop("decisions over time", "sum of path probabilities",
         sum(oc_2in1(d_t)$paths$prob), 1)

# Property: a boundary Inf equals no test --------------------------------
r4 <- corr_pairs(c("X", "Y", "Z1", "Z2"),
                 c(X.Y = 0.5, X.Z1 = 0.3, X.Z2 = 0.25, Z1.Z2 = 0.8))
d_inf <- design_kin1(r4, list(
  path_kin1(list(X = c(-Inf, 1)), tests = c(Y = za)),
  path_kin1(list(X = c(1, Inf)), tests = c(Z1 = Inf, Z2 = za))),
  mean = c(X = 0.5, Y = 1, Z1 = 1.5, Z2 = 2))
d_one <- design_kin1(r4, list(
  path_kin1(list(X = c(-Inf, 1)), tests = c(Y = za)),
  path_kin1(list(X = c(1, Inf)), tests = c(Z2 = za))),
  mean = c(X = 0.5, Y = 1, Z1 = 1.5, Z2 = 2))
add_prop("boundary Inf", "power", oc_2in1(d_inf)$power, oc_2in1(d_one)$power)

# Property: Miwa's algorithm against Genz and Bretz -----------------------
# Ten correlation matrices per dimension: five random with positive
# correlations and five mixing a group sequential structure with an
# exchangeable one, with random upper limits. The reference is the
# algorithm of Genz and Bretz with up to 2e6 points; the tolerance is 1e-5
# plus three times its error estimate (with 1024 grid points Miwa's
# algorithm erred by up to 1e-4 on such matrices).
set.seed(SEED + 1)
orth_diff <- numeric(0)
for (d in 4:7) {
  for (rep in 1:10) {
    if (rep <= 5) {
      a <- matrix(stats::rnorm(d * (d + 2)), d + 2)
      s <- stats::cov2cor(crossprod(a))
      s <- 0.3 * s + 0.7 * stats::cov2cor(s + 0.5)
    } else {
      tt <- sort(stats::runif(d, 0.05, 1))
      w <- stats::runif(1, 0.3, 0.95)
      s <- w * sqrt(outer(tt, tt, pmin) / outer(tt, tt, pmax)) +
        (1 - w) * (0.3 + 0.7 * diag(d))
    }
    u <- stats::runif(d, -1, 3.5)
    st_d <- paste0("S", 1:d)
    dimnames(s) <- list(st_d, st_d)
    # P(all S_i < u_i) as the probability of accepting all tests of a
    # path without decision statistics
    dg <- design_kin1(s, path_kin1(tests = stats::setNames(u, st_d)))
    pkg <- 1 - oc_2in1(dg)$power
    gb <- mvtnorm::pmvnorm(upper = u, corr = unname(s),
                           algorithm = mvtnorm::GenzBretz(maxpts = 2e6,
                                                          abseps = 1e-10,
                                                          releps = 0))
    orth_diff <- c(orth_diff, abs(pkg - as.numeric(gb)))
    add_prop(sprintf("orthant, %d dimensions", d), sprintf("matrix %d", rep),
             pkg, as.numeric(gb), 1e-5 + 3 * attr(gb, "error"))
  }
}
rows[[length(rows) + 1L]] <- data.frame(
  check = "property", scenario = "orthant, 4 to 7 dimensions",
  quantity = "largest absolute difference (INFO)", package = max(orth_diff),
  reference = NA_real_, difference = NA_real_, mc_se = NA_real_,
  tolerance = NA_real_, verdict = "INFO")

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "validate_kin1_engine.csv"),
                 row.names = FALSE)
print(table(res$check, res$verdict))
print(res[res$verdict != "PASS", ], row.names = FALSE)
