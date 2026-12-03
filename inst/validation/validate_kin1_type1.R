# Validation of the type I error rate and of the correlation conditions of
# designs created by design_kin1() against the statements and figures of
#   Chen, Li and Deng (2020), Contemporary Clinical Trials (Extensions of
#   the 2-in-1 adaptive design, doi:10.1016/j.cct.2020.106053): Figure 2
#   (decisions over time), Figure 4 (group sequential tests on both paths)
#   and Figure A.2 (multiple endpoints with a common correlation);
#   Zhang, Jia, Xing and Chen (2024), Statistics in Biopharmaceutical
#   Research (Application of group sequential methods to the 2-in-1 design
#   and its extensions for interim monitoring,
#   doi:10.1080/19466315.2023.2197402): Figure 2 (two analyses of Z after
#   expansion, conditions (2.6) and (2.14));
#   Jin and Zhang (2021), Statistical Methods in Medical Research (An
#   adaptive seamless phase 2-3 design with multiple endpoints,
#   doi:10.1177/0962280220986935): Figures 3 and 4 (two endpoints tested by
#   graphs G1 and G2);
#   Jin and Zhang (2022), Statistics in Biopharmaceutical Research (A
#   seamless adaptive 2-in-1 design expanding a phase 2 trial for treatment
#   or dose selection into a phase 3 trial,
#   doi:10.1080/19466315.2021.1914717): Figure 3 (two arms, graph G1).
#
# A statement of an article (type I error rate at most alpha, decreasing in
# K, increasing in a correlation, inflation above alpha) is PASS when it
# holds for the package values on the grid of the figure. Values read from
# the figures are INFO. The thresholds of the conditions of Zhang et al.
# (2024) are computed in this script from their closed forms (roots of a
# quadratic) and compared with the largest and smallest correlations on a
# grid of step 0.001 at which the package reports the condition (PASS
# within the step). At rho = 0 in Figure A.2 the statistics are independent
# and the type I error rate has a closed form, compared to 1e-10.
#
# Findings reported as INFO: with graph G1, the type I error rate of Jin
# and Zhang (2021) tends to the Bonferroni level of two statistics with
# correlation 0.3 (0.02421) for very small or large cutpoints, not to 0.025
# as the text says (it does with G2). The figure of Jin and Zhang (2022)
# shows the sum (7) over the arms, an upper bound of the familywise error
# rate; the familywise error rate of the design itself is also checked
# under an assumption on the correlations between the arms (shared
# control).
#
# Findings reported as INFO: the green line of the left panel of Figure 2
# of Zhang et al. (2024) lies at about 0.656, whereas condition (2.6) holds
# up to 0.704; and with delta1 = 1, condition (2.14) holds for rho_x2 below
# 0.296, where (2.6) does not, so (2.14) is not a special case of (2.6)
# there (the type I error rate is controlled in these cells, as checked).
# The package also checks (2.14) with Z2 in the role of Z1 (the same
# argument with the labels exchanged), which holds for rho_x2 between
# rho_x1 / r12 and rho_xy; both ends are compared with their closed forms.
#
# A value is at most a bound (and a type I error rate at most alpha) within
# LE_TOL = 1e-9, the numerical error of the group sequential boundaries of
# bound_2in1() (gsDesign with r = 80 and tol = 1e-10). With the defaults of
# gsDesign (r = 18, tol = 1e-6) the largest type I error rate of Zhang et
# al. (2024) where (2.6) holds was 0.025 + 1.6e-8, where the theory gives
# 0.025.
#
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_kin1_type1.R")   # a few minutes

TAMPER <- FALSE  # TRUE moves each package value across its bound (the
                 # checks must FAIL)
LE_TOL <- 1e-9
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
za <- stats::qnorm(0.975)
rows <- list()
row <- function(source, item, reference, package, tol, verdict) {
  rows[[length(rows) + 1L]] <<- data.frame(
    source = source, item = item, reference = reference, package = package,
    difference = package - reference, tolerance = tol, verdict = verdict)
}
add_le <- function(source, item, bound, package) {
  if (TAMPER) package <- max(package, bound) + 0.01
  row(source, item, bound, package, LE_TOL,
      if (package <= bound + LE_TOL) "PASS" else "FAIL")
}
add_gt <- function(source, item, bound, package) {
  if (TAMPER) package <- min(package, bound) - 0.01
  row(source, item, bound, package, NA_real_,
      if (package > bound) "PASS" else "FAIL")
}
add_eq <- function(source, item, reference, package, tol) {
  if (TAMPER) package <- package + max(10 * tol, 1)
  row(source, item, reference, package, tol,
      if (abs(package - reference) <= tol) "PASS" else "FAIL")
}
add_info <- function(source, item, reference, package) {
  row(source, item, reference, package, NA_real_, "INFO")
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
holds <- function(t1, cond) {
  h <- t1$condition$holds[t1$condition$condition == cond]
  length(h) == 1L && h
}

# Chen et al. (2020), Figure 2: decisions over time ------------------------
src <- "Chen et al. (2020), Figure 2"
over_time <- function(K, rho, cut) {
  xs <- paste0("X", seq_len(K - 1))
  ys <- paste0("Y", seq_len(K))
  st <- c(xs, ys)
  r <- matrix(NA_real_, length(st), length(st), dimnames = list(st, st))
  diag(r) <- 1
  for (i in 1:K) for (j in 1:K) {
    if (i < j) {
      r[ys[i], ys[j]] <- r[ys[j], ys[i]] <- sqrt(i / j)
      if (j < K) r[xs[i], xs[j]] <- r[xs[j], xs[i]] <- sqrt(i / j)
    }
    if (i <= j && i < K) {
      r[xs[i], ys[j]] <- r[ys[j], xs[i]] <- rho * sqrt(i / j)
    }
  }
  design_kin1(r, lapply(1:K, function(k) {
    reg <- list()
    for (i in seq_len(k - 1)) reg[[xs[i]]] <- c(cut[i], Inf)
    if (k < K) reg[[xs[k]]] <- c(-Inf, cut[k])
    path_kin1(reg, tests = stats::setNames(za, ys[k]))
  }))
}
rho2 <- seq(0.15, 0.95, by = 0.05)
cuts <- list("C = 0" = function(K) rep(0, K - 1),
             "C varies" = function(K) 0.5 * seq_len(K - 1) / K)
f2 <- list()
for (cs in names(cuts)) {
  f2[[cs]] <- sapply(2:5, function(K) {
    vapply(rho2, function(rho) {
      t1 <- type1_2in1(over_time(K, rho, cuts[[cs]](K)),
                       shift = data.frame(X1 = 0))
      cond <- if (K == 2) "nested" else "nested_over_time"
      if (!holds(t1, cond)) return(NA_real_)
      t1$type1
    }, numeric(1))
  })
  colnames(f2[[cs]]) <- paste0("K", 2:5)
  for (K in 2:5) {
    v <- f2[[cs]][, K - 1]
    add_eq(src, sprintf("%s, K = %d, condition holds at every rho", cs, K),
           0, sum(is.na(v)), 0)
    add_le(src, sprintf("%s, K = %d, max type I error rate", cs, K), 0.025,
           max(v))
    i <- which.min(v)
    add_gt(src, sprintf("%s, K = %d, minimum inside the range of rho",
                        cs, K), 0, as.numeric(i > 1 && i < length(v)))
    if (K > 2) {
      add_le(src, sprintf("%s, F(%d) - F(%d), max over rho", cs, K, K - 1),
             0, max(v - f2[[cs]][, K - 2]))
    }
  }
}
f2_read <- list(c("C = 0", 2, 0.55, 0.02255), c("C = 0", 5, 0.6, 0.0194),
                c("C varies", 2, 0.6, 0.0219), c("C varies", 5, 0.65, 0.0172))
for (x in f2_read) {
  K <- as.integer(x[2])
  i <- which.min(abs(rho2 - as.numeric(x[3])))
  add_info(src, sprintf("%s, K = %d, type I error rate at rho = %s (read)",
                        x[1], K, x[3]), as.numeric(x[4]), f2[[x[1]]][i, K - 1])
}

# Chen et al. (2020), Figure 4: group sequential tests on both paths -------
src <- "Chen et al. (2020), Figure 4"
by <- bound_2in1(c(150, 200))
bz <- bound_2in1(c(200, 300, 400))
gs_design <- function(rxy, rxz, cut) {
  st <- c("X", "Y1", "Y2", "Z1", "Z2", "Z3")
  r <- matrix(NA_real_, 6, 6, dimnames = list(st, st))
  diag(r) <- 1
  r["Y1", "Y2"] <- r["Y2", "Y1"] <- sqrt(150 / 200)
  nz <- c(200, 300, 400)
  for (i in 1:2) for (j in (i + 1):3) {
    r[st[3 + i], st[3 + j]] <- r[st[3 + j], st[3 + i]] <- sqrt(nz[i] / nz[j])
  }
  r["X", c("Y1", "Y2")] <- r[c("Y1", "Y2"), "X"] <- rxy * sqrt(100 / c(150, 200))
  r["X", c("Z1", "Z2", "Z3")] <- r[c("Z1", "Z2", "Z3"), "X"] <- rxz * sqrt(100 / nz)
  design_kin1(r, list(
    path_kin1(list(X = c(-Inf, cut)), tests = c(Y1 = by[1], Y2 = by[2])),
    path_kin1(list(X = c(cut, Inf)), tests = c(Z1 = bz[1], Z2 = bz[2],
                                                Z3 = bz[3]))))
}
rxy4 <- c(0.6, 0.7, 0.8, 0.9)
rxz4 <- seq(0, 0.6, by = 0.05)
f4_read <- list("0" = rbind(c(0.0158, 0.0145, 0.0137, 0.013),
                            c(0.0228, 0.0216, 0.0208, 0.0201)),
                "0.5" = rbind(c(0.0147, 0.013, 0.0115, 0.01),
                              c(0.022, 0.0204, 0.0188, 0.0174)))
for (cut in c(0, 0.5)) {
  f4 <- sapply(rxy4, function(rxy) {
    vapply(rxz4, function(rxz) {
      type1_2in1(gs_design(rxy, rxz, cut), shift = 0)$type1
    }, numeric(1))
  })
  add_le(src, sprintf("C = %s, max type I error rate", cut), 0.025, max(f4))
  for (j in seq_along(rxy4)) {
    add_gt(src, sprintf("C = %s, rho_XY = %s, increasing in rho_XZ (min step)",
                        cut, rxy4[j]), 0, min(diff(f4[, j])))
  }
  add_le(src, sprintf("C = %s, decreasing in rho_XY (max step)", cut), 0,
         max(apply(f4, 1, diff)))
  for (j in seq_along(rxy4)) {
    add_info(src, sprintf("C = %s, rho_XY = %s, rho_XZ = 0 (read)", cut,
                          rxy4[j]), f4_read[[as.character(cut)]][1, j],
             f4[1, j])
    add_info(src, sprintf("C = %s, rho_XY = %s, rho_XZ = 0.6 (read)", cut,
                          rxy4[j]), f4_read[[as.character(cut)]][2, j],
             f4[nrow(f4), j])
  }
}

# Chen et al. (2020), Figure A.2: K endpoints, common correlation ----------
src <- "Chen et al. (2020), Figure A.2"
rho_a <- seq(0, 0.98, by = 0.02)
maxes <- matrix(NA_real_, 2, 4, dimnames = list(c("K2", "K4"),
                                                c("0", "0.5", "1", "2")))
ends <- maxes  # largest rho with a type I error rate above alpha
for (K in c(2, 4)) {
  st <- c("X", "Y", paste0("Z", 1:K))
  bk <- stats::qnorm(1 - 0.025 / K)
  for (cut in c(0, 0.5, 1, 2)) {
    n_cond_above <- 0
    v <- vapply(rho_a, function(rho) {
      r <- matrix(rho, K + 2, K + 2, dimnames = list(st, st))
      diag(r) <- 1
      t1 <- type1_2in1(design_kin1(r, list(
        path_kin1(list(X = c(-Inf, cut)), tests = c(Y = za)),
        path_kin1(list(X = c(cut, Inf)),
                  tests = stats::setNames(rep(bk, K), st[-(1:2)])))),
        shift = 0)
      if (t1$type1 > 0.025 + LE_TOL && any(t1$condition$holds)) {
        n_cond_above <<- n_cond_above + 1
      }
      t1$type1
    }, numeric(1))
    maxes[paste0("K", K), as.character(cut)] <- max(v)
    ends[paste0("K", K), as.character(cut)] <- max(rho_a[v > 0.025 + LE_TOL])
    # rho = 0: independent statistics
    exact0 <- stats::pnorm(cut) * 0.025 +
      stats::pnorm(cut, lower.tail = FALSE) * (1 - (1 - 0.025 / K)^K)
    add_eq(src, sprintf("K = %d, C = %s, rho = 0 (closed form)", K, cut),
           exact0, v[1], 1e-10)
    add_eq(src, sprintf("K = %d, C = %s, cells above alpha with a condition",
                        K, cut), 0, n_cond_above, 0)
  }
  add_gt(src, sprintf("K = %d, C = 2, inflation in the middle of rho", K),
         0.025, maxes[paste0("K", K), "2"])
  # "appears to increase with the cutpoint": the region of rho with
  # inflation extends to larger rho as C increases
  add_gt(src, sprintf("K = %d, inflation region widens with C (min step)",
                      K), 0, min(diff(ends[paste0("K", K), ])))
  for (cut in colnames(maxes)) {
    add_info(src, sprintf("K = %d, C = %s, max type I error rate", K, cut),
             NA_real_, maxes[paste0("K", K), cut])
  }
}
for (cut in c("0", "0.5", "1", "2")) {
  add_gt(src, sprintf("C = %s, max type I error rate K = 4 above K = 2", cut),
         0, maxes["K4", cut] - maxes["K2", cut])
}
add_info(src, "K = 2, C = 2, maximum (read, about 0.0253)", 0.0253,
         maxes["K2", "2"])
add_info(src, "K = 4, C = 2, maximum (read, about 0.0255)", 0.0255,
         maxes["K4", "2"])

# Zhang et al. (2024), Figure 2 --------------------------------------------
src <- "Zhang et al. (2024), Figure 2"
rxy <- sqrt(100 / 200)
r12 <- sqrt(300 / 400)
zhang_design <- function(delta1, rx2, a1, c2) {
  r <- corr_pairs(c("X", "Y", "Z1", "Z2"),
                  c(X.Y = rxy, X.Z1 = delta1 * sqrt(100 / 300), X.Z2 = rx2,
                    Z1.Z2 = r12))
  design_kin1(r, list(
    path_kin1(list(X = c(-Inf, 0.5)), tests = c(Y = za)),
    path_kin1(list(X = c(0.5, Inf)), tests = c(Z1 = stats::qnorm(1 - a1),
                                                Z2 = c2))))
}
# Thresholds from the closed forms: condition (2.6) with K = 2 paths is
# rho_x1^2 - 2 r12 rho_x1 rho_x2 + rho_x2^2 <= rho_xy^2 (1 - r12^2);
# condition (2.14) is rho_x2 <= r12 rho_x1
threshold <- function(delta1) {
  rx1 <- delta1 * sqrt(100 / 300)
  b <- -2 * r12 * rx1
  cc <- rx1^2 - rxy^2 * (1 - r12^2)
  disc <- sqrt(b^2 - 4 * cc)
  c(lower = (-b - disc) / 2, upper = (-b + disc) / 2, eq214 = r12 * rx1)
}
fine <- seq(0.25, 0.75, by = 0.001)
lines_read <- list("1" = c(green = 0.656, yellow = 0.5),
                   "0.6" = c(green = 0.606, yellow = 0.3))
rho_z <- seq(0.25, 0.75, by = 0.01)
a1_z <- c(0.0005, 0.001, 0.0025, 0.005, 0.01, 0.015, 0.02, 0.0245)
c2_z <- vapply(a1_z, function(a1) {
  bound_2in1(c(300, 400), spending = c(a1, 0.025))[2]
}, numeric(1))
for (delta1 in c(1, 0.6)) {
  th <- threshold(delta1)
  fl <- t(vapply(fine, function(rx2) {
    t1 <- type1_2in1(zhang_design(delta1, rx2, 0.01, c2_z[5]), shift = 0)
    c(holds(t1, "nested"), holds(t1, "equality_2.14"))
  }, logical(2)))
  if (th[["lower"]] > min(fine)) {
    add_eq(src, sprintf("delta1 = %s, lower threshold of (2.6)", delta1),
           th[["lower"]], min(fine[fl[, 1]]), 0.001)
  }
  add_eq(src, sprintf("delta1 = %s, upper threshold of (2.6)", delta1),
         th[["upper"]], max(fine[fl[, 1]]), 0.001)
  # (2.14) with Z1 linking X and Z2 holds from the start of the grid up to
  # r12 * rho_x1; the package also checks Z2 in the role of Z1, which holds
  # for rho_x2 in [rho_x1 / r12, rho_xy] (the same argument with the labels
  # exchanged)
  add_eq(src, sprintf("delta1 = %s, threshold of (2.14)", delta1),
         th[["eq214"]], fine[which(!fl[, 2])[1] - 1L], 0.001)
  rx1 <- delta1 * sqrt(100 / 300)
  second <- fine[fl[, 2] & fine > th[["eq214"]] + 0.002]
  add_eq(src, sprintf("delta1 = %s, (2.14) with Z2, lower end", delta1),
         rx1 / r12, min(second), 0.001)
  add_eq(src, sprintf("delta1 = %s, (2.14) with Z2, upper end", delta1),
         rxy, max(second), 0.001)
  rd <- lines_read[[as.character(delta1)]]
  add_info(src, sprintf("delta1 = %s, green line (2.6) (read)", delta1),
           rd[["green"]], th[["upper"]])
  add_info(src, sprintf("delta1 = %s, yellow line (2.14) (read)", delta1),
           rd[["yellow"]], th[["eq214"]])
  # Grid of the figure (coarser): type I error rate at c_x = 0.5 with
  # E(X) = 0, and its maximum over the means of X
  cells <- expand.grid(rx2 = rho_z, i = seq_along(a1_z))
  res <- t(vapply(seq_len(nrow(cells)), function(m) {
    t1 <- type1_2in1(zhang_design(delta1, cells$rx2[m], a1_z[cells$i[m]],
                                  c2_z[cells$i[m]]),
                     shift = seq(-3, 3, by = 0.5))
    c(type1 = t1$type1, max = t1$max_type1, nested = holds(t1, "nested"),
      eq214 = holds(t1, "equality_2.14"))
  }, numeric(4)))
  any_cond <- res[, "nested"] == 1 | res[, "eq214"] == 1
  add_le(src, sprintf("delta1 = %s, max over cutpoints where (2.6) holds",
                      delta1), 0.025, max(res[res[, "nested"] == 1, "max"]))
  add_le(src, sprintf("delta1 = %s, max over cutpoints where (2.14) holds",
                      delta1), 0.025, max(res[res[, "eq214"] == 1, "max"]))
  add_eq(src, sprintf("delta1 = %s, cells above alpha with a condition",
                      delta1), 0,
         sum(res[, "type1"] > 0.025 + LE_TOL & any_cond), 0)
  add_gt(src, sprintf(paste0("delta1 = %s, cells at most alpha without a ",
                             "condition (control beyond the conditions)"),
                      delta1), 0,
         sum(res[, "type1"] <= 0.025 + LE_TOL & !any_cond))
  above <- res[, "type1"] > 0.025 + LE_TOL
  add_info(src, sprintf("delta1 = %s, cells above alpha (of %d)", delta1,
                        nrow(res)), NA_real_, sum(above))
  first <- if (any(above & cells$i == 1)) min(cells$rx2[above & cells$i == 1]) else NA
  add_info(src, sprintf(paste0("delta1 = %s, smallest rho_x2 above alpha at ",
                               "alpha1 = 0.0005 (read about 0.69)"), delta1),
           0.69, first)
  only214 <- res[, "eq214"] == 1 & res[, "nested"] == 0
  add_info(src, sprintf("delta1 = %s, cells with (2.14) but not (2.6)",
                        delta1), NA_real_, sum(only214))
}

# Jin and Zhang (2021), Figures 3 and 4: two endpoints, graphs G1 and G2 ---
# The familywise error rate (8) at cutpoint c with E(X) = 0 is that of the
# design with cutpoint 0 at E(X) = -c. Minima over the grid of the figures
# (c from -3.5 to 3.5 by 0.1) are compared with an independent Python
# computation (quadrature over X of the bivariate normal distribution from
# Owen's T function), printed to 17 digits.
src <- "Jin and Zhang (2021), Figures 3 and 4"
g1 <- graph_2in1(c(H1 = 0.5, H2 = 0.5), rbind(c(0, 1), c(1, 0)))
g2 <- graph_2in1(c(H1 = 1, H2 = 0), rbind(c(0, 1), c(1, 0)))
jin21 <- function(rxy, rxz, graph) {
  r <- corr_pairs(c("X", "Y1", "Y2", "Z1", "Z2"),
                  c(Y1.Y2 = 0.3, Z1.Z2 = 0.3, Y1.Z1 = 0.2, Y2.Z2 = 0.2,
                    Y1.Z2 = 0.1, Y2.Z1 = 0.1, X.Y1 = rxy[1], X.Y2 = rxy[2],
                    X.Z1 = rxz[1], X.Z2 = rxz[2]))
  design_kin1(r, paths_select(c(H1 = "X", H2 = "X"), cutpoint = 0,
                              phase2 = c("Y1", "Y2"),
                              phase3 = c("Z1", "Z2")), graph = graph)
}
rxz_a <- list(c(0.5, 0.05), c(0.6, 0.1), c(0.7, 0.15))
rxz_b <- list(c(0.3, 0.2), c(0.4, 0.3), c(0.5, 0.4))
scen21 <- list("1" = list(rxy = c(0.8, 0.2), rxz = rxz_a, graph = g1),
               "2" = list(rxy = c(0.6, 0.5), rxz = rxz_b, graph = g1),
               "3" = list(rxy = c(0.8, 0.2), rxz = rxz_a, graph = g2),
               "4" = list(rxy = c(0.6, 0.5), rxz = rxz_b, graph = g2))
py21 <- list("1" = c(0.018560003099055852, 0.020247542032211643,
                     0.02210606276190629),
             "2" = c(0.016264099073618865, 0.018712057450944675,
                     0.021349945194829523),
             "3" = c(0.015837106246068558, 0.01846799097442145,
                     0.02147327191109437),
             "4" = c(0.017244959500335444, 0.01963764815588645,
                     0.022211418622034157))
read21 <- list("1" = c(0.0185, 0.0205, 0.022), "2" = c(0.0165, 0.019, 0.0212),
               "3" = c(0.0157, 0.0183, 0.0215),
               "4" = c(0.0172, 0.0197, 0.0222))
# P(U > q or V > q) for standard normal U, V with correlation 0.3,
# q = qnorm(1 - alpha / 2), by one-dimensional integration
q1 <- stats::qnorm(1 - 0.025 / 2)
bonf <- 1 - stats::integrate(function(u) {
  stats::dnorm(u) * stats::pnorm((q1 - 0.3 * u) / sqrt(1 - 0.3^2))
}, -Inf, q1, rel.tol = 1e-13)$value
c21 <- round(seq(-3.5, 3.5, by = 0.1), 10)
n_holds <- 0
for (sc in names(scen21)) {
  x <- scen21[[sc]]
  gname <- if (identical(x$graph, g1)) "G1" else "G2"
  curves <- sapply(x$rxz, function(rz) {
    t1 <- type1_2in1(jin21(x$rxy, rz, x$graph), shift = -c21)
    n_holds <<- n_holds + holds(t1, "graph_hypotheses")
    t1$curve$type1
  })
  add_le(src, sprintf("scenario %s (%s), max over c", sc, gname), 0.025,
         max(curves))
  for (k in seq_along(x$rxz)) {
    lab <- sprintf("scenario %s (%s), rho_XZ = (%s)", sc, gname,
                   paste(x$rxz[[k]], collapse = ", "))
    add_eq(src, paste(lab, "minimum over c (Python)"), py21[[sc]][k],
           min(curves[, k]), 1e-9)
    add_info(src, paste(lab, "minimum over c (read)"), read21[[sc]][k],
             min(curves[, k]))
  }
  # "The greater the difference between rho_XYi and rho_XZi, the smaller
  # the type I error": pointwise in c
  add_le(src, sprintf("scenario %s (%s), increasing in rho_XZ (max step)",
                      sc, gname), 0,
         max(curves[, 1] - curves[, 2], curves[, 2] - curves[, 3]))
  ends <- type1_2in1(jin21(x$rxy, x$rxz[[2]], x$graph),
                     shift = c(8, -8))$curve$type1
  if (gname == "G2") {
    add_eq(src, sprintf("scenario %s (G2), c = -8 and 8: alpha", sc), 0.025,
           ends[which.max(abs(ends - 0.025))], 1e-9)
  } else {
    add_eq(src, sprintf(paste0("scenario %s (G1), c = -8 and 8: Bonferroni ",
                               "level with correlation 0.3"), sc), bonf,
           ends[which.max(abs(ends - bonf))], 1e-9)
    add_info(src, sprintf(paste0("scenario %s (G1), largest value (the text ",
                                 "says it reaches 0.025)"), sc), 0.025,
             max(ends))
  }
}
add_eq(src, "condition graph_hypotheses holds (of 12 designs)", 12, n_holds,
       0)

# Jin and Zhang (2022), Figure 3: two arms, sum (7) over the arms ---------
# The figure shows the sum over the arms of P(Xi < ci, Yi > Q) +
# P(Xi >= ci, Zi > Q) with Q = qnorm(1 - wi * alpha) (equation (7)), an
# upper bound of the familywise error rate; each term is the type I error
# rate of a 2-in-1 design at level wi * alpha, computed by the package.
# Minima over the grid (c1, c2 from -3 to 3 by 0.1) are compared with an
# independent Python computation (bivariate normal from Owen's T function).
# Graph G2 (Figure S1, not available) is checked against the statement of
# the text ("a similar trend").
src <- "Jin and Zhang (2022), Figure 3"
arm_curve <- function(rxy, rxz, w, cx) {
  if (w == 0) return(rep(0, length(cx)))
  b <- stats::qnorm(1 - w * 0.025)
  d <- design_kin1(corr_pairs(c("X", "Y", "Z"), c(X.Y = rxy, X.Z = rxz)),
                   list(path_kin1(list(X = c(-Inf, 0)), tests = c(Y = b)),
                        path_kin1(list(X = c(0, Inf)), tests = c(Z = b))))
  type1_2in1(d, shift = -cx)$curve$type1
}
c22 <- round(seq(-3, 3, by = 0.1), 10)
py22 <- list(G1 = c(0.01685959047485608, 0.019404854783156678,
                    0.022114091382687162, 0.011171217041443082,
                    0.013401282672279802, 0.015866746500445617),
             G2 = c(0.01761093052463314, 0.019935132655896748,
                    0.022392305325421136, 0.012323679319329095,
                    0.014419366418839896, 0.01669566413270207))
part <- c("A", "B", "C", "D", "E", "F")
for (gname in c("G1", "G2")) {
  w <- if (gname == "G1") c(0.5, 0.5) else c(1, 0)
  for (j in 1:2) {
    rxy <- c(0.5, 0.7)[j]
    surf <- lapply(1:3, function(k) {
      rxz <- c(0.2, 0.3, 0.4)[k]
      outer(arm_curve(rxy, rxz, w[1], c22), arm_curve(rxy, rxz, w[2], c22),
            "+")
    })
    for (k in 1:3) {
      i <- 3 * (j - 1) + k
      lab <- sprintf("%s, rho_XY = %s, rho_XZ = %s", gname, rxy,
                     c(0.2, 0.3, 0.4)[k])
      if (gname == "G1") lab <- sprintf("part %s, %s", part[i], lab)
      add_le(src, paste(lab, "max over (c1, c2)"), 0.025, max(surf[[k]]))
      add_eq(src, paste(lab, "minimum over (c1, c2) (Python)"),
             py22[[gname]][i], min(surf[[k]]), 1e-9)
      lim <- sum(vapply(1:2, function(a) {
        arm_curve(rxy, c(0.2, 0.3, 0.4)[k], w[a], c(-8, 8))
      }, numeric(2))[1, ])
      add_eq(src, paste(lab, "c1 = c2 = -8: alpha"), 0.025, lim, 1e-9)
      add_info(src, paste(lab, "corner c1 = c2 = -3 (red in the figure)"),
               0.025, surf[[k]][1, 1])
    }
    add_le(src, sprintf("%s, rho_XY = %s, increasing in rho_XZ (max step)",
                        gname, rxy), 0,
           max(surf[[1]] - surf[[2]], surf[[2]] - surf[[3]]))
  }
}
# Familywise error rate of the design with graph G1 itself (not given in
# the article). Assumption of this script: a shared control group with equal
# allocation, so that the correlations between the arms are half of those
# within an arm; corr(Y, Z) = sqrt(120 / 358) (120 and 358 events, Section
# 4.1.2). Checked on the grid of step 0.5: at most the sum (7) and at most
# alpha.
cg <- seq(-3, 3, by = 0.5)
n_holds <- 0
worst <- c(sum = -Inf, alpha = -Inf)
for (rxy in c(0.5, 0.7)) {
  for (rxz in c(0.2, 0.3, 0.4)) {
    b <- matrix(c(1, rxy, rxz, rxy, 1, sqrt(120 / 358), rxz,
                  sqrt(120 / 358), 1), 3)
    r <- kronecker(matrix(c(1, 0.5, 0.5, 1), 2), b)
    s <- c("X1", "Y1", "Z1", "X2", "Y2", "Z2")
    dimnames(r) <- list(s, s)
    d <- design_kin1(r, paths_select(c(H1 = "X1", H2 = "X2"), cutpoint = 0,
                                     phase2 = c("Y1", "Y2"),
                                     phase3 = c("Z1", "Z2")), graph = g1)
    t1 <- type1_2in1(d, shift = expand.grid(X1 = -cg, X2 = -cg))
    n_holds <- n_holds + holds(t1, "graph_hypotheses")
    f <- arm_curve(rxy, rxz, 0.5, cg)
    bound <- as.vector(outer(f, f, "+"))
    worst <- pmax(worst, c(max(t1$curve$type1 - bound),
                           max(t1$curve$type1)))
  }
}
add_le(src, "G1 with two arms (assumed correlations), at most the sum (7)",
       0, worst[["sum"]])
add_le(src, "G1 with two arms (assumed correlations), max over (c1, c2)",
       0.025, worst[["alpha"]])
add_eq(src, "condition graph_hypotheses holds (of 6 designs)", 6, n_holds, 0)

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "validate_kin1_type1.csv"),
                 row.names = FALSE)
print(table(res$source, res$verdict))
print(res[res$verdict != "PASS", ], row.names = FALSE)
