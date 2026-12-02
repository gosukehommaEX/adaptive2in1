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
#   expansion, conditions (2.6) and (2.14)).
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

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "validate_kin1_type1.csv"),
                 row.names = FALSE)
print(table(res$source, res$verdict))
print(res[res$verdict != "PASS", ], row.names = FALSE)
