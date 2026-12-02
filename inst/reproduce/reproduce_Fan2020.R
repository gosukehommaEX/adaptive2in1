# Reproduction of Fan, Zhao and Li (2020), Contemporary Clinical Trials
# (The extension of 2-in-1 adaptive phase 2/3 designs and its application in
# oncology clinical trials, doi:10.1016/j.cct.2020.106148): the motivating
# example (Section 2, Figure 1), the counterexample (Section 3.2, Figure 2),
# its remedy (Section 4.1, Figure 3) and the case study (Section 5, Table 1,
# Figures 5 and 6), with design_kin1(), corr_2in1(), bound_2in1(),
# oc_2in1() and type1_2in1().
#
# Section 2: X is the PFS statistic at 60 events, Y the PFS statistic of
# Phase 2 at 120 events, Z1 the PFS statistic and Z2 the OS statistic of
# Phase 3. The formulas of the article give w = 1.96, w1 = 2.05 and w2 =
# 2.58 with P(Z1 > w1) = 2% and P(Z2 > w2) = 0.5% (the text of Scenario 2
# allocates 0.5% to PFS and 2% to OS; the formulas are followed). The
# correlations are rho_XY = sqrt(60 / 120), rho_XZ1 = sqrt(60 / 570) and the
# four scenarios of (rho_XZ2, rho_Z1Z2) of Figure 1.
#
# Section 5: X is the PFS statistic at 60 events, Y the PFS statistic of
# Phase 2 at 120 events; Z11 and Z12 the PFS statistics at 300 and 530
# events, Z22 and Z23 the OS statistics at 280 and 350 events, with the
# correlation matrix of Section 5.2 for gamma = 1.2, 2 and 10. PFS is tested
# with alpha = 0.2% and OS with 2.3%, each with the O'Brien-Fleming spending
# function. The article gives the boundaries 3.7, 2.9, 2.3 and 2.0; the
# spending function of Lan and DeMets gives 3.94, 2.88, 2.29 and 2.06 (INFO).
# With the published boundaries the Phase 3 path alone has a level of about
# 0.027, whereas Figure 5 starts at about 0.0245 at c = -3, so Figures 5 and
# 6 are reproduced with the boundaries of bound_2in1(). The minima read
# from Figure 5 are about 0.001 above the package values with either set of
# boundaries (and with the correlations sqrt(60 / 300) and so on in place of
# their rounded values); the article does not give the details of its
# simulation, so these values are INFO. The means of the
# statistics in Figure 6 are those of hazard ratios 0.6 (PFS) and 0.7 (OS)
# with variance 4 / events.
#
# The figures report curves over the cutpoint c in [-3, 3]; their
# statements (type I error rate at most 0.025, above 0.025 at c = 2.35,
# power above 80%) are checked on a grid of step 0.05, and values read from
# the figures are given for information (INFO). Published numbers are
# compared to half a unit of their last digit. A value is at most a bound
# within LE_TOL = 1e-9, the numerical error of the group sequential
# boundaries of bound_2in1() (gsDesign with r = 80 and tol = 1e-10). With
# the defaults of gsDesign (r = 18, tol = 1e-6) the largest type I error
# rate of the joint split in Figure 3 was 0.025 + 1.4e-9, where the theory
# gives 0.025.
#
# Values registered in inst/validation/explained.csv are EXPLAINED when the
# package agrees with the independent reference value given there (within
# 1e-10) and the published numbers satisfy the condition of the
# explanation (checked below); otherwise they FAIL.
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Fan2020.R")   # about a minute

TAMPER <- FALSE  # TRUE moves each package value across its tolerance or
                 # bound (the checks must FAIL)
LE_TOL <- 1e-9
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"))
explained <- explained[explained$script == "reproduce_Fan2020.R", ]
rows <- list()
row <- function(item, published, package, tol, verdict) {
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = published, package = package,
    difference = package - published, tolerance = tol, verdict = verdict)
}
# Published number with 'digits' decimals; 'why' is TRUE when the published
# numbers satisfy the condition of the explanation in explained.csv
add <- function(item, published, package, digits, why = FALSE) {
  if (TAMPER) package <- package + 10^(1 - digits)
  tol <- 0.5 * 10^(-digits)
  verdict <- if (abs(package - published) <= tol + 1e-9) "PASS" else "FAIL"
  if (item %in% explained$item) {
    ref <- explained$reference[explained$item == item]
    verdict <- if (abs(package - ref) <= 1e-10 && why) "EXPLAINED" else
      "FAIL"
  }
  row(item, published, package, tol, verdict)
}
# Statements: package value at most / above / at least a bound
add_le <- function(item, bound, package) {
  if (TAMPER) package <- package + 0.01
  row(item, bound, package, LE_TOL,
      if (package <= bound + LE_TOL) "PASS" else "FAIL")
}
add_gt <- function(item, bound, package) {
  if (TAMPER) package <- package - 0.01
  row(item, bound, package, NA_real_, if (package > bound) "PASS" else "FAIL")
}
add_ge <- function(item, bound, package, digits) {
  if (TAMPER) package <- package - 0.1
  tol <- 0.5 * 10^(-digits)
  row(item, bound, package, tol,
      if (package >= bound - tol) "PASS" else "FAIL")
}
add_info <- function(item, published, package) {
  row(item, published, package, NA_real_, "INFO")
}
za <- stats::qnorm(0.975)
grid_c <- seq(-3, 3, by = 0.05)
# Correlation matrix from pairs named "A.B" (NA for the other pairs)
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
# Design with Y on the Phase 2 path (X < c) and 'tests' on the Phase 3
# path (X >= c)
two_paths <- function(r, c, w, tests, mean = 0) {
  design_kin1(r, list(phase2 = path_kin1(list(X = c(-Inf, c)),
                                         tests = c(Y = w)),
                      phase3 = path_kin1(list(X = c(c, Inf)),
                                         tests = tests)),
              mean = mean)
}
# Type I error rate (means of all statistics zero) over the grid of c
type1_curve <- function(r, w, tests) {
  vapply(grid_c, function(cc) {
    type1_2in1(two_paths(r, cc, w, tests), shift = 0)$type1
  }, numeric(1))
}
c_star <- -log(0.8) / sqrt(4 / 60)

# Section 2: motivating example -------------------------------------------
add("Section 2, w (alpha 2.5%)", 1.96, bound_2in1(120, alpha = 0.025), 2)
add("Section 2, w1 (alpha 2%)", 2.05, bound_2in1(570, alpha = 0.02), 2)
add("Section 2, w2 (alpha 0.5%)", 2.58, bound_2in1(350, alpha = 0.005), 2)
r_pfs <- corr_2in1(data.frame(name = c("X", "Y", "Z1"), endpoint = "PFS",
                              info = c(60, 120, 570)))
add("Section 2, rho_XY", 0.7, r_pfs["X", "Y"], 1)
add("Section 2, rho_XZ1", 0.3, r_pfs["X", "Z1"], 1)
add("Section 2, cutpoint c", 0.86, c_star, 2)
w12 <- c(Z1 = stats::qnorm(0.98), Z2 = stats::qnorm(0.995))
fig1 <- list(high = c(0.7, 0.8), medium = c(0.5, 0.6), low = c(0.2, 0.3),
             low_high = c(0.2, 0.8))
fig1_read <- c(high = 0.0215, medium = 0.023, low = 0.0245,
               low_high = 0.0215)
for (s in names(fig1)) {
  r <- corr_pairs(c("X", "Y", "Z1", "Z2"),
                  c(X.Y = r_pfs["X", "Y"], X.Z1 = r_pfs["X", "Z1"],
                    X.Z2 = fig1[[s]][1], Z1.Z2 = fig1[[s]][2]))
  t1 <- type1_curve(r, za, w12)
  add_le(sprintf("Figure 1, %s, max type I error rate, c in [-3, 3]", s),
         0.025, max(t1))
  add_info(sprintf("Figure 1, %s, type I error rate at c = -3 (read)", s),
           fig1_read[[s]], t1[1])
  if (s == "high") {
    add_info("Figure 1, high, type I error rate at c = 0.86 (read)", 0.0145,
             type1_2in1(two_paths(r, c_star, za, w12), shift = 0)$type1)
  }
}

# Section 3.2: counterexample (Figure 2) ----------------------------------
r_ce <- corr_pairs(c("X", "Y", "Z1", "Z2"),
                   c(X.Y = 0.86, X.Z1 = 0.86, X.Z2 = 0.86, Z1.Z2 = 0.74))
# Joint split: alpha1 = 2%, w2 from P(Z1 > w1 or Z2 > w2) = 2.5%, which is
# the group sequential boundary with correlation 0.74 = sqrt(t)
w2_joint <- bound_2in1(c(0.74^2, 1), spending = c(0.02, 0.025))[2]
add("Section 4.1, alpha2 of the joint split (0.9%)", 0.009,
    stats::pnorm(w2_joint, lower.tail = FALSE), 3)
w_bonf <- c(Z1 = stats::qnorm(0.98), Z2 = stats::qnorm(0.995))
w_joint <- c(Z1 = stats::qnorm(0.98), Z2 = w2_joint)
t_bonf <- type1_curve(r_ce, za, w_bonf)
t_joint <- type1_curve(r_ce, za, w_joint)
i235 <- which(abs(grid_c - 2.35) < 1e-9)
add_gt("Figure 2, Bonferroni, type I error rate at c = 2.35 above 0.025",
       0.025, t_bonf[i235])
add_gt("Figure 2, joint, type I error rate at c = 2.35 above 0.025",
       0.025, t_joint[i235])
add_gt("Figure 2, joint inflation larger than Bonferroni (max difference)",
       0, max(t_joint) - max(t_bonf))
add_info("Figure 2, Bonferroni, type I error rate at c = -3 (read)", 0.0223,
         t_bonf[1])
add_info("Figure 2, joint, maximum type I error rate (read, c about 1.8)",
         0.0262, max(t_joint))
add_info("Figure 2, Bonferroni, maximum type I error rate (read, c about 2.3)",
         0.0251, max(t_bonf))

# Section 4.1: remedy w = min(w1, w2) (Figure 3) -------------------------
# The article writes min(2.05, 2.85); 2.85 is a transposition of 2.58, the
# boundary of 0.5% given in Section 2 (explained.csv)
why_285 <- identical(sort(strsplit("2.85", "")[[1]]),
                     sort(strsplit("2.58", "")[[1]])) &&
  round(stats::qnorm(0.995), 2) == 2.58 &&
  round(stats::pnorm(2.85, lower.tail = FALSE), 4) != 0.005
add("Section 4.1, w2 of the Bonferroni split (2.85)", 2.85,
    bound_2in1(350, alpha = 0.005), 2, why = why_285)
for (split in c("Bonferroni", "joint")) {
  tests <- if (split == "Bonferroni") w_bonf else w_joint
  t1 <- type1_curve(r_ce, min(tests), tests)
  add_le(sprintf("Figure 3, %s, max type I error rate, c in [-3, 3]",
                 split), 0.025, max(t1))
  cond <- type1_2in1(two_paths(r_ce, 2.35, min(tests), tests),
                     shift = 0)$condition
  ok <- cond$holds[cond$condition == "fan"]
  add_le(sprintf("Section 4.1, %s, bound of the condition (holds: %s)",
                 split, ok), 0.025,
         if (ok) cond$bound[cond$condition == "fan"] else Inf)
}

# Section 5: case study ----------------------------------------------------
hr <- c(0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9)
tab1 <- c(0.867, 0.789, 0.697, 0.599, 0.5, 0.407, 0.324)
r_x <- corr_pairs(c("X", "Z"), c(X.Z = 0.5))
for (i in seq_along(hr)) {
  des <- design_kin1(r_x, path_kin1(list(X = c(c_star, Inf)),
                                    tests = c(Z = za)),
                     mean = c(X = -log(hr[i]) * sqrt(60 / 4)))
  add(sprintf("Table 1, P(observed PFS HR <= 0.8), true HR %.2f", hr[i]),
      tab1[i], oc_2in1(des)$paths$prob, 3)
}
r_cs <- corr_2in1(data.frame(name = c("X", "Y", "Z11", "Z12", "Z22", "Z23"),
                             endpoint = c("PFS", "PFS", "PFS", "PFS", "OS",
                                          "OS"),
                             info = c(60, 120, 300, 530, 280, 350)))
add("Section 5.2, rho_XY", 0.7, r_cs["X", "Y"], 1)
add("Section 5.2, rho_XZ11", 0.4, r_cs["X", "Z11"], 1)
add("Section 5.2, rho_XZ12", 0.3, r_cs["X", "Z12"], 1)
add("Section 5.2, rho_Z11Z12", 0.8, r_cs["Z11", "Z12"], 1)
add("Section 5.2, rho_Z22Z23", 0.9, r_cs["Z22", "Z23"], 1)
b_pfs <- bound_2in1(c(300, 530), alpha = 0.002)
b_os <- bound_2in1(c(280, 350), alpha = 0.023)
b_pub <- c(Z11 = 3.7, Z12 = 2.9, Z22 = 2.3, Z23 = 2.0)
b_pkg <- c(Z11 = b_pfs[1], Z12 = b_pfs[2], Z22 = b_os[1], Z23 = b_os[2])
for (s in names(b_pub)) {
  add_info(sprintf("Section 5.2, O'Brien-Fleming boundary %s", s),
           b_pub[[s]], b_pkg[[s]])
}
add("Section 5.2, alpha of Y with w = 2.0 (2.28%)", 0.0228,
    stats::pnorm(2, lower.tail = FALSE), 4)
corr_case <- function(gm) {
  corr_pairs(c("X", "Y", "Z11", "Z12", "Z22", "Z23"),
             c(X.Y = 0.7, X.Z11 = 0.4, X.Z12 = 0.3, X.Z22 = 0.3 / gm,
               X.Z23 = 0.2 / gm, Z11.Z12 = 0.8, Z11.Z22 = 0.4 / gm,
               Z11.Z23 = 0.3 / gm, Z12.Z22 = 0.5 / gm, Z12.Z23 = 0.4 / gm,
               Z22.Z23 = 0.9))
}
mu1 <- c(X = -log(0.6) * sqrt(60 / 4), Y = -log(0.6) * sqrt(120 / 4),
         Z11 = -log(0.6) * sqrt(300 / 4), Z12 = -log(0.6) * sqrt(530 / 4),
         Z22 = -log(0.7) * sqrt(280 / 4), Z23 = -log(0.7) * sqrt(350 / 4))
fig5_min_read <- c("1.2" = 0.0133, "2" = 0.012, "10" = 0.0108)
for (gm in c(1.2, 2, 10)) {
  r <- corr_case(gm)
  t1 <- type1_curve(r, za, b_pkg)
  add_le(sprintf("Figure 5, gamma %s, max type I error rate, c in [-3, 3]",
                 gm), 0.025, max(t1))
  add_info(sprintf("Figure 5, gamma %s, type I error rate at c = -3 (read)",
                   gm), 0.0245, t1[1])
  add_info(sprintf("Figure 5, gamma %s, minimum type I error rate (read)",
                   gm), fig5_min_read[[as.character(gm)]], min(t1))
  add_info(sprintf(paste0("Figure 5, gamma %s, type I error rate at c = -3 ",
                          "with the published boundaries"), gm), 0.0245,
           type1_curve(r, za, b_pub)[1])
  # Theory with w = min of the boundaries
  cond <- type1_2in1(two_paths(r, c_star, min(b_pkg), b_pkg),
                     shift = 0)$condition
  ok <- cond$holds[cond$condition == "fan"]
  add_le(sprintf("Section 5.2, gamma %s, bound of the condition (holds: %s)",
                 gm, ok), 0.025,
         if (ok) cond$bound[cond$condition == "fan"] else Inf)
  pw <- vapply(grid_c, function(cc) {
    oc_2in1(two_paths(r, cc, za, b_pkg, mean = mu1))$power
  }, numeric(1))
  add_ge(sprintf("Figure 6, gamma %s, min power, c in [-3, 3] (80%%)", gm),
         0.8, min(pw), 2)
  p_star <- oc_2in1(two_paths(r, c_star, za, b_pkg, mean = mu1))$power
  add_info(sprintf("Section 6, gamma %s, power at c = 0.86 (90%%)", gm),
           0.9, p_star)
  add_info(sprintf(paste0("Section 5.3, gamma %s, power gain at c = 0.86 ",
                          "over Phase 2 alone (10%%)"), gm), 0.1,
           p_star - stats::pnorm(za - mu1[["Y"]], lower.tail = FALSE))
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "reproduce_Fan2020.csv"),
                 row.names = FALSE)
print(table(res$verdict))
print(res[res$verdict != "PASS", ], row.names = FALSE)
