# Correlation matrix of the statistics 'stats' with the correlations
# 'pairs' (named "A.B") and NA for the other pairs.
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

# Case study of Fan et al. (2020, Section 5) with gamma = 2 and c = 0.86:
# X (ORR) and Y (PFS) in Phase 2; PFS (Z11, Z12) and OS (Z22, Z23) at two
# analyses each in Phase 3. Means for hazard ratios 0.6 (PFS) and 0.7 (OS).
fan_case_study <- function() {
  gm <- 2
  r <- corr_pairs(c("X", "Y", "Z11", "Z12", "Z22", "Z23"),
                  c(X.Y = 0.7, X.Z11 = 0.4, X.Z12 = 0.3, X.Z22 = 0.3 / gm,
                    X.Z23 = 0.2 / gm, Z11.Z12 = 0.8, Z11.Z22 = 0.4 / gm,
                    Z11.Z23 = 0.3 / gm, Z12.Z22 = 0.5 / gm,
                    Z12.Z23 = 0.4 / gm, Z22.Z23 = 0.9))
  mu <- c(X = -log(0.6) * sqrt(60 / 4), Y = -log(0.6) * sqrt(120 / 4),
          Z11 = -log(0.6) * sqrt(300 / 4), Z12 = -log(0.6) * sqrt(530 / 4),
          Z22 = -log(0.7) * sqrt(280 / 4), Z23 = -log(0.7) * sqrt(350 / 4))
  design_kin1(r, list(
    phase2 = path_kin1(list(X = c(-Inf, 0.86)), tests = c(Y = qnorm(0.975)),
                       hypothesis = "PFS"),
    phase3 = path_kin1(list(X = c(0.86, Inf)),
                       tests = c(Z11 = 3.7, Z12 = 2.9, Z22 = 2.3, Z23 = 2.0),
                       hypothesis = c("PFS", "PFS", "OS", "OS"))),
    mean = mu)
}

# Graphs G1 and G2 of Jin and Zhang (2021, 2022) for hypotheses H1 and H2.
graph_g1 <- function() {
  graph_2in1(c(H1 = 0.5, H2 = 0.5), rbind(c(0, 1), c(1, 0)))
}
graph_g2 <- function() {
  graph_2in1(c(H1 = 1, H2 = 0), rbind(c(0, 1), c(1, 0)))
}

# Jin and Zhang (2021), scenario 1 with corr(X, Z1) = 0.6 and
# corr(X, Z2) = 0.1: two endpoints tested with Y1 and Y2 when X < 1.5 and
# with Z1 and Z2 otherwise.
jin21_design <- function(graph = graph_g1(), mean = 0, rxz1 = 0.6) {
  s <- c("X", "Y1", "Y2", "Z1", "Z2")
  r <- matrix(c(1, 0.8, 0.2, rxz1, 0.1,
                0.8, 1, 0.3, 0.2, 0.1,
                0.2, 0.3, 1, 0.1, 0.2,
                rxz1, 0.2, 0.1, 1, 0.3,
                0.1, 0.1, 0.2, 0.3, 1), 5, dimnames = list(s, s))
  design_kin1(r, paths_select(c(H1 = "X", H2 = "X"), cutpoint = 1.5,
                              phase2 = c("Y1", "Y2"),
                              phase3 = c("Z1", "Z2")),
              mean = mean, graph = graph)
}

# Jin and Zhang (2022) with two arms and a shared control: correlations
# within an arm B (corr(X, Y) = 0.5, corr(X, Z) = 0.3,
# corr(Y, Z) = sqrt(120 / 358)) and half of them between the arms;
# cutpoints 1 (X1) and 0.5 (X2).
jin22_design <- function(graph = graph_g1(), mean = 0) {
  b <- matrix(c(1, 0.5, 0.3, 0.5, 1, sqrt(120 / 358), 0.3, sqrt(120 / 358),
                1), 3)
  r <- kronecker(matrix(c(1, 0.5, 0.5, 1), 2), b)
  s <- c("X1", "Y1", "Z1", "X2", "Y2", "Z2")
  dimnames(r) <- list(s, s)
  design_kin1(r, paths_select(c(H1 = "X1", H2 = "X2"), cutpoint = c(1, 0.5),
                              phase2 = c("Y1", "Y2"),
                              phase3 = c("Z1", "Z2")),
              mean = mean, graph = graph)
}

# Absolute difference in Monte Carlo standard errors.
z_mc <- function(estimate, se, reference) abs(estimate - reference) / se
