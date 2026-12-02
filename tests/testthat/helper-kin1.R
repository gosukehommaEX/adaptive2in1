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
