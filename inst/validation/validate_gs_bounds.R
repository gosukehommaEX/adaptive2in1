# Validation of bound_2in1() (group sequential boundaries from the
# spending functions of gsDesign) against
#   (1) the recursive numerical integration of Armitage, McPherson and Rowe
#       (1969) (Jennison and Turnbull, 2000, Chapter 19), written in this
#       script with Simpson's rule, which calls neither gsDesign nor
#       mvtnorm, with the spending functions written from their
#       definitions (t = information fraction):
#         O'Brien-Fleming type (Lan and DeMets, 1983):
#           2 - 2 * Phi(qnorm(1 - alpha / 2) / sqrt(t));
#         Pocock type (Lan and DeMets, 1983): alpha * log(1 + (e - 1) * t);
#         Hwang, Shih and DeCani (1990):
#           alpha * (1 - exp(-gamma * t)) / (1 - exp(-gamma));
#         a numeric vector: the cumulative alpha at each analysis.
#       Verdict PASS when the boundaries agree within 1e-6 (bound_2in1()
#       calls gsDesign with r = 80 and tol = 1e-10; with the defaults of
#       gsDesign, r = 18 and tol = 1e-6, the second boundary of the PFS
#       test of Fan et al. (2020) was off by 1.1e-6);
#   (2) the cumulative probability of crossing the boundaries of the
#       package under the null hypothesis, computed with mvtnorm (TVPACK up
#       to three analyses, Miwa's algorithm with 4097 steps beyond), against
#       the spending function, within 1e-6.
# The largest absolute differences of (1) and (2) are reported as INFO.
#
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_gs_bounds.R")   # under a minute

TAMPER <- FALSE  # TRUE adds ten times the tolerance (at least 1e-5) to
                 # every value of the package (the checks must FAIL)
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rows <- list()
add <- function(check, scenario, quantity, package, reference, tol = 1e-6) {
  if (TAMPER) package <- package + max(10 * tol, 1e-5)
  d <- package - reference
  rows[[length(rows) + 1L]] <<- data.frame(
    check = check, scenario = scenario, quantity = quantity,
    package = package, reference = reference, difference = d,
    tolerance = tol, verdict = if (abs(d) <= tol) "PASS" else "FAIL")
}

# Spending functions written from their definitions
spend <- function(type, alpha, t, gamma = -4) {
  switch(type,
         obf = 2 - 2 * stats::pnorm(stats::qnorm(1 - alpha / 2) / sqrt(t)),
         pocock = alpha * log(1 + (exp(1) - 1) * t),
         hsd = alpha * (1 - exp(-gamma * t)) / (1 - exp(-gamma)))
}

# Simpson's rule on [lo, hi]: nodes and weights
simpson <- function(lo, hi, h = 0.004) {
  n <- max(2L, as.integer(ceiling((hi - lo) / h)))
  if (n %% 2L == 1L) n <- n + 1L
  x <- seq(lo, hi, length.out = n + 1L)
  w <- rep(c(2, 4), length.out = n + 1L)
  w[1] <- 1
  w[n + 1L] <- 1
  list(x = x, w = w * (x[2] - x[1]) / 3)
}

# Boundaries on the Z scale for information fractions 't' (increasing,
# last 1) and alpha increments 'inc' (zero: no test, boundary Inf). The
# score S_k = Z_k * sqrt(t_k) is a Brownian motion; 'cont' holds the
# nodes, weights and density of S on the continuation region of the last
# analysis.
gs_recursive <- function(t, inc, L = 10) {
  k <- length(t)
  b <- rep(Inf, k)
  cont <- NULL
  for (j in seq_len(k)) {
    sj <- sqrt(t[j])
    # Probability of crossing u (Z scale) at analysis j and not before
    cross <- function(u) {
      if (is.null(cont)) return(stats::pnorm(u, lower.tail = FALSE))
      sd <- sqrt(t[j] - t[j - 1L])
      sum(cont$w * cont$f *
            stats::pnorm((u * sj - cont$x) / sd, lower.tail = FALSE))
    }
    if (inc[j] > 0) {
      b[j] <- stats::uniroot(function(u) cross(u) - inc[j], c(-10, 20),
                             tol = 1e-13)$root
    }
    # Density of S_j on the continuation region (S_j < b_j * sqrt(t_j))
    g <- simpson(-L * sj, min(b[j] * sj, L * sj))
    f <- if (is.null(cont)) {
      stats::dnorm(g$x, sd = sj)
    } else {
      sd <- sqrt(t[j] - t[j - 1L])
      vapply(g$x, function(s) {
        sum(cont$w * cont$f * stats::dnorm(s, cont$x, sd))
      }, numeric(1))
    }
    cont <- list(x = g$x, w = g$w, f = f)
  }
  b
}

# Cumulative crossing probability of boundaries 'b' (mvtnorm)
crossing <- function(info, b) {
  vapply(seq_along(b), function(k) {
    keep <- which(is.finite(b[1:k]))
    if (length(keep) == 0L) return(0)
    if (length(keep) == 1L) {
      return(stats::pnorm(b[keep], lower.tail = FALSE))
    }
    r <- sqrt(outer(info[keep], info[keep], pmin) /
                outer(info[keep], info[keep], pmax))
    alg <- if (length(keep) <= 3L) mvtnorm::TVPACK(abseps = 1e-12) else
      mvtnorm::Miwa(steps = 4097)
    1 - as.numeric(mvtnorm::pmvnorm(upper = b[keep], corr = r,
                                    algorithm = alg))
  }, numeric(1))
}

scenarios <- list(
  list(name = "OBF, 2 equal", info = c(1, 2), alpha = 0.025, type = "obf"),
  list(name = "OBF, 3 equal", info = 1:3, alpha = 0.025, type = "obf"),
  list(name = "OBF, 4 equal", info = 1:4, alpha = 0.025, type = "obf"),
  list(name = "OBF, 5 equal", info = 1:5, alpha = 0.025, type = "obf"),
  list(name = "OBF, 100/250/400, alpha 0.01", info = c(100, 250, 400),
       alpha = 0.01, type = "obf"),
  list(name = "OBF, Fan PFS 300/530, alpha 0.002", info = c(300, 530),
       alpha = 0.002, type = "obf"),
  list(name = "OBF, Fan OS 280/350, alpha 0.023", info = c(280, 350),
       alpha = 0.023, type = "obf"),
  list(name = "OBF, Chen Y 150/200", info = c(150, 200), alpha = 0.025,
       type = "obf"),
  list(name = "OBF, Chen Z 200/300/400", info = c(200, 300, 400),
       alpha = 0.025, type = "obf"),
  list(name = "Pocock, 2 equal", info = c(1, 2), alpha = 0.025,
       type = "pocock"),
  list(name = "Pocock, 100/250/400", info = c(100, 250, 400), alpha = 0.025,
       type = "pocock"),
  list(name = "HSD -4, 100/250/400", info = c(100, 250, 400), alpha = 0.025,
       type = "hsd", gamma = -4),
  list(name = "HSD -2, 4 equal", info = 1:4, alpha = 0.025, type = "hsd",
       gamma = -2),
  list(name = "HSD 1, 100/250/400", info = c(100, 250, 400), alpha = 0.025,
       type = "hsd", gamma = 1),
  list(name = "numeric 0.01/0.025, 300/400", info = c(300, 400),
       alpha = 0.025, spending = c(0.01, 0.025)),
  list(name = "numeric 0.005/0.015/0.025", info = c(100, 200, 300),
       alpha = 0.025, spending = c(0.005, 0.015, 0.025)),
  list(name = "numeric 0/0.01/0.025", info = c(100, 300, 400),
       alpha = 0.025, spending = c(0, 0.01, 0.025)),
  list(name = "numeric 0.025/0.025", info = c(300, 400), alpha = 0.025,
       spending = c(0.025, 0.025)),
  list(name = "single analysis", info = 400, alpha = 0.025, type = "obf"))

for (s in scenarios) {
  t <- s$info / max(s$info)
  cum <- if (!is.null(s$spending)) s$spending else
    spend(s$type, s$alpha, t, if (is.null(s$gamma)) -4 else s$gamma)
  pkg <- if (!is.null(s$spending)) {
    bound_2in1(s$info, alpha = s$alpha, spending = s$spending)
  } else {
    bound_2in1(s$info, alpha = s$alpha, spending = s$type,
               gamma = if (is.null(s$gamma)) -4 else s$gamma)
  }
  ref <- gs_recursive(t, diff(c(0, cum)))
  for (k in seq_along(pkg)) {
    if (is.infinite(ref[k]) || is.infinite(pkg[k])) {
      add("boundary", s$name, sprintf("analysis %d (no test)", k),
          as.numeric(is.infinite(pkg[k])), as.numeric(is.infinite(ref[k])),
          0)
    } else {
      add("boundary", s$name, sprintf("analysis %d", k), pkg[k], ref[k])
    }
  }
  cr <- crossing(s$info, pkg)
  for (k in seq_along(pkg)) {
    add("crossing", s$name, sprintf("cumulative alpha, analysis %d", k),
        cr[k], cum[k])
  }
}

res <- do.call(rbind, rows)
for (ck in c("boundary", "crossing")) {
  d <- abs(res$difference[res$check == ck & res$tolerance > 0])
  res <- rbind(res, data.frame(
    check = ck, scenario = "all scenarios",
    quantity = "largest absolute difference (INFO)", package = max(d),
    reference = NA_real_, difference = NA_real_, tolerance = NA_real_,
    verdict = "INFO"))
}
utils::write.csv(res, file.path(out_dir, "validate_gs_bounds.csv"),
                 row.names = FALSE)
print(table(res$check, res$verdict))
print(res[res$verdict != "PASS", ], row.names = FALSE)
