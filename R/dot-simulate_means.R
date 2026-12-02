#' Simulation for Continuous and Binary Endpoints
#'
#' @description
#' Internal helper of \code{\link{simulate_2in1}} for continuous and binary
#' endpoints.
#'
#' @param design An object of class \code{design_2in1}.
#' @param b Number of simulated trials.
#' @param n Integer vector of the three sample sizes.
#'
#' @return A data frame with the statistics and estimates (without the
#'   decisions). With sample size re-estimation, it also has the columns
#'   \code{z_interim} and \code{n_star} (the re-estimated sample size
#'   rounded up), and the Phase 3 columns are computed on the first
#'   \code{n_star} patients.
#'
#' @importFrom stats rnorm runif
#' @keywords internal
#' @noRd
.simulate_means <- function(design, b, n) {
  a <- design$allocation
  nt <- round(a * n)
  nc <- n - nt
  y <- design$y
  ssr <- design$ssr
  # Patients generated: up to the maximum Phase 3 sample size
  n_gen <- if (!is.null(ssr) && ssr$rule == "li2024") {
    max(n[3], ceiling(ssr$n_max))
  } else {
    n[3]
  }
  ng_t <- round(a * n_gen)
  ng_c <- n_gen - ng_t
  gen <- function(m, trt) {
    if (y$type == "continuous") {
      matrix(rnorm(b * m), b, m)
    } else {
      p <- if (trt) y$p_trt else y$p_ctl
      matrix(as.numeric(runif(b * m) < p), b, m)
    }
  }
  # Standardized (continuous) or 0/1 (binary) outcomes of the final endpoint
  ft <- gen(ng_t, TRUE)
  fc <- gen(ng_c, FALSE)
  same_x <- design$same[["xy"]]
  if (!same_x) {
    r <- design$r[["xy"]]
    xt <- r * ft + sqrt(1 - r ^ 2) * matrix(rnorm(b * ng_t), b, ng_t)
    xc <- r * fc + sqrt(1 - r ^ 2) * matrix(rnorm(b * ng_c), b, ng_c)
  }
  mean_cols <- function(m, k) rowMeans(m[, seq_len(k), drop = FALSE])
  stat <- function(mt, mc, k, ep) {
    mean_t <- mean_cols(mt, nt[k])
    mean_c <- mean_cols(mc, nc[k])
    if (ep$type == "continuous") {
      est <- ep$sd * (mean_t - mean_c) + ep$delta
      se <- ep$sd * sqrt(1 / nt[k] + 1 / nc[k])
      z <- est / se
    } else {
      est <- mean_t - mean_c
      se <- sqrt(mean_t * (1 - mean_t) / nt[k] +
                   mean_c * (1 - mean_c) / nc[k])
      z <- ifelse(se > 0, est / se, 0)
    }
    list(est = est, z = z)
  }
  fy <- stat(ft, fc, 2L, y)
  fz <- stat(ft, fc, 3L, y)
  fu <- stat(ft, fc, 1L, y)
  if (same_x) {
    fx <- fu
    fx2 <- fy
    fx3 <- fz
  } else {
    fx <- stat(xt, xc, 1L, design$x)
    fx2 <- stat(xt, xc, 2L, design$x)
    fx3 <- stat(xt, xc, 3L, design$x)
  }
  out <- data.frame(z_x = fx$z, z_y = fy$z, z_z = fz$z, theta_x = fx$est,
                    theta_y = fy$est, theta_z = fz$est, theta_u = fu$est,
                    theta_x2 = fx2$est, theta_x3 = fx3$est)
  if (!is.null(ssr)) {
    # Row-wise cumulative sums: column j holds the sum of the first j
    cum <- function(m) {
      cs <- apply(m, 1L, cumsum)
      if (is.null(dim(cs))) matrix(cs, nrow = b) else t(cs)
    }
    # Statistic of trial i on its first m[i] patients
    stat_rows <- function(ct, cc, m, ep) {
      mt <- round(a * m)
      mc <- m - mt
      mean_t <- ct[cbind(seq_len(b), mt)] / mt
      mean_c <- cc[cbind(seq_len(b), mc)] / mc
      if (ep$type == "continuous") {
        est <- ep$sd * (mean_t - mean_c) + ep$delta
        z <- est / (ep$sd * sqrt(1 / mt + 1 / mc))
      } else {
        est <- mean_t - mean_c
        se <- sqrt(mean_t * (1 - mean_t) / mt + mean_c * (1 - mean_c) / mc)
        z <- ifelse(se > 0, est / se, 0)
      }
      list(est = est, z = z)
    }
    ct <- cum(ft)
    cc <- cum(fc)
    z1 <- if (ssr$rule == "cui2019") fx$z else
      stat_rows(ct, cc, rep(ssr$n_interim, b), y)$z
    n_star <- ceiling(.n_star(design, z1) - 1e-9)
    fz_star <- stat_rows(ct, cc, n_star, y)
    out$z_z <- fz_star$z
    out$theta_z <- fz_star$est
    out$theta_x3 <- if (same_x) fz_star$est else
      stat_rows(cum(xt), cum(xc), n_star, design$x)$est
    out$z_interim <- z1
    out$n_star <- n_star
  }
  out
}
