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
#'   decisions).
#'
#' @importFrom stats rnorm runif
#' @keywords internal
#' @noRd
.simulate_means <- function(design, b, n) {
  a <- design$allocation
  nt <- round(a * n)
  nc <- n - nt
  y <- design$y
  gen <- function(m, trt) {
    if (y$type == "continuous") {
      matrix(rnorm(b * m), b, m)
    } else {
      p <- if (trt) y$p_trt else y$p_ctl
      matrix(as.numeric(runif(b * m) < p), b, m)
    }
  }
  # Standardized (continuous) or 0/1 (binary) outcomes of the final endpoint
  ft <- gen(nt[3], TRUE)
  fc <- gen(nc[3], FALSE)
  same_x <- design$same[["xy"]]
  if (!same_x) {
    r <- design$r[["xy"]]
    xt <- r * ft + sqrt(1 - r ^ 2) * matrix(rnorm(b * nt[3]), b, nt[3])
    xc <- r * fc + sqrt(1 - r ^ 2) * matrix(rnorm(b * nc[3]), b, nc[3])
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
  data.frame(z_x = fx$z, z_y = fy$z, z_z = fz$z, theta_x = fx$est,
             theta_y = fy$est, theta_z = fz$est, theta_u = fu$est,
             theta_x2 = fx2$est, theta_x3 = fx3$est)
}
