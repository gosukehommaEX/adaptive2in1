#' Point Estimates and Confidence Intervals after a 2-in-1 Trial
#'
#' @description
#' Computes five estimates of the treatment effect on the final endpoint
#' after a 2-in-1 trial, together with confidence intervals where available:
#' the naive estimate, the mean unbiased and the median unbiased estimates
#' (Li et al., 2021), and the two conditional bias adjusted estimates of
#' Bai et al. (2024). Y and Z must be the same endpoint.
#'
#' @details
#' Let \code{I1}, \code{Ik} be the informations of the final endpoint on the
#' interim patients and at the final analysis of the path taken, and let
#' \code{theta_s2 = (Ik * theta_final - I1 * theta_u) / (Ik - I1)} be the
#' estimate from the patients enrolled after the interim analysis.
#' \describe{
#'   \item{naive}{\code{theta_final}, with the usual Wald interval.}
#'   \item{mean_unbiased}{\code{w1 * theta_u + w2 * theta_s2} with fixed
#'     weights summing to 1 (default \code{w1 = n[1] / n[2]}). It is
#'     unbiased over the two paths. No interval is given.}
#'   \item{median_unbiased}{\code{(w1 * sqrt(I1) * theta_u + w2 *
#'     sqrt(Ik - I1) * theta_s2) / (w1 * sqrt(I1) + w2 * sqrt(Ik - I1))}
#'     with fixed weights whose squares sum to 1 (default
#'     \code{w1 = sqrt(n[1] / n[2])}). The interval inverts the weighted
#'     statistic, which is standard normal at the true effect.}
#'   \item{cba_all, cba_s2}{The naive estimate minus its conditional bias
#'     given the path, with the effect on X in the bias replaced by its
#'     estimate on all patients of the path (\code{cba_all}) or on the
#'     patients enrolled after the interim analysis (\code{cba_s2}). The
#'     interval uses the conditional variance from the multivariate delta
#'     method, with the variances of the estimates given the path derived
#'     from the truncated normal distribution of the interim statistic. The
#'     covariance given the path is set by \code{cba_se}.}
#' }
#' The variances of the endpoints are treated as known and equal to their
#' design values, as in Li et al. (2021) and Bai et al. (2024). When the
#' correlation of the statistics was given through \code{stat_corr}, the
#' patient-level correlation needed for \code{cba_all} and \code{cba_s2} is
#' taken as the statistic correlation divided by \code{sqrt(n[1] / n[k])}.
#'
#' @param design An object created by \code{\link{design_2in1}} with
#'   \code{z = NULL}, the conventional final test and no sample size
#'   re-estimation.
#' @param theta_x Estimate of the effect on X at the interim analysis. It
#'   determines the path taken.
#' @param theta_final Estimate of the effect on the final endpoint at the
#'   final analysis of the path taken.
#' @param theta_u Estimate of the effect on the final endpoint from the
#'   interim patients. The default, \code{NULL}, uses \code{theta_x} when X
#'   is the same endpoint; otherwise the mean and median unbiased estimates
#'   are \code{NA}.
#' @param theta_x_final Estimate of the effect on X from all patients of the
#'   path taken, used by \code{cba_all}. The default, \code{NULL}, uses
#'   \code{theta_final} when X is the same endpoint; otherwise
#'   \code{cba_all} is \code{NA}.
#' @param theta_x_stage2 Estimate of the effect on X from the patients
#'   enrolled after the interim analysis, used by \code{cba_s2}. The default,
#'   \code{NULL}, derives it from \code{theta_x} and \code{theta_final} when
#'   X is the same endpoint; otherwise \code{cba_s2} is \code{NA}.
#' @param conf_level Confidence level of the two-sided intervals. The default
#'   is 0.95.
#' @param weights_mean Weights \code{c(w1, w2)} of the mean unbiased
#'   estimate, summing to 1. The default is
#'   \code{c(n[1] / n[2], 1 - n[1] / n[2])}.
#' @param weights_median Weights \code{c(w1, w2)} of the median unbiased
#'   estimate, with \code{w1^2 + w2^2 = 1}. The default is
#'   \code{c(sqrt(n[1] / n[2]), sqrt(1 - n[1] / n[2]))}.
#' @param cba_se Covariance of the estimate on X and the naive estimate given
#'   the path, used in the standard errors of \code{cba_all} and
#'   \code{cba_s2}. \code{"exact"} (the default) uses the covariance given
#'   the path from the truncated normal distribution of the interim
#'   statistic. \code{"bai"} follows Bai et al. (2024, Appendices I and II):
#'   the product of the two standard deviations given the path and the
#'   unconditional correlation of the two estimates. The two agree for
#'   \code{cba_all} when X is the same endpoint as Y and Z, and differ
#'   otherwise. With \code{"bai"}, the interval of \code{cba_s2} given the
#'   Phase 2 path can be slightly too narrow: in the patient-level
#'   simulation of \code{inst/validation/validate_estimators.R}, its 95\%
#'   interval covered about 0.94, against about 0.95 with \code{"exact"}.
#'
#' @return An object of class \code{estimate_2in1}, a data frame with one row
#'   per method and the columns \code{method}, \code{estimate}, \code{se}
#'   (\code{NA} for the mean unbiased estimate), \code{lower} and
#'   \code{upper}. The attribute \code{"path"} is \code{"phase2"} or
#'   \code{"phase3"}.
#'
#' @references
#' Li W, Bai X, Deng Q, Liu F, Chen C (2021). Estimation of treatment effect
#' in 2-in-1 adaptive design and some of its extensions. Statistics in
#' Medicine, 40, 2556-2577. \doi{10.1002/sim.8917}
#'
#' Bai X, Deng Q, Li W (2024). Conditional bias adjusted estimator of
#' treatment effect in 2-in-1 adaptive design. Journal of Biopharmaceutical
#' Statistics. \doi{10.1080/10543406.2024.2359147}
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(100, 200, 600), cutpoint = 1.5)
#' estimate_2in1(des, theta_x = 0.35, theta_final = 0.28)
#'
#' @importFrom stats dnorm pnorm qnorm
#' @export
estimate_2in1 <- function(design, theta_x, theta_final, theta_u = NULL,
                          theta_x_final = NULL, theta_x_stage2 = NULL,
                          conf_level = 0.95, weights_mean = NULL,
                          weights_median = NULL,
                          cba_se = c("exact", "bai")) {
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1().", call. = FALSE)
  }
  if (.is_extended(design)) {
    stop("estimate_2in1() is not available with the weighted test or ",
         "sample size re-estimation.", call. = FALSE)
  }
  if (!design$same[["yz"]]) {
    stop("estimate_2in1() requires Y and Z to be the same endpoint.",
         call. = FALSE)
  }
  scalar <- function(v, name) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) {
      stop(sprintf("'%s' must be a single finite number.", name),
           call. = FALSE)
    }
  }
  cba_se <- match.arg(cba_se)
  scalar(theta_x, "theta_x")
  scalar(theta_final, "theta_final")
  for (nm in c("theta_u", "theta_x_final", "theta_x_stage2")) {
    v <- get(nm)
    if (!is.null(v)) scalar(v, nm)
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be a single number in (0, 1).", call. = FALSE)
  }
  n <- design$n
  same_x <- design$same[["xy"]]
  a_rate <- design$allocation
  i_x1 <- design$info[["x"]]
  expand <- theta_x * sqrt(i_x1) >= design$cutpoint_z
  k <- if (expand) 3L else 2L
  i_k <- .info(design$y, n[k], a_rate)
  i_u <- .info(design$y, n[1], a_rate)
  i_2 <- .info(design$y, n[2], a_rate)
  zq <- qnorm(1 - (1 - conf_level) / 2)

  ci <- function(est, se) c(est, se, est - zq * se, est + zq * se)

  # Mean and median unbiased estimates
  if (is.null(theta_u) && same_x) theta_u <- theta_x
  valid_u <- !is.null(theta_u) &&
    !(design$y$type == "tte" && !same_x)
  if (is.null(weights_mean)) weights_mean <- c(i_u / i_2, 1 - i_u / i_2)
  if (is.null(weights_median)) {
    weights_median <- c(sqrt(i_u / i_2), sqrt(1 - i_u / i_2))
  }
  if (length(weights_mean) != 2L || any(weights_mean <= 0) ||
      abs(sum(weights_mean) - 1) > 1e-8) {
    stop("'weights_mean' must be two positive numbers summing to 1.",
         call. = FALSE)
  }
  if (length(weights_median) != 2L || any(weights_median <= 0) ||
      abs(sum(weights_median ^ 2) - 1) > 1e-8) {
    stop("'weights_median' must be two positive numbers whose squares ",
         "sum to 1.", call. = FALSE)
  }
  if (valid_u) {
    theta_s2 <- (i_k * theta_final - i_u * theta_u) / (i_k - i_u)
    est_mean <- weights_mean[1] * theta_u + weights_mean[2] * theta_s2
    w <- weights_median
    denom <- w[1] * sqrt(i_u) + w[2] * sqrt(i_k - i_u)
    est_median <- (w[1] * sqrt(i_u) * theta_u +
                     w[2] * sqrt(i_k - i_u) * theta_s2) / denom
    row_mean <- c(est_mean, NA_real_, NA_real_, NA_real_)
    row_median <- ci(est_median, 1 / denom)
  } else {
    row_mean <- rep(NA_real_, 4L)
    row_median <- rep(NA_real_, 4L)
  }

  # Conditional bias adjusted estimates
  if (is.null(theta_x_final) && same_x) theta_x_final <- theta_final
  if (is.null(theta_x_stage2) && same_x) {
    theta_x_stage2 <- (i_k * theta_final - i_x1 * theta_x) / (i_k - i_x1)
  }
  pair <- if (expand) "xz" else "xy"
  rho <- design$corr[[pair]]
  r <- design$r[[pair]]
  if (is.na(r)) r <- rho / sqrt(n[1] / n[k])
  cba_ok <- !(design$x$type == "tte" && !same_x)
  cba <- function(u, stage2) {
    if (is.null(u) || !cba_ok) return(rep(NA_real_, 4L))
    i_xk <- .info(design$x, n[k], a_rate)
    s <- 1 / sqrt(i_k)
    a <- design$cutpoint_z - sqrt(i_x1) * u
    ph <- dnorm(a)
    if (expand) {
      q <- pnorm(a, lower.tail = FALSE)
      est <- theta_final - rho * s * ph / q
      grad <- rho * s * sqrt(i_x1) * (ph ^ 2 - a * ph * q) / q ^ 2
    } else {
      q <- pnorm(a)
      est <- theta_final + rho * s * ph / q
      grad <- rho * s * sqrt(i_x1) * (a * ph * q + ph ^ 2) / q ^ 2
    }
    if (stage2) {
      var_u <- 1 / (i_xk - i_x1)
      c_u <- 0
      cov_uf <- r * sqrt(i_k - i_u) / (i_k * sqrt(i_xk - i_x1))
    } else {
      var_u <- 1 / i_xk
      c_u <- sqrt(i_x1) / i_xk
      cov_uf <- r / sqrt(i_xk * i_k)
    }
    c_f <- rho / sqrt(i_k)
    shrink <- 1 - .trunc_var(a, upper = !expand)
    s11 <- var_u - c_u ^ 2 * shrink
    s22 <- 1 / i_k - c_f ^ 2 * shrink
    if (cba_se == "exact") {
      s12 <- cov_uf - c_u * c_f * shrink
    } else {
      # Bai et al. (2024), Appendices I and II: the standard deviations given
      # the path times the unconditional correlation of the two estimates
      s12 <- sqrt(s11 * s22) * cov_uf / sqrt(var_u / i_k)
    }
    v <- grad ^ 2 * s11 + 2 * grad * s12 + s22
    ci(est, sqrt(max(v, 0)))
  }
  rows <- list(ci(theta_final, 1 / sqrt(i_k)), row_mean, row_median,
               cba(theta_x_final, FALSE), cba(theta_x_stage2, TRUE))
  m <- do.call(rbind, rows)
  out <- data.frame(method = c("naive", "mean_unbiased", "median_unbiased",
                               "cba_all", "cba_s2"),
                    estimate = m[, 1], se = m[, 2], lower = m[, 3],
                    upper = m[, 4])
  attr(out, "path") <- if (expand) "phase3" else "phase2"
  attr(out, "conf_level") <- conf_level
  class(out) <- c("estimate_2in1", "data.frame")
  out
}
