#' Simulation for a Time-to-Event Endpoint
#'
#' @description
#' Internal helper of \code{\link{simulate_2in1}} for a time-to-event
#' endpoint. All patients start at time zero and the log-rank statistic is
#' computed at the \code{n[k]}-th event from the cumulative sums over the
#' ordered event times.
#'
#' @param design An object of class \code{design_2in1}.
#' @param b Number of simulated trials.
#' @param n Integer vector of the three numbers of events.
#' @param n_patients Number of patients, or \code{NULL} for the default.
#'
#' @return A data frame with the statistics and estimates (without the
#'   decisions).
#'
#' @importFrom stats rexp
#' @keywords internal
#' @noRd
.simulate_tte <- function(design, b, n, n_patients) {
  if (is.null(n_patients)) n_patients <- ceiling(1.25 * n[3])
  if (n_patients < n[3]) {
    stop("'n_patients' must be at least n[3].", call. = FALSE)
  }
  n_trt <- round(design$allocation * n_patients)
  group <- rep(c(1, 0), c(n_trt, n_patients - n_trt))
  rate_ctl <- log(2) / design$y$median_ctl
  rate <- ifelse(group == 1, rate_ctl * design$y$hr, rate_ctl)
  res <- matrix(NA_real_, b, 6L)
  at_risk <- n_patients - seq_len(n_patients) + 1
  for (i in seq_len(b)) {
    g <- group[order(rexp(n_patients, rate))]
    # Treatment patients at risk just before each ordered event
    trt_risk <- n_trt - c(0, cumsum(g)[-n_patients])
    p <- trt_risk / at_risk
    oe <- cumsum(g - p)
    v <- cumsum(p * (1 - p))
    res[i, ] <- c(-oe[n] / sqrt(v[n]), -oe[n] / v[n])
  }
  data.frame(z_x = res[, 1], z_y = res[, 2], z_z = res[, 3],
             theta_x = res[, 4], theta_y = res[, 5], theta_z = res[, 6],
             theta_u = res[, 4], theta_x2 = res[, 5], theta_x3 = res[, 6])
}
