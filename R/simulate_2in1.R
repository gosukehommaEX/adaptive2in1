#' Patient-Level Simulation of a 2-in-1 Design
#'
#' @description
#' Simulates trials of a 2-in-1 design from patient-level data and returns
#' the test statistics, the effect estimates and the decisions of each
#' simulated trial. It is used to check the normal approximation of
#' \code{\link{oc_2in1}} and the properties of the estimators of
#' \code{\link{estimate_2in1}}.
#'
#' @details
#' The patients of the interim analysis, of the Phase 2 analysis and of the
#' Phase 3 analysis are nested: the first \code{n[1]}, the first \code{n[2]}
#' and all \code{n[3]} patients. Within each of these sets the numbers of
#' patients in the treatment group are \code{round(allocation * n[k])}.
#' The supported settings are:
#' \itemize{
#'   \item Continuous endpoints: Y and Z the same endpoint; X the same
#'     endpoint or another continuous endpoint, generated as bivariate normal
#'     with correlation \code{endpoint_corr["xy"]}. The statistics use the
#'     known standard deviations.
#'   \item Binary endpoint: X, Y and Z the same endpoint. The statistics are
#'     Wald statistics with the unpooled variance (zero when the variance
#'     estimate is zero).
#'   \item Time-to-event endpoint: X, Y and Z the same endpoint. All
#'     \code{n_patients} patients start at time zero with exponential survival
#'     times, and the analyses are made at the \code{n[1]}-th, \code{n[2]}-th
#'     and \code{n[3]}-th events with the log-rank statistic. The effect
#'     estimates are the Peto estimates of the negative log hazard ratio.
#' }
#'
#' @param design An object created by \code{\link{design_2in1}} with integer
#'   sample sizes.
#' @param nsim Number of simulated trials. The default is 10000.
#' @param seed Optional random seed.
#' @param n_patients Number of patients for a time-to-event endpoint. The
#'   default is \code{ceiling(1.25 * n[3])}.
#'
#' @return A data frame with one row per simulated trial and the columns
#'   \code{z_x}, \code{z_y}, \code{z_z} (the statistics of X at the interim
#'   analysis, of Y at the Phase 2 analysis and of Z at the Phase 3
#'   analysis), \code{theta_x}, \code{theta_y}, \code{theta_z} (the
#'   corresponding effect estimates), \code{theta_u} (the estimate of the
#'   final endpoint on the interim patients), \code{theta_x2},
#'   \code{theta_x3} (the estimates of X on the Phase 2 and Phase 3
#'   patients), \code{expand} (logical) and \code{reject} (logical: whether
#'   the final analysis of the path taken is significant).
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(100, 200, 600), cutpoint = 1.5)
#' sim <- simulate_2in1(des, nsim = 1000, seed = 1)
#' mean(sim$expand)
#'
#' @importFrom stats rnorm runif rexp
#' @export
simulate_2in1 <- function(design, nsim = 10000, seed = NULL,
                          n_patients = NULL) {
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1().", call. = FALSE)
  }
  if (!is.numeric(nsim) || length(nsim) != 1L || nsim < 1) {
    stop("'nsim' must be a single positive integer.", call. = FALSE)
  }
  n <- design$n
  if (any(abs(n - round(n)) > 1e-8)) {
    stop("Simulation requires integer sample sizes.", call. = FALSE)
  }
  n <- round(n)
  type <- design$y$type
  if (!design$same[["yz"]]) {
    stop("Simulation requires Y and Z to be the same endpoint.",
         call. = FALSE)
  }
  if (!design$same[["xy"]] &&
      !(type == "continuous" && design$x$type == "continuous")) {
    stop("Simulation with a different X endpoint is available only for ",
         "continuous endpoints.", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  nsim <- as.integer(nsim)
  chunk <- 2000L
  starts <- seq(1L, nsim, by = chunk)
  out <- lapply(starts, function(s) {
    b <- min(chunk, nsim - s + 1L)
    if (type == "tte") {
      .simulate_tte(design, b, n, n_patients)
    } else {
      .simulate_means(design, b, n)
    }
  })
  res <- do.call(rbind, out)
  res$expand <- res$z_x >= design$cutpoint_z
  res$reject <- ifelse(res$expand, res$z_z > design$crit[2],
                       res$z_y > design$crit[1])
  rownames(res) <- NULL
  res
}
