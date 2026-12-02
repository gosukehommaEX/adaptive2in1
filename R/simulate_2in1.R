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
#' With the weighted (CHW) test, the statistic of the patients after the
#' interim analysis is recovered from the conventional statistics as in
#' \code{\link{analyze_2in1}}. With sample size re-estimation
#' (\code{\link{ssr_2in1}}; continuous and binary endpoints only), the
#' patients are generated up to the maximum sample size, the interim
#' statistic of Z is computed on the first \code{n_interim} patients, and
#' the Phase 3 analysis uses the first \code{n*} patients, where \code{n*}
#' is the re-estimated sample size rounded up to an integer. With rule
#' \code{"li2024"} and a different X endpoint, \code{n_interim} must be at
#' least \code{n[1]}, so that X does not depend on the patients after the
#' interim analysis of Z, as the normal approximation assumes.
#'
#' @param design An object created by \code{\link{design_2in1}} with integer
#'   sample sizes (and, with sample size re-estimation, an integer
#'   \code{n_interim} and a finite maximum).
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
#'   patients), \code{z_interim} (only with sample size re-estimation: the
#'   interim statistic of Z), \code{expand} (logical), \code{n_final} (the
#'   final sample size of the path taken), \code{stat_final} (the statistic
#'   of the final analysis of the path taken: the weighted statistic with the
#'   CHW test) and \code{reject} (logical: whether the final analysis of the
#'   path taken is significant). With sample size re-estimation, \code{z_z},
#'   \code{theta_z} and \code{theta_x3} are computed on the first \code{n*}
#'   patients.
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
  s <- design$ssr
  li <- !is.null(s) && s$rule == "li2024"
  if (!is.null(s)) {
    if (type == "tte") {
      stop("Simulation with sample size re-estimation is not available ",
           "for time-to-event endpoints.", call. = FALSE)
    }
    if (li && (!is.finite(s$n_max) ||
               abs(s$n_interim - round(s$n_interim)) > 1e-8)) {
      stop("Simulation with sample size re-estimation requires a finite ",
           "'n_max' and an integer 'n_interim'.", call. = FALSE)
    }
    if (li && !design$same[["xz"]] && s$n_interim < n[1]) {
      stop("Simulation with rule \"li2024\" and a different X endpoint ",
           "requires n_interim >= n[1].", call. = FALSE)
    }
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
  n3 <- if (is.null(s)) n[3] else res$n_star
  res$n_star <- NULL
  res$n_final <- ifelse(res$expand, n3, n[2])
  stat2 <- res$z_y
  stat3 <- res$z_z
  if (identical(design$final_test, "chw")) {
    w <- design$chw_weight
    # Weighted statistic from the conventional statistics (analyze_2in1())
    chw <- function(u, n_u, z_f, n_f) {
      sqrt(w) * u + sqrt(1 - w) * (z_f * sqrt(n_f) - u * sqrt(n_u)) /
        sqrt(n_f - n_u)
    }
    if (isTRUE(design$chw_phase2)) stat2 <- chw(res$z_x, n[1], res$z_y, n[2])
    stat3 <- if (li) chw(res$z_interim, s$n_interim, res$z_z, n3) else
      chw(res$z_x, n[1], res$z_z, n3)
  }
  res$stat_final <- ifelse(res$expand, stat3, stat2)
  res$reject <- ifelse(res$expand, stat3 > design$crit[2],
                       stat2 > design$crit[1])
  rownames(res) <- NULL
  res
}
