#' Interim Decision With the Full Data Strategy
#'
#' @description
#' Simulates the operating characteristics of a 2-in-1 design whose interim
#' decision uses the "full data strategy" of Bai and Deng (2023): the final
#' endpoint observed on the first patients and, for the "pipeline" patients
#' with only an intermediate endpoint, the final endpoint predicted from a
#' linear regression fitted in each group.
#'
#' @details
#' X of \code{design} is the intermediate endpoint and Y (= Z) the final
#' endpoint, both continuous. At the interim analysis the first \code{n[1]}
#' patients have X and the first \code{n_final} of them also have Y. In
#' each group the regression of Y on X is fitted by least squares on the
#' patients with both endpoints, and Y of the other interim patients is
#' replaced by its fitted value. The decision statistic is the difference
#' between the group means of these observed and fitted values
#' (\eqn{\hat\delta_{fit}} of Bai and Deng, 2023), on the scale of Y; the
#' trial is expanded to Phase 3 when it is at least \code{cutpoint}.
#'
#' The patients are generated as in \code{\link{simulate_2in1}}: (X, Y) is
#' bivariate normal with the means of the endpoints (zero in the control
#' group), their standard deviations and the patient-level correlation
#' \code{endpoint_corr["xy"]} of \code{design}. The final analyses use Y of
#' the first \code{n[2]} (Phase 2) or all \code{n[3]} (Phase 3) patients,
#' including the interim patients, with the known standard deviation, and
#' the critical values of \code{design}. Within each set the number of
#' patients in the treatment group is \code{round(allocation * n)}.
#'
#' All values of \code{cutpoint} are evaluated on the same simulated
#' trials, so that the results can be drawn as a curve of the probability
#' of expansion under two hypotheses (the ROC curves of Bai and Deng,
#' 2023).
#'
#' @param design An object created by \code{\link{design_2in1}} with a
#'   continuous endpoint \code{y} (and \code{z = NULL}), a different
#'   continuous endpoint \code{x}, the patient-level correlation
#'   \code{endpoint_corr = c(xy = ...)}, the standard final test, no sample
#'   size re-estimation and integer sample sizes with
#'   \code{n[1] <= n[2]}.
#' @param n_final Total number of interim patients (both groups) with the
#'   final endpoint, at most \code{n[1]} and with at least three patients in
#'   each group.
#' @param cutpoint Numeric vector of cutpoints of the decision statistic,
#'   on the scale of the difference in means of Y.
#' @param nsim Number of simulated trials. The default is 10000.
#' @param seed Optional random seed.
#'
#' @return An object of class \code{fulldata_2in1}: a list with
#'   \describe{
#'     \item{results}{Data frame with one row per cutpoint and the columns
#'       \code{cutpoint}, \code{prob_expand}, \code{power_phase2} and
#'       \code{power_phase3} (the probabilities of rejection on the Phase 2
#'       and Phase 3 paths, that is, of not expanding and succeeding and of
#'       expanding and succeeding), \code{power}, \code{expected_n},
#'       \code{mc_se_prob_expand} and \code{mc_se_power} (Monte Carlo
#'       standard errors).}
#'     \item{n_final}{The argument \code{n_final}.}
#'     \item{nsim}{The number of simulated trials.}
#'     \item{design}{The argument \code{design}.}
#'   }
#'
#' @references
#' Bai X, Deng Q (2023). Incorporating intermediate endpoint in two-stage
#' design decision making. Statistics in Biopharmaceutical Research, 15(3),
#' 510-518. \doi{10.1080/19466315.2022.2108134}
#'
#' @examples
#' # Bai and Deng (2023), Section 3: 45 patients per group with the
#' # intermediate endpoint, 30 of them with the final endpoint
#' des <- design_2in1(y = endpoint_continuous(delta = 0.4),
#'                    x = endpoint_continuous(delta = 0.3),
#'                    n = c(90, 120, 200), cutpoint = 0.3,
#'                    alpha = c(0.15, 0.05), endpoint_corr = c(xy = 0.6),
#'                    cutpoint_scale = "effect")
#' fulldata_2in1(des, n_final = 60, cutpoint = c(0.28, 0.3), nsim = 2000,
#'               seed = 1)
#'
#' @importFrom stats rnorm
#' @export
fulldata_2in1 <- function(design, n_final, cutpoint, nsim = 10000,
                          seed = NULL) {
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1().", call. = FALSE)
  }
  if (design$y$type != "continuous" || is.null(design$x) ||
      design$x$type != "continuous" || isTRUE(design$same[["xy"]]) ||
      !isTRUE(design$same[["yz"]])) {
    stop("'design' must have a continuous Y (= Z) and a different ",
         "continuous X.", call. = FALSE)
  }
  r <- design$r[["xy"]]
  if (!is.numeric(r) || !is.finite(r)) {
    stop("'design' must be created with endpoint_corr = c(xy = ...).",
         call. = FALSE)
  }
  if (!identical(design$final_test, "standard") || !is.null(design$ssr)) {
    stop("'design' must use the standard final test without sample size ",
         "re-estimation.", call. = FALSE)
  }
  n <- design$n
  if (any(abs(n - round(n)) > 1e-8) || n[1] > n[2]) {
    stop("'design' must have integer sample sizes with n[1] <= n[2].",
         call. = FALSE)
  }
  n <- round(n)
  if (!is.numeric(cutpoint) || length(cutpoint) < 1L || anyNA(cutpoint)) {
    stop("'cutpoint' must be a numeric vector.", call. = FALSE)
  }
  if (!is.numeric(nsim) || length(nsim) != 1L || !is.finite(nsim) ||
      nsim < 1) {
    stop("'nsim' must be a single positive integer.", call. = FALSE)
  }
  ntrt <- function(m) round(design$allocation * m)
  if (!is.numeric(n_final) || length(n_final) != 1L ||
      !is.finite(n_final) || abs(n_final - round(n_final)) > 1e-8 ||
      n_final > n[1] || ntrt(n_final) < 3 ||
      round(n_final) - ntrt(n_final) < 3) {
    stop("'n_final' must be an integer of at most n[1] with at least ",
         "three patients in each group.", call. = FALSE)
  }
  n_final <- round(n_final)
  if (!is.null(seed)) set.seed(seed)
  nsim <- as.integer(nsim)
  # Patients per group (treatment, control) at each analysis
  g <- function(m) c(ntrt(m), m - ntrt(m))
  gf <- g(n_final)
  g1 <- g(n[1])
  g2 <- g(n[2])
  g3 <- g(n[3])
  sx <- design$x$sd
  sy <- design$y$sd
  mx <- c(design$x$delta, 0)
  my <- c(design$y$delta, 0)
  chunk <- 2000L
  starts <- seq(1L, nsim, by = chunk)
  draws <- lapply(starts, function(s) {
    b <- min(chunk, nsim - s + 1L)
    fit <- sum2 <- sum3 <- matrix(0, b, 2)
    for (k in 1:2) {
      m1 <- g1[k]
      x <- matrix(rnorm(b * m1, mx[k], sx), b, m1)
      y <- my[k] + r * sy / sx * (x - mx[k]) +
        sy * sqrt(1 - r^2) * matrix(rnorm(b * m1), b, m1)
      jf <- seq_len(gf[k])
      xf <- x[, jf, drop = FALSE]
      yf <- y[, jf, drop = FALSE]
      xc <- xf - rowMeans(xf)
      slope <- rowSums(xc * (yf - rowMeans(yf))) / rowSums(xc^2)
      icpt <- rowMeans(yf) - slope * rowMeans(xf)
      jp <- setdiff(seq_len(m1), jf)
      fitted <- if (length(jp) == 0L) 0 else
        length(jp) * icpt + slope * rowSums(x[, jp, drop = FALSE])
      fit[, k] <- (rowSums(yf) + fitted) / m1
      # Final endpoint of the later patients as sums of independent normals
      e2 <- g2[k] - m1
      e3 <- g3[k] - g2[k]
      sum2[, k] <- rowSums(y) + rnorm(b, e2 * my[k], sy * sqrt(e2))
      sum3[, k] <- sum2[, k] + rnorm(b, e3 * my[k], sy * sqrt(e3))
    }
    z2 <- (sum2[, 1] / g2[1] - sum2[, 2] / g2[2]) /
      (sy * sqrt(1 / g2[1] + 1 / g2[2]))
    z3 <- (sum3[, 1] / g3[1] - sum3[, 2] / g3[2]) /
      (sy * sqrt(1 / g3[1] + 1 / g3[2]))
    cbind(est = fit[, 1] - fit[, 2], rej2 = z2 > design$crit[1],
          rej3 = z3 > design$crit[2])
  })
  d <- do.call(rbind, draws)
  res <- do.call(rbind, lapply(cutpoint, function(cc) {
    ex <- d[, "est"] >= cc
    pe <- mean(ex)
    p2 <- mean(!ex & d[, "rej2"] == 1)
    p3 <- mean(ex & d[, "rej3"] == 1)
    data.frame(cutpoint = cc, prob_expand = pe, power_phase2 = p2,
               power_phase3 = p3, power = p2 + p3,
               expected_n = n[2] + pe * (n[3] - n[2]),
               mc_se_prob_expand = sqrt(pe * (1 - pe) / nsim),
               mc_se_power = sqrt((p2 + p3) * (1 - p2 - p3) / nsim))
  }))
  structure(list(results = res, n_final = n_final, nsim = nsim,
                 design = design), class = "fulldata_2in1")
}
