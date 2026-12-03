#' Benefit-Cost Ratio of the Expansion Cutpoint
#'
#' @description
#' Computes the benefit-cost ratio (BCR) of a 2-in-1 design as a function of
#' the cutpoint of the interim decision and finds the cutpoint that
#' maximizes it (Sun et al., 2020, Section 4).
#'
#' @details
#' The effect of the treatment has a discrete prior distribution: scenario
#' \eqn{i} has probability \eqn{\pi_i} and is described by the design
#' \code{designs[[i]]} (the same design with the effects of the scenario).
#' With relative values \eqn{v_2} and \eqn{v_3} of a positive Phase 2 and a
#' positive Phase 3 result (\eqn{w = v_2 / (v_2 + v_3)}), cost
#' \eqn{M_{II}} of the Phase 2 part and additional cost \eqn{M_A} of the
#' expansion, the BCR at cutpoint \eqn{C} is \eqn{U = B / D} with
#' \deqn{B = \sum_i \pi_i e_i \{w P_i(X < C, Y > W_2) +
#'   (1 - w) P_i(X \ge C, Z > W_3)\},}
#' \deqn{D = M_{II} + M_A \sum_i \pi_i P_i(X \ge C),}
#' where \eqn{e_i} is 1 for an effective scenario and 0 otherwise (a
#' positive result has no value when the treatment is not effective), and
#' the probabilities are those of \code{\link{oc_2in1}} (normal
#' approximation). Sun et al. (2020) use two scenarios, the alternative
#' (effective) and the null hypothesis, \eqn{\pi = 0.5}, \eqn{w = 1/4},
#' \eqn{M_{II} = 240} and \eqn{M_A = 360}.
#'
#' For each value of \code{cutpoint} the designs are rebuilt by
#' \code{\link{design_2in1}} with that cutpoint, on the scale of the
#' \code{cutpoint_scale} of each design. On the effect scale the same
#' observed effect is used in every scenario, and its standardized value
#' uses the variance of the scenario (for a binary endpoint). The cutpoint
#' of the largest BCR on the grid is refined by \code{\link[stats]{optimize}}
#' between its neighbours.
#'
#' The probability of a negative Phase 3 result is
#' \eqn{1 - \sum_i \pi_i P_i(X \ge C, Z > W_3) / \sum_i \pi_i P_i(X \ge C)}
#' (Sun et al., 2020).
#'
#' @param designs List of objects created by \code{\link{design_2in1}}, one
#'   per scenario of the prior distribution, with the standard final test
#'   and without sample size re-estimation. Their cutpoints are replaced by
#'   the values of \code{cutpoint}.
#' @param prior Numeric vector of the prior probabilities of the scenarios
#'   (non-negative, adding up to 1).
#' @param cutpoint Numeric vector of at least two increasing cutpoints, the
#'   grid of the search.
#' @param value Named numeric vector \code{c(phase2 = , phase3 = )} of the
#'   relative values of a positive Phase 2 and a positive Phase 3 result.
#'   The default is \code{c(phase2 = 1, phase3 = 3)}.
#' @param cost Named numeric vector \code{c(phase2 = , expansion = )} of
#'   the cost of the Phase 2 part and the additional cost of the
#'   expansion. The default is \code{c(phase2 = 240, expansion = 360)}.
#' @param effective Logical vector: whether a positive result has value in
#'   each scenario. \code{NULL} (the default) means scenarios with a
#'   positive effect on Z (\code{designs[[i]]$z$theta > 0}).
#'
#' @return An object of class \code{bcr_2in1}: a list with
#'   \describe{
#'     \item{results}{Data frame with one row per cutpoint of the grid and
#'       the columns \code{cutpoint}, \code{bcr}, \code{benefit},
#'       \code{cost}, \code{prob_negative_phase3} and
#'       \code{prob_expand_1}, \code{prob_expand_2}, ... (the probability
#'       of expansion in each scenario, or with the names of
#'       \code{designs}).}
#'     \item{optimum}{One-row data frame with the same columns at the
#'       cutpoint that maximizes the BCR.}
#'     \item{prior, value, cost, effective}{The inputs.}
#'   }
#'
#' @references
#' Sun LZ, Li W, Chen C, Zhao J (2020). Advanced utilization of
#' intermediate endpoints for making optimized cost-effective decisions in
#' seamless Phase II/III oncology trials. Statistics in Biopharmaceutical
#' Research, 12(2), 224-233. \doi{10.1080/19466315.2019.1665578}
#'
#' @examples
#' # Sun et al. (2020), Section 4: ORR 0.5 versus 0.3 and OS hazard ratio
#' # 0.74 (effective) or no effect, 40 patients per group at the interim
#' # analysis, 240 patients in Phase 2 and 460 OS events in Phase 3
#' sun <- function(p_trt, hr) {
#'   design_2in1(y = endpoint_binary(p_trt = p_trt, p_ctl = 0.3),
#'               z = endpoint_tte(hr = hr), n = c(80, 240, 460),
#'               cutpoint = 0.1, cutpoint_scale = "effect",
#'               stat_corr = c(xy = sqrt(80 / 240), xz = 0))
#' }
#' b <- bcr_2in1(list(alternative = sun(0.5, 0.74), null = sun(0.3, 1)),
#'               prior = c(0.5, 0.5), cutpoint = seq(-0.1, 0.3, by = 0.01))
#' b$optimum
#'
#' @importFrom stats optimize
#' @export
bcr_2in1 <- function(designs, prior, cutpoint,
                     value = c(phase2 = 1, phase3 = 3),
                     cost = c(phase2 = 240, expansion = 360),
                     effective = NULL) {
  if (!is.list(designs) || inherits(designs, "design_2in1") ||
      length(designs) < 1L ||
      !all(vapply(designs, inherits, logical(1), "design_2in1"))) {
    stop("'designs' must be a list of objects created by design_2in1().",
         call. = FALSE)
  }
  ok <- vapply(designs, function(d) {
    identical(d$final_test, "standard") && is.null(d$ssr)
  }, logical(1))
  if (!all(ok)) {
    stop("The designs must use the standard final test without sample ",
         "size re-estimation.", call. = FALSE)
  }
  k <- length(designs)
  if (!is.numeric(prior) || length(prior) != k || anyNA(prior) ||
      any(prior < 0) || abs(sum(prior) - 1) > 1e-8) {
    stop("'prior' must be one probability per design, adding up to 1.",
         call. = FALSE)
  }
  if (!is.numeric(cutpoint) || length(cutpoint) < 2L ||
      any(!is.finite(cutpoint)) || any(diff(cutpoint) <= 0)) {
    stop("'cutpoint' must be at least two increasing finite numbers.",
         call. = FALSE)
  }
  if (!is.numeric(value) || length(value) != 2L ||
      !setequal(names(value), c("phase2", "phase3")) || anyNA(value) ||
      any(value < 0) || sum(value) <= 0) {
    stop("'value' must be c(phase2 = , phase3 = ) with non-negative ",
         "values.", call. = FALSE)
  }
  if (!is.numeric(cost) || length(cost) != 2L ||
      !setequal(names(cost), c("phase2", "expansion")) || anyNA(cost) ||
      any(cost < 0) || sum(cost) <= 0) {
    stop("'cost' must be c(phase2 = , expansion = ) with non-negative ",
         "values.", call. = FALSE)
  }
  if (is.null(effective)) {
    effective <- vapply(designs, function(d) d$z$theta > 0, logical(1))
  }
  if (!is.logical(effective) || length(effective) != k || anyNA(effective)) {
    stop("'effective' must be one logical value per design.", call. = FALSE)
  }
  w <- value[["phase2"]] / (value[["phase2"]] + value[["phase3"]])
  labels <- names(designs)
  if (is.null(labels) || any(labels == "")) labels <- as.character(seq_len(k))
  at <- function(cc) {
    o <- lapply(designs, function(d) {
      oc_2in1(do.call(design_2in1,
                      utils::modifyList(d$args, list(cutpoint = cc),
                                        keep.null = TRUE)))
    })
    pe <- vapply(o, function(x) x$prob_expand, numeric(1))
    p2 <- vapply(o, function(x) x$power_phase2, numeric(1))
    p3 <- vapply(o, function(x) x$power_phase3, numeric(1))
    benefit <- sum(prior * effective * (w * p2 + (1 - w) * p3))
    cst <- cost[["phase2"]] + cost[["expansion"]] * sum(prior * pe)
    neg <- if (sum(prior * pe) > 0) 1 - sum(prior * p3) / sum(prior * pe) else
      NA_real_
    out <- data.frame(cutpoint = cc, bcr = benefit / cst, benefit = benefit,
                      cost = cst, prob_negative_phase3 = neg)
    for (i in seq_len(k)) out[[paste0("prob_expand_", labels[i])]] <- pe[i]
    out
  }
  res <- do.call(rbind, lapply(cutpoint, at))
  j <- which.max(res$bcr)
  lo <- cutpoint[max(j - 1L, 1L)]
  hi <- cutpoint[min(j + 1L, length(cutpoint))]
  opt <- optimize(function(cc) at(cc)$bcr, c(lo, hi), maximum = TRUE,
                  tol = 1e-6)
  best <- if (opt$objective >= res$bcr[j]) at(opt$maximum) else res[j, ]
  rownames(best) <- NULL
  structure(list(results = res, optimum = best, prior = prior,
                 value = value, cost = cost, effective = effective),
            class = "bcr_2in1")
}
