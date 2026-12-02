#' Sample Size of a 2-in-1 Design
#'
#' @description
#' Finds the sample sizes that give a target overall power, keeping the
#' ratios of the three sample sizes of the design.
#'
#' @details
#' With \code{method = "normal"}, the three sample sizes are multiplied by a
#' common factor, found by root finding on the overall power from the normal
#' approximation, and rounded up to integers. The cutpoint is kept on the
#' scale on which it was given to \code{\link{design_2in1}}: a cutpoint on
#' the effect scale keeps the observed effect needed for expansion, while a
#' cutpoint on the standardized scale keeps the test statistic needed.
#'
#' With \code{method = "exact"} (binary endpoints only, the same endpoint at
#' all three analyses), the maximum sample size is found with the overall
#' power computed exactly as in \code{oc_2in1(method = "exact")}, following
#' Homma and Yoshida (2026, formula (7)). Let \code{r = allocation / (1 -
#' allocation)}, which must be a whole number, and let \code{N2} be the
#' maximum sample size of the control group. The control group has
#' \code{ceiling(pi1 * N2)} patients at the interim analysis and
#' \code{ceiling(pi2 * N2)} patients added in the Phase 2 part, where
#' \code{pi1 = n[1] / n[3]} and \code{pi2 = (n[2] - n[1]) / n[3]} are taken
#' from \code{design}, and the treatment group has \code{r} times as many
#' patients at each stage. \code{N2} starts from the sample size of the
#' control group of a traditional (single-stage) trial with the same test,
#' the level \code{min(alpha)} and the target power, and is increased by one
#' until the overall power reaches the target. Because the power of a
#' discrete test is not monotone in the sample size, the result is the
#' smallest sample size at or above the starting value, not necessarily the
#' smallest overall. The cutpoint is kept on the effect scale (the observed
#' difference in proportions), as in Homma and Yoshida (2026).
#'
#' @param design An object created by \code{\link{design_2in1}} with the
#'   conventional final test and no sample size re-estimation.
#' @param power Target overall power, a single number in (0, 1). The default
#'   is 0.8.
#' @param max_factor Largest multiplication factor of the sample sizes of
#'   \code{design} searched. The default is 100.
#' @param method \code{"normal"} (the default) or \code{"exact"}.
#' @param test Test of the final analyses for \code{method = "exact"}, as in
#'   \code{\link{oc_2in1}}: \code{"wald"} (the default), \code{"chisq"},
#'   \code{"fisher"}, \code{"fisher_midp"}, \code{"zpool"} or
#'   \code{"boschloo"}.
#'
#' @return A list with the elements \code{n} (the rounded sample sizes),
#'   \code{factor} (the multiplication factor before rounding; \code{NA} for
#'   \code{method = "exact"}), \code{power} (the power achieved with the
#'   rounded sample sizes), \code{design} (the design with the rounded
#'   sample sizes), \code{method}, \code{test} (the test for
#'   \code{method = "exact"}, otherwise \code{NULL}) and
#'   \code{n_traditional} (for \code{method = "exact"}, the total sample
#'   size of the traditional trial used as the starting value, otherwise
#'   \code{NULL}).
#'
#' @references
#' Homma G, Yoshida T (2026). Analytical evaluation of the 2-in-1 adaptive
#' design for binary endpoints. Statistics in Medicine, 45, e70349.
#' \doi{10.1002/sim.70349}
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(50, 100, 300), cutpoint = 0.2,
#'                    cutpoint_scale = "effect")
#' size_2in1(des, power = 0.8)
#'
#' # Exact calculation for a binary endpoint (Homma and Yoshida, 2026,
#' # Table 1, Case A with r = 1 and C = 0.2)
#' des_b <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
#'                      n = c(18, 36, 60), cutpoint = 0.2,
#'                      cutpoint_scale = "effect")
#' size_2in1(des_b, power = 0.8, method = "exact", test = "chisq")$n
#'
#' @importFrom stats uniroot
#' @export
size_2in1 <- function(design, power = 0.8, max_factor = 100,
                      method = c("normal", "exact"),
                      test = c("wald", "chisq", "fisher", "fisher_midp",
                               "zpool", "boschloo")) {
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1().", call. = FALSE)
  }
  if (.is_extended(design)) {
    stop("size_2in1() is not available with the weighted test or ",
         "sample size re-estimation.", call. = FALSE)
  }
  if (!is.numeric(power) || length(power) != 1L || power <= 0 ||
      power >= 1) {
    stop("'power' must be a single number in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(max_factor) || length(max_factor) != 1L ||
      !is.finite(max_factor) || max_factor <= 0) {
    stop("'max_factor' must be a single positive number.", call. = FALSE)
  }
  method <- match.arg(method)
  test <- match.arg(test)
  rebuild <- function(n, ...) {
    do.call(design_2in1, utils::modifyList(design$args, list(n = n, ...),
                                           keep.null = TRUE))
  }
  if (method == "exact") {
    if (design$y$type != "binary" || !design$same[["xy"]] ||
        !design$same[["xz"]]) {
      stop(paste0("method = \"exact\" requires the same binary endpoint at ",
                  "all three analyses (x and z NULL)."), call. = FALSE)
    }
    a <- design$allocation
    r <- a / (1 - a)
    if (abs(r - round(r)) > 1e-8 || round(r) < 1) {
      stop(paste0("method = \"exact\" requires allocation / ",
                  "(1 - allocation) to be a whole number."), call. = FALSE)
    }
    r <- round(r)
    p1 <- design$y$p_trt
    p2 <- design$y$p_ctl
    if (p1 <= p2) {
      stop("method = \"exact\" requires p_trt > p_ctl.", call. = FALSE)
    }
    n <- design$n
    res <- .size_2in1_binary(
      p1, p2, r, n[1] / n[3], (n[2] - n[1]) / n[3], design$cutpoint_effect,
      design$alpha[1], design$alpha[2], power, .test_name(test),
      N2.max = ceiling(max_factor * n[3] / (1 + r)))
    n1 <- res[["N11"]] + res[["N21"]]
    n_new <- c(n1, n1 + res[["N12"]] + res[["N22"]], res[["N"]])
    des_new <- rebuild(n_new, cutpoint = design$cutpoint_effect,
                       cutpoint_scale = "effect")
    return(list(n = n_new, factor = NA_real_, power = res[["Power.Total"]],
                design = des_new, method = method, test = test,
                n_traditional = res[["N.trad"]]))
  }
  pow <- function(k) {
    des_k <- rebuild(design$n * k)
    .oc_normal(des_k, des_k$mean)[["power"]]
  }
  lo <- min(1, 1 / min(design$n))
  if (pow(lo) >= power) {
    stop("The target power is reached by the smallest sample sizes.",
         call. = FALSE)
  }
  if (pow(max_factor) < power) {
    stop("The target power is not reached within 'max_factor'.",
         call. = FALSE)
  }
  k <- stats::uniroot(function(k) pow(k) - power, c(lo, max_factor),
                      tol = 1e-10)$root
  n_new <- ceiling(design$n * k - 1e-8)
  des_new <- rebuild(n_new)
  achieved <- .oc_normal(des_new, des_new$mean)[["power"]]
  list(n = n_new, factor = k, power = achieved, design = des_new,
       method = method, test = NULL, n_traditional = NULL)
}
