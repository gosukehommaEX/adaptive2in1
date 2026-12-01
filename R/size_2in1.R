#' Sample Size of a 2-in-1 Design
#'
#' @description
#' Finds the sample sizes that give a target overall power, keeping the
#' ratios of the three sample sizes of the design.
#'
#' @details
#' The three sample sizes are multiplied by a common factor, found by root
#' finding on the overall power from the normal approximation, and rounded
#' up to integers. The cutpoint is kept on the scale on which it was given to
#' \code{\link{design_2in1}}: a cutpoint on the effect scale keeps the
#' observed effect needed for expansion, while a cutpoint on the
#' standardized scale keeps the test statistic needed.
#'
#' @param design An object created by \code{\link{design_2in1}}.
#' @param power Target overall power, a single number in (0, 1). The default
#'   is 0.8.
#' @param max_factor Largest multiplication factor searched. The default is
#'   100.
#'
#' @return A list with the elements \code{n} (the rounded sample sizes),
#'   \code{factor} (the multiplication factor before rounding), \code{power}
#'   (the power achieved with the rounded sample sizes) and \code{design} (the
#'   design with the rounded sample sizes).
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(50, 100, 300), cutpoint = 0.2,
#'                    cutpoint_scale = "effect")
#' size_2in1(des, power = 0.8)
#'
#' @importFrom stats uniroot
#' @export
size_2in1 <- function(design, power = 0.8, max_factor = 100) {
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1().", call. = FALSE)
  }
  if (!is.numeric(power) || length(power) != 1L || power <= 0 ||
      power >= 1) {
    stop("'power' must be a single number in (0, 1).", call. = FALSE)
  }
  rebuild <- function(n) {
    do.call(design_2in1, utils::modifyList(design$args, list(n = n),
                                           keep.null = TRUE))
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
  list(n = n_new, factor = k, power = achieved, design = des_new)
}
