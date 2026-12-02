#' Smallest Cutpoint That Controls the Type I Error Rate
#'
#' @description
#' Finds \code{Cmin}, the standardized cutpoint of the interim decision
#' above which the overall type I error rate of a 2-in-1 design does not
#' exceed the level (Li et al., 2024, equation (5)). It is mainly used with
#' sample size re-estimation of the Phase 3 path (\code{\link{ssr_2in1}}),
#' which can inflate the type I error rate when the cutpoint is low.
#'
#' @details
#' Under the null hypothesis the effects on X, Y and Z are zero, so the
#' statistic of X has mean zero and the cutpoint is on the scale of
#' \code{shift} in \code{\link{type1_2in1}}. The type I error rate is
#' evaluated with the normal approximation of \code{\link{oc_2in1}} at the
#' cutpoints of the design replaced by the values of a grid with step 0.1 on
#' \code{interval}; \code{Cmin} is the root of \code{type1(c) = level} found
#' by \code{\link[stats]{uniroot}} between the largest grid point with a
#' type I error rate of at least \code{level} and the next grid point.
#'
#' @param design An object created by \code{\link{design_2in1}}.
#' @param interval Numeric vector of length 2: the range of standardized
#'   cutpoints searched. The default is \code{c(-5, 5)}.
#' @param level The level not to be exceeded. The default is the larger of
#'   the two levels of the design.
#'
#' @return A single number: \code{Cmin} on the standardized scale.
#'   \code{-Inf} (with a warning) when the type I error rate is below
#'   \code{level} over the whole interval.
#'
#' @references
#' Li R, Wu L, Liu R, Lin J (2024). Flexible seamless 2-in-1 design with
#' sample size adaptation. Journal of Biopharmaceutical Statistics.
#' \doi{10.1080/10543406.2024.2330211}
#'
#' @examples
#' # Li et al. (2024), Section 4.2: Cmin = -0.596
#' des <- design_2in1(y = endpoint_tte(hr = 0.55), z = endpoint_tte(hr = 0.617),
#'                    x = endpoint_binary(p_trt = 0.25, p_ctl = 0.1),
#'                    n = c(120, 118, 180), cutpoint = 2.206,
#'                    stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(60 / 180)),
#'                    ssr = ssr_2in1("li2024", n_max = 330, n_interim = 60))
#' cmin_2in1(des)
#'
#' @importFrom stats uniroot
#' @export
cmin_2in1 <- function(design, interval = c(-5, 5),
                      level = max(design$alpha)) {
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1().", call. = FALSE)
  }
  if (!is.numeric(interval) || length(interval) != 2L ||
      any(!is.finite(interval)) || interval[1] >= interval[2]) {
    stop("'interval' must be two finite numbers in increasing order.",
         call. = FALSE)
  }
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("'level' must be a single number in (0, 1).", call. = FALSE)
  }
  excess <- function(cz) {
    d <- design
    d$cutpoint_z <- cz
    .oc_normal(d, c(0, 0, 0))[["power"]] - level
  }
  grid <- unique(c(seq(interval[1], interval[2], by = 0.1), interval[2]))
  vals <- vapply(grid, excess, numeric(1))
  above <- which(vals >= 0)
  if (length(above) == 0L) {
    warning("The type I error rate is below 'level' over the whole ",
            "interval.", call. = FALSE)
    return(-Inf)
  }
  k <- max(above)
  if (k == length(grid)) {
    stop("The type I error rate is at least 'level' at the upper end of ",
         "'interval'; widen 'interval'.", call. = FALSE)
  }
  uniroot(excess, grid[c(k, k + 1L)], f.lower = vals[k],
          f.upper = vals[k + 1L], tol = 1e-10)$root
}
