#' Smallest Cutpoint That Controls the Type I Error Rate
#'
#' @description
#' Finds \code{Cmin}, the standardized cutpoint of the interim decision
#' above which the overall type I error rate of a 2-in-1 design does not
#' exceed the level (Li et al., 2024, equation (5)). It is mainly used with
#' sample size re-estimation of the Phase 3 path (\code{\link{ssr_2in1}}),
#' which can inflate the type I error rate when the cutpoint is low, and
#' with subgroup enrichment (\code{\link{paths_enrich}}; Wu and Lin, 2024;
#' Tian et al., 2025).
#'
#' @details
#' For a design created by \code{\link{design_2in1}}: under the null
#' hypothesis the effects on X, Y and Z are zero, so the statistic of X has
#' mean zero and the cutpoint is on the scale of \code{shift} in
#' \code{\link{type1_2in1}}. The type I error rate is evaluated with the
#' normal approximation of \code{\link{oc_2in1}} at the cutpoints of the
#' design replaced by the values of a grid with step 0.1 on
#' \code{interval}; \code{Cmin} is the root of \code{type1(c) = level}
#' found by \code{\link[stats]{uniroot}} between the largest grid point
#' with a type I error rate of at least \code{level} and the next grid
#' point.
#'
#' For a design created by \code{\link{design_kin1}}: the test statistics
#' have mean zero and \code{c} is the cutpoint of the decision statistic
#' \code{cutpoint} when the decision statistics have mean zero. Every
#' finite limit of the regions of the decision statistics keeps its
#' distance to the cutpoint of \code{cutpoint} in the design, so that with
#' the cutpoints \code{c} and \code{d = c + Delta} of
#' \code{\link{paths_enrich}}, \code{Cmin} solves
#' \code{T(Cmin, Cmin + Delta) = level} (Tian et al., 2025). With
#' \code{free}, the cutpoint \code{d} of the decision statistic
#' \code{free} is not tied to \code{c}: the type I error rate at \code{c}
#' is its maximum over \code{c <= d <= c + 6} (a grid with step 0.25
#' refined by \code{\link[stats]{optimize}}), and \code{Cmin} is the
#' smallest \code{c} at which this maximum does not exceed \code{level}
#' (Wu and Lin, 2024, equation (8)). The search over \code{c} is the same
#' as for \code{\link{design_2in1}}, with the type I error rate compared
#' with \code{level + 1e-10}: when condition (8) of Wu and Lin (2024) holds
#' with equality, the maximum equals the level (to rounding) for all large
#' \code{c}, and the margin, of the order of the accuracy of the
#' probabilities, keeps \code{Cmin} defined.
#'
#' @param design An object created by \code{\link{design_2in1}} or
#'   \code{\link{design_kin1}}.
#' @param interval Numeric vector of length 2: the range of standardized
#'   cutpoints searched. The default is \code{c(-5, 5)}.
#' @param level The level not to be exceeded. \code{NULL} (the default)
#'   gives the larger of the two levels of a design created by
#'   \code{\link{design_2in1}}, and for a design created by
#'   \code{\link{design_kin1}} the largest probability, over the paths,
#'   that a test statistic of the path exceeds its boundary under the null
#'   hypothesis (0.025 for one test at \code{qnorm(0.975)}).
#' @param cutpoint For a design created by \code{\link{design_kin1}}: the
#'   name of the decision statistic whose cutpoint is returned; its regions
#'   must have a single finite limit. \code{NULL} (the default) gives the
#'   first decision statistic of the design.
#' @param free For a design created by \code{\link{design_kin1}}:
#'   \code{NULL} (the default) or the name of another decision statistic,
#'   with a single finite limit, whose cutpoint is maximized over as
#'   described in Details.
#'
#' @return A single number: \code{Cmin} on the standardized scale.
#'   \code{-Inf} (with a warning) when the type I error rate is below
#'   \code{level} over the whole interval.
#'
#' @references
#' Li R, Wu L, Liu R, Lin J (2024). Flexible seamless 2-in-1 design with
#' sample size adaptation. Journal of Biopharmaceutical Statistics, 34(6),
#' 1007-1025. \doi{10.1080/10543406.2024.2330211}
#'
#' Wu L, Lin J (2024). An adaptive seamless 2-in-1 design with
#' biomarker-driven subgroup enrichment. Journal of Biopharmaceutical
#' Statistics. \doi{10.1080/10543406.2024.2341683}
#'
#' Tian Z, Wu L, Liu R, Lin J (2025). A flexible seamless phase 2/3 design
#' with biomarker-driven subgroup enrichment and sample size re-estimation.
#' Pharmaceutical Statistics, 24, e70026. \doi{10.1002/pst.70026}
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
#' # Wu and Lin (2024), Table 1: tau = 0.5, t = 0.7, rho_XY = 0.7,
#' # rho_XZ = 0.5 gives Cmin = 0.03
#' tau <- 0.5
#' t <- 0.7
#' b <- qnorm(0.975)
#' R <- corr_2in1(data.frame(name = c("XF", "XS", "YF", "YS", "ZF", "ZS"),
#'                           endpoint = rep(c("X", "Y", "Z"), each = 2),
#'                           info = c(t, t * tau, t, t * tau, 1, tau)),
#'                endpoint_corr = c(X.Y = 0.7, X.Z = 0.5),
#'                given = c(XF.ZS = 0.5 * sqrt(tau * t)))
#' p <- paths_enrich(cutpoint = 0,
#'                   tests = list(phase2_full = c(YF = b),
#'                                phase2_sub = c(YS = b),
#'                                phase3_full = c(ZF = b),
#'                                phase3_sub = c(ZS = b)))
#' \donttest{
#' cmin_2in1(design_kin1(R, p), interval = c(-1, 1), free = "XS")
#' }
#'
#' @importFrom stats uniroot
#' @export
cmin_2in1 <- function(design, interval = c(-5, 5), level = NULL,
                      cutpoint = NULL, free = NULL) {
  kin1 <- inherits(design, "design_kin1")
  if (!kin1 && !inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1() or design_kin1().",
         call. = FALSE)
  }
  if (!is.numeric(interval) || length(interval) != 2L ||
      any(!is.finite(interval)) || interval[1] >= interval[2]) {
    stop("'interval' must be two finite numbers in increasing order.",
         call. = FALSE)
  }
  if (is.null(level)) {
    level <- if (kin1) {
      max(vapply(design$paths, function(p) {
        s <- names(p$tests)
        1 - .kin1_orthant(p$tests, design$corr[s, s, drop = FALSE])
      }, numeric(1)))
    } else {
      max(design$alpha)
    }
  }
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("'level' must be a single number in (0, 1).", call. = FALSE)
  }
  if (kin1) {
    type1 <- .cmin_kin1(design, cutpoint, free)
    # A margin of 1e-10 (the accuracy of the probabilities) keeps the root
    # defined when the type I error rate equals the level over a range
    excess <- function(cz) type1(cz) - level - 1e-10
  } else {
    if (!is.null(cutpoint) || !is.null(free)) {
      stop("'cutpoint' and 'free' apply only to a design created by ",
           "design_kin1().", call. = FALSE)
    }
    excess <- function(cz) {
      d <- design
      d$cutpoint_z <- cz
      .oc_normal(d, c(0, 0, 0))[["power"]] - level
    }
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
