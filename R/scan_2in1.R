#' Operating Characteristics of a 2-in-1 Design over Cutpoints
#'
#' @description
#' Evaluates the probability of expansion, the expected sample size, the
#' type I error rate and the power of a 2-in-1 design for a range of
#' cutpoints of the interim decision, so that they can be drawn as curves
#' (Chen et al., 2018, Figure 1; Homma and Yoshida, 2026, Figures 2 and 3).
#'
#' @details
#' With \code{method = "normal"}, the design is rebuilt by
#' \code{\link{design_2in1}} with each cutpoint and evaluated by
#' \code{\link{oc_2in1}} and \code{\link{type1_2in1}}. The column
#' \code{type1} is the type I error rate under the null hypothesis that the
#' effects on Y and Z are zero, with the effect on X of the design when X is
#' a different endpoint (the element \code{type1} of
#' \code{\link{type1_2in1}}).
#'
#' With \code{method = "exact"} (the same binary endpoint at all analyses),
#' the interim decision compares the observed difference in response
#' proportions with the cutpoint. This difference takes a finite number of
#' values, and the default cutpoints are all of them, as in Homma and
#' Yoshida (2026); with few patients at the interim analysis there are few
#' such values, and with more patients the curves become smoother. The
#' conditional rejection probabilities given the interim data are computed
#' once and summed for all cutpoints, which gives the same values as
#' \code{\link{oc_2in1}} and \code{\link{type1_2in1}} with
#' \code{method = "exact"} at each cutpoint. The column \code{type1} is the
#' test size, the maximum of the type I error rate over the common response
#' probabilities \code{p_grid}. Several tests can be given in \code{test}.
#'
#' @param design An object created by \code{\link{design_2in1}}. Its
#'   cutpoint is replaced by the values of \code{cutpoint}.
#' @param cutpoint Numeric vector of cutpoints, on the scale given by
#'   \code{cutpoint_scale} of \code{design}. \code{NULL} (the default) means
#'   all values of the observed difference in proportions at the interim
#'   analysis for \code{method = "exact"}, and \code{seq(-3, 3, by = 0.05)}
#'   on the standardized scale (converted to the effect scale when the
#'   design uses it) for \code{method = "normal"}.
#' @param method \code{"normal"} (the default) or \code{"exact"}. The exact
#'   calculation is not available with the weighted test or sample size
#'   re-estimation.
#' @param test Tests of the final analyses for \code{method = "exact"}: one
#'   or more of \code{"wald"} (the default), \code{"chisq"},
#'   \code{"fisher"}, \code{"fisher_midp"}, \code{"zpool"} and
#'   \code{"boschloo"} (see \code{\link{oc_2in1}}). Not used with
#'   \code{method = "normal"}.
#' @param p_grid Common response probabilities over which the type I error
#'   rate is maximized with \code{method = "exact"}. The default is
#'   \code{seq(0, 1, length.out = 100)}, as in Homma and Yoshida (2026).
#'
#' @return An object of class \code{scan_2in1}: a list with the elements
#'   \describe{
#'     \item{results}{Data frame with one row per cutpoint (and test) and
#'       the columns \code{cutpoint} (on the scale of the design),
#'       \code{test} (\code{NA} for \code{method = "normal"}),
#'       \code{prob_expand}, \code{power_phase2}, \code{power_phase3},
#'       \code{power}, \code{expected_n} and \code{type1}.}
#'     \item{method, test, cutpoint_scale}{The method, the tests and the
#'       scale of the cutpoints.}
#'     \item{design}{The argument \code{design}.}
#'   }
#'
#' @references
#' Chen C, Anderson K, Mehrotra DV, Rubin EH, Tse A (2018). A 2-in-1 adaptive
#' phase 2/3 design for expedited oncology drug development. Contemporary
#' Clinical Trials, 64, 238-242. \doi{10.1016/j.cct.2017.09.006}
#'
#' Homma G, Yoshida T (2026). Analytical evaluation of the 2-in-1 adaptive
#' design for binary endpoints. Statistics in Medicine, 45, e70349.
#' \doi{10.1002/sim.70349}
#'
#' @examples
#' # Case A of Homma and Yoshida (2026), balanced allocation
#' des <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
#'                    n = c(18, 36, 60), cutpoint = 0.4,
#'                    cutpoint_scale = "effect")
#' s <- scan_2in1(des, method = "exact", test = c("fisher", "boschloo"))
#' s
#' plot(s)
#'
#' # Normal approximation over the standardized cutpoint
#' des_n <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                      n = c(100, 200, 600), cutpoint = 1.5)
#' plot(scan_2in1(des_n))
#'
#' @export
scan_2in1 <- function(design, cutpoint = NULL,
                      method = c("normal", "exact"), test = "wald",
                      p_grid = seq(0, 1, length.out = 100)) {
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1().", call. = FALSE)
  }
  method <- match.arg(method)
  tests <- c("wald", "chisq", "fisher", "fisher_midp", "zpool", "boschloo")
  if (method == "normal" && !missing(test)) {
    stop("'test' is used only with method = \"exact\".", call. = FALSE)
  }
  if (!is.character(test) || length(test) < 1L || anyNA(test) ||
      !all(test %in% tests) || anyDuplicated(test)) {
    stop("'test' must be distinct values among \"wald\", \"chisq\", ",
         "\"fisher\", \"fisher_midp\", \"zpool\" and \"boschloo\".",
         call. = FALSE)
  }
  if (!is.null(cutpoint) &&
      (!is.numeric(cutpoint) || length(cutpoint) < 1L ||
       any(!is.finite(cutpoint)))) {
    stop("'cutpoint' must be a numeric vector of finite values.",
         call. = FALSE)
  }
  if (!is.null(cutpoint)) cutpoint <- sort(unique(cutpoint))
  scale <- match.arg(design$args$cutpoint_scale, c("z", "effect"))
  sd_x <- sqrt(design$info[["x"]])
  if (method == "exact") {
    if (.is_extended(design)) {
      stop("method = \"exact\" is not available with the weighted test ",
           "or sample size re-estimation.", call. = FALSE)
    }
    if (!is.numeric(p_grid) || length(p_grid) < 1L || anyNA(p_grid) ||
        any(p_grid < 0) || any(p_grid > 1)) {
      stop("'p_grid' must be a numeric vector of values in [0, 1].",
           call. = FALSE)
    }
    N <- .binary_stage_sizes(design)
    # Cutpoints on the effect scale, used by the exact calculation
    cut_eff <- if (is.null(cutpoint)) NULL else
      if (scale == "z") cutpoint / sd_x else cutpoint
    p <- c(design$y$p_trt, p_grid)
    q <- c(design$y$p_ctl, p_grid)
    res <- do.call(rbind, lapply(test, function(tt) {
      v <- .scan_2in1_binary(p, q, N[["N11"]], N[["N21"]], N[["N12"]],
                             N[["N22"]], N[["N13"]], N[["N23"]], cut_eff,
                             design$alpha[1], design$alpha[2],
                             .test_name(tt))
      go <- v$Go.prob[1, ]
      total <- v$Power.2 + v$Power.3
      data.frame(
        cutpoint = if (scale == "z") v$cutpoint * sd_x else v$cutpoint,
        test = tt, prob_expand = go, power_phase2 = v$Power.2[1, ],
        power_phase3 = v$Power.3[1, ], power = total[1, ],
        expected_n = (N[["N11"]] + N[["N21"]]) +
          (1 - go) * (N[["N12"]] + N[["N22"]]) +
          go * (N[["N13"]] + N[["N23"]]),
        type1 = apply(total[-1, , drop = FALSE], 2, max))
    }))
  } else {
    if (is.null(cutpoint)) {
      cutpoint <- seq(-3, 3, by = 0.05)
      if (scale == "effect") cutpoint <- cutpoint / sd_x
    }
    res <- do.call(rbind, lapply(cutpoint, function(cc) {
      d <- do.call(design_2in1,
                   utils::modifyList(design$args, list(cutpoint = cc),
                                     keep.null = TRUE))
      o <- oc_2in1(d)
      data.frame(cutpoint = cc, test = NA_character_,
                 prob_expand = o$prob_expand,
                 power_phase2 = o$power_phase2,
                 power_phase3 = o$power_phase3, power = o$power,
                 expected_n = o$expected_n,
                 type1 = type1_2in1(d, shift = 0)$type1)
    }))
    test <- NULL
  }
  rownames(res) <- NULL
  structure(list(results = res, method = method, test = test,
                 cutpoint_scale = scale, design = design),
            class = "scan_2in1")
}
