#' Plot the Operating Characteristics over Cutpoints
#'
#' @description
#' Plot method for objects created by \code{\link{scan_2in1}}: the
#' probability of expansion, the expected sample size, the type I error rate
#' (the test size for \code{method = "exact"}) and the power against the
#' cutpoint, one panel each, with one line per test (Homma and Yoshida,
#' 2026, Figures 2 and 3). The values at the cutpoints of \code{x} are
#' joined by lines; with \code{method = "exact"} these are all the values of
#' the observed difference in proportions by default.
#'
#' @param x An object of class \code{scan_2in1}.
#' @param what Quantities to draw, any of \code{"prob_expand"},
#'   \code{"expected_n"}, \code{"type1"} and \code{"power"} (all by
#'   default), in the order of the panels.
#' @param ... Not used.
#'
#' @return A \code{ggplot} object. The dashed line in the panel of the type I
#'   error rate is the largest one-sided level of the design.
#'
#' @references
#' Homma G, Yoshida T (2026). Analytical evaluation of the 2-in-1 adaptive
#' design for binary endpoints. Statistics in Medicine, 45, e70349.
#' \doi{10.1002/sim.70349}
#'
#' @examples
#' des <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
#'                    n = c(18, 36, 60), cutpoint = 0.4,
#'                    cutpoint_scale = "effect")
#' s <- scan_2in1(des, method = "exact",
#'                test = c("chisq", "fisher", "fisher_midp", "zpool",
#'                         "boschloo"))
#' plot(s, what = c("type1", "power"))
#'
#' @importFrom ggplot2 .data
#' @export
plot.scan_2in1 <- function(x, what = c("prob_expand", "expected_n", "type1",
                                       "power"), ...) {
  all_what <- c("prob_expand", "expected_n", "type1", "power")
  if (!is.character(what) || length(what) < 1L ||
      !all(what %in% all_what) || anyDuplicated(what)) {
    stop("'what' must be distinct values among \"prob_expand\", ",
         "\"expected_n\", \"type1\" and \"power\".", call. = FALSE)
  }
  exact <- x$method == "exact"
  labels <- c(prob_expand = "Probability of expansion",
              expected_n = "Expected sample size",
              type1 = if (exact) "Test size" else "Type I error rate",
              power = "Power")
  r <- x$results
  r$group <- if (exact) {
    factor(vapply(r$test, .test_name, character(1)),
           levels = vapply(x$test, .test_name, character(1)))
  } else {
    factor("Normal approximation")
  }
  long <- do.call(rbind, lapply(what, function(w) {
    data.frame(cutpoint = r$cutpoint, group = r$group, value = r[[w]],
               panel = labels[[w]])
  }))
  long$panel <- factor(long$panel, levels = unname(labels[what]))
  k <- nlevels(r$group)
  xlab <- if (x$cutpoint_scale == "z") "Cutpoint (standardized scale)" else
    "Cutpoint (effect scale)"
  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$cutpoint,
                                          y = .data$value,
                                          colour = .data$group,
                                          linetype = .data$group)) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = "free_y") +
    ggplot2::scale_colour_manual(values = .plot_colours(k), name = NULL) +
    ggplot2::scale_linetype_manual(values = .plot_linetypes(k),
                                   name = NULL) +
    ggplot2::labs(x = xlab, y = NULL) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom")
  if ("type1" %in% what) {
    ref <- data.frame(panel = factor(labels[["type1"]],
                                     levels = levels(long$panel)),
                      level = max(x$design$alpha))
    p <- p + ggplot2::geom_hline(data = ref,
                                 ggplot2::aes(yintercept = .data$level),
                                 linetype = "dashed", colour = "grey50")
  }
  if (!exact) p <- p + ggplot2::theme(legend.position = "none")
  p
}
