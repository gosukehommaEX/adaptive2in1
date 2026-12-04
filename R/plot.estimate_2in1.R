#' Plot the Estimates after a 2-in-1 Trial
#'
#' @description
#' Plot method for objects created by \code{\link{estimate_2in1}}: the
#' estimates of the treatment effect with their confidence intervals, one
#' row per method (a forest plot). The mean unbiased estimate has no
#' interval and is drawn as a point only.
#'
#' @param x An object of class \code{estimate_2in1}.
#' @param ... Not used.
#'
#' @return A \code{ggplot} object. The dashed line is the effect zero, and
#'   the subtitle gives the path of the trial and the confidence level.
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(100, 200, 600), cutpoint = 1.5)
#' plot(estimate_2in1(des, theta_x = 0.35, theta_final = 0.28))
#'
#' @importFrom ggplot2 .data
#' @export
plot.estimate_2in1 <- function(x, ...) {
  d <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  d$method <- factor(d$method, levels = rev(d$method))
  ci <- d[!is.na(d$lower) & !is.na(d$upper), ]
  path <- if (attr(x, "path") == "phase3") "Phase 3" else "Phase 2"
  ggplot2::ggplot(d, ggplot2::aes(x = .data$estimate, y = .data$method)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        colour = "grey50") +
    ggplot2::geom_errorbar(data = ci,
                           ggplot2::aes(xmin = .data$lower,
                                        xmax = .data$upper),
                           width = 0.2, orientation = "y",
                           colour = .plot_colours(1)) +
    ggplot2::geom_point(size = 2.5, colour = .plot_colours(2)[2]) +
    ggplot2::scale_y_discrete(limits = levels(d$method)) +
    ggplot2::labs(x = "Estimate of the treatment effect", y = NULL,
                  subtitle = sprintf("%s path, %g%% confidence intervals",
                                     path, 100 * attr(x, "conf_level"))) +
    ggplot2::theme_bw()
}
