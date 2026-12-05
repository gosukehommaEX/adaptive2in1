#' Plot a 2-in-1 Design
#'
#' @description
#' Plot method for objects created by \code{\link{design_2in1}}. Without
#' sample size re-estimation, a diagram of the design: the interim analysis,
#' the decision and the final analyses of the two paths with their sample
#' sizes and levels. With sample size re-estimation
#' (\code{\link{ssr_2in1}}), the final sample size of the Phase 3 path
#' against the interim statistic used by the rule (Cui et al., 2019; Li et
#' al., 2024).
#'
#' @param x An object of class \code{design_2in1}.
#' @param ... Not used.
#'
#' @return A \code{ggplot} object. For sample size re-estimation, the
#'   dashed lines are the bounds of the re-estimated sample size
#'   (\code{n[2]} and \code{n[3]} for the rule \code{"cui2019"}, \code{n[3]}
#'   and \code{n_max} for \code{"li2024"}), and for the rule
#'   \code{"cui2019"} the dotted line is the cutpoint, above which the trial
#'   is expanded.
#'
#' @references
#' Cui L, Hung HMJ, Wang SJ (2019). Commentary on "Applying CHW method to
#' 2-in-1 design: gain or lose". Journal of Biopharmaceutical Statistics,
#' 29(4), 722-727. \doi{10.1080/10543406.2019.1634088}
#'
#' Li R, Wu L, Liu R, Lin J (2024). Flexible seamless 2-in-1 design with
#' sample size adaptation. Journal of Biopharmaceutical Statistics, 34(6),
#' 1007-1025. \doi{10.1080/10543406.2024.2330211}
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(100, 200, 600), cutpoint = 1.5)
#' plot(des)
#'
#' # Sample size re-estimation of Li et al. (2024)
#' des_s <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(60, 120, 180),
#'                      cutpoint = 0,
#'                      ssr = ssr_2in1("li2024", n_max = 330,
#'                                     n_interim = 60))
#' plot(des_s)
#'
#' @importFrom ggplot2 .data
#' @importFrom stats qnorm
#' @export
plot.design_2in1 <- function(x, ...) {
  unit <- function(ep) if (ep$type == "tte") "events" else "patients"
  n <- x$n
  s <- x$ssr
  if (!is.null(s)) {
    if (s$rule == "li2024") {
      t <- s$n_interim / n[3]
      w_bound <- x$crit[2] * sqrt(t) + qnorm(s$power) * sqrt(t * (1 - t))
      z <- seq(-1, max(4, w_bound + 1), length.out = 801)
      bounds <- c(n[3], s$n_max)
      xlab <- sprintf("Interim statistic of Z (%s %s)", format(s$n_interim),
                      unit(x$z))
    } else {
      z <- seq(x$cutpoint_z, x$cutpoint_z + 4, length.out = 801)
      bounds <- c(n[2], n[3])
      xlab <- "Interim statistic of X"
    }
    d <- data.frame(z = z, n = .n_star(x, z))
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$z, y = .data$n)) +
      ggplot2::geom_hline(yintercept = bounds, linetype = "dashed",
                          colour = "grey50") +
      ggplot2::geom_line(linewidth = 0.7, colour = .plot_colours(1)) +
      ggplot2::labs(x = xlab,
                    y = sprintf("Final sample size of the Phase 3 path (%s)",
                                unit(x$z))) +
      ggplot2::theme_bw()
    if (s$rule == "cui2019") {
      p <- p + ggplot2::geom_vline(xintercept = x$cutpoint_z,
                                   linetype = "dotted", colour = "grey30")
    }
    return(p)
  }
  scale <- match.arg(x$args$cutpoint_scale, c("z", "effect"))
  cut <- if (scale == "z") x$cutpoint_z else x$cutpoint_effect
  cut_text <- format(signif(cut, 4))
  final3 <- if (identical(x$final_test, "chw")) "weighted test of Z" else "Z"
  boxes <- data.frame(
    cx = c(0, 2.8, 2.8), cy = c(0, -0.8, 0.8),
    w = c(1.8, 2.1, 2.1), h = c(0.7, 0.85, 0.85),
    label = c(sprintf("Interim analysis\nX on %s %s", format(n[1]),
                      unit(x$x)),
              sprintf("Phase 2 final analysis\nY on %s %s\nlevel %s",
                      format(n[2]), unit(x$y), format(x$alpha[1])),
              sprintf("Phase 3 final analysis\n%s on %s %s\nlevel %s",
                      final3, format(n[3]), unit(x$z),
                      format(x$alpha[2]))),
    # Light tints of the logo: background, Phase 2 (blue-grey), Phase 3 (teal)
    fill = c("#EEF2F6", "#DEE4EA", "#CFEBE8"))
  arrows <- data.frame(x0 = 0.9, y0 = c(-0.12, 0.12), x1 = 1.75,
                       y1 = c(-0.8, 0.8),
                       label = c(sprintf("Stay: X < %s", cut_text),
                                 sprintf("Expand: X >= %s", cut_text)),
                       vjust = c(1.6, -0.6),
                       # Phase 2 (blue-grey) and Phase 3 (teal), as the boxes
                       colour = .plot_colours(3)[c(3, 2)])
  ggplot2::ggplot() +
    ggplot2::geom_rect(data = boxes,
                       ggplot2::aes(xmin = .data$cx - .data$w / 2,
                                    xmax = .data$cx + .data$w / 2,
                                    ymin = .data$cy - .data$h / 2,
                                    ymax = .data$cy + .data$h / 2,
                                    fill = .data$fill),
                       colour = .plot_colours(1)) +
    ggplot2::scale_fill_identity() +
    ggplot2::geom_text(data = boxes,
                       ggplot2::aes(x = .data$cx, y = .data$cy,
                                    label = .data$label),
                       size = 3.5, lineheight = 0.95) +
    ggplot2::geom_segment(data = arrows,
                          ggplot2::aes(x = .data$x0, y = .data$y0,
                                       xend = .data$x1, yend = .data$y1),
                          arrow = ggplot2::arrow(
                            length = ggplot2::unit(2.5, "mm"),
                            type = "closed"),
                          colour = .plot_colours(1)) +
    ggplot2::geom_text(data = arrows,
                       ggplot2::aes(x = (.data$x0 + .data$x1) / 2 - 0.45,
                                    y = (.data$y0 + .data$y1) / 2,
                                    label = .data$label,
                                    vjust = .data$vjust,
                                    colour = .data$colour),
                       size = 3.5) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(limits = c(-1.1, 4)) +
    ggplot2::scale_y_continuous(limits = c(-1.35, 1.35)) +
    ggplot2::labs(subtitle = sprintf("Cutpoint on the %s scale",
                                     if (scale == "z") "standardized" else
                                       "effect")) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white",
                                                           colour = NA),
                   plot.margin = ggplot2::margin(8, 8, 8, 8))
}

