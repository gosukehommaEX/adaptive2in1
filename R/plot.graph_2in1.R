#' Plot the Graph of a Sequentially Rejective Test
#'
#' @description
#' Plot method for objects created by \code{\link{graph_2in1}}: the
#' hypotheses as nodes with their initial weights, and the transitions as
#' arrows with the fractions of the weight passed on after a rejection
#' (Bretz et al., 2009), as in the graphs of Jin and Zhang (2021, 2022).
#'
#' @param x An object of class \code{graph_2in1}.
#' @param ... Not used.
#'
#' @return A \code{ggplot} object. The nodes are placed on a circle in the
#'   order of the hypotheses, starting at the upper left and going
#'   clockwise.
#'
#' @references
#' Bretz F, Maurer W, Brannath W, Posch M (2009). A graphical approach to
#' sequentially rejective multiple test procedures. Statistics in Medicine,
#' 28(4), 586-604. \doi{10.1002/sim.3495}
#'
#' Jin M, Zhang P (2021). An adaptive seamless phase 2-3 design with
#' multiple endpoints. Statistical Methods in Medical Research, 30(4),
#' 1143-1151. \doi{10.1177/0962280220986935}
#'
#' Jin M, Zhang P (2022). A seamless adaptive 2-in-1 design expanding a
#' phase 2 trial for treatment or dose selection into a phase 3 trial.
#' Statistics in Biopharmaceutical Research, 14(3), 334-341.
#' \doi{10.1080/19466315.2021.1914717}
#'
#' @examples
#' # Holm's procedure for three hypotheses
#' plot(graph_2in1(weights = rep(1 / 3, 3),
#'                 transitions = (1 - diag(3)) / 2))
#'
#' @importFrom ggplot2 .data
#' @export
plot.graph_2in1 <- function(x, ...) {
  w <- x$weights
  m <- length(w)
  # Node positions on the unit circle, clockwise from the upper left
  ang <- if (m == 1L) 0 else pi / 2 + pi / m - 2 * pi * (seq_len(m) - 1) / m
  px <- if (m == 1L) 0 else cos(ang)
  py <- if (m == 1L) 0 else sin(ang)
  rad <- if (m <= 2L) 0.3 else min(0.3, 0.8 * sin(pi / m))
  fmt <- function(v) vapply(v, function(a) format(signif(a, 3)), "")
  theta <- seq(0, 2 * pi, length.out = 61)
  circles <- data.frame(node = rep(seq_len(m), each = length(theta)),
                        cx = rep(px, each = length(theta)) +
                          rad * cos(theta),
                        cy = rep(py, each = length(theta)) +
                          rad * sin(theta))
  nodes <- data.frame(px = px, py = py,
                      label = sprintf("%s\n%s", names(w), fmt(w)))
  p <- ggplot2::ggplot() +
    ggplot2::geom_polygon(data = circles,
                          ggplot2::aes(x = .data$cx, y = .data$cy,
                                       group = .data$node),
                          fill = "#EEF2F6", colour = .plot_colours(1),
                          linewidth = 0.7) +
    ggplot2::geom_text(data = nodes,
                       ggplot2::aes(x = .data$px, y = .data$py,
                                    label = .data$label),
                       size = 3.5, lineheight = 0.95)
  tr <- which(x$transitions > 0, arr.ind = TRUE)
  if (nrow(tr) > 0L) {
    i <- tr[, 1]
    j <- tr[, 2]
    dx <- px[j] - px[i]
    dy <- py[j] - py[i]
    len <- sqrt(dx ^ 2 + dy ^ 2)
    ux <- dx / len
    uy <- dy / len
    # Arrows start and end at the circles; an arrow between two nodes that
    # pass weight both ways is shifted to the left of its direction, so
    # that the two arrows do not overlap
    both <- x$transitions[cbind(j, i)] > 0
    off <- ifelse(both, 0.35 * rad, 0)
    nx <- -uy
    ny <- ux
    edges <- data.frame(
      x0 = px[i] + rad * ux + off * nx, y0 = py[i] + rad * uy + off * ny,
      x1 = px[j] - rad * ux + off * nx, y1 = py[j] - rad * uy + off * ny,
      label = fmt(x$transitions[tr]))
    # Labels a little beyond the middle of each arrow, on its left side
    edges$lx <- edges$x0 + 0.6 * (edges$x1 - edges$x0) + 0.09 * nx
    edges$ly <- edges$y0 + 0.6 * (edges$y1 - edges$y0) + 0.09 * ny
    p <- p +
      ggplot2::geom_segment(data = edges,
                            ggplot2::aes(x = .data$x0, y = .data$y0,
                                         xend = .data$x1, yend = .data$y1),
                            arrow = ggplot2::arrow(
                              length = ggplot2::unit(2.5, "mm"),
                              type = "closed"),
                            colour = .plot_colours(1)) +
      ggplot2::geom_text(data = edges,
                         ggplot2::aes(x = .data$lx, y = .data$ly,
                                      label = .data$label),
                         size = 3.2, colour = .plot_colours(2)[2])
  }
  xlim <- if (m == 1L) c(-0.6, 0.6) else c(-1.45, 1.45)
  ylim <- if (m <= 2L) c(-0.6, 0.6) else c(-1.45, 1.45)
  p +
    ggplot2::coord_equal(xlim = xlim, ylim = ylim) +
    ggplot2::labs(subtitle = sprintf("Weights of alpha = %s",
                                     format(x$alpha))) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white",
                                                           colour = NA),
                   plot.margin = ggplot2::margin(8, 8, 8, 8))
}
