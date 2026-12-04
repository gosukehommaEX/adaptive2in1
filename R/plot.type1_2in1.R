#' Plot the Type I Error Rate of a 2-in-1 Design
#'
#' @description
#' Plot method for objects created by \code{\link{type1_2in1}}. When X is a
#' different endpoint from Y and Z, the type I error rate is drawn against
#' the standardized cutpoint (the cutpoint minus the mean of the statistic
#' of X), as in Figure 1 of Chen et al. (2018); with
#' \code{method = "exact"}, it is drawn against the common response
#' probability of the two groups. Further objects given in \code{...} are
#' drawn in the same plot, for example designs with different correlations.
#'
#' @param x An object of class \code{type1_2in1} with a curve (X a different
#'   endpoint, or \code{method = "exact"}).
#' @param ... Further objects of class \code{type1_2in1} with the same
#'   method, drawn in the same plot.
#' @param labels Character vector of legend labels, one per object (first
#'   \code{x}, then the objects in \code{...}). By default there is no
#'   legend for one object, and the labels are \code{"Design 1"},
#'   \code{"Design 2"}, ... for several.
#'
#' @return A \code{ggplot} object. The dashed lines are the one-sided levels
#'   of the final analyses of the designs, and the points mark the maximum of
#'   each curve.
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
#' # Chen et al. (2018), Figure 1: correlation 0.5 of X with Y and 0.2 or
#' # 0.4 of X with Z
#' chen <- function(xz) {
#'   design_2in1(y = endpoint_continuous(delta = 0.3),
#'               x = endpoint_continuous(delta = 0.3),
#'               n = c(100, 200, 600), cutpoint = 1.5,
#'               stat_corr = c(xy = 0.5, xz = xz))
#' }
#' shift <- seq(-4, 4, by = 0.05)
#' plot(type1_2in1(chen(0.2), shift = shift),
#'      type1_2in1(chen(0.4), shift = shift),
#'      labels = c("corr(X, Z) = 0.2", "corr(X, Z) = 0.4"))
#'
#' @importFrom ggplot2 .data
#' @export
plot.type1_2in1 <- function(x, ..., labels = NULL) {
  objs <- c(list(x), list(...))
  if (!all(vapply(objs, inherits, logical(1), "type1_2in1"))) {
    stop("All objects in '...' must be created by type1_2in1().",
         call. = FALSE)
  }
  if (any(vapply(objs, function(o) is.null(o$curve), logical(1)))) {
    stop("There is no curve to draw: when X is the same endpoint as Y or ",
         "Z, the type I error rate is a single number.", call. = FALSE)
  }
  methods <- unique(vapply(objs, function(o) o$method, character(1)))
  if (length(methods) > 1L) {
    stop("All objects must use the same method.", call. = FALSE)
  }
  k <- length(objs)
  if (k > 6L) stop("At most 6 objects can be drawn.", call. = FALSE)
  legend <- !is.null(labels) || k > 1L
  if (is.null(labels)) labels <- paste("Design", seq_len(k))
  if (!is.character(labels) || length(labels) != k || anyNA(labels) ||
      anyDuplicated(labels)) {
    stop("'labels' must be distinct character strings, one per object.",
         call. = FALSE)
  }
  exact <- methods == "exact"
  curves <- do.call(rbind, lapply(seq_len(k), function(i) {
    cv <- objs[[i]]$curve
    data.frame(x = if (exact) cv$p else cv$shift, type1 = cv$type1,
               group = labels[i])
  }))
  curves$group <- factor(curves$group, levels = labels)
  maxima <- do.call(rbind, lapply(split(curves, curves$group), function(d) {
    d[which.max(d$type1), ]
  }))
  levels_alpha <- unique(unlist(lapply(objs, function(o) o$design$alpha)))
  xlab <- if (exact) "Common response probability" else
    "Standardized cutpoint (cutpoint minus the mean of X)"
  ggplot2::ggplot(curves, ggplot2::aes(x = .data$x, y = .data$type1,
                                       colour = .data$group,
                                       linetype = .data$group)) +
    ggplot2::geom_hline(yintercept = levels_alpha, linetype = "dashed",
                        colour = "grey50") +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(data = maxima, size = 2, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = .plot_colours(k), name = NULL) +
    ggplot2::scale_linetype_manual(values = .plot_linetypes(k),
                                   name = NULL) +
    ggplot2::labs(x = xlab, y = "Type I error rate") +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = if (legend) "bottom" else "none")
}
