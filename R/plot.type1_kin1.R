#' Plot the Type I Error Rate of a Design Specified by Paths
#'
#' @description
#' Plot method for objects created by \code{\link{type1_2in1}} from a design
#' of \code{\link{design_kin1}}. The type I error rate under the global null
#' hypothesis is drawn against the mean of the decision statistic, or as a
#' heat map over the means of two decision statistics (Fan et al., 2020;
#' Chen et al., 2020).
#'
#' @param x An object of class \code{type1_kin1} whose curve varies the
#'   means of one or two decision statistics.
#' @param ... Not used.
#'
#' @return A \code{ggplot} object. With one decision statistic, the dashed
#'   line is the largest level of the paths and the point marks the maximum.
#'   With two, the line is the contour of the type I error rate at the
#'   largest level of the paths (when the rate crosses it) and the point
#'   marks the maximum.
#'
#' @references
#' Fan L, Zhao J, Li W (2020). The extension of 2-in-1 adaptive phase 2/3
#' designs and its application in oncology clinical trials. Contemporary
#' Clinical Trials, 98, 106148. \doi{10.1016/j.cct.2020.106148}
#'
#' Chen C, Li W, Deng Q (2020). Extensions of the 2-in-1 adaptive design.
#' Contemporary Clinical Trials, 95, 106053.
#' \doi{10.1016/j.cct.2020.106053}
#'
#' @examples
#' # Decisions over time (Chen et al., 2020, Section 2.1)
#' R <- corr_2in1(stats = data.frame(name = c("X1", "X2", "Y1", "Y2", "Y3"),
#'                                   endpoint = c("X", "X", "Y", "Y", "Y"),
#'                                   info = c(100, 200, 100, 200, 300)),
#'                endpoint_corr = c(X.Y = 0.6))
#' za <- qnorm(0.975)
#' d <- design_kin1(corr = R, paths = list(
#'   stop1 = path_kin1(region = list(X1 = c(-Inf, 0)), tests = c(Y1 = za)),
#'   stop2 = path_kin1(region = list(X1 = c(0, Inf), X2 = c(-Inf, 0.5)),
#'                     tests = c(Y2 = za)),
#'   full = path_kin1(region = list(X1 = c(0, Inf), X2 = c(0.5, Inf)),
#'                    tests = c(Y3 = za))))
#' plot(type1_2in1(d))
#'
#' @importFrom ggplot2 .data
#' @export
plot.type1_kin1 <- function(x, ...) {
  cv <- x$curve
  if (is.null(cv)) {
    stop("There is no curve to draw: the design has no decision ",
         "statistics.", call. = FALSE)
  }
  vars <- setdiff(names(cv), "type1")
  if (length(vars) > 2L) {
    stop("Only one or two decision statistics can be drawn; give 'shift' ",
         "with one or two columns to type1_2in1().", call. = FALSE)
  }
  level <- max(x$alpha_paths)
  top <- cv[which.max(cv$type1), ]
  if (length(vars) == 1L) {
    d <- data.frame(m = cv[[vars]], type1 = cv$type1)
    d <- d[order(d$m), ]
    return(
      ggplot2::ggplot(d, ggplot2::aes(x = .data$m, y = .data$type1)) +
        ggplot2::geom_hline(yintercept = level, linetype = "dashed",
                            colour = "grey50") +
        ggplot2::geom_line(linewidth = 0.7, colour = .plot_colours(1)) +
        ggplot2::geom_point(data = data.frame(m = top[[vars]],
                                              type1 = top$type1),
                            size = 2, colour = .plot_colours(1)) +
        ggplot2::labs(x = sprintf("Mean of %s", vars),
                      y = "Type I error rate") +
        ggplot2::theme_bw()
    )
  }
  d <- data.frame(m1 = cv[[vars[1]]], m2 = cv[[vars[2]]], type1 = cv$type1)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$m1, y = .data$m2)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$type1)) +
    ggplot2::scale_fill_gradient(low = "#F4F1EA", high = "#1B2A49",
                                 name = "Type I\nerror rate") +
    ggplot2::geom_point(data = data.frame(m1 = top[[vars[1]]],
                                          m2 = top[[vars[2]]]),
                        size = 2.5, colour = .plot_colours(2)[2]) +
    ggplot2::labs(x = sprintf("Mean of %s", vars[1]),
                  y = sprintf("Mean of %s", vars[2])) +
    ggplot2::theme_bw()
  # The contour needs a complete grid and a level inside the range
  complete <- nrow(unique(d[c("m1", "m2")])) == nrow(d) &&
    nrow(d) == length(unique(d$m1)) * length(unique(d$m2))
  if (complete && min(d$type1) < level && max(d$type1) > level) {
    p <- p + ggplot2::geom_contour(ggplot2::aes(z = .data$type1),
                                   breaks = level,
                                   colour = .plot_colours(2)[2],
                                   linewidth = 0.7)
  }
  p
}
