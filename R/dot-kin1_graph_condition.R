#' Correlation Condition for a General Design with a Graph
#'
#' @description
#' Internal helper for \code{type1_2in1()} with a design created by
#' \code{design_kin1()} with a graph. Hypothesis \code{h} is tested on each
#' path by at most one statistic, and its statistic over the paths is
#' \code{T_h}: the statistic of the path taken, or none when the path does
#' not test \code{h} (p-value 1). The condition \code{graph_hypotheses}
#' holds when, for every hypothesis,
#' \itemize{
#'   \item one statistic tests \code{h} on all paths that test it; or
#'   \item two statistics \code{Y} and \code{Z} test it, and a decision
#'     statistic \code{X} of the regions of all these paths separates them:
#'     the paths with \code{Y} lie in \code{X < c} and those with \code{Z}
#'     in \code{X >= c} for some \code{c}, and
#'     \code{corr(X, Y) >= corr(X, Z)}.
#' }
#' Then \code{P(T_h > q) <= P(X < c, Y > q) + P(X >= c, Z > q) <=
#' 1 - pnorm(q)} under \code{h} for every \code{q} and every mean of the
#' decision statistics (Chen et al., 2018), so that the p-value of
#' \code{h} is valid, and the closed test with the weighted Bonferroni tests
#' of the graph rejects at least one true hypothesis with probability at
#' most \code{alpha * sum(weights)} (Jin and Zhang, 2021, Section 3.2; Jin
#' and Zhang, 2022, Section 3.4): the familywise error rate is strongly
#' controlled. A complement of a single one-sided interval is first replaced
#' by the opposite interval. When some hypothesis fits neither shape (for
#' example three statistics, or a path with a complement of a rectangle),
#' no condition is available.
#'
#' @param design An object of class \code{design_kin1} with a graph.
#'
#' @return A data frame with the columns \code{condition},
#'   \code{reference}, \code{holds} and \code{bound} (one row, or zero rows
#'   when the condition is not available).
#'
#' @keywords internal
#' @noRd
.kin1_graph_condition <- function(design) {
  R <- design$corr
  tol <- 1e-10
  out <- data.frame(condition = character(0), reference = character(0),
                    holds = logical(0), bound = numeric(0),
                    stringsAsFactors = FALSE)
  holds <- TRUE
  for (h in names(design$graph$weights)) {
    use <- list()
    for (p in design$paths) {
      t <- names(p$hypothesis)[p$hypothesis == h]
      if (length(t) == 0L) next
      reg <- p$region
      comp <- p$complement
      if (comp && length(reg) == 1L) {
        v <- reg[[1]]
        if (!is.finite(v[1])) {
          reg[[1]] <- c(v[2], Inf)
          comp <- FALSE
        } else if (!is.finite(v[2])) {
          reg[[1]] <- c(-Inf, v[1])
          comp <- FALSE
        }
      }
      if (comp) return(out)
      use[[length(use) + 1L]] <- list(stat = t, region = reg)
    }
    stat <- vapply(use, function(u) u$stat, character(1))
    st <- unique(stat)
    if (length(st) == 1L) next
    if (length(st) != 2L) return(out)
    dec <- Reduce(intersect, lapply(use, function(u) names(u$region)))
    shape <- FALSE
    ok <- FALSE
    for (x in dec) {
      for (a in 1:2) {
        y <- st[a]
        z <- st[3 - a]
        hi_y <- max(vapply(use[stat == y], function(u) u$region[[x]][2],
                           numeric(1)))
        lo_z <- min(vapply(use[stat == z], function(u) u$region[[x]][1],
                           numeric(1)))
        if (hi_y <= lo_z) {
          shape <- TRUE
          ok <- ok || R[x, y] >= R[x, z] - tol
        }
      }
    }
    if (!shape) return(out)
    holds <- holds && ok
  }
  out[1L, ] <- list("graph_hypotheses",
                    "Jin and Zhang (2021, Section 3.2; 2022, Section 3.4)",
                    holds, design$graph$alpha * sum(design$graph$weights))
  out
}
