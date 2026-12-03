#' Weights of a Graph for Every Set of Remaining Hypotheses
#'
#' @description
#' Internal helper that returns the weights \code{w_j(J)} of the graph for
#' every set \code{J} of hypotheses, obtained by removing the hypotheses not
#' in \code{J} one at a time with the update of Bretz et al. (2009,
#' Algorithm 1). Row \code{1 + sum(2^(j - 1))} over \code{j} in \code{J}
#' holds the weights of \code{J} (zero for the hypotheses not in \code{J}).
#'
#' @param graph An object of class \code{graph_2in1}.
#'
#' @return A numeric matrix with \code{2^m} rows and one column per
#'   hypothesis.
#'
#' @keywords internal
#' @noRd
.graph_weights <- function(graph) {
  w0 <- unname(graph$weights)
  g0 <- unname(graph$transitions)
  m <- length(w0)
  out <- matrix(0, 2^m, m, dimnames = list(NULL, names(graph$weights)))
  for (mask in seq_len(2^m) - 1L) {
    keep <- bitwAnd(mask, 2^(seq_len(m) - 1L)) > 0
    w <- w0
    g <- g0
    act <- rep(TRUE, m)
    for (j in which(!keep)) {
      act[j] <- FALSE
      l <- which(act)
      w[l] <- w[l] + w[j] * g[j, l]
      gn <- g
      for (a in l) {
        for (b in l) {
          d <- g[a, j] * g[j, a]
          gn[a, b] <- if (a == b || d >= 1) 0 else
            (g[a, b] + g[a, j] * g[j, b]) / (1 - d)
        }
      }
      g <- gn
      w[j] <- 0
      g[j, ] <- 0
      g[, j] <- 0
    }
    out[mask + 1L, ] <- w
  }
  out
}
