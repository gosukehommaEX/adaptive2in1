#' Sequentially Rejective Graphical Test
#'
#' @description
#' Internal helper that applies the sequentially rejective procedure of
#' Bretz et al. (2009, Algorithm 1) to each row of a matrix of one-sided
#' p-values: while some remaining hypothesis \code{j} has a p-value at most
#' \code{w_j(I) * alpha}, the first such hypothesis is rejected and removed.
#' The weights of the remaining set \code{I} are read from the table of
#' \code{.graph_weights()}.
#'
#' @param W Matrix of weights from \code{.graph_weights()}.
#' @param p Numeric matrix of p-values with one column per hypothesis (1
#'   for a hypothesis that is not tested).
#' @param alpha Familywise level.
#'
#' @return A list with \code{rejected} (logical matrix like \code{p}) and
#'   \code{level} (the local level \code{w_j(I) * alpha} at which each
#'   hypothesis was rejected, or of the final set for the others).
#'
#' @keywords internal
#' @noRd
.graph_reject <- function(W, p, alpha) {
  n <- nrow(p)
  m <- ncol(p)
  mask <- rep(2^m - 1, n)
  rejected <- matrix(FALSE, n, m, dimnames = dimnames(p))
  level <- matrix(NA_real_, n, m, dimnames = dimnames(p))
  for (step in seq_len(m)) {
    w <- W[mask + 1, , drop = FALSE]
    cand <- !rejected & w > 0 & p <= w * alpha
    rows <- which(rowSums(cand) > 0)
    if (length(rows) == 0L) break
    j <- max.col(cand[rows, , drop = FALSE], ties.method = "first")
    idx <- cbind(rows, j)
    rejected[idx] <- TRUE
    level[idx] <- w[idx] * alpha
    mask[rows] <- mask[rows] - 2^(j - 1)
  }
  w <- W[mask + 1, , drop = FALSE]
  level[!rejected] <- w[!rejected] * alpha
  list(rejected = rejected, level = level)
}
