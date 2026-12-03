#' Simulated Probabilities of One Path of a General Design
#'
#' @description
#' Internal helper for \code{oc_2in1(method = "simulation")} with a design
#' created by \code{design_kin1()}: draws \code{nsim} vectors of the
#' decision and test statistics of the path from their multivariate normal
#' distribution (with the Cholesky factor of the correlation matrix, which
#' is unique, so that a seed gives the same draws on every platform) and
#' returns the proportions of draws in the region of the
#' path, in the region with at least one hypothesis rejected, and in the
#' region with each hypothesis of the path rejected. Without a graph, a
#' hypothesis is rejected when one of its statistics exceeds its boundary;
#' with a graph, by the sequentially rejective procedure of the graph
#' applied to the p-values \code{1 - pnorm(T)} (1 for the hypotheses not
#' tested on the path).
#'
#' @param path An object of class \code{path_kin1}.
#' @param corr Correlation matrix of the statistics.
#' @param mu Named numeric vector of means of the statistics.
#' @param graph \code{NULL} or an object of class \code{graph_2in1}.
#' @param W \code{NULL} or the weights of the graph from
#'   \code{.graph_weights()}.
#' @param nsim Number of draws.
#'
#' @return A named numeric vector: \code{region}, \code{any} and one
#'   element per hypothesis of the path.
#'
#' @importFrom mvtnorm rmvnorm
#' @importFrom stats pnorm
#' @keywords internal
#' @noRd
.kin1_path_sim <- function(path, corr, mu, graph, W, nsim) {
  rs <- names(path$region)
  ts <- names(path$tests)
  s <- c(rs, ts)
  z <- mvtnorm::rmvnorm(nsim, mean = unname(mu[s]),
                        sigma = unname(corr[s, s, drop = FALSE]),
                        method = "chol")
  colnames(z) <- s
  inr <- rep(TRUE, nsim)
  for (v in rs) {
    inr <- inr & z[, v] >= path$region[[v]][1] & z[, v] < path$region[[v]][2]
  }
  if (path$complement) inr <- !inr
  h <- unique(unname(path$hypothesis))
  if (is.null(graph)) {
    rej <- matrix(vapply(h, function(k) {
      t <- ts[path$hypothesis == k]
      rowSums(z[, t, drop = FALSE] >
                matrix(path$tests[t], nsim, length(t), byrow = TRUE)) > 0
    }, logical(nsim)), nsim, length(h), dimnames = list(NULL, h))
  } else {
    pv <- matrix(1, nsim, length(graph$weights),
                 dimnames = list(NULL, names(graph$weights)))
    pv[, unname(path$hypothesis)] <- pnorm(z[, ts, drop = FALSE],
                                           lower.tail = FALSE)
    rej <- .graph_reject(W, pv, graph$alpha)$rejected[, h, drop = FALSE]
  }
  rej <- rej & inr
  c(region = mean(inr), any = mean(rowSums(rej) > 0), colMeans(rej))
}
