#' Probabilities of One Path of a General Design
#'
#' @description
#' Internal helper that returns the probability of taking a path and, for
#' each set of test statistics in \code{sets}, the probability of taking the
#' path and having at least one statistic of the set above its boundary:
#' \code{P(region) - P(region, T < b)}. With \code{complement = TRUE},
#' \code{P(not region) = 1 - P(region)} and
#' \code{P(not region, T < b) = P(T < b) - P(region, T < b)}. A path with
#' sample size re-estimation is handled by \code{.kin1_ssr_prob()}.
#'
#' @param path An object of class \code{path_kin1}.
#' @param corr Correlation matrix of the statistics.
#' @param mu Named numeric vector of means of the statistics.
#' @param sets Named list of character vectors of test statistics.
#'
#' @return A named numeric vector: \code{region} and one element per set.
#'
#' @importFrom stats setNames
#' @keywords internal
#' @noRd
.kin1_path_prob <- function(path, corr, mu, sets) {
  if (!is.null(path$ssr)) return(.kin1_ssr_prob(path, corr, mu, sets))
  rs <- names(path$region)
  lo <- vapply(path$region, function(v) v[1], numeric(1))
  hi <- vapply(path$region, function(v) v[2], numeric(1))
  joint <- function(s) {
    v <- c(rs, s)
    .kin1_rect(c(lo, rep(-Inf, length(s))), c(hi, path$tests[s]), mu[v],
               corr[v, v, drop = FALSE])
  }
  p_rect <- if (length(rs) > 0L) joint(character(0)) else 1
  if (!path$complement) {
    region <- p_rect
    accept <- vapply(sets, joint, numeric(1))
  } else {
    region <- 1 - p_rect
    accept <- vapply(sets, function(s) {
      .kin1_rect(rep(-Inf, length(s)), path$tests[s], mu[s],
                 corr[s, s, drop = FALSE]) - joint(s)
    }, numeric(1))
  }
  out <- pmin(region, pmax(0, region - accept))
  c(region = unname(region), setNames(unname(out), names(sets)))
}
