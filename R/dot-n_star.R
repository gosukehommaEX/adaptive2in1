#' Re-estimated Phase 3 Sample Size
#'
#' @description
#' Internal helper that returns the final sample size of the Phase 3 path
#' given the interim statistic, under the rule of \code{design$ssr} (see
#' \code{\link{ssr_2in1}}).
#'
#' @param design An object of class \code{design_2in1} with \code{ssr}.
#' @param z1 Numeric vector: the statistic of Z on \code{n_interim} patients
#'   (rule \code{"li2024"}) or the statistic of X (rule \code{"cui2019"}).
#'
#' @return Numeric vector of final sample sizes (not rounded).
#'
#' @importFrom stats qnorm pnorm
#' @keywords internal
#' @noRd
.n_star <- function(design, z1) {
  s <- design$ssr
  n <- design$n
  za <- design$crit[2]
  zb <- qnorm(s$power)
  if (s$rule == "li2024") {
    ni <- s$n_interim
    t <- ni / n[3]
    w_bound <- za * sqrt(t) + zb * sqrt(t * (1 - t))
    out <- rep(n[3], length(z1))
    low <- z1 < w_bound
    if (any(low)) {
      z <- z1[low]
      # Equation (3) of Li et al. (2024); Inf at z = 0
      n2s <- ni / z ^ 2 *
        ((za * sqrt(n[3]) - z * sqrt(ni)) / sqrt(n[3] - ni) + zb) ^ 2
      out[low] <- pmin(s$n_max, pmax(n[3], ni + n2s))
    }
    out
  } else {
    w <- design$chw_weight
    cp_switch <- pnorm((za - sqrt(w) * z1) / sqrt(1 - w) -
                         z1 * sqrt((s$n_switch - n[1]) / n[1]),
                       lower.tail = FALSE)
    m <- n[1] + ((za - sqrt(w) * z1) / sqrt(1 - w) + zb) ^ 2 * n[1] / z1 ^ 2
    ifelse(cp_switch > s$p_switch, pmax(n[2], pmin(m, n[3])), n[3])
  }
}
