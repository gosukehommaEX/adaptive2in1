#' Points Where the Re-estimated Sample Size Changes Form
#'
#' @description
#' Internal helper that returns the values of the interim statistic at which
#' the re-estimated sample size of \code{.n_star()} is discontinuous or
#' starts or stops being truncated. They split the numerical integration in
#' \code{.oc_ssr()}.
#'
#' @param design An object of class \code{design_2in1} with \code{ssr}.
#'
#' @return Numeric vector of finite break points (possibly empty).
#'
#' @importFrom stats qnorm
#' @keywords internal
#' @noRd
.ssr_breaks <- function(design) {
  s <- design$ssr
  n <- design$n
  za <- design$crit[2]
  zb <- qnorm(s$power)
  if (s$rule == "li2024") {
    ni <- s$n_interim
    t <- ni / n[3]
    w_bound <- za * sqrt(t) + zb * sqrt(t * (1 - t))
    # n_interim + n2*(z) = N  <=>  (W - z t)^2 = K z^2,
    # K = (N - n_interim) t (1 - t) / n_interim
    roots <- function(nn) {
      if (!is.finite(nn)) return(0)
      k <- sqrt((nn - ni) * t * (1 - t) / ni)
      w_bound / c(t + k, t - k)
    }
    b <- c(w_bound, 0, roots(s$n_max), roots(n[3]))
    b <- b[is.finite(b) & b <= w_bound]
  } else {
    w <- design$chw_weight
    a <- za / sqrt(1 - w)
    slope <- sqrt(w / (1 - w))
    # CP(x, n_switch) = p_switch
    x_switch <- (a - qnorm(1 - s$p_switch)) /
      (slope + sqrt((s$n_switch - n[1]) / n[1]))
    # m(x) = N  <=>  a + zb - slope x = +/- sqrt((N - n1) / n1) x
    roots <- function(nn) {
      k <- sqrt((nn - n[1]) / n[1])
      (a + zb) / c(slope + k, slope - k)
    }
    b <- c(x_switch, 0, roots(n[2]), roots(n[3]))
    b <- b[is.finite(b)]
  }
  sort(unique(b))
}
