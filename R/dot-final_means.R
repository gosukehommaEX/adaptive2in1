#' Means of the Statistics of a 2-in-1 Design
#'
#' @description
#' Internal helper that returns the means of the statistic of X and of the
#' statistics of the two final analyses for given effects. For the
#' conventional test these are \code{theta * sqrt(info)}. For a final
#' analysis with the weighted statistic \code{sqrt(w) * X + sqrt(1 - w) * V}
#' (without sample size re-estimation), the mean is \code{sqrt(w)} times the
#' mean of X plus \code{sqrt(1 - w)} times the mean of the statistic
#' \code{V} of the patients enrolled after the interim analysis. With sample
#' size re-estimation, the element \code{z} stays \code{theta_z *
#' sqrt(info_z)} at \code{n[3]}, from which \code{.oc_ssr()} recovers the
#' effect.
#'
#' @param design An object of class \code{design_2in1}.
#' @param th Named numeric vector of the effects \code{x}, \code{y} and
#'   \code{z}.
#'
#' @return A named numeric vector with the elements \code{x}, \code{y} and
#'   \code{z}.
#'
#' @keywords internal
#' @noRd
.final_means <- function(design, th) {
  info <- design$info
  m <- c(x = th[["x"]], y = th[["y"]], z = th[["z"]]) * sqrt(info)
  if (identical(design$final_test, "chw")) {
    w <- design$chw_weight
    n <- design$n
    mx <- m[["x"]]
    # Mean of the statistic of the patients after the interim analysis
    # (same endpoint as X, information proportional to the sample size)
    increment <- function(theta, info_k, k) {
      theta * sqrt(info_k * (n[k] - n[1]) / n[k])
    }
    if (isTRUE(design$chw_phase2)) {
      m[["y"]] <- sqrt(w) * mx + sqrt(1 - w) *
        increment(th[["y"]], info[["y"]], 2L)
    }
    if (is.null(design$ssr)) {
      m[["z"]] <- sqrt(w) * mx + sqrt(1 - w) *
        increment(th[["z"]], info[["z"]], 3L)
    }
  }
  m
}
