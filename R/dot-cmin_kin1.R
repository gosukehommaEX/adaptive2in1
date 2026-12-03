#' Type I Error Rate of a General Design as a Function of the Cutpoint
#'
#' @description
#' Internal helper for \code{cmin_2in1()} with a design created by
#' \code{design_kin1()}. Returns a function of the standardized cutpoint
#' \code{c} of the decision statistic \code{cutpoint}: the type I error rate
#' when the test statistics have mean zero and the decision statistics have
#' the common mean \code{c0 - c}, with \code{c0} the cutpoint of
#' \code{cutpoint} in the design. With \code{free}, the mean of that
#' decision statistic is \code{d0 - d} instead and the function returns the
#' maximum over \code{c <= d <= c + 6}.
#'
#' @param design An object of class \code{design_kin1}.
#' @param cutpoint \code{NULL} or the name of a decision statistic.
#' @param free \code{NULL} or the name of another decision statistic.
#'
#' @return A function of one number.
#'
#' @importFrom stats optimize
#' @keywords internal
#' @noRd
.cmin_kin1 <- function(design, cutpoint = NULL, free = NULL) {
  dec <- design$decision
  if (length(dec) == 0L) {
    stop("The design has no decision statistic.", call. = FALSE)
  }
  limit <- function(s, arg) {
    v <- unlist(lapply(design$paths, function(p) p$region[[s]]))
    v <- unique(v[is.finite(v)])
    if (length(v) != 1L) {
      stop(sprintf(paste0("The regions of the decision statistic '%s' ",
                          "('%s') must have a single finite limit."), s, arg),
           call. = FALSE)
    }
    v
  }
  if (is.null(cutpoint)) cutpoint <- dec[1]
  if (!is.character(cutpoint) || length(cutpoint) != 1L ||
      !cutpoint %in% dec) {
    stop("'cutpoint' must be the name of a decision statistic of the ",
         "design: ", paste(dec, collapse = ", "), ".", call. = FALSE)
  }
  c0 <- limit(cutpoint, "cutpoint")
  if (!is.null(free)) {
    if (!is.character(free) || length(free) != 1L || !free %in% dec ||
        free == cutpoint) {
      stop("'free' must be the name of another decision statistic of the ",
           "design.", call. = FALSE)
    }
    d0 <- limit(free, "free")
  }
  mu0 <- design$mean
  mu0[design$tested] <- 0
  rej <- function(mu) {
    sum(vapply(design$paths, function(p) {
      .kin1_path_prob(p, design$corr, mu, list(any = names(p$tests)))[["any"]]
    }, numeric(1)))
  }
  at <- function(cz, dz = NULL) {
    mu <- mu0
    mu[dec] <- c0 - cz
    if (!is.null(dz)) mu[free] <- d0 - dz
    rej(mu)
  }
  if (is.null(free)) return(function(cz) at(cz))
  function(cz) {
    ds <- cz + seq(0, 6, by = 0.25)
    v <- vapply(ds, function(dz) at(cz, dz), numeric(1))
    k <- which.max(v)
    lo <- ds[max(k - 1L, 1L)]
    hi <- ds[min(k + 1L, length(ds))]
    opt <- optimize(function(dz) at(cz, dz), c(lo, hi), maximum = TRUE,
                    tol = 1e-6)
    max(v[k], opt$objective)
  }
}
