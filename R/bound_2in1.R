#' Group Sequential Boundaries
#'
#' @description
#' Computes one-sided efficacy boundaries (on the z scale) of a group
#' sequential test from an alpha-spending function, for the paths of a
#' design created by \code{\link{design_kin1}}.
#'
#' @details
#' The boundaries are computed by \code{gsDesign::gsDesign()} with
#' \code{test.type = 1} and the information fractions \code{info /
#' max(info)}, with the finest grid of its numerical integration
#' (\code{r = 80}) and the tolerance \code{tol = 1e-10} in place of its
#' defaults (\code{r = 18}, \code{tol = 1e-6}), with which a boundary can
#' be off by about 1e-6. The spending functions are the Lan-DeMets
#' approximations to the O'Brien-Fleming (\code{"obf"},
#' \code{gsDesign::sfLDOF}) and Pocock
#' (\code{"pocock"}, \code{gsDesign::sfLDPocock}) boundaries and the
#' Hwang-Shih-DeCani family (\code{"hsd"}, \code{gsDesign::sfHSD} with
#' parameter \code{gamma}). A numeric \code{spending} gives the cumulative
#' alpha spent at each analysis (\code{gsDesign::sfPoints}); an analysis at
#' which no alpha is spent gets the boundary \code{Inf} and is left out of
#' the computation of the other boundaries. With a single analysis the
#' boundary is \code{qnorm(1 - alpha)}.
#'
#' @param info Increasing positive numbers: the information (number of
#'   patients or events) at each analysis.
#' @param alpha One-sided level, a single number in (0, 0.5). The default is
#'   0.025.
#' @param spending \code{"obf"} (the default), \code{"pocock"}, \code{"hsd"},
#'   or a numeric vector of the cumulative alpha spent at each analysis
#'   (nondecreasing, ending at \code{alpha}).
#' @param gamma Parameter of the Hwang-Shih-DeCani spending function. The
#'   default is -4.
#'
#' @return A numeric vector of boundaries, one per analysis.
#'
#' @references
#' Lan KKG, DeMets DL (1983). Discrete sequential boundaries for clinical
#' trials. Biometrika, 70(3), 659-663. \doi{10.1093/biomet/70.3.659}
#'
#' @examples
#' # O'Brien-Fleming type boundaries at half and full information
#' bound_2in1(info = c(100, 200))
#'
#' # Cumulative alpha of 0.01 and 0.025 (Zhang et al., 2024)
#' bound_2in1(info = c(300, 400), spending = c(0.01, 0.025))
#'
#' @importFrom gsDesign gsDesign sfLDOF sfLDPocock sfHSD sfPoints
#' @importFrom stats qnorm
#' @export
bound_2in1 <- function(info, alpha = 0.025,
                       spending = c("obf", "pocock", "hsd"), gamma = -4) {
  if (!is.numeric(info) || length(info) < 1L || anyNA(info) ||
      any(!is.finite(info)) || any(info <= 0) || any(diff(info) <= 0)) {
    stop("'info' must be increasing positive numbers.", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 0.5) {
    stop("'alpha' must be a single number in (0, 0.5).", call. = FALSE)
  }
  k <- length(info)
  if (is.numeric(spending)) {
    inc <- diff(c(0, spending))
    if (length(spending) != k || anyNA(spending) || any(inc < 0) ||
        abs(spending[k] - alpha) > 1e-12) {
      stop("A numeric 'spending' must give the cumulative alpha at each ",
           "analysis: nondecreasing and ending at 'alpha'.", call. = FALSE)
    }
    out <- rep(Inf, k)
    pos <- which(inc > 0)
    if (length(pos) == 1L) {
      out[pos] <- qnorm(1 - alpha)
    } else {
      out[pos] <- gsDesign::gsDesign(
        k = length(pos), test.type = 1, alpha = alpha,
        timing = info[pos] / info[max(pos)], sfu = gsDesign::sfPoints,
        sfupar = c(spending[pos[-length(pos)]] / alpha, 1),
        tol = 1e-10, r = 80)$upper$bound
    }
    return(out)
  }
  if (!is.character(spending)) {
    stop("'spending' must be \"obf\", \"pocock\", \"hsd\" or a numeric ",
         "vector.", call. = FALSE)
  }
  spending <- match.arg(spending)
  if (spending == "hsd" && (!is.numeric(gamma) || length(gamma) != 1L ||
                            !is.finite(gamma))) {
    stop("'gamma' must be a single finite number.", call. = FALSE)
  }
  if (k == 1L) return(qnorm(1 - alpha))
  sf <- switch(spending, obf = gsDesign::sfLDOF,
               pocock = gsDesign::sfLDPocock, hsd = gsDesign::sfHSD)
  par <- switch(spending, obf = 1, pocock = 0, hsd = gamma)
  gsDesign::gsDesign(k = k, test.type = 1, alpha = alpha,
                     timing = info / info[k], sfu = sf,
                     sfupar = par, tol = 1e-10, r = 80)$upper$bound
}
