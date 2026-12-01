#' Operating Characteristics of a 2-in-1 Design
#'
#' @description
#' Computes the probability of expanding to Phase 3, the probabilities of a
#' positive result through the Phase 2 path and the Phase 3 path, the overall
#' rejection probability (power, or the type I error rate under the null
#' hypothesis) and the expected sample size of a 2-in-1 design.
#'
#' @details
#' With \code{method = "normal"}, the probabilities are
#' \code{P(X < c, Y > w2)} and \code{P(X >= c, Z > w3)} under the bivariate
#' normal distributions of the test statistics (Chen et al., 2018), where
#' \code{c} is the cutpoint and \code{w2}, \code{w3} are the critical
#' values. With \code{method = "simulation"}, they are the proportions in
#' patient-level simulations by \code{\link{simulate_2in1}}.
#'
#' @param design An object created by \code{\link{design_2in1}}.
#' @param theta Optional named numeric vector with elements \code{"x"},
#'   \code{"y"} and \code{"z"} giving effects (on the scale of the
#'   \code{theta} element of each endpoint) that replace those of the
#'   endpoints. Missing elements keep the design values. Used only with
#'   \code{method = "normal"}; for a simulation, change the endpoints
#'   instead. The information is not recomputed, so for a binary endpoint
#'   it stays that of the design proportions.
#' @param method \code{"normal"} (the default) or \code{"simulation"}.
#' @param nsim Number of simulated trials for \code{method = "simulation"}.
#'   The default is 10000.
#' @param seed Optional random seed for \code{method = "simulation"}.
#'
#' @return An object of class \code{oc_2in1}: a list with the elements
#'   \code{prob_expand}, \code{power_phase2}, \code{power_phase3},
#'   \code{power}, \code{expected_n}, \code{method}, \code{mc_se} (Monte
#'   Carlo standard errors of the probabilities for a simulation, otherwise
#'   \code{NULL}) and \code{design}.
#'
#' @references
#' Chen C, Anderson K, Mehrotra DV, Rubin EH, Tse A (2018). A 2-in-1 adaptive
#' phase 2/3 design for expedited oncology drug development. Contemporary
#' Clinical Trials, 64, 238-242. \doi{10.1016/j.cct.2017.09.006}
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(100, 200, 600), cutpoint = 1.5)
#' oc_2in1(des)
#' # Under the null hypothesis
#' oc_2in1(des, theta = c(x = 0, y = 0, z = 0))
#'
#' @export
oc_2in1 <- function(design, theta = NULL, method = c("normal", "simulation"),
                    nsim = 10000, seed = NULL) {
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1().", call. = FALSE)
  }
  method <- match.arg(method)
  if (method == "normal") {
    th <- c(x = design$x$theta, y = design$y$theta, z = design$z$theta)
    if (!is.null(theta)) {
      if (!is.numeric(theta) || is.null(names(theta)) ||
          !all(names(theta) %in% c("x", "y", "z"))) {
        stop("'theta' must be a numeric vector named with x, y and z.",
             call. = FALSE)
      }
      th[names(theta)] <- theta
    }
    res <- .oc_normal(design, th * sqrt(design$info))
    mc_se <- NULL
  } else {
    if (!is.null(theta)) {
      stop("'theta' is used only with method = \"normal\".", call. = FALSE)
    }
    sim <- simulate_2in1(design, nsim = nsim, seed = seed)
    p2 <- mean(!sim$expand & sim$reject)
    p3 <- mean(sim$expand & sim$reject)
    pe <- mean(sim$expand)
    res <- c(prob_expand = pe, power_phase2 = p2, power_phase3 = p3,
             power = p2 + p3,
             expected_n = design$n[2] + pe * (design$n[3] - design$n[2]))
    se <- function(p) sqrt(p * (1 - p) / nsim)
    mc_se <- c(prob_expand = se(pe), power_phase2 = se(p2),
               power_phase3 = se(p3), power = se(p2 + p3))
  }
  structure(c(as.list(res), list(method = method, mc_se = mc_se,
                                 design = design)),
            class = "oc_2in1")
}
