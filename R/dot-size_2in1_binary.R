#' Maximum Sample Size of a 2-in-1 Design for Binary Endpoints
#'
#' @description
#' Internal function ported from \code{sample.size.2in1.binary()} of the
#' adaptive2in1binary package, for one test. Finds the smallest maximum
#' sample size of group 2 (control group) at or above the starting value
#' that gives the target overall power, computed exactly by
#' \code{.power_2in1_binary()} (Homma and Yoshida, 2026, formula (7) and the
#' algorithm that follows it).
#'
#' @details
#' For a maximum sample size \code{N2} of group 2, the stage sizes are
#' \code{N21 = ceiling(pi1 * N2)}, \code{N11 = ceiling(r * N21)},
#' \code{N22 = ceiling(pi2 * N2)}, \code{N12 = ceiling(r * N22)},
#' \code{N23 = N2 - N21} and \code{N13 = ceiling(r * N2) - N11}. The search
#' starts from the sample size of group 2 of the traditional design for the
#' same test with the level \code{min(alpha2, alpha3)}, as suggested by Homma
#' and Yoshida (2026), and adds one patient of group 2 at a time.
#' adaptive2in1binary runs the five tests together and starts from the
#' smallest of their traditional sample sizes.
#'
#' @param p1 Response probability of group 1 (treatment group).
#' @param p2 Response probability of group 2 (control group).
#' @param r Allocation ratio (group 1 : group 2 = r : 1).
#' @param pi1 Ratio of the stage 1 sample size to the maximum sample size.
#' @param pi2 Ratio of the stage 2 sample size (added in the Phase 2 part)
#'   to the maximum sample size.
#' @param cutpoint Cutpoint of the observed risk difference at stage 1.
#' @param alpha2 One-sided level of significance of the Phase 2 analysis.
#' @param alpha3 One-sided level of significance of the Phase 3 analysis.
#' @param tar.power Target power.
#' @param Test Test name, as in \code{.rr_binary()}.
#' @param N2.max Largest maximum sample size of group 2 searched.
#'
#' @return A named numeric vector with the maximum sample sizes \code{N1},
#'   \code{N2} and \code{N}, the stage sizes \code{N11}, \code{N21},
#'   \code{N12}, \code{N22}, \code{N13} and \code{N23}, the results of
#'   \code{.power_2in1_binary()} (\code{Go.prob}, \code{Power.2},
#'   \code{Power.3}, \code{Power.Total} and \code{ESS}), and the sample sizes
#'   of the traditional design \code{N1.trad}, \code{N2.trad} and
#'   \code{N.trad}.
#'
#' @keywords internal
#' @noRd
.size_2in1_binary <- function(p1, p2, r, pi1, pi2, cutpoint, alpha2, alpha3,
                              tar.power, Test, N2.max = Inf) {
  # Step 0: sample size calculation for a traditional design of a phase 3
  # trial ensuring power = tar.power
  info.trad <- .size_binary(p1, p2, r, min(c(alpha2, alpha3)), tar.power,
                            Test, N2.max)
  # Power for a 2-in-1 adaptive phase 2/3 design given the maximum sample
  # size of group 2. A small tolerance keeps ceiling() from rounding up a
  # product such as pi1 * N2 that is a whole number up to rounding error.
  power.2in1 <- function(N2) {
    N1 <- ceiling(r * N2)
    N21 <- ceiling(pi1 * N2 - 1e-8)
    N11 <- ceiling(r * N21)
    N22 <- ceiling(pi2 * N2 - 1e-8)
    N12 <- ceiling(r * N22)
    N23 <- N2 - N21
    N13 <- N1 - N11
    c(N1 = N1, N2 = N2, N = N1 + N2, N11 = N11, N21 = N21, N12 = N12,
      N22 = N22, N13 = N13, N23 = N23,
      .power_2in1_binary(p1, p2, N11, N21, N12, N22, N13, N23, cutpoint,
                         alpha2, alpha3, Test)[1, ])
  }
  # Step 1: power calculation given the initial sample size
  N2 <- info.trad[["N2"]]
  info.2in1 <- power.2in1(N2)
  # Step 2: sample size will be increased until calculated power satisfying
  # the target power
  while (info.2in1[["Power.Total"]] < tar.power) {
    N2 <- N2 + 1
    if (N2 > N2.max) {
      stop("The target power is not reached within 'max_factor'.",
           call. = FALSE)
    }
    info.2in1 <- power.2in1(N2)
  }
  # Return result
  c(info.2in1, N1.trad = info.trad[["N1"]], N2.trad = info.trad[["N2"]],
    N.trad = info.trad[["N"]])
}
