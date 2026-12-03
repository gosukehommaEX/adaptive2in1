#' Sample Size Re-estimation Rule for the Phase 3 Path
#'
#' @description
#' Specifies a rule that re-estimates the sample size of the Phase 3 path of
#' a 2-in-1 design at the interim analysis from the conditional power. The
#' rule is passed to \code{\link{design_2in1}} through its argument
#' \code{ssr}.
#'
#' @details
#' Sample sizes are in the unit of Z (numbers of events for a time-to-event
#' endpoint) and total over the two groups. The final sample size \code{n*}
#' of the Phase 3 path is not rounded; \code{\link{simulate_2in1}} rounds it
#' up to an integer.
#'
#' \strong{Rule \code{"li2024"}} (flexible 2-in-1 design, Li et al., 2024).
#' The statistic \code{z1} of Z on the first \code{n_interim} patients is
#' observed at the interim analysis. With \code{n = n[3]} the planned Phase 3
#' sample size of the design, \code{t = n_interim / n},
#' \code{W = qnorm(1 - alpha) * sqrt(t) + qnorm(power) * sqrt(t * (1 - t))}
#' and \code{alpha} the level of the Phase 3 analysis, the final sample size
#' is \code{n* = n} when \code{z1 >= W}, and otherwise
#' \code{n* = min(n_max, max(n, n_interim + n2*(z1)))} with
#' \code{n2*(z1) = (n_interim / z1^2) * ((qnorm(1 - alpha) * sqrt(n) -
#' z1 * sqrt(n_interim)) / sqrt(n - n_interim) + qnorm(power))^2}, the
#' number of additional patients that gives conditional power \code{power}
#' (equations (1) to (3) of Li et al., 2024). The final analysis uses the
#' conventional statistic of Z on \code{n*} patients (or the weighted
#' statistic with \code{final_test = "chw"} in \code{\link{design_2in1}}).
#' The statistic of X is related to the final statistic of Z only through
#' \code{z1}; their correlation is \code{corr_xz * sqrt(n[3] / n_interim)},
#' where \code{corr_xz} is the correlation of the statistics of X and Z at
#' \code{n[3]} in the design. The type I error rate can exceed the nominal
#' level for low cutpoints; \code{\link{cmin_2in1}} gives the smallest
#' cutpoint above which it does not.
#'
#' \strong{Rule \code{"cui2019"}} (CHW 2-in-1 design, Cui et al., 2019). X,
#' Y and Z are the same endpoint and the final analyses use the weighted
#' statistic \code{sqrt(w) * X + sqrt(1 - w) * Z~} (\code{final_test =
#' "chw"} in \code{\link{design_2in1}}, with weight \code{w}), where
#' \code{Z~} is the statistic of the patients enrolled after the interim
#' analysis. The conditional power of a final sample size \code{m} given
#' X is \code{CP(X, m) = 1 - pnorm((qnorm(1 - alpha) - sqrt(w) * X) /
#' sqrt(1 - w) - X * sqrt((m - n[1]) / n[1]))}. Here \code{n[3]} of the
#' design is the maximum Phase 3 sample size (\code{n_max1} of Cui et al.),
#' and the final sample size is \code{n* = max(n[2], min(m(X), n[3]))} when
#' \code{CP(X, n_switch) > p_switch}, and \code{n* = n[3]} otherwise, where
#' \code{m(X) = n[1] + ((qnorm(1 - alpha) - sqrt(w) * X) / sqrt(1 - w) +
#' qnorm(power))^2 * n[1] / X^2} gives conditional power \code{power}.
#' The expansion criterion \code{CP(X, n[3]) >= p1} of Cui et al. is
#' equivalent to \code{X >= c} with \code{c = (qnorm(1 - alpha) / sqrt(1 -
#' w) - qnorm(1 - p1)) / (sqrt(w / (1 - w)) + sqrt((n[3] - n[1]) /
#' n[1]))}, which is given as the cutpoint of the design.
#'
#' @param rule \code{"li2024"} (the default) or \code{"cui2019"}.
#' @param n_max For rule \code{"li2024"}: the maximum Phase 3 sample size,
#'   at least \code{n[3]} of the design; \code{Inf} means no maximum. Not
#'   used by rule \code{"cui2019"}, for which \code{n[3]} is the maximum.
#' @param n_interim For rule \code{"li2024"}: the sample size of Z at the
#'   interim analysis, smaller than \code{n[3]}. \code{NULL} (the default)
#'   means \code{n[1]}, which is required when X is the same endpoint as Z.
#'   For rule \code{"cui2019"} it must be \code{NULL} (the statistic of X is
#'   used).
#' @param power Target conditional power, a single number in (0, 1). The
#'   default is 0.9.
#' @param p_switch,n_switch For rule \code{"cui2019"}: the re-estimated
#'   sample size is used when the conditional power at \code{n_switch}
#'   exceeds \code{p_switch} (\code{p2} and \code{2 * n_max2} of Cui et
#'   al.); otherwise the final sample size is \code{n[3]}.
#'
#' @return An object of class \code{ssr_2in1}: a list with the elements
#'   \code{rule}, \code{n_max}, \code{n_interim}, \code{power},
#'   \code{p_switch} and \code{n_switch} (\code{NULL} when not used).
#'
#' @references
#' Cui L, Hung HMJ, Wang SJ (2019). Commentary on "Applying CHW method to
#' 2-in-1 design: gain or lose". Journal of Biopharmaceutical Statistics,
#' 29(4), 722-727. \doi{10.1080/10543406.2019.1634088}
#'
#' Li R, Wu L, Liu R, Lin J (2024). Flexible seamless 2-in-1 design with
#' sample size adaptation. Journal of Biopharmaceutical Statistics, 34(6),
#' 1007-1025. \doi{10.1080/10543406.2024.2330211}
#'
#' @examples
#' # Li et al. (2024): 60 of 180 planned OS events at the interim analysis,
#' # at most 330 events
#' ssr_2in1("li2024", n_max = 330, n_interim = 60)
#'
#' # Cui et al. (2019): re-estimated size used when the conditional power
#' # at 270 patients exceeds 0.5
#' ssr_2in1("cui2019", p_switch = 0.5, n_switch = 270)
#'
#' @export
ssr_2in1 <- function(rule = c("li2024", "cui2019"), n_max = NULL,
                     n_interim = NULL, power = 0.9, p_switch = NULL,
                     n_switch = NULL) {
  rule <- match.arg(rule)
  if (!is.numeric(power) || length(power) != 1L || !is.finite(power) ||
      power <= 0 || power >= 1) {
    stop("'power' must be a single number in (0, 1).", call. = FALSE)
  }
  positive <- function(v) {
    is.numeric(v) && length(v) == 1L && !is.na(v) && v > 0
  }
  if (rule == "li2024") {
    if (!positive(n_max)) {
      stop("Rule \"li2024\" needs 'n_max', a single positive number ",
           "(Inf for no maximum).", call. = FALSE)
    }
    if (!is.null(n_interim) &&
        (!positive(n_interim) || !is.finite(n_interim))) {
      stop("'n_interim' must be NULL or a single positive number.",
           call. = FALSE)
    }
    if (!is.null(p_switch) || !is.null(n_switch)) {
      stop("'p_switch' and 'n_switch' are used only with rule ",
           "\"cui2019\".", call. = FALSE)
    }
  } else {
    if (!is.null(n_max) || !is.null(n_interim)) {
      stop("Rule \"cui2019\" does not use 'n_max' or 'n_interim': n[3] of ",
           "the design is the maximum and X is the interim statistic.",
           call. = FALSE)
    }
    if (!is.numeric(p_switch) || length(p_switch) != 1L ||
        !is.finite(p_switch) || p_switch <= 0 || p_switch >= 1) {
      stop("Rule \"cui2019\" needs 'p_switch', a single number in (0, 1).",
           call. = FALSE)
    }
    if (!positive(n_switch) || !is.finite(n_switch)) {
      stop("Rule \"cui2019\" needs 'n_switch', a single positive number.",
           call. = FALSE)
    }
  }
  structure(list(rule = rule, n_max = n_max, n_interim = n_interim,
                 power = power, p_switch = p_switch, n_switch = n_switch),
            class = "ssr_2in1")
}
