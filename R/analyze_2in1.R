#' Final Analysis of a 2-in-1 Trial
#'
#' @description
#' Applies the decision rule and the final test of a 2-in-1 design to the
#' observed test statistics.
#'
#' @details
#' With sample size re-estimation (\code{\link{ssr_2in1}}), the final sample
#' size of the Phase 3 path is computed from the interim statistic: the
#' statistic of Z on \code{n_interim} patients (\code{z_interim}) for rule
#' \code{"li2024"}, or \code{z_x} for rule \code{"cui2019"}.
#'
#' With the weighted (CHW) test, \code{z_final} is still the conventional
#' statistic of all patients of the path. The statistic of the patients
#' enrolled after the interim analysis is recovered as \code{V = (z_final *
#' sqrt(n_final) - U * sqrt(n_u)) / sqrt(n_final - n_u)}, where \code{U} is
#' the interim statistic of the final endpoint on \code{n_u} patients
#' (\code{z_x} on \code{n[1]}, or \code{z_interim} on \code{n_interim} with
#' rule \code{"li2024"}), and the test uses \code{sqrt(w) * U + sqrt(1 - w)
#' * V}. This assumes that the information is proportional to the sample
#' size (the number of events for a time-to-event endpoint).
#'
#' For a design created by \code{\link{design_kin1}}, the path is the one
#' whose region contains the observed decision statistics (\code{z_x}),
#' and each observed test statistic of the path (\code{z_final}) is
#' compared with its boundary; a hypothesis is rejected when at least one of
#' its statistics exceeds its boundary. With a graph (argument \code{graph}
#' of \code{\link{design_kin1}}), all test statistics of the path must be
#' given, and the hypotheses are tested by the sequentially rejective
#' procedure of the graph with the p-values \code{1 - pnorm(z_final)} (1
#' for the hypotheses not tested on the path); the boundary of a rejected
#' hypothesis is then \code{qnorm(1 - w_j(I) * alpha)} with its weight
#' \code{w_j(I)} in the set \code{I} of hypotheses not yet rejected at its
#' step, and that of the others is the one of the final set.
#'
#' @param design An object created by \code{\link{design_2in1}} or
#'   \code{\link{design_kin1}}.
#' @param z_x Observed statistic of X at the interim analysis. For a design
#'   created by \code{\link{design_kin1}}, a numeric vector of the observed
#'   decision statistics, named by them.
#' @param z_final Observed statistic of the final analysis of the path taken:
#'   Y at the Phase 2 analysis if \code{z_x} is below the cutpoint,
#'   otherwise Z at the Phase 3 analysis. \code{NULL} (the default) returns
#'   only the interim decision. For a design created by
#'   \code{\link{design_kin1}}, a numeric vector of observed test
#'   statistics of the path taken, named by them; statistics not given (for
#'   example analyses not yet done) are \code{NA} (not allowed with a
#'   graph).
#' @param z_interim Observed statistic of Z on the \code{n_interim} patients
#'   of rule \code{"li2024"} of sample size re-estimation. \code{NULL} (the
#'   default) means \code{z_x}, which is allowed only when X is the same
#'   endpoint as Z. Not used otherwise.
#' @param n_final Sample size of the final analysis actually reached, used
#'   for the weighted test. \code{NULL} (the default) means the planned or
#'   re-estimated sample size. \code{z_interim} and \code{n_final} are not
#'   used with a design created by \code{\link{design_kin1}}.
#'
#' @return An object of class \code{analysis_2in1}: a list with the elements
#'   \code{path} (\code{"phase2"} or \code{"phase3"}), \code{z_x},
#'   \code{cutpoint_z}, \code{z_final}, \code{critical} (the critical value
#'   of the path), \code{p_value} (the one-sided p-value of the final
#'   analysis), \code{reject} (logical, \code{NA} without \code{z_final}),
#'   \code{statistic} (the statistic compared with the critical value: the
#'   weighted statistic with the CHW test, otherwise \code{z_final}),
#'   \code{n_final} (the planned or re-estimated final sample size of the
#'   path, or the value given) and \code{weighted} (logical: whether the
#'   path uses the weighted statistic).
#'
#'   For a design created by \code{\link{design_kin1}}, an object of class
#'   \code{analysis_kin1}: a list with the elements \code{path} (the name of
#'   the path taken, \code{NA} if none), \code{z_x}, \code{tests} (a data
#'   frame with the columns \code{statistic}, \code{hypothesis},
#'   \code{boundary}, \code{z} and \code{reject}, or \code{NULL} when no
#'   path is taken), \code{reject} (\code{TRUE} when a hypothesis is
#'   rejected, \code{FALSE} when all statistics are given and none exceeds
#'   its boundary, otherwise \code{NA}), \code{rejected} (the rejected
#'   hypotheses) and \code{graph} (the graph of the design, or
#'   \code{NULL}).
#'
#' @examples
#' des <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                    n = c(100, 200, 600), cutpoint = 1.5)
#' analyze_2in1(des, z_x = 1.8, z_final = 2.4)
#'
#' # Re-estimated sample size (Cui et al., 2019)
#' des_c <- design_2in1(y = endpoint_continuous(delta = 0.3),
#'                      n = c(160, 200, 1050), cutpoint = 0.794,
#'                      final_test = "chw", chw_weight = 0.6,
#'                      ssr = ssr_2in1("cui2019", p_switch = 0.5,
#'                                     n_switch = 270))
#' analyze_2in1(des_c, z_x = 2)$n_final
#'
#' # General design with a group sequential Phase 3 path
#' R <- corr_2in1(stats = data.frame(name = c("X", "Y", "Z1", "Z2"),
#'                                   endpoint = "A",
#'                                   info = c(100, 200, 300, 400)))
#' d <- design_kin1(corr = R, paths = list(
#'   phase2 = path_kin1(region = list(X = c(-Inf, 0.5)),
#'                      tests = c(Y = qnorm(0.975))),
#'   phase3 = path_kin1(region = list(X = c(0.5, Inf)),
#'                      tests = c(Z1 = 2.34, Z2 = 2.01))))
#' analyze_2in1(d, z_x = c(X = 1.1), z_final = c(Z1 = 2.1))
#'
#' @importFrom stats pnorm
#' @export
analyze_2in1 <- function(design, z_x, z_final = NULL, z_interim = NULL,
                         n_final = NULL) {
  if (inherits(design, "design_kin1")) {
    if (!is.null(z_interim) || !is.null(n_final)) {
      stop("'z_interim' and 'n_final' are not used with a design created ",
           "by design_kin1().", call. = FALSE)
    }
    return(.analyze_kin1(design, z_x, z_final))
  }
  if (!inherits(design, "design_2in1")) {
    stop("'design' must be created by design_2in1() or design_kin1().",
         call. = FALSE)
  }
  if (!is.numeric(z_x) || length(z_x) != 1L || !is.finite(z_x)) {
    stop("'z_x' must be a single finite number.", call. = FALSE)
  }
  if (!is.null(z_final) && (!is.numeric(z_final) || length(z_final) != 1L ||
                            !is.finite(z_final))) {
    stop("'z_final' must be NULL or a single finite number.", call. = FALSE)
  }
  single <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!is.null(z_interim) && !single(z_interim)) {
    stop("'z_interim' must be NULL or a single finite number.",
         call. = FALSE)
  }
  expand <- z_x >= design$cutpoint_z
  path <- if (expand) "phase3" else "phase2"
  critical <- design$crit[if (expand) 2L else 1L]
  n <- design$n
  s <- design$ssr
  li <- !is.null(s) && s$rule == "li2024"
  # Interim statistic of the final endpoint of the Phase 3 path
  u3 <- z_x
  if (li && expand) {
    if (is.null(z_interim)) {
      if (!design$same[["xz"]]) {
        stop("Give 'z_interim', the statistic of Z on n_interim patients.",
             call. = FALSE)
      }
    } else {
      u3 <- z_interim
    }
  }
  n_plan <- if (!expand) n[2] else if (is.null(s)) n[3] else
    .n_star(design, u3)
  if (is.null(n_final)) {
    n_final <- n_plan
  } else if (!single(n_final) || n_final <= 0) {
    stop("'n_final' must be NULL or a single positive number.",
         call. = FALSE)
  }
  weighted <- identical(design$final_test, "chw") &&
    (expand || isTRUE(design$chw_phase2))
  statistic <- NA_real_
  if (!is.null(z_final)) {
    statistic <- z_final
    if (weighted) {
      u <- if (expand) u3 else z_x
      n_u <- if (expand && li) s$n_interim else n[1]
      if (n_final <= n_u) {
        stop("'n_final' must be larger than the interim sample size.",
             call. = FALSE)
      }
      v <- (z_final * sqrt(n_final) - u * sqrt(n_u)) / sqrt(n_final - n_u)
      w <- design$chw_weight
      statistic <- sqrt(w) * u + sqrt(1 - w) * v
    }
  }
  p_value <- if (is.null(z_final)) NA_real_ else
    pnorm(statistic, lower.tail = FALSE)
  reject <- if (is.null(z_final)) NA else statistic > critical
  structure(list(path = path, z_x = z_x, cutpoint_z = design$cutpoint_z,
                 z_final = if (is.null(z_final)) NA_real_ else z_final,
                 critical = critical, p_value = p_value, reject = reject,
                 statistic = statistic, n_final = n_final,
                 weighted = weighted),
            class = "analysis_2in1")
}
