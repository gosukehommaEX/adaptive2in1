#' Specify a 2-in-1 Adaptive Design
#'
#' @description
#' Specifies a two-group 2-in-1 adaptive design (Chen et al., 2018). An
#' interim analysis of the endpoint X is made on the first \code{n[1]}
#' patients. If the test statistic of X is below the cutpoint, the trial stays
#' a Phase 2 trial and the endpoint Y is tested on \code{n[2]} patients;
#' otherwise it is expanded to a Phase 3 trial and the endpoint Z is tested on
#' \code{n[3]} patients. All patients enrolled before the decision are used in
#' the final analysis. Each final analysis is a one-sided test at its full
#' level.
#'
#' @details
#' The three test statistics are treated as jointly normal. Their means are
#' \code{theta * sqrt(I)}, where \code{I} is the information of the endpoint
#' at the corresponding sample size. The correlation between the statistics
#' of X and Y (and of X and Z) is obtained as follows, unless it is given in
#' \code{stat_corr}:
#' \itemize{
#'   \item When X is the same endpoint as Y, the patients of the interim
#'     analysis are nested in those of the final analysis and the correlation
#'     is \code{sqrt(n[1] / n[2])}.
#'   \item When X is a different endpoint, the correlation is
#'     \code{r * sqrt(n[1] / n[2])}, where \code{r} is the patient-level
#'     correlation between the two endpoints given in \code{endpoint_corr}.
#'     This requires both endpoints to be continuous or binary; when a
#'     time-to-event endpoint is involved, give the correlation of the test
#'     statistics in \code{stat_corr}.
#' }
#' The same rules apply to X and Z with \code{n[3]}. The overall type I error
#' rate does not exceed the nominal level when the correlation of X with Y is
#' not smaller than that with Z (Chen et al., 2018).
#'
#' With \code{final_test = "chw"}, a final analysis uses the weighted
#' statistic of Cui, Hung and Wang (1999), \code{sqrt(w) * U + sqrt(1 - w) *
#' V}, instead of the conventional statistic, where \code{w} is
#' \code{chw_weight}, \code{U} is the statistic of the final endpoint at the
#' interim analysis and \code{V} is the statistic of the patients enrolled
#' after it (Bai and Deng, 2019). Without sample size re-estimation, X, Y and
#' Z must be the same endpoint and \code{U} is X. With the default weight
#' \code{n[1] / n[2]}, the weighted statistic of the Phase 2 path equals the
#' conventional statistic, and the overall type I error rate equals the
#' level when the two levels are the same. With \code{ssr} (see
#' \code{\link{ssr_2in1}}), the Phase 3 sample size is re-estimated at the
#' interim analysis; with rule \code{"li2024"} and \code{final_test =
#' "chw"}, \code{U} of the Phase 3 path is the statistic of Z on
#' \code{n_interim} patients, and the Phase 2 path uses the weighted
#' statistic only when Y is the same endpoint as X.
#'
#' @param y Endpoint of the Phase 2 final analysis, an object created by
#'   \code{\link{endpoint_continuous}}, \code{\link{endpoint_binary}} or
#'   \code{\link{endpoint_tte}}.
#' @param n Numeric vector of length 3: the total sample sizes (both groups)
#'   at the interim analysis, at the Phase 2 final analysis and at the Phase 3
#'   final analysis, with \code{n[2] < n[3]} (and \code{n[1] <= n[2]} when
#'   X is the same endpoint as Y). For a time-to-event endpoint these are
#'   numbers of events; \code{n[1]} is counted in the unit of X.
#' @param cutpoint Cutpoint of the interim decision: the trial is expanded to
#'   Phase 3 when the statistic of X is at least \code{cutpoint}.
#' @param x Endpoint of the interim analysis. \code{NULL} (the default) means
#'   the same endpoint as \code{y}.
#' @param z Endpoint of the Phase 3 final analysis. \code{NULL} (the default)
#'   means the same endpoint as \code{y}.
#' @param alpha One-sided significance level of the final analyses: a single
#'   number used for both, or a vector of length 2 for the Phase 2 and the
#'   Phase 3 analyses. The default is 0.025.
#' @param allocation Proportion of patients allocated to the treatment group.
#'   The default is 0.5.
#' @param endpoint_corr Named numeric vector of patient-level correlations
#'   between endpoints, with names \code{"xy"} and \code{"xz"}. Used only for
#'   pairs of different endpoints whose correlation is not in
#'   \code{stat_corr}. When \code{z} is \code{NULL} and \code{"xz"} is not
#'   given, the value of \code{"xy"} is used.
#' @param stat_corr Named numeric vector of correlations between the test
#'   statistics, with names \code{"xy"} and \code{"xz"}. Values given here
#'   override the automatic calculation.
#' @param cutpoint_scale Scale of \code{cutpoint}: \code{"z"} (the default)
#'   for the standardized test statistic of X, or \code{"effect"} for the
#'   effect estimate of X (the difference in means or proportions, or the
#'   negative log hazard ratio).
#' @param final_test Statistic of the final analyses: \code{"standard"} (the
#'   default) for the conventional statistic on all patients, or
#'   \code{"chw"} for the weighted statistic (see Details).
#' @param chw_weight Weight \code{w} of the interim statistic in the weighted
#'   statistic, a single number in (0, 1). Used only with
#'   \code{final_test = "chw"}. \code{NULL} (the default) means
#'   \code{n[1] / n[2]}, or \code{n_interim / n[3]} with rule
#'   \code{"li2024"} of \code{ssr}.
#' @param ssr Sample size re-estimation rule of the Phase 3 path, an object
#'   created by \code{\link{ssr_2in1}}, or \code{NULL} (the default) for a
#'   fixed Phase 3 sample size \code{n[3]}.
#'
#' @return An object of class \code{design_2in1}: a list with the elements
#'   \code{x}, \code{y}, \code{z} (the endpoints), \code{n},
#'   \code{alpha} (length 2), \code{crit} (the critical values of the two
#'   final analyses), \code{allocation}, \code{cutpoint_z} (the cutpoint on
#'   the standardized scale), \code{cutpoint_effect} (the cutpoint on the
#'   effect scale), \code{info} (a named vector of the informations of X at
#'   \code{n[1]}, Y at \code{n[2]} and Z at \code{n[3]}), \code{mean} (the
#'   means of the three statistics), \code{corr} (the correlations of the
#'   statistics of X with those of Y and Z), \code{r} (the patient-level
#'   correlations used, \code{NA} when not applicable), \code{same} (logical
#'   flags \code{xy}, \code{xz} and \code{yz} for identical endpoints),
#'   \code{final_test}, \code{chw_weight} (\code{NA} for the standard
#'   test), \code{chw_phase2} (logical: whether the Phase 2 path uses the
#'   weighted statistic), \code{ssr} (the rule of \code{\link{ssr_2in1}}
#'   with \code{n_interim} filled in and the correlation \code{corr_xz1} of
#'   X with the interim statistic of Z added, or \code{NULL}) and
#'   \code{args} (the arguments, used to rebuild the design). With the
#'   weighted statistic, \code{mean} and \code{corr} refer to the weighted
#'   statistics of the final analyses at the planned sample sizes.
#'
#' @references
#' Chen C, Anderson K, Mehrotra DV, Rubin EH, Tse A (2018). A 2-in-1 adaptive
#' phase 2/3 design for expedited oncology drug development. Contemporary
#' Clinical Trials, 64, 238-242. \doi{10.1016/j.cct.2017.09.006}
#'
#' Bai X, Deng Q (2019). Applying CHW method to 2-in-1 design: gain or lose?
#' Journal of Biopharmaceutical Statistics, 29(4), 714-721.
#' \doi{10.1080/10543406.2019.1633656}
#'
#' Cui L, Hung HMJ, Wang SJ (1999). Modification of sample size in group
#' sequential clinical trials. Biometrics, 55(3), 853-857.
#' \doi{10.1111/j.0006-341X.1999.00853.x}
#'
#' @examples
#' # Same continuous endpoint at all three analyses
#' design_2in1(y = endpoint_continuous(delta = 0.3), n = c(100, 200, 600),
#'             cutpoint = 1.5)
#'
#' # Binary interim endpoint and continuous final endpoint
#' design_2in1(y = endpoint_continuous(delta = 0.3),
#'             x = endpoint_binary(p_trt = 0.45, p_ctl = 0.3),
#'             n = c(100, 200, 600), cutpoint = 1.5,
#'             endpoint_corr = c(xy = 0.5))
#'
#' # Weighted (CHW) final test (Bai and Deng, 2019)
#' design_2in1(y = endpoint_continuous(delta = 0.3), n = c(100, 200, 600),
#'             cutpoint = 1.5, final_test = "chw")
#'
#' # Sample size re-estimation of the Phase 3 path (Li et al., 2024)
#' design_2in1(y = endpoint_tte(hr = 0.55), z = endpoint_tte(hr = 0.617),
#'             x = endpoint_binary(p_trt = 0.25, p_ctl = 0.1),
#'             n = c(120, 118, 180), cutpoint = 2.206,
#'             stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(60 / 180)),
#'             ssr = ssr_2in1("li2024", n_max = 330, n_interim = 60))
#'
#' @importFrom stats qnorm
#' @export
design_2in1 <- function(y, n, cutpoint, x = NULL, z = NULL, alpha = 0.025,
                        allocation = 0.5, endpoint_corr = NULL,
                        stat_corr = NULL, cutpoint_scale = c("z", "effect"),
                        final_test = c("standard", "chw"), chw_weight = NULL,
                        ssr = NULL) {
  args <- list(y = y, n = n, cutpoint = cutpoint, x = x, z = z,
               alpha = alpha, allocation = allocation,
               endpoint_corr = endpoint_corr, stat_corr = stat_corr,
               cutpoint_scale = cutpoint_scale, final_test = final_test,
               chw_weight = chw_weight, ssr = ssr)
  cutpoint_scale <- match.arg(cutpoint_scale)
  final_test <- match.arg(final_test)
  if (!inherits(y, "endpoint_2in1")) {
    stop("'y' must be an endpoint created by an endpoint_*() function.",
         call. = FALSE)
  }
  if (!is.null(x) && !inherits(x, "endpoint_2in1")) {
    stop("'x' must be NULL or an endpoint.", call. = FALSE)
  }
  if (!is.null(z) && !inherits(z, "endpoint_2in1")) {
    stop("'z' must be NULL or an endpoint.", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 3L || any(!is.finite(n)) ||
      any(n <= 0) || n[2] >= n[3] || (is.null(x) && n[1] > n[2])) {
    stop("'n' must be a vector of 3 positive numbers with n[2] < n[3] ",
         "(and n[1] <= n[2] when X is the same endpoint as Y).",
         call. = FALSE)
  }
  if (!is.numeric(cutpoint) || length(cutpoint) != 1L || is.na(cutpoint)) {
    stop("'cutpoint' must be a single number.", call. = FALSE)
  }
  if (!is.numeric(alpha) || !(length(alpha) %in% 1:2) || any(alpha <= 0) ||
      any(alpha >= 0.5)) {
    stop("'alpha' must be one or two numbers in (0, 0.5).", call. = FALSE)
  }
  if (!is.numeric(allocation) || length(allocation) != 1L ||
      allocation <= 0 || allocation >= 1) {
    stop("'allocation' must be a single number in (0, 1).", call. = FALSE)
  }
  alpha <- rep_len(alpha, 2L)
  same <- c(xy = is.null(x), xz = is.null(x) && is.null(z), yz = is.null(z))
  x_ep <- if (is.null(x)) y else x
  z_ep <- if (is.null(z)) y else z
  info <- c(x = .info(x_ep, n[1], allocation),
            y = .info(y, n[2], allocation),
            z = .info(z_ep, n[3], allocation))
  means <- c(x = x_ep$theta, y = y$theta, z = z_ep$theta) * sqrt(info)

  # Patient-level correlations of X with the final endpoints
  get_val <- function(v, name) {
    if (!is.null(v) && name %in% names(v)) unname(v[[name]]) else NA_real_
  }
  r <- c(xy = if (same[["xy"]]) 1 else get_val(endpoint_corr, "xy"),
         xz = if (same[["xz"]]) 1 else get_val(endpoint_corr, "xz"))
  if (!same[["xz"]] && is.na(r[["xz"]]) && same[["yz"]]) {
    r[["xz"]] <- r[["xy"]]
  }
  if (any(abs(r[!is.na(r)]) > 1)) {
    stop("Correlations in 'endpoint_corr' must be in [-1, 1].", call. = FALSE)
  }

  # Correlations of the test statistics
  stat_rho <- function(pair, k) {
    given <- get_val(stat_corr, pair)
    if (!is.na(given)) {
      if (abs(given) > 1) {
        stop("Correlations in 'stat_corr' must be in [-1, 1].", call. = FALSE)
      }
      return(given)
    }
    other <- if (pair == "xy") y else z_ep
    if (!same[[pair]] && (x_ep$type == "tte" || other$type == "tte")) {
      stop(sprintf(paste0("Give the correlation of the test statistics of ",
                          "X and %s in 'stat_corr' when a time-to-event ",
                          "endpoint is involved."),
                   toupper(substr(pair, 2, 2))), call. = FALSE)
    }
    if (is.na(r[[pair]])) {
      stop(sprintf("Give endpoint_corr[\"%s\"] or stat_corr[\"%s\"].",
                   pair, pair), call. = FALSE)
    }
    if (n[1] > n[k]) {
      stop(sprintf("Give stat_corr[\"%s\"] when n[1] > n[%d].", pair, k),
           call. = FALSE)
    }
    r[[pair]] * sqrt(n[1] / n[k])
  }
  corr <- c(xy = stat_rho("xy", 2L), xz = stat_rho("xz", 3L))

  if (cutpoint_scale == "z") {
    cutpoint_z <- cutpoint
    cutpoint_effect <- cutpoint / sqrt(info[["x"]])
  } else {
    cutpoint_effect <- cutpoint
    cutpoint_z <- cutpoint * sqrt(info[["x"]])
  }
  ext <- .design_extension(n, same, info, corr, final_test, chw_weight, ssr)
  des <- structure(list(x = x_ep, y = y, z = z_ep, n = n, alpha = alpha,
                        crit = qnorm(1 - alpha), allocation = allocation,
                        cutpoint_z = cutpoint_z,
                        cutpoint_effect = cutpoint_effect, info = info,
                        mean = means, corr = ext$corr, r = r, same = same,
                        final_test = final_test, chw_weight = ext$chw_weight,
                        chw_phase2 = ext$chw_phase2, ssr = ext$ssr,
                        args = args),
                   class = "design_2in1")
  des$mean <- .final_means(des, c(x = x_ep$theta, y = y$theta,
                                  z = z_ep$theta))
  des
}
