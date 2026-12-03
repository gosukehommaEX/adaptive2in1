#' Paths of a Design With Subgroup Enrichment
#'
#' @description
#' Creates the four paths of a 2-in-1 design with biomarker-driven subgroup
#' enrichment (Wu and Lin, 2024; Tian et al., 2025). The trial starts in the
#' full population; at the interim analysis the decision statistic of the
#' full population (\code{XF}) is compared with \code{cutpoint} and that of
#' the subgroup (\code{XS}) with \code{cutpoint_sub}. The paths are given to
#' \code{\link{design_kin1}}.
#'
#' @details
#' With \code{c = cutpoint} and \code{cutpoint_sub = c(d1, d2)}, the paths
#' are
#' \itemize{
#'   \item \code{phase2_full}: \code{XF < c} and \code{XS < d1} (Phase 2 in
#'     the full population);
#'   \item \code{phase2_sub}: \code{XF < c} and \code{XS >= d1} (Phase 2 in
#'     the subgroup);
#'   \item \code{phase3_full}: \code{XF >= c} and \code{XS < d2} (Phase 3 in
#'     the full population);
#'   \item \code{phase3_sub}: \code{XF >= c} and \code{XS >= d2} (Phase 3 in
#'     the subgroup).
#' }
#' A single \code{cutpoint_sub = d} gives \code{d1 = d2 = d} (Wu and Lin,
#' 2024, Figure 1(a)). \code{d1 = Inf} removes the Phase 2 path in the
#' subgroup (Figure 1(b)) and \code{d2 = Inf} the Phase 3 path in the
#' subgroup (Figure 1(c)); \code{tests} and \code{n} then need no element
#' for the removed path.
#'
#' The correlations of the statistics are given to
#' \code{\link{design_kin1}}. With the subgroup a fraction \code{tau} of the
#' patients, \code{t} the information fraction of the interim analysis
#' within Phase 3 and patient-level correlations \code{rho_XY} and
#' \code{rho_XZ}, Wu and Lin (2024, equations (2) to (4)) give
#' \code{corr(XS, XF) = sqrt(tau)}, \code{corr(XS, YS) = rho_XY},
#' \code{corr(XS, YF) = corr(XF, YS) = sqrt(tau) rho_XY},
#' \code{corr(XS, ZS) = rho_XZ sqrt(t)} and
#' \code{corr(XS, ZF) = corr(XF, ZS) = rho_XZ sqrt(tau t)}.
#' \code{\link{corr_2in1}} gives all of them from the numbers of patients,
#' except \code{corr(XF, ZS)}: the interim patients of the full population
#' and the Phase 3 patients of the subgroup are not nested, so this
#' correlation is given with \code{given} (see the examples).
#'
#' @param cutpoint Finite cutpoint of the decision statistic of the full
#'   population.
#' @param cutpoint_sub Cutpoint of the decision statistic of the subgroup: a
#'   single number, or two numbers \code{c(d1, d2)} used when the statistic
#'   of the full population is below and at or above \code{cutpoint}. A
#'   value can be \code{Inf} (never enrich). The default is
#'   \code{cutpoint}.
#' @param tests Named list of the boundaries of the paths, with elements
#'   \code{phase2_full}, \code{phase2_sub}, \code{phase3_full} and
#'   \code{phase3_sub}, each a named numeric vector as in argument
#'   \code{tests} of \code{\link{path_kin1}}, for example
#'   \code{list(phase2_full = c(YF = 1.96), ...)}.
#' @param n \code{NULL} (the default) or a numeric vector of the sample
#'   sizes at the end of the paths, named like \code{tests}.
#' @param x Character vector of length 2: the names of the decision
#'   statistics of the full population and of the subgroup. The default is
#'   \code{c("XF", "XS")}.
#' @param ssr \code{NULL} (the default) or a named list of objects created
#'   by \code{\link{ssr_2in1}}, named by the paths with sample size
#'   re-estimation (Tian et al., 2025), for example
#'   \code{list(phase3_full = ssr_2in1("li2024", n_max = 330,
#'   n_interim = 80))}; see \code{\link{path_kin1}}. These paths need
#'   \code{n} (the planned sample size) and \code{interim}.
#' @param interim \code{NULL} (the default) or a character vector of the
#'   names of the interim statistics of the paths in \code{ssr}, named like
#'   \code{ssr}.
#'
#' @return A named list of objects of class \code{path_kin1} (see
#'   \code{\link{path_kin1}}), four or fewer when a value of
#'   \code{cutpoint_sub} is \code{Inf}.
#'
#' @references
#' Wu L, Lin J (2024). An adaptive seamless 2-in-1 design with
#' biomarker-driven subgroup enrichment. Journal of Biopharmaceutical
#' Statistics. \doi{10.1080/10543406.2024.2341683}
#'
#' Tian Z, Wu L, Liu R, Lin J (2025). A flexible seamless phase 2/3 design
#' with biomarker-driven subgroup enrichment and sample size re-estimation.
#' Pharmaceutical Statistics, 24, e70026. \doi{10.1002/pst.70026}
#'
#' @examples
#' # Wu and Lin (2024), Table 3: tau = 0.5, t = 0.7, rho_XY = 0.7,
#' # rho_XZ = 0.5 and (c, d) = (0.9, 0.9)
#' tau <- 0.5
#' t <- 0.7
#' b <- qnorm(0.975)
#' p <- paths_enrich(cutpoint = 0.9,
#'                   tests = list(phase2_full = c(YF = b),
#'                                phase2_sub = c(YS = b),
#'                                phase3_full = c(ZF = b),
#'                                phase3_sub = c(ZS = b)))
#' R <- corr_2in1(data.frame(name = c("XF", "XS", "YF", "YS", "ZF", "ZS"),
#'                           endpoint = rep(c("X", "Y", "Z"), each = 2),
#'                           info = c(t, t * tau, t, t * tau, 1, tau)),
#'                endpoint_corr = c(X.Y = 0.7, X.Z = 0.5),
#'                given = c(XF.ZS = 0.5 * sqrt(tau * t)))
#' d <- design_kin1(corr = R, paths = p)
#' type1_2in1(d)$type1
#'
#' # Tian et al. (2025): sample size re-estimation of the Phase 3 paths from
#' # the interim statistics Z1F and Z1S (80 of 200 and 40 of 110 events)
#' ps <- paths_enrich(cutpoint = 0, cutpoint_sub = 0.5,
#'                    tests = list(phase2_full = c(YF = b),
#'                                 phase2_sub = c(YS = b),
#'                                 phase3_full = c(ZF = b),
#'                                 phase3_sub = c(ZS = b)),
#'                    n = c(phase3_full = 200, phase3_sub = 110),
#'                    ssr = list(phase3_full = ssr_2in1("li2024", n_max = 330,
#'                                                      n_interim = 80),
#'                               phase3_sub = ssr_2in1("li2024", n_max = 170,
#'                                                     n_interim = 40)),
#'                    interim = c(phase3_full = "Z1F", phase3_sub = "Z1S"))
#' ps$phase3_full
#'
#' @export
paths_enrich <- function(cutpoint, cutpoint_sub = cutpoint, tests, n = NULL,
                         x = c("XF", "XS"), ssr = NULL, interim = NULL) {
  if (!is.numeric(cutpoint) || length(cutpoint) != 1L ||
      !is.finite(cutpoint)) {
    stop("'cutpoint' must be a single finite number.", call. = FALSE)
  }
  if (!is.numeric(cutpoint_sub) || !(length(cutpoint_sub) %in% 1:2) ||
      anyNA(cutpoint_sub) || any(cutpoint_sub == -Inf)) {
    stop("'cutpoint_sub' must be one or two numbers (finite or Inf).",
         call. = FALSE)
  }
  d <- rep(as.numeric(cutpoint_sub), length.out = 2L)
  if (!is.character(x) || length(x) != 2L || anyNA(x) || any(x == "") ||
      x[1] == x[2]) {
    stop("'x' must be two different names of decision statistics.",
         call. = FALSE)
  }
  all_paths <- c("phase2_full", "phase2_sub", "phase3_full", "phase3_sub")
  keep <- all_paths[c(TRUE, is.finite(d[1]), TRUE, is.finite(d[2]))]
  if (missing(tests) || !is.list(tests) || is.null(names(tests)) ||
      anyDuplicated(names(tests)) || !all(names(tests) %in% all_paths) ||
      !all(keep %in% names(tests))) {
    stop("'tests' must be a list named by the paths: ",
         paste(keep, collapse = ", "), ".", call. = FALSE)
  }
  if (!is.null(n)) {
    if (!is.numeric(n) || is.null(names(n)) || anyDuplicated(names(n)) ||
        !all(names(n) %in% all_paths)) {
      stop("'n' must be NULL or a numeric vector named by the paths.",
           call. = FALSE)
    }
  }
  if (!is.null(ssr)) {
    if (!is.list(ssr) || inherits(ssr, "ssr_2in1") || is.null(names(ssr)) ||
        anyDuplicated(names(ssr)) || !all(names(ssr) %in% keep)) {
      stop("'ssr' must be NULL or a list named by paths of the design.",
           call. = FALSE)
    }
    if (!is.character(interim) || is.null(names(interim)) ||
        !setequal(names(interim), names(ssr))) {
      stop("'interim' must be a character vector named like 'ssr'.",
           call. = FALSE)
    }
  } else if (!is.null(interim)) {
    stop("'interim' is used only with 'ssr'.", call. = FALSE)
  }
  xf <- x[1]
  xs <- x[2]
  region <- function(full, sub) {
    r <- list(full)
    names(r) <- xf
    if (!is.null(sub)) r[[xs]] <- sub
    r
  }
  regions <- list(
    phase2_full = region(c(-Inf, cutpoint),
                         if (is.finite(d[1])) c(-Inf, d[1])),
    phase2_sub = region(c(-Inf, cutpoint), c(d[1], Inf)),
    phase3_full = region(c(cutpoint, Inf),
                         if (is.finite(d[2])) c(-Inf, d[2])),
    phase3_sub = region(c(cutpoint, Inf), c(d[2], Inf)))
  out <- lapply(keep, function(k) {
    nk <- if (!is.null(n) && k %in% names(n)) n[[k]] else NA_real_
    if (!is.null(ssr) && k %in% names(ssr)) {
      path_kin1(region = regions[[k]], tests = tests[[k]], n = nk,
                ssr = ssr[[k]], interim = interim[[k]])
    } else {
      path_kin1(region = regions[[k]], tests = tests[[k]], n = nk)
    }
  })
  names(out) <- keep
  out
}
