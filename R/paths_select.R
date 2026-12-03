#' Paths That Expand Hypotheses Separately
#'
#' @description
#' Creates the paths of a design in which each hypothesis is tested with
#' Phase 2 data, or with Phase 3 data when its decision statistic is at or
#' above its cutpoint: several treatment arms or doses, each expanded on its
#' own (Jin and Zhang, 2022), or several endpoints expanded together on one
#' decision statistic (Jin and Zhang, 2021). The paths are given to
#' \code{\link{design_kin1}}.
#'
#' @details
#' Hypothesis \code{h} is tested with the statistic \code{phase3[h]} when
#' its decision statistic \code{arms[h]} is at or above its cutpoint, and
#' with \code{phase2[h]} otherwise. Hypotheses with the same decision
#' statistic are expanded together and must have the same cutpoint. With
#' \code{D} distinct decision statistics there are \code{2^D} paths, named
#' \code{"expand_none"} and \code{"expand_"} followed by the expanded
#' hypotheses separated by \code{"_"}.
#'
#' @param arms Named character vector giving the decision statistic of each
#'   hypothesis, named by the hypotheses, for example
#'   \code{c(H1 = "X1", H2 = "X2")}.
#' @param cutpoint Finite cutpoints of the decision statistics: a single
#'   number for all, or one per hypothesis (in the order of \code{arms}).
#' @param phase2,phase3 Test statistics of the hypotheses without and with
#'   expansion, in the order of \code{arms}: a character vector of names
#'   when the boundaries are set by a graph (\code{graph} of
#'   \code{\link{design_kin1}}), or a numeric vector of boundaries named by
#'   the statistics.
#'
#' @return A named list of \code{2^D} objects of class \code{path_kin1}
#'   (see \code{\link{path_kin1}}) with \code{n = NA}.
#'
#' @references
#' Jin M, Zhang P (2021). An adaptive seamless phase 2-3 design with
#' multiple endpoints. Statistical Methods in Medical Research, 30(4),
#' 1143-1151. \doi{10.1177/0962280220986935}
#'
#' Jin M, Zhang P (2022). A seamless adaptive 2-in-1 design expanding a
#' phase 2 trial for treatment or dose selection into a phase 3 trial.
#' Statistics in Biopharmaceutical Research, 14(3), 334-341.
#' \doi{10.1080/19466315.2021.1914717}
#'
#' @examples
#' # Two treatment arms against a shared control, each expanded when its
#' # Phase 2 statistic is at least 1 (Jin and Zhang, 2022)
#' p <- paths_select(arms = c(H1 = "X1", H2 = "X2"), cutpoint = 1,
#'                   phase2 = c("Y1", "Y2"), phase3 = c("Z1", "Z2"))
#' names(p)
#'
#' # Correlations within an arm (B) and half of them between the arms
#' B <- matrix(c(1, 0.5, 0.3, 0.5, 1, 0.58, 0.3, 0.58, 1), 3)
#' R <- kronecker(matrix(c(1, 0.5, 0.5, 1), 2), B)
#' s <- c("X1", "Y1", "Z1", "X2", "Y2", "Z2")
#' dimnames(R) <- list(s, s)
#' g <- graph_2in1(weights = c(H1 = 0.5, H2 = 0.5),
#'                 transitions = rbind(c(0, 1), c(1, 0)))
#' design_kin1(corr = R, paths = p, graph = g)
#'
#' # The same paths with Bonferroni boundaries
#' b <- qnorm(1 - 0.025 / 2)
#' names(paths_select(arms = c(H1 = "X1", H2 = "X2"), cutpoint = 1,
#'                    phase2 = c(Y1 = b, Y2 = b),
#'                    phase3 = c(Z1 = b, Z2 = b)))
#'
#' @export
paths_select <- function(arms, cutpoint, phase2, phase3) {
  if (!is.character(arms) || length(arms) < 1L || anyNA(arms) ||
      any(arms == "") || is.null(names(arms)) || anyNA(names(arms)) ||
      any(names(arms) == "") || anyDuplicated(names(arms))) {
    stop("'arms' must be a character vector of decision statistics named ",
         "by the hypotheses.", call. = FALSE)
  }
  K <- length(arms)
  hyp <- names(arms)
  if (!is.numeric(cutpoint) || !(length(cutpoint) %in% c(1L, K)) ||
      any(!is.finite(cutpoint))) {
    stop("'cutpoint' must be a finite number or one finite number per ",
         "hypothesis.", call. = FALSE)
  }
  cutpoint <- rep_len(as.numeric(cutpoint), K)
  dec <- unique(unname(arms))
  cut_dec <- vapply(dec, function(v) {
    cc <- unique(cutpoint[arms == v])
    if (length(cc) != 1L) {
      stop(sprintf(paste0("Hypotheses with the same decision statistic ",
                          "(%s) must have the same cutpoint."), v),
           call. = FALSE)
    }
    cc
  }, numeric(1))
  stats_of <- function(v, arg) {
    if (is.character(v) && length(v) == K && !anyNA(v) && all(v != "") &&
        !anyDuplicated(v)) {
      return(stats::setNames(rep(NA_real_, K), v))
    }
    if (is.numeric(v) && length(v) == K && !is.null(names(v)) &&
        !anyNA(names(v)) && all(names(v) != "") &&
        !anyDuplicated(names(v)) && !anyNA(v) && all(v > -Inf)) {
      return(v)
    }
    stop(sprintf(paste0("'%s' must be a character vector of statistic ",
                        "names or a numeric vector of boundaries named by ",
                        "statistics, one per hypothesis."), arg),
         call. = FALSE)
  }
  b2 <- stats_of(phase2, "phase2")
  b3 <- stats_of(phase3, "phase3")
  all_stats <- c(dec, names(b2), names(b3))
  if (anyDuplicated(all_stats)) {
    stop("The decision statistics and the statistics of 'phase2' and ",
         "'phase3' must all be different.", call. = FALSE)
  }
  D <- length(dec)
  out <- lapply(seq_len(2^D) - 1L, function(mask) {
    up <- bitwAnd(mask, 2^(seq_len(D) - 1L)) > 0
    region <- lapply(seq_len(D), function(d) {
      if (up[d]) c(cut_dec[[d]], Inf) else c(-Inf, cut_dec[[d]])
    })
    names(region) <- dec
    expand <- up[match(arms, dec)]
    tests <- ifelse(expand, b3, b2)
    names(tests) <- ifelse(expand, names(b3), names(b2))
    path_kin1(region = region, tests = tests, hypothesis = hyp)
  })
  names(out) <- vapply(seq_len(2^D) - 1L, function(mask) {
    up <- bitwAnd(mask, 2^(seq_len(D) - 1L)) > 0
    h <- hyp[up[match(arms, dec)]]
    if (length(h) == 0L) "expand_none" else
      paste0("expand_", paste(h, collapse = "_"))
  }, character(1))
  out
}
