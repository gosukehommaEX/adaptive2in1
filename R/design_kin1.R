#' General Design with Several Paths
#'
#' @description
#' Specifies a design at the level of the standardized test statistics: the
#' trial takes one of several paths according to decision statistics, and
#' on each path one or more test statistics are compared with boundaries.
#' This covers the extensions of the 2-in-1 design with several cutpoints
#' or decisions (K-in-1 designs), group sequential analyses after the
#' decision, several decision endpoints, several hypotheses with fixed
#' (Bonferroni) boundaries (Chen et al., 2020; Fan et al., 2020; Zhang et
#' al., 2024) and several hypotheses tested by a graph, for example several
#' endpoints or treatment arms (Jin and Zhang, 2021, 2022). The design is
#' evaluated by \code{\link{oc_2in1}} and \code{\link{type1_2in1}} and
#' analyzed by \code{\link{analyze_2in1}}.
#'
#' @details
#' All statistics are jointly normal with unit variances, means \code{mean}
#' and correlation matrix \code{corr} (see \code{\link{corr_2in1}}).
#' Correlations of statistics that are never used together in a path may be
#' \code{NA}. The probabilities are sums of multivariate normal rectangle
#' probabilities, computed by deterministic algorithms of the mvtnorm
#' package (see \code{\link{oc_2in1}}). The regions of the paths must not
#' overlap; where no region applies, the trial stops without a test.
#'
#' With \code{graph} (see \code{\link{graph_2in1}}), the hypotheses are
#' tested on the path taken by the sequentially rejective procedure of the
#' graph (Bretz et al., 2009), applied to the one-sided p-values
#' \code{1 - pnorm(T)} of the test statistics of the path (one statistic
#' per hypothesis; a hypothesis not tested on the path has the p-value 1),
#' as in Jin and Zhang (2021, 2022). The boundaries of the paths are then
#' given as \code{NA} and are replaced by those of the first step of the
#' graph, \code{qnorm(1 - w_j * alpha)} with the initial weight \code{w_j}
#' of the hypothesis of each statistic (\code{Inf} for a weight of 0): at
#' least one hypothesis is rejected exactly when a statistic exceeds this
#' boundary, and later steps can only reject more.
#'
#' A path with sample size re-estimation (\code{ssr} of
#' \code{\link{path_kin1}}; Tian et al., 2025) needs the correlations of
#' its interim statistic with its decision statistics; the probability of
#' rejection on the path is a one-dimensional integral over the interim
#' statistic. Such a path cannot be used with \code{graph}.
#'
#' @param corr Correlation matrix of the statistics, with the statistic
#'   names as row and column names.
#' @param paths A list of paths created by \code{\link{path_kin1}}. The
#'   names of the list, if given, name the paths; otherwise they are
#'   \code{"path1"}, \code{"path2"}, and so on.
#' @param mean Means of the statistics: a single number for all of them, or
#'   a numeric vector named by statistics (the others are 0). The default is
#'   0.
#' @param graph \code{NULL} (the default) for fixed boundaries, or an object
#'   created by \code{\link{graph_2in1}} whose hypotheses are those of the
#'   paths; the boundaries of all paths must then be \code{NA}.
#'
#' @return An object of class \code{design_kin1}: a list with the elements
#'   \code{corr}, \code{paths}, \code{mean} (named by statistic),
#'   \code{decision} (names of the decision statistics that are not tested
#'   on any path), \code{tested} (names of the test statistics and of the
#'   interim statistics of paths with sample size re-estimation) and
#'   \code{structure} (the recognized structure used for the correlation
#'   conditions of \code{\link{type1_2in1}}: \code{"cutpoints"},
#'   \code{"sequential"}, \code{"rectangle"} or \code{"general"}) and
#'   \code{graph} (\code{NULL} without a graph).
#'
#' @references
#' Bretz F, Maurer W, Brannath W, Posch M (2009). A graphical approach to
#' sequentially rejective multiple test procedures. Statistics in Medicine,
#' 28(4), 586-604. \doi{10.1002/sim.3495}
#'
#' Chen C, Li W, Deng Q (2020). Extensions of the 2-in-1 adaptive design.
#' Contemporary Clinical Trials, 95, 106053.
#' \doi{10.1016/j.cct.2020.106053}
#'
#' Fan L, Zhao J, Li W (2020). The extension of 2-in-1 adaptive phase 2/3
#' designs and its application in oncology clinical trials. Contemporary
#' Clinical Trials, 98, 106148. \doi{10.1016/j.cct.2020.106148}
#'
#' Jin M, Zhang P (2021). An adaptive seamless phase 2-3 design with
#' multiple endpoints. Statistical Methods in Medical Research, 30(4),
#' 1143-1151. \doi{10.1177/0962280220986935}
#'
#' Jin M, Zhang P (2022). A seamless adaptive 2-in-1 design expanding a
#' phase 2 trial for treatment or dose selection into a phase 3 trial.
#' Statistics in Biopharmaceutical Research, 14(3), 334-341.
#' \doi{10.1080/19466315.2021.1914717}
#'
#' Tian Z, Wu L, Liu R, Lin J (2025). A flexible seamless phase 2/3 design
#' with biomarker-driven subgroup enrichment and sample size re-estimation.
#' Pharmaceutical Statistics, 24, e70026. \doi{10.1002/pst.70026}
#'
#' Zhang X, Jia H, Xing L, Chen C (2024). Application of group sequential
#' methods to the 2-in-1 design and its extensions for interim monitoring.
#' Statistics in Biopharmaceutical Research, 16(1), 130-139.
#' \doi{10.1080/19466315.2023.2197402}
#'
#' @examples
#' # Zhang et al. (2024): group sequential Phase 3 with two analyses
#' b <- bound_2in1(info = c(300, 400), spending = c(0.01, 0.025))
#' R <- corr_2in1(stats = data.frame(name = c("X", "Y", "Z1", "Z2"),
#'                                   endpoint = c("A", "A", "B", "B"),
#'                                   info = c(100, 200, 300, 400)),
#'                given = c(X.Z1 = 0.6 * sqrt(100 / 300)), fill = "product")
#' d <- design_kin1(corr = R, paths = list(
#'   phase2 = path_kin1(region = list(X = c(-Inf, 0.5)),
#'                      tests = c(Y = qnorm(0.975)), n = 200),
#'   phase3 = path_kin1(region = list(X = c(0.5, Inf)),
#'                      tests = c(Z1 = b[1], Z2 = b[2]), n = 400)))
#' d
#'
#' # Jin and Zhang (2021), scenario 1: PFS and OS tested with Y1 and Y2 in
#' # Phase 2 or with Z1 and Z2 after expansion, by graph G1
#' s <- c("X", "Y1", "Y2", "Z1", "Z2")
#' R <- matrix(c(1, 0.8, 0.2, 0.6, 0.1,
#'               0.8, 1, 0.3, 0.2, 0.1,
#'               0.2, 0.3, 1, 0.1, 0.2,
#'               0.6, 0.2, 0.1, 1, 0.3,
#'               0.1, 0.1, 0.2, 0.3, 1), 5, dimnames = list(s, s))
#' g <- graph_2in1(weights = c(PFS = 0.5, OS = 0.5),
#'                 transitions = rbind(c(0, 1), c(1, 0)))
#' design_kin1(corr = R, graph = g,
#'             paths = paths_select(c(PFS = "X", OS = "X"), cutpoint = 1.5,
#'                                  phase2 = c("Y1", "Y2"),
#'                                  phase3 = c("Z1", "Z2")))
#'
#' @importFrom stats qnorm setNames
#' @export
design_kin1 <- function(corr, paths, mean = 0, graph = NULL) {
  if (!is.matrix(corr) || !is.numeric(corr) || nrow(corr) != ncol(corr) ||
      is.null(rownames(corr)) || !identical(rownames(corr), colnames(corr)) ||
      anyDuplicated(rownames(corr))) {
    stop("'corr' must be a square numeric matrix with the statistic names ",
         "as row and column names.", call. = FALSE)
  }
  nm <- rownames(corr)
  if (!identical(is.na(corr), t(is.na(corr))) ||
      any(abs(corr - t(corr)) > 1e-12, na.rm = TRUE) ||
      any(abs(diag(corr) - 1) > 1e-12, na.rm = TRUE) || anyNA(diag(corr)) ||
      any(abs(corr) > 1 + 1e-12, na.rm = TRUE)) {
    stop("'corr' must be a symmetric correlation matrix (NA allowed off ",
         "the diagonal).", call. = FALSE)
  }
  if (inherits(paths, "path_kin1")) paths <- list(paths)
  if (!is.list(paths) || length(paths) < 1L ||
      !all(vapply(paths, inherits, logical(1), "path_kin1"))) {
    stop("'paths' must be a list of objects created by path_kin1().",
         call. = FALSE)
  }
  pn <- names(paths)
  if (is.null(pn) || anyNA(pn) || any(pn == "") || anyDuplicated(pn)) {
    pn <- paste0("path", seq_along(paths))
  }
  names(paths) <- pn
  for (k in seq_along(paths)) {
    p <- paths[[k]]
    s <- c(names(p$region), names(p$tests), p$interim)
    if (!all(s %in% nm)) {
      stop(sprintf("Path \"%s\" uses statistics that are not in 'corr': %s.",
                   pn[k], paste(setdiff(s, nm), collapse = ", ")),
           call. = FALSE)
    }
    # With sample size re-estimation, the final statistic enters only
    # through the interim statistic
    if (!is.null(p$ssr)) s <- c(names(p$region), p$interim)
    r <- corr[s, s, drop = FALSE]
    if (anyNA(r)) {
      stop(sprintf(paste0("Path \"%s\" needs the correlations of all its ",
                          "statistics, but some are NA in 'corr'."), pn[k]),
           call. = FALSE)
    }
    if (min(eigen(r, symmetric = TRUE, only.values = TRUE)$values) <= 1e-10) {
      stop(sprintf(paste0("The correlation matrix of the statistics of path ",
                          "\"%s\" is not positive definite."), pn[k]),
           call. = FALSE)
    }
  }
  if (sum(vapply(paths, function(p) p$complement, logical(1))) > 1L) {
    stop("At most one path can have 'complement = TRUE'.", call. = FALSE)
  }
  if (length(paths) > 1L) {
    for (i in seq_along(paths)) {
      for (j in seq_along(paths)) {
        if (i < j && .kin1_overlap(paths[[i]], paths[[j]])) {
          stop(sprintf("The regions of paths \"%s\" and \"%s\" overlap.",
                       pn[i], pn[j]), call. = FALSE)
        }
      }
    }
  }
  if (is.null(graph)) {
    if (any(vapply(paths, function(p) anyNA(p$tests), logical(1)))) {
      stop("Boundaries can be NA only in a design with a graph ",
           "('graph').", call. = FALSE)
    }
  } else {
    if (any(vapply(paths, function(p) !is.null(p$ssr), logical(1)))) {
      stop("A design with a graph cannot have sample size re-estimation ",
           "('ssr' of path_kin1()).", call. = FALSE)
    }
    if (!inherits(graph, "graph_2in1")) {
      stop("'graph' must be NULL or an object created by graph_2in1().",
           call. = FALSE)
    }
    gh <- names(graph$weights)
    for (k in seq_along(paths)) {
      p <- paths[[k]]
      if (!all(is.na(p$tests))) {
        stop(sprintf(paste0("In a design with a graph, the boundaries are ",
                            "set by the graph and must be NA (path \"%s\")."),
                     pn[k]), call. = FALSE)
      }
      if (!all(p$hypothesis %in% gh)) {
        stop(sprintf(paste0("Path \"%s\" tests hypotheses that are not in ",
                            "the graph: %s."), pn[k],
                     paste(setdiff(p$hypothesis, gh), collapse = ", ")),
             call. = FALSE)
      }
      if (anyDuplicated(p$hypothesis)) {
        stop(sprintf(paste0("In a design with a graph, a path tests each ",
                            "hypothesis with one statistic (path \"%s\")."),
                     pn[k]), call. = FALSE)
      }
      paths[[k]]$tests[] <- unname(qnorm(graph$alpha *
                                           graph$weights[p$hypothesis],
                                         lower.tail = FALSE))
    }
    used <- unique(unlist(lapply(paths, function(p) p$hypothesis)))
    if (!all(gh %in% used)) {
      stop("Every hypothesis of the graph must be tested on some path; ",
           "not tested: ", paste(setdiff(gh, used), collapse = ", "), ".",
           call. = FALSE)
    }
  }
  mu <- setNames(rep(0, length(nm)), nm)
  if (!is.numeric(mean) || anyNA(mean) || any(!is.finite(mean))) {
    stop("'mean' must be finite numbers.", call. = FALSE)
  }
  if (is.null(names(mean))) {
    if (length(mean) != 1L) {
      stop("'mean' must be a single number or a vector named by ",
           "statistics.", call. = FALSE)
    }
    mu[] <- mean
  } else {
    if (!all(names(mean) %in% nm) || anyDuplicated(names(mean))) {
      stop("The names of 'mean' must be statistics of 'corr'.",
           call. = FALSE)
    }
    mu[names(mean)] <- mean
  }
  tested <- unique(unlist(lapply(paths, function(p) {
    c(names(p$tests), p$interim)
  })))
  decision <- setdiff(unique(unlist(lapply(paths, function(p) {
    names(p$region)
  }))), tested)
  structure(list(corr = corr, paths = paths, mean = mu,
                 decision = if (is.null(decision)) character(0) else
                   decision,
                 tested = tested, structure = .kin1_structure(paths),
                 graph = graph),
            class = "design_kin1")
}
