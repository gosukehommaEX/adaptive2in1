#' General Design with Several Paths
#'
#' @description
#' Specifies a design at the level of the standardized test statistics: the
#' trial takes one of several paths according to decision statistics, and
#' on each path one or more test statistics are compared with boundaries.
#' This covers the extensions of the 2-in-1 design with several cutpoints
#' or decisions (K-in-1 designs), group sequential analyses after the
#' decision, several decision endpoints and several hypotheses with fixed
#' (Bonferroni) boundaries (Chen et al., 2020; Fan et al., 2020; Zhang et
#' al., 2024). The design is evaluated by \code{\link{oc_2in1}} and
#' \code{\link{type1_2in1}} and analysed by \code{\link{analyze_2in1}}.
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
#' @param corr Correlation matrix of the statistics, with the statistic
#'   names as row and column names.
#' @param paths A list of paths created by \code{\link{path_kin1}}. The
#'   names of the list, if given, name the paths; otherwise they are
#'   \code{"path1"}, \code{"path2"}, and so on.
#' @param mean Means of the statistics: a single number for all of them, or
#'   a numeric vector named by statistics (the others are 0). The default is
#'   0.
#'
#' @return An object of class \code{design_kin1}: a list with the elements
#'   \code{corr}, \code{paths}, \code{mean} (named by statistic),
#'   \code{decision} (names of the decision statistics that are not tested
#'   on any path), \code{tested} (names of the test statistics) and
#'   \code{structure} (the recognized structure used for the correlation
#'   conditions of \code{\link{type1_2in1}}: \code{"cutpoints"},
#'   \code{"sequential"}, \code{"rectangle"} or \code{"general"}).
#'
#' @references
#' Chen C, Li W, Deng Q (2020). Extensions of the 2-in-1 adaptive design.
#' Contemporary Clinical Trials, 95, 106053.
#' \doi{10.1016/j.cct.2020.106053}
#'
#' Fan L, Zhao J, Li W (2020). The extension of 2-in-1 adaptive phase 2/3
#' designs and its application in oncology clinical trials. Contemporary
#' Clinical Trials, 98, 106148. \doi{10.1016/j.cct.2020.106148}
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
#' @importFrom stats setNames
#' @export
design_kin1 <- function(corr, paths, mean = 0) {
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
    s <- c(names(p$region), names(p$tests))
    if (!all(s %in% nm)) {
      stop(sprintf("Path \"%s\" uses statistics that are not in 'corr': %s.",
                   pn[k], paste(setdiff(s, nm), collapse = ", ")),
           call. = FALSE)
    }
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
  tested <- unique(unlist(lapply(paths, function(p) names(p$tests))))
  decision <- setdiff(unique(unlist(lapply(paths, function(p) {
    names(p$region)
  }))), tested)
  structure(list(corr = corr, paths = paths, mean = mu,
                 decision = if (is.null(decision)) character(0) else
                   decision,
                 tested = tested, structure = .kin1_structure(paths)),
            class = "design_kin1")
}
