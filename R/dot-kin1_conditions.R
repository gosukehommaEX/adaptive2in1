#' Sufficient Correlation Conditions for a General Design
#'
#' @description
#' Internal helper for \code{type1_2in1()} that checks the sufficient
#' conditions on the correlations under which the type I error rate of a
#' design created by \code{design_kin1()} does not exceed a bound for any
#' means of the decision statistics (any cutpoints). The conditions depend
#' on the structure recognized by \code{.kin1_structure()}; for the
#' structure \code{"general"} none is available. The levels of the paths
#' are \code{alpha_k = P(at least one test of path k above its boundary)}
#' under the null hypothesis. When the levels differ, lowering the
#' boundaries until all levels equal their maximum only adds rejections, so
#' the bound of a condition proved for equal levels is the largest level.
#' For a design with a graph, only the condition of
#' \code{.kin1_graph_condition()} is checked.
#'
#' Structure \code{"cutpoints"} (paths ordered by the interval of X):
#' \itemize{
#'   \item \code{nested}: every path but the last has one test statistic
#'     and the correlations of X with these statistics do not increase,
#'     down to \code{sqrt(r' S^-1 r)} for the statistics of the last path
#'     (their correlations \code{r} with X and correlation matrix \code{S});
#'     Chen et al. (2018), Chen et al. (2020, Section 2.2) and Zhang et al.
#'     (2024, condition (2.6), Theorems 1 and 2). Bound: the largest level.
#'   \item \code{equality_2.14}: as \code{nested}, with the last path having
#'     two or more statistics, one of which (\code{Zj}) satisfies
#'     \code{corr(X, Zi) <= corr(Zj, Zi) * corr(X, Zj)} for the others and
#'     \code{corr(X, Zj)} in place of the projection (Zhang et al., 2024,
#'     condition (2.14) and Lemma 3; with \code{<=}, the probability of
#'     accepting all statistics of the last path only decreases by Slepian's
#'     lemma). Bound: the largest level.
#'   \item \code{fan}: two paths, one test statistic Y on the first, and a
#'     statistic Zi of the second with a boundary not above that of Y and
#'     \code{corr(X, Y) >= corr(X, Zi)} (Fan et al., 2020, Section 4).
#'     Bound: the level of the second path.
#'   \item \code{bonferroni_pairs}: two paths, two or more statistics on
#'     the first, each paired with a different statistic of the second with
#'     a boundary not above its own and a correlation with X not above its
#'     own (Chen et al., 2020, Section 4.2). Bound: the sum of the marginal
#'     levels of the statistics of the second path.
#' }
#' Structure \code{"sequential"} (decisions over time):
#' \itemize{
#'   \item \code{nested_over_time}: one statistic per path and, for each
#'     decision statistic Xj, the correlations of Xj with the statistics of
#'     paths j, j + 1, ..., K do not increase (Chen et al., 2020, Section
#'     2.1). Bound: the largest level.
#'   \item \code{theorem_3}: one statistic per path but the last; a
#'     statistic Zm of the last path with \code{corr(Xj, Zi) = corr(Zm, Zi)
#'     * corr(Xj, Zm)} for all decision statistics and the other statistics
#'     Zi of the last path; and the correlations of Xj with the statistics
#'     of paths j, ..., K - 1 and then with Zm do not increase (Zhang et
#'     al., 2024, Theorem 3, stated for K = 3). Bound: the largest level.
#' }
#' Structure \code{"rectangle"}:
#' \itemize{
#'   \item \code{nested_rectangle}: one statistic per path and
#'     \code{corr(Xj, Y) >= corr(Xj, Z)} for every decision statistic, with
#'     Y the statistic of the complement and Z that of the rectangle (Chen et
#'     al., 2020, Section 4.1). Bound: the largest level.
#' }
#'
#' @param design An object of class \code{design_kin1}.
#'
#' @return A data frame with the columns \code{condition},
#'   \code{reference}, \code{holds} and \code{bound} (zero rows when no
#'   condition applies).
#'
#' @importFrom stats pnorm
#' @keywords internal
#' @noRd
.kin1_conditions <- function(design) {
  if (!is.null(design$graph)) return(.kin1_graph_condition(design))
  st <- design$structure
  R <- design$corr
  paths <- design$paths[st$order]
  K <- length(paths)
  tol <- 1e-10
  out <- data.frame(condition = character(0), reference = character(0),
                    holds = logical(0), bound = numeric(0),
                    stringsAsFactors = FALSE)
  if (st$type == "general") return(out)
  # The conditions assume fixed sample sizes
  if (any(vapply(design$paths, function(p) !is.null(p$ssr), logical(1)))) {
    return(out)
  }
  add <- function(condition, reference, holds, bound) {
    out[nrow(out) + 1L, ] <<- list(condition, reference, holds, bound)
  }
  tn <- lapply(paths, function(p) names(p$tests))
  nt <- lengths(tn)
  lev <- vapply(paths, function(p) {
    s <- names(p$tests)
    1 - .kin1_orthant(p$tests, R[s, s, drop = FALSE])
  }, numeric(1))
  nonincr <- function(v) all(diff(v) <= tol)
  if (st$type == "cutpoints") {
    x <- st$decision
    if (all(nt[-K] == 1L)) {
      r <- vapply(tn[-K], function(s) R[x, s], numeric(1))
      s <- tn[[K]]
      rho <- R[x, s]
      L <- sqrt(max(0, sum(rho * solve(R[s, s, drop = FALSE], rho))))
      ref <- if (nt[K] > 1L) {
        "Zhang et al. (2024), condition (2.6), Theorems 1 and 2"
      } else if (K == 2L) {
        "Chen et al. (2018)"
      } else {
        "Chen et al. (2020), Section 2.2"
      }
      add("nested", ref, nonincr(r) && r[K - 1L] >= L - tol, max(lev))
      if (nt[K] > 1L) {
        ok <- vapply(s, function(j) {
          o <- setdiff(s, j)
          all(R[x, o] <= R[j, o] * R[x, j] + tol) && nonincr(r) &&
            r[K - 1L] >= R[x, j] - tol
        }, logical(1))
        add("equality_2.14",
            "Zhang et al. (2024), condition (2.14), Lemma 3", any(ok),
            max(lev))
      }
    }
    if (K == 2L && nt[1] == 1L) {
      y <- tn[[1]]
      ok <- vapply(tn[[2]], function(i) {
        paths[[2]]$tests[[i]] <= paths[[1]]$tests[[y]] + tol &&
          R[x, y] >= R[x, i] - tol
      }, logical(1))
      add("fan", "Fan et al. (2020), Section 4", any(ok), lev[2])
    }
    if (K == 2L && nt[1] >= 2L && nt[2] >= nt[1]) {
      ok <- outer(tn[[1]], tn[[2]], Vectorize(function(y, z) {
        paths[[2]]$tests[[z]] <= paths[[1]]$tests[[y]] + tol &&
          R[x, y] >= R[x, z] - tol
      }))
      add("bonferroni_pairs", "Chen et al. (2020), Section 4.2",
          .kin1_matching(ok),
          sum(pnorm(paths[[2]]$tests, lower.tail = FALSE)))
    }
  } else if (st$type == "sequential") {
    xs <- st$decision
    if (all(nt == 1L)) {
      ok <- vapply(seq_along(xs), function(j) {
        nonincr(vapply(j:K, function(l) R[xs[j], tn[[l]]], numeric(1)))
      }, logical(1))
      add("nested_over_time", "Chen et al. (2020), Section 2.1", all(ok),
          max(lev))
    } else if (all(nt[-K] == 1L)) {
      s <- tn[[K]]
      ok <- vapply(s, function(m) {
        o <- setdiff(s, m)
        eq <- all(vapply(xs, function(xj) {
          all(abs(R[xj, o] - R[m, o] * R[xj, m]) <= 1e-8)
        }, logical(1)))
        chain <- all(vapply(seq_along(xs), function(j) {
          nonincr(c(vapply(j:(K - 1L), function(l) R[xs[j], tn[[l]]],
                           numeric(1)), R[xs[j], m]))
        }, logical(1)))
        eq && chain
      }, logical(1))
      add("theorem_3", "Zhang et al. (2024), Theorem 3", any(ok), max(lev))
    }
  } else if (st$type == "rectangle" && all(nt == 1L)) {
    y <- tn[[1]]
    z <- tn[[2]]
    ok <- vapply(st$decision, function(xj) R[xj, y] >= R[xj, z] - tol,
                 logical(1))
    add("nested_rectangle", "Chen et al. (2020), Section 4.1", all(ok),
        max(lev))
  }
  out
}
