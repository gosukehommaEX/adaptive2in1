#' Structure of the Paths of a General Design
#'
#' @description
#' Internal helper for \code{design_kin1()} that recognizes the structures
#' for which \code{type1_2in1()} checks sufficient correlation conditions.
#' A complement of a single one-sided interval is first replaced by the
#' opposite interval.
#' \itemize{
#'   \item \code{"cutpoints"}: one decision statistic and two or more
#'     paths given by intervals of it (2-in-1 design and K-in-1 design with
#'     cutpoints at the same time); \code{order} sorts the paths by their
#'     intervals.
#'   \item \code{"sequential"}: decisions over time (Chen et al., 2020,
#'     Section 2.1) with K paths and K - 1 decision statistics: path j is
#'     taken when the first j - 1 statistics are at or above their cutpoints
#'     and the j-th is below its cutpoint, and the last path when all are
#'     at or above; \code{decision} gives the statistics in time order.
#'   \item \code{"rectangle"}: two paths, one taken when every decision
#'     statistic is at or above its cutpoint and the other otherwise (Chen
#'     et al., 2020, Section 4.1); \code{order} puts the complement first.
#'   \item \code{"general"}: anything else.
#' }
#'
#' @param paths Named list of objects of class \code{path_kin1}.
#'
#' @return A list with the elements \code{type}, \code{order} (indices of
#'   the paths in the order of the structure) and \code{decision} (names of
#'   the decision statistics).
#'
#' @keywords internal
#' @noRd
.kin1_structure <- function(paths) {
  K <- length(paths)
  norm <- lapply(paths, function(p) {
    if (p$complement && length(p$region) == 1L) {
      v <- p$region[[1]]
      if (!is.finite(v[1])) {
        p$region[[1]] <- c(v[2], Inf)
        p$complement <- FALSE
      } else if (!is.finite(v[2])) {
        p$region[[1]] <- c(-Inf, v[1])
        p$complement <- FALSE
      }
    }
    p
  })
  dec <- unique(unlist(lapply(norm, function(p) names(p$region))))
  if (is.null(dec)) dec <- character(0)
  general <- list(type = "general", order = seq_len(K), decision = dec)
  if (K < 2L || length(dec) == 0L) return(general)
  comp <- vapply(norm, function(p) p$complement, logical(1))
  nreg <- vapply(norm, function(p) length(p$region), integer(1))
  lower_type <- function(v) !is.finite(v[1]) && is.finite(v[2])
  upper_type <- function(v) is.finite(v[1]) && !is.finite(v[2])
  if (length(dec) == 1L && !any(comp) && all(nreg == 1L)) {
    lo <- vapply(norm, function(p) p$region[[1]][1], numeric(1))
    return(list(type = "cutpoints", order = order(lo), decision = dec))
  }
  if (K == 2L && sum(comp) == 1L && length(dec) >= 2L) {
    e <- which(!comp)
    re <- norm[[e]]$region
    rc <- norm[[which(comp)]]$region
    same <- setequal(names(re), names(rc)) &&
      all(vapply(names(re), function(v) identical(re[[v]], rc[[v]]),
                 logical(1)))
    if (same && all(vapply(re, upper_type, logical(1)))) {
      return(list(type = "rectangle", order = unname(c(which(comp), e)),
                  decision = names(re)))
    }
    return(general)
  }
  if (K >= 3L && !any(comp) && length(dec) == K - 1L) {
    all_up <- vapply(norm, function(p) {
      all(vapply(p$region, upper_type, logical(1)))
    }, logical(1))
    last <- which(nreg == K - 1L & all_up)
    if (length(last) != 1L) return(general)
    cut <- vapply(norm[[last]]$region, function(v) v[1], numeric(1))
    ord <- character(0)
    pord <- integer(0)
    for (j in seq_len(K - 1L)) {
      cand <- which(nreg == j & seq_len(K) != last)
      if (length(cand) != 1L) return(general)
      reg <- norm[[cand]]$region
      new <- setdiff(names(reg), ord)
      if (!all(ord %in% names(reg)) || length(new) != 1L ||
          !lower_type(reg[[new]]) || reg[[new]][2] != cut[[new]]) {
        return(general)
      }
      for (v in ord) {
        if (!upper_type(reg[[v]]) || reg[[v]][1] != cut[[v]]) return(general)
      }
      ord <- c(ord, new)
      pord <- c(pord, cand)
    }
    return(list(type = "sequential", order = unname(c(pord, last)),
                decision = unname(ord)))
  }
  general
}
