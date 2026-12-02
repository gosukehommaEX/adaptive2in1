#' Whether the Regions of Two Paths Overlap
#'
#' @description
#' Internal helper for \code{design_kin1()}. Two rectangles overlap when
#' their intervals overlap (with positive length) for every statistic; a
#' statistic that a path does not constrain has the interval of the whole
#' line. The complement of a rectangle P overlaps a rectangle Q unless Q
#' lies inside P. Two complements always overlap.
#'
#' @param p,q Objects of class \code{path_kin1}.
#'
#' @return \code{TRUE} or \code{FALSE}.
#'
#' @keywords internal
#' @noRd
.kin1_overlap <- function(p, q) {
  if (p$complement && q$complement) return(TRUE)
  if (q$complement) {
    tmp <- p
    p <- q
    q <- tmp
  }
  s <- union(names(p$region), names(q$region))
  iv <- function(path, v) {
    if (v %in% names(path$region)) path$region[[v]] else c(-Inf, Inf)
  }
  if (!p$complement) {
    return(all(vapply(s, function(v) {
      a <- iv(p, v)
      b <- iv(q, v)
      max(a[1], b[1]) < min(a[2], b[2])
    }, logical(1))))
  }
  !all(vapply(s, function(v) {
    a <- iv(p, v)
    b <- iv(q, v)
    b[1] >= a[1] && b[2] <= a[2]
  }, logical(1)))
}
