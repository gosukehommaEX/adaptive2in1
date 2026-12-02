#' Whether Every Row Can Be Paired with a Different Column
#'
#' @description
#' Internal helper for the condition of Chen et al. (2020, Section 4.2):
#' returns whether each row of a logical matrix can be assigned a different
#' column with a \code{TRUE} entry (a matching that covers all rows). The
#' search is exhaustive, which is fast for the few statistics of a path.
#'
#' @param ok Logical matrix.
#'
#' @return \code{TRUE} or \code{FALSE}.
#'
#' @keywords internal
#' @noRd
.kin1_matching <- function(ok) {
  rec <- function(i, used) {
    if (i > nrow(ok)) return(TRUE)
    for (j in which(ok[i, ] & !used)) {
      u <- used
      u[j] <- TRUE
      if (rec(i + 1L, u)) return(TRUE)
    }
    FALSE
  }
  rec(1L, rep(FALSE, ncol(ok)))
}
