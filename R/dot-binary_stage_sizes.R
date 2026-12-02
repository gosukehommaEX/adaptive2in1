#' Stage Sample Sizes of a Binary 2-in-1 Design for the Exact Calculation
#'
#' @description
#' Internal function. Checks that a design can be evaluated by the exact
#' calculation for binary endpoints and returns the per-group sample sizes
#' of the three stages in the notation of Homma and Yoshida (2026).
#'
#' @param design An object created by \code{\link{design_2in1}}.
#'
#' @return A named numeric vector with the elements \code{N11}, \code{N21},
#'   \code{N12}, \code{N22}, \code{N13} and \code{N23}: the sample sizes of
#'   the treatment (1) and control (2) groups at stage 1 (interim), stage 2
#'   (added in the Phase 2 part) and stage 3 (added in the Phase 3 part).
#'
#' @keywords internal
#' @noRd
.binary_stage_sizes <- function(design) {
  if (design$y$type != "binary" || !design$same[["xy"]] ||
      !design$same[["xz"]]) {
    stop(paste0("method = \"exact\" requires the same binary endpoint at ",
                "all three analyses (x and z NULL)."), call. = FALSE)
  }
  a <- design$allocation
  n1 <- design$n * a
  n2 <- design$n * (1 - a)
  if (any(abs(n1 - round(n1)) > 1e-8) || any(abs(n2 - round(n2)) > 1e-8)) {
    stop(paste0("method = \"exact\" requires whole numbers of patients in ",
                "each group: n * allocation and n * (1 - allocation) must ",
                "be integers."), call. = FALSE)
  }
  n1 <- round(n1)
  n2 <- round(n2)
  if (any(n1 < 1) || any(n2 < 1) || n1[1] > n1[2] || n2[1] > n2[2]) {
    stop("Each group needs at least one patient at the interim analysis.",
         call. = FALSE)
  }
  c(N11 = n1[1], N21 = n2[1], N12 = n1[2] - n1[1], N22 = n2[2] - n2[1],
    N13 = n1[3] - n1[1], N23 = n2[3] - n2[1])
}
