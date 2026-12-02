#' Whether a Design Uses the Weighted Test or Sample Size Re-estimation
#'
#' @description
#' Internal helper. Designs created before these options existed have no
#' \code{final_test} element and count as standard designs.
#'
#' @param design An object of class \code{design_2in1}.
#'
#' @return \code{TRUE} or \code{FALSE}.
#'
#' @keywords internal
#' @noRd
.is_extended <- function(design) {
  identical(design$final_test, "chw") || !is.null(design$ssr)
}
