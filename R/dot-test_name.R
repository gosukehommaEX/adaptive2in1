#' Name of a Test for Binary Endpoints
#'
#' @description
#' Internal function. Converts the name of a test used in the user interface
#' to the name used by \code{\link{.rr_binary}}.
#'
#' @param test One of \code{"wald"}, \code{"chisq"}, \code{"fisher"},
#'   \code{"fisher_midp"}, \code{"zpool"} and \code{"boschloo"}.
#'
#' @return The corresponding name: \code{"Wald"}, \code{"Chisq"},
#'   \code{"Fisher"}, \code{"Fisher-midP"}, \code{"Z-pool"} or
#'   \code{"Boschloo"}.
#'
#' @keywords internal
#' @noRd
.test_name <- function(test) {
  c(wald = "Wald", chisq = "Chisq", fisher = "Fisher",
    fisher_midp = "Fisher-midP", zpool = "Z-pool",
    boschloo = "Boschloo")[[test]]
}
