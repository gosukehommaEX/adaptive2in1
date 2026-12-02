#' Comparison of Floating-Point Numbers with a Tolerance
#'
#' @description
#' Internal function. Base R version of the operators of the fpCompare
#' package used by adaptive2in1binary: \code{"<<"} (\code{\%<<\%}),
#' \code{"<="} (\code{\%<=\%}), \code{">>"} (\code{\%>>\%}), \code{">="}
#' (\code{\%>=\%}) and \code{"=="} (\code{\%==\%}).
#'
#' @param x,y Numeric vectors or matrices.
#' @param op One of \code{"<<"}, \code{"<="}, \code{">>"}, \code{">="} and
#'   \code{"=="}.
#' @param tol Tolerance. The default is the square root of the machine
#'   epsilon, the default of fpCompare.
#'
#' @return A logical vector or matrix.
#'
#' @keywords internal
#' @noRd
.fp_compare <- function(x, y, op, tol = .Machine$double.eps^0.5) {
  switch(op,
         "<<" = x < (y - tol),
         "<=" = x < (y + tol),
         ">>" = (x - tol) > y,
         ">=" = (x + tol) > y,
         "==" = abs(x - y) < tol,
         stop("Unknown operator.", call. = FALSE))
}
