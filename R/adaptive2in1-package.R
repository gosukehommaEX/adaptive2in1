#' adaptive2in1: Design and Analysis of 2-in-1 Adaptive Phase 2/3 Designs
#'
#' @description
#' Tools for the 2-in-1 adaptive design of Chen et al. (2018), in which an
#' ongoing Phase 2 trial is kept as a Phase 2 trial or expanded into a Phase 3
#' trial according to an interim decision. Endpoints are specified with
#' \code{\link{endpoint_continuous}}, \code{\link{endpoint_binary}} and
#' \code{\link{endpoint_tte}}, and a design with \code{\link{design_2in1}}.
#' The operating characteristics are computed by \code{\link{oc_2in1}},
#' \code{\link{type1_2in1}}, \code{\link{cutpoint_2in1}} and
#' \code{\link{size_2in1}}, and checked by patient-level simulation with
#' \code{\link{simulate_2in1}}. After the trial, \code{\link{analyze_2in1}}
#' gives the final test and \code{\link{estimate_2in1}} the point estimates
#' and confidence intervals.
#'
#' @references
#' Chen C, Anderson K, Mehrotra DV, Rubin EH, Tse A (2018). A 2-in-1 adaptive
#' phase 2/3 design for expedited oncology drug development. Contemporary
#' Clinical Trials, 64, 238-242. \doi{10.1016/j.cct.2017.09.006}
#'
#' @keywords internal
"_PACKAGE"
