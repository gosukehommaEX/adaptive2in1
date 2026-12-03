#' Graph of a Sequentially Rejective Multiple Test
#'
#' @description
#' Specifies the graphical approach of Bretz et al. (2009) to test several
#' hypotheses with weighted Bonferroni tests that pass on the level of a
#' rejected hypothesis. Given to \code{\link{design_kin1}}, the same graph
#' is used on every path of the design, as in the adaptive designs with
#' several endpoints (Jin and Zhang, 2021) or several treatment arms (Jin
#' and Zhang, 2022).
#'
#' @details
#' Hypothesis \code{H_j} of the current set \code{I} is rejected when its
#' one-sided p-value is at most \code{w_j(I) * alpha}. It is then removed,
#' and the weights and transitions of the others are updated (Bretz et al.,
#' 2009, Algorithm 1):
#' \code{w_l <- w_l + w_j * g_jl} and
#' \code{g_lk <- (g_lk + g_lj * g_jk) / (1 - g_lj * g_jl)} (0 when
#' \code{g_lj * g_jl = 1}); the procedure is repeated until no hypothesis
#' can be rejected. The weights of a set of hypotheses do not depend on the
#' order in which the others are removed, and the procedure is the
#' shortcut of the closed test with weighted Bonferroni tests of the
#' intersection hypotheses.
#'
#' @param weights Nonnegative initial weights of the hypotheses, summing to
#'   at most 1, named by the hypotheses (or named by \code{names}).
#' @param transitions Square matrix of transition weights: row \code{j}
#'   gives the fractions of the weight of hypothesis \code{j} passed on to
#'   the others when it is rejected (values between 0 and 1, zero diagonal, row
#'   sums at most 1).
#' @param names Names of the hypotheses. \code{NULL} (the default) takes the
#'   names of \code{weights}, or \code{"H1"}, \code{"H2"}, and so on.
#' @param alpha One-sided familywise level, a single number in (0, 0.5).
#'   The default is 0.025.
#'
#' @return An object of class \code{graph_2in1}: a list with the elements
#'   \code{weights} (named), \code{transitions} (with the names of the
#'   hypotheses as row and column names) and \code{alpha}.
#'
#' @references
#' Bretz F, Maurer W, Brannath W, Posch M (2009). A graphical approach to
#' sequentially rejective multiple test procedures. Statistics in Medicine,
#' 28(4), 586-604. \doi{10.1002/sim.3495}
#'
#' Jin M, Zhang P (2021). An adaptive seamless phase 2-3 design with
#' multiple endpoints. Statistical Methods in Medical Research, 30(4),
#' 1143-1151. \doi{10.1177/0962280220986935}
#'
#' Jin M, Zhang P (2022). A seamless adaptive 2-in-1 design expanding a
#' phase 2 trial for treatment or dose selection into a phase 3 trial.
#' Statistics in Biopharmaceutical Research, 14(3), 334-341.
#' \doi{10.1080/19466315.2021.1914717}
#'
#' @examples
#' # Graph G1 of Jin and Zhang (2021): PFS and OS at 0.5 * alpha each,
#' # passing the whole level on after a rejection
#' graph_2in1(weights = c(PFS = 0.5, OS = 0.5),
#'            transitions = rbind(c(0, 1), c(1, 0)))
#'
#' # Holm's procedure for three hypotheses
#' graph_2in1(weights = rep(1 / 3, 3),
#'            transitions = (1 - diag(3)) / 2)
#'
#' @export
graph_2in1 <- function(weights, transitions, names = NULL, alpha = 0.025) {
  if (!is.numeric(weights) || length(weights) < 1L || anyNA(weights) ||
      any(weights < 0) || sum(weights) > 1 + 1e-12) {
    stop("'weights' must be nonnegative numbers summing to at most 1.",
         call. = FALSE)
  }
  m <- length(weights)
  if (m > 10L) {
    stop("A graph can have at most 10 hypotheses.", call. = FALSE)
  }
  if (is.null(names)) {
    names <- if (is.null(names(weights))) paste0("H", seq_len(m)) else
      names(weights)
  }
  if (!is.character(names) || length(names) != m || anyNA(names) ||
      any(names == "") || anyDuplicated(names)) {
    stop("'names' must be unique names, one per hypothesis.", call. = FALSE)
  }
  if (!is.matrix(transitions) || !is.numeric(transitions) ||
      nrow(transitions) != m || ncol(transitions) != m ||
      anyNA(transitions) || any(transitions < 0) || any(transitions > 1) ||
      any(diag(transitions) != 0) ||
      any(rowSums(transitions) > 1 + 1e-12)) {
    stop("'transitions' must be a square matrix with one row and column ",
         "per hypothesis, values in [0, 1], a zero diagonal and row sums at ",
         "most 1.", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 0.5) {
    stop("'alpha' must be a single number in (0, 0.5).", call. = FALSE)
  }
  weights <- as.numeric(weights)
  names(weights) <- names
  transitions <- matrix(as.numeric(transitions), m, m,
                        dimnames = list(names, names))
  structure(list(weights = weights, transitions = transitions,
                 alpha = alpha),
            class = "graph_2in1")
}
