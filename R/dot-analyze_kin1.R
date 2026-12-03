#' Analysis of a Trial with a General Design
#'
#' @description
#' Internal helper for \code{analyze_2in1()} with a design created by
#' \code{design_kin1()}: finds the path whose region contains the observed
#' decision statistics and compares the observed test statistics with their
#' boundaries, or tests the hypotheses by the graph of the design.
#'
#' @param design An object of class \code{design_kin1}.
#' @param z_x Numeric vector of observed decision statistics, named by
#'   them.
#' @param z_final \code{NULL} or a numeric vector of observed test
#'   statistics of the path taken, named by them (some may be missing, for
#'   example analyses not yet done).
#'
#' @return An object of class \code{analysis_kin1}; see
#'   \code{analyze_2in1()}.
#'
#' @importFrom stats pnorm qnorm setNames
#' @keywords internal
#' @noRd
.analyze_kin1 <- function(design, z_x, z_final = NULL) {
  reg <- unique(unlist(lapply(design$paths, function(p) names(p$region))))
  if (length(reg) > 0L &&
      (!is.numeric(z_x) || is.null(names(z_x)) || !all(reg %in% names(z_x)) ||
       any(!is.finite(z_x[reg])))) {
    stop("For a design created by design_kin1(), 'z_x' must be a numeric ",
         "vector with a finite value for each decision statistic: ",
         paste(reg, collapse = ", "), ".", call. = FALSE)
  }
  inside <- vapply(design$paths, function(p) {
    if (length(p$region) == 0L) return(TRUE)
    inr <- all(vapply(names(p$region), function(v) {
      z_x[[v]] >= p$region[[v]][1] && z_x[[v]] < p$region[[v]][2]
    }, logical(1)))
    if (p$complement) !inr else inr
  }, logical(1))
  k <- which(inside)
  if (length(k) == 0L) {
    if (!is.null(z_final)) {
      stop("No path is taken for these values of 'z_x', so 'z_final' ",
           "cannot be used.", call. = FALSE)
    }
    return(structure(list(path = NA_character_, z_x = z_x, tests = NULL,
                          reject = NA, rejected = character(0),
                          graph = design$graph),
                     class = "analysis_kin1"))
  }
  p <- design$paths[[k[1]]]
  path <- names(design$paths)[k[1]]
  z <- setNames(rep(NA_real_, length(p$tests)), names(p$tests))
  if (!is.null(z_final)) {
    if (!is.numeric(z_final) || is.null(names(z_final)) ||
        !all(names(z_final) %in% names(p$tests)) ||
        anyDuplicated(names(z_final)) || any(!is.finite(z_final))) {
      stop(sprintf(paste0("'z_final' must be a numeric vector of finite ",
                          "values named by test statistics of path \"%s\" ",
                          "(%s)."), path, paste(names(p$tests),
                                                collapse = ", ")),
           call. = FALSE)
    }
    z[names(z_final)] <- z_final
  }
  bnd <- p$tests
  rej <- unname(z > p$tests)
  g <- design$graph
  if (!is.null(g) && !is.null(z_final)) {
    if (anyNA(z)) {
      stop(sprintf(paste0("In a design with a graph, 'z_final' must give ",
                          "all test statistics of path \"%s\" (%s)."), path,
                   paste(names(p$tests), collapse = ", ")), call. = FALSE)
    }
    pv <- setNames(rep(1, length(g$weights)), names(g$weights))
    pv[p$hypothesis] <- pnorm(z, lower.tail = FALSE)
    gr <- .graph_reject(.graph_weights(g),
                        matrix(pv, 1L, dimnames = list(NULL, names(pv))),
                        g$alpha)
    rej <- unname(gr$rejected[1L, p$hypothesis])
    bnd[] <- qnorm(gr$level[1L, p$hypothesis], lower.tail = FALSE)
  }
  tests <- data.frame(statistic = names(p$tests),
                      hypothesis = unname(p$hypothesis),
                      boundary = unname(bnd), z = unname(z),
                      reject = rej, stringsAsFactors = FALSE)
  rejected <- unique(tests$hypothesis[tests$reject %in% TRUE])
  reject <- if (length(rejected) > 0L) TRUE else
    if (anyNA(tests$z)) NA else FALSE
  structure(list(path = path, z_x = z_x, tests = tests, reject = reject,
                 rejected = rejected, graph = g),
            class = "analysis_kin1")
}
