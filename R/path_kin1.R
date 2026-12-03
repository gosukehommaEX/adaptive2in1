#' Path of a General Design
#'
#' @description
#' Specifies one path of a design created by \code{\link{design_kin1}}: the
#' region of the decision statistics in which the trial takes the path, and
#' the test statistics of the path with their boundaries.
#'
#' @details
#' The trial takes the path when every decision statistic named in
#' \code{region} lies in its interval \code{[lower, upper)} or, with
#' \code{complement = TRUE}, when at least one of them lies outside its
#' interval (for example, the trial is expanded when all intermediate
#' endpoints exceed their cutpoints and stays in Phase 2 otherwise; Chen et
#' al., 2020, Section 4.1). A hypothesis is rejected on the path when at
#' least one of its test statistics exceeds its boundary, so that several
#' statistics of one hypothesis form a group sequential test and statistics
#' of several hypotheses with fixed boundaries a weighted Bonferroni test.
#'
#' With \code{ssr}, the sample size of the path is re-estimated from its
#' interim statistic \code{interim} by the rule "li2024" of
#' \code{\link{ssr_2in1}} (Tian et al., 2025): \code{n} is the planned
#' sample size, \code{n_interim} of the rule the sample size at the interim
#' statistic, and the path has one test statistic, the final statistic of
#' the endpoint of \code{interim} computed on all the patients of the path
#' and compared with its boundary (the standard test). Its mean in
#' \code{\link{design_kin1}} is the mean at the planned sample size; the
#' mean of the interim statistic is derived from it, and its correlations
#' with the decision statistics are those of \code{interim} in the
#' correlation matrix. Given the interim statistic, the decision statistics
#' and the increment of the final statistic are independent.
#'
#' @param region Named list of intervals \code{c(lower, upper)}, one per
#'   decision statistic, each with at least one finite limit. An empty list
#'   (the default) means that the path is always taken.
#' @param complement Logical: whether the path is taken outside the
#'   rectangle given by \code{region}. The default is \code{FALSE}.
#' @param tests Named numeric vector of boundaries (z scale) of the test
#'   statistics of the path, for example \code{c(Z1 = 2.96, Z2 = 1.97)}. A
#'   boundary of \code{Inf} (from \code{\link{bound_2in1}} when no alpha is
#'   spent at an analysis) never rejects. In a design with a graph (argument
#'   \code{graph} of \code{\link{design_kin1}}), the boundaries are set by
#'   the graph and are given as \code{NA}, for example
#'   \code{c(Z1 = NA, Z2 = NA)}.
#' @param hypothesis Character vector giving the hypothesis tested by each
#'   statistic of \code{tests} (named like \code{tests}, or in the same
#'   order). \code{NULL} (the default) means a single hypothesis \code{"H"}.
#' @param n Sample size at the end of the path, used for the expected sample
#'   size. The default is \code{NA}. With \code{ssr}, the planned sample
#'   size (required).
#' @param ssr \code{NULL} (the default) or an object created by
#'   \code{\link{ssr_2in1}} with rule \code{"li2024"} and
#'   \code{n_interim}: sample size re-estimation of the path.
#' @param interim With \code{ssr}, the name of the interim statistic of the
#'   endpoint tested on the path (for example \code{"Z1F"}); it is a
#'   statistic of the correlation matrix of \code{\link{design_kin1}}.
#'
#' @return An object of class \code{path_kin1}: a list with the elements
#'   \code{region}, \code{complement}, \code{tests}, \code{hypothesis}
#'   (named by the test statistics), \code{n}, \code{ssr} and
#'   \code{interim}.
#'
#' @references
#' Chen C, Li W, Deng Q (2020). Extensions of the 2-in-1 adaptive design.
#' Contemporary Clinical Trials, 95, 106053.
#' \doi{10.1016/j.cct.2020.106053}
#'
#' Tian Z, Wu L, Liu R, Lin J (2025). A flexible seamless phase 2/3 design
#' with biomarker-driven subgroup enrichment and sample size re-estimation.
#' Pharmaceutical Statistics, 24, e70026. \doi{10.1002/pst.70026}
#'
#' @examples
#' # Phase 3 path with two analyses of Z after X >= 0.5
#' path_kin1(region = list(X = c(0.5, Inf)),
#'           tests = c(Z1 = 2.96, Z2 = 1.97), n = 400)
#'
#' # Phase 3 path testing two endpoints with boundaries set by a graph
#' path_kin1(region = list(X = c(0.5, Inf)), tests = c(Z1 = NA, Z2 = NA),
#'           hypothesis = c("PFS", "OS"))
#'
#' # Phase 3 path with 200 planned events, re-estimated from the interim
#' # statistic Z1 at 80 events up to 330 events (Tian et al., 2025)
#' path_kin1(region = list(X = c(0.5, Inf)), tests = c(Z = qnorm(0.975)),
#'           n = 200, ssr = ssr_2in1("li2024", n_max = 330, n_interim = 80),
#'           interim = "Z1")
#'
#' @export
path_kin1 <- function(region = list(), complement = FALSE, tests,
                      hypothesis = NULL, n = NA_real_, ssr = NULL,
                      interim = NULL) {
  if (!is.list(region) ||
      (length(region) > 0L &&
       (is.null(names(region)) || anyNA(names(region)) ||
        any(names(region) == "") || anyDuplicated(names(region))))) {
    stop("'region' must be a list of intervals named by the decision ",
         "statistics.", call. = FALSE)
  }
  ok <- vapply(region, function(v) {
    is.numeric(v) && length(v) == 2L && !anyNA(v) && v[1] < v[2] &&
      any(is.finite(v))
  }, logical(1))
  if (!all(ok)) {
    stop("Each element of 'region' must be an interval c(lower, upper) ",
         "with lower < upper and at least one finite limit.", call. = FALSE)
  }
  region <- lapply(region, as.numeric)
  if (!is.logical(complement) || length(complement) != 1L ||
      is.na(complement)) {
    stop("'complement' must be TRUE or FALSE.", call. = FALSE)
  }
  if (complement && length(region) == 0L) {
    stop("'complement = TRUE' needs a non-empty 'region'.", call. = FALSE)
  }
  if (!missing(tests) && is.logical(tests) && length(tests) > 0L &&
      all(is.na(tests))) {
    storage.mode(tests) <- "double"
  }
  if (missing(tests) || !is.numeric(tests) || length(tests) < 1L ||
      is.null(names(tests)) || anyNA(names(tests)) ||
      any(names(tests) == "") || anyDuplicated(names(tests)) ||
      any(tests == -Inf, na.rm = TRUE)) {
    stop("'tests' must be a named numeric vector of boundaries (Inf for ",
         "an analysis without a test, NA for a boundary set by a graph).",
         call. = FALSE)
  }
  if (any(names(tests) %in% names(region))) {
    stop("A statistic cannot be both in 'region' and in 'tests' of a path.",
         call. = FALSE)
  }
  if (is.null(hypothesis)) {
    hypothesis <- rep("H", length(tests))
  } else {
    if (!is.character(hypothesis) || length(hypothesis) != length(tests) ||
        anyNA(hypothesis) || any(hypothesis == "")) {
      stop("'hypothesis' must be a character vector with one name per ",
           "test statistic.", call. = FALSE)
    }
    if (!is.null(names(hypothesis))) {
      if (!setequal(names(hypothesis), names(tests))) {
        stop("The names of 'hypothesis' must be those of 'tests'.",
             call. = FALSE)
      }
      hypothesis <- hypothesis[names(tests)]
    }
  }
  names(hypothesis) <- names(tests)
  if (!is.numeric(n) && !(length(n) == 1L && is.na(n))) {
    stop("'n' must be a single positive number or NA.", call. = FALSE)
  }
  if (length(n) != 1L || (!is.na(n) && (!is.finite(n) || n <= 0))) {
    stop("'n' must be a single positive number or NA.", call. = FALSE)
  }
  if (is.null(ssr)) {
    if (!is.null(interim)) {
      stop("'interim' is used only with 'ssr'.", call. = FALSE)
    }
  } else {
    if (!inherits(ssr, "ssr_2in1") || ssr$rule != "li2024" ||
        is.null(ssr$n_interim)) {
      stop("'ssr' must be created by ssr_2in1() with rule \"li2024\" and ",
           "'n_interim'.", call. = FALSE)
    }
    if (is.na(n) || !is.finite(n) || ssr$n_interim >= n || ssr$n_max < n) {
      stop("With 'ssr', 'n' must be the planned sample size, above ",
           "'n_interim' and at most 'n_max' of the rule.", call. = FALSE)
    }
    if (length(tests) != 1L || anyNA(tests) || !is.finite(tests)) {
      stop("With 'ssr', the path has one test statistic with a finite ",
           "boundary.", call. = FALSE)
    }
    if (complement) {
      stop("'ssr' cannot be used with 'complement = TRUE'.", call. = FALSE)
    }
    if (!is.character(interim) || length(interim) != 1L || is.na(interim) ||
        interim == "" || interim %in% c(names(region), names(tests))) {
      stop("With 'ssr', 'interim' must be the name of the interim ",
           "statistic, different from the statistics of 'region' and ",
           "'tests'.", call. = FALSE)
    }
  }
  structure(list(region = region, complement = complement,
                 tests = tests[names(tests)], hypothesis = hypothesis,
                 n = as.numeric(n), ssr = ssr, interim = interim),
            class = "path_kin1")
}
