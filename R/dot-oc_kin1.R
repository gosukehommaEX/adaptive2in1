#' Operating Characteristics of a General Design
#'
#' @description
#' Internal helper for \code{oc_2in1()} with a design created by
#' \code{design_kin1()}.
#'
#' @param design An object of class \code{design_kin1}.
#' @param theta \code{NULL} or a numeric vector of means named by
#'   statistics, replacing those of the design.
#' @param method Only \code{"normal"} is available.
#'
#' @return An object of class \code{oc_kin1}; see \code{oc_2in1()}.
#'
#' @importFrom stats setNames
#' @keywords internal
#' @noRd
.oc_kin1 <- function(design, theta = NULL, method = "normal") {
  if (method != "normal") {
    stop("For a design created by design_kin1(), only method = \"normal\" ",
         "is available.", call. = FALSE)
  }
  mu <- design$mean
  if (!is.null(theta)) {
    if (!is.numeric(theta) || is.null(names(theta)) ||
        !all(names(theta) %in% names(mu)) || anyNA(theta) ||
        any(!is.finite(theta))) {
      stop("For a design created by design_kin1(), 'theta' must be a ",
           "numeric vector of means named by statistics.", call. = FALSE)
    }
    mu[names(theta)] <- theta
  }
  hyps <- unique(unlist(lapply(design$paths, function(p) {
    unname(p$hypothesis)
  })))
  res <- lapply(design$paths, function(p) {
    sets <- lapply(setNames(hyps, hyps), function(h) {
      names(p$hypothesis)[p$hypothesis == h]
    })
    sets <- c(list(any = names(p$tests)), sets[lengths(sets) > 0L])
    .kin1_path_prob(p, design$corr, mu, sets)
  })
  prob <- vapply(res, function(v) v[["region"]], numeric(1))
  reject <- vapply(res, function(v) v[["any"]], numeric(1))
  n <- vapply(design$paths, function(p) p$n, numeric(1))
  hyp_reject <- vapply(hyps, function(h) {
    sum(vapply(res, function(v) if (h %in% names(v)) v[[h]] else 0,
               numeric(1)))
  }, numeric(1))
  no_path <- max(0, 1 - sum(prob))
  expected_n <- if (no_path > 1e-10) NA_real_ else sum(prob * n)
  structure(list(paths = data.frame(path = names(design$paths),
                                    prob = unname(prob),
                                    reject = unname(reject), n = unname(n),
                                    stringsAsFactors = FALSE),
                 hypotheses = data.frame(hypothesis = hyps,
                                         reject = unname(hyp_reject),
                                         stringsAsFactors = FALSE),
                 power = sum(reject), prob_no_path = no_path,
                 expected_n = expected_n, mean = mu, method = method,
                 design = design),
            class = "oc_kin1")
}
