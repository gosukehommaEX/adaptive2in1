#' Operating Characteristics of a General Design
#'
#' @description
#' Internal helper for \code{oc_2in1()} with a design created by
#' \code{design_kin1()}.
#'
#' @param design An object of class \code{design_kin1}.
#' @param theta \code{NULL} or a numeric vector of means named by
#'   statistics, replacing those of the design.
#' @param method \code{"normal"} or \code{"simulation"}.
#' @param nsim Number of draws of the statistics of each path for
#'   \code{method = "simulation"}.
#' @param seed Optional random seed for \code{method = "simulation"}.
#'
#' @return An object of class \code{oc_kin1}; see \code{oc_2in1()}.
#'
#' @importFrom stats setNames
#' @keywords internal
#' @noRd
.oc_kin1 <- function(design, theta = NULL, method = "normal", nsim = 10000,
                     seed = NULL) {
  if (!method %in% c("normal", "simulation")) {
    stop("For a design created by design_kin1(), method must be ",
         "\"normal\" or \"simulation\".", call. = FALSE)
  }
  if (method == "simulation" &&
      (!is.numeric(nsim) || length(nsim) != 1L || !is.finite(nsim) ||
       nsim < 1 || nsim != round(nsim))) {
    stop("'nsim' must be a positive whole number.", call. = FALSE)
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
  graph <- design$graph
  if (method == "simulation") {
    if (!is.null(seed)) set.seed(seed)
    W <- if (is.null(graph)) NULL else .graph_weights(graph)
    res <- lapply(design$paths, function(p) {
      .kin1_path_sim(p, design$corr, mu, graph, W, nsim)
    })
  } else {
    res <- lapply(design$paths, function(p) {
      sets <- lapply(setNames(hyps, hyps), function(h) {
        names(p$hypothesis)[p$hypothesis == h]
      })
      sets <- sets[lengths(sets) > 0L & is.null(graph)]
      sets <- c(list(any = names(p$tests)), sets)
      .kin1_path_prob(p, design$corr, mu, sets)
    })
  }
  prob <- vapply(res, function(v) v[["region"]], numeric(1))
  reject <- vapply(res, function(v) v[["any"]], numeric(1))
  n <- vapply(design$paths, function(p) p$n, numeric(1))
  # Paths with sample size re-estimation: expected sample size on the path
  for (k in which(vapply(design$paths, function(p) !is.null(p$ssr),
                         logical(1)))) {
    if (prob[k] > 0) n[k] <- attr(res[[k]], "n_sum") / prob[k]
  }
  hyp_reject <- vapply(hyps, function(h) {
    sum(vapply(res, function(v) if (h %in% names(v)) v[[h]] else 0,
               numeric(1)))
  }, numeric(1))
  if (!is.null(graph) && method == "normal") hyp_reject[] <- NA_real_
  no_path <- max(0, 1 - sum(prob))
  mc_se <- NULL
  if (method == "simulation") {
    cover <- sum(vapply(design$paths, function(p) {
      .kin1_path_prob(p, design$corr, mu, list())[["region"]]
    }, numeric(1)))
    if (1 - cover <= 1e-10) no_path <- 0
    se <- function(v) sqrt(sum(v * (1 - v)) / nsim)
    mc_se <- list(
      paths = data.frame(path = names(design$paths),
                         prob = unname(sqrt(prob * (1 - prob) / nsim)),
                         reject = unname(sqrt(reject * (1 - reject) / nsim)),
                         stringsAsFactors = FALSE),
      hypotheses = data.frame(hypothesis = hyps, reject = unname(vapply(
        hyps, function(h) {
          se(vapply(res, function(v) if (h %in% names(v)) v[[h]] else 0,
                    numeric(1)))
        }, numeric(1))), stringsAsFactors = FALSE),
      power = se(reject))
  }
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
                 mc_se = mc_se, design = design),
            class = "oc_kin1")
}
