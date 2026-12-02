#' Correlation Matrix of the Test Statistics of a General Design
#'
#' @description
#' Builds the correlation matrix of the standardized test statistics of a
#' design created by \code{\link{design_kin1}} from the endpoint and the
#' information (number of patients or events) of each statistic.
#'
#' @details
#' Each statistic is computed on a growing (nested) set of patients. The
#' correlation of two statistics is
#' \itemize{
#'   \item \code{sqrt(min(info) / max(info))} for the same endpoint, with
#'     \code{info} the number of patients (continuous or binary endpoint) or
#'     of events (time-to-event endpoint, from the independent increments of
#'     the log-rank statistic);
#'   \item \code{r * sqrt(min(info) / max(info))} for two endpoints measured
#'     on the same patients with patient-level correlation \code{r}
#'     (\code{endpoint_corr}), where \code{info} is the number of patients
#'     (Chen et al., 2018);
#'   \item the value in \code{given}, which takes precedence over the two
#'     rules above. Statistics of two different time-to-event endpoints, or
#'     of a time-to-event and another endpoint, need \code{given}.
#' }
#' With \code{fill = "product"}, a correlation that is still undetermined
#' between statistics \code{u} and \code{v} is set to
#' \code{corr(u, m) * sqrt(info(m) / info(v))}, where \code{m} is the
#' statistic of the endpoint of \code{v} with the largest information not
#' exceeding that of \code{v}, at least that of \code{u}, and a determined
#' correlation with \code{u} (both orders of the pair are tried).
#' This is the equality \code{rho_xi = rho_x1 * rho_1i} of condition (2.14)
#' of Zhang et al. (2024): the information added to the endpoint of
#' \code{v} after \code{m} is independent of \code{u}, which holds for
#' nested patients of a continuous or binary endpoint and for the log-rank
#' statistic when the follow-up of the patients of \code{u} after \code{m}
#' is not used.
#'
#' @param stats A data frame with one row per statistic and the columns
#'   \code{name} (unique names without \code{"."}), \code{endpoint} (names
#'   without \code{"."}) and \code{info} (positive numbers).
#' @param endpoint_corr Named numeric vector of patient-level correlations
#'   between endpoints, with names of the form \code{"A.B"} for endpoints
#'   \code{A} and \code{B}. \code{NULL} (the default) gives none.
#' @param given Named numeric vector of correlations of statistics, with
#'   names of the form \code{"X.Z1"} for statistics \code{X} and \code{Z1}.
#'   \code{NULL} (the default) gives none.
#' @param fill \code{"none"} (the default) leaves undetermined correlations
#'   as \code{NA}; \code{"product"} fills them as described in Details.
#'
#' @return A symmetric matrix with the statistic names as row and column
#'   names and ones on the diagonal. Correlations that are not determined
#'   are \code{NA}; \code{\link{design_kin1}} needs only those of the
#'   statistics used together in a path.
#'
#' @references
#' Chen C, Anderson K, Mehrotra DV, Rubin EH, Tse A (2018). A 2-in-1 adaptive
#' phase 2/3 design for expedited oncology drug development. Contemporary
#' Clinical Trials, 64, 238-242. \doi{10.1016/j.cct.2017.09.006}
#'
#' Zhang X, Jia H, Xing L, Chen C (2024). Application of group sequential
#' methods to the 2-in-1 design and its extensions for interim monitoring.
#' Statistics in Biopharmaceutical Research, 16(1), 130-139.
#' \doi{10.1080/19466315.2023.2197402}
#'
#' @examples
#' # Zhang et al. (2024): X and Y on a short-term endpoint, Z1 and Z2 on
#' # overall survival
#' corr_2in1(stats = data.frame(name = c("X", "Y", "Z1", "Z2"),
#'                              endpoint = c("A", "A", "B", "B"),
#'                              info = c(100, 200, 300, 400)),
#'           given = c(X.Z1 = 0.6 * sqrt(100 / 300)), fill = "product")
#'
#' @export
corr_2in1 <- function(stats, endpoint_corr = NULL, given = NULL,
                      fill = c("none", "product")) {
  fill <- match.arg(fill)
  if (!is.data.frame(stats) ||
      !all(c("name", "endpoint", "info") %in% names(stats)) ||
      nrow(stats) < 1L) {
    stop("'stats' must be a data frame with the columns 'name', ",
         "'endpoint' and 'info'.", call. = FALSE)
  }
  nm <- as.character(stats$name)
  ep <- as.character(stats$endpoint)
  info <- stats$info
  if (anyNA(nm) || anyDuplicated(nm) || any(grepl(".", nm, fixed = TRUE)) ||
      any(nm == "")) {
    stop("'stats$name' must be unique non-empty names without '.'.",
         call. = FALSE)
  }
  if (anyNA(ep) || any(grepl(".", ep, fixed = TRUE)) || any(ep == "")) {
    stop("'stats$endpoint' must be non-empty names without '.'.",
         call. = FALSE)
  }
  if (!is.numeric(info) || anyNA(info) || any(!is.finite(info)) ||
      any(info <= 0)) {
    stop("'stats$info' must be positive numbers.", call. = FALSE)
  }
  pairs <- function(v, what, allowed) {
    if (is.null(v)) return(NULL)
    if (!is.numeric(v) || is.null(names(v)) || anyNA(v) || any(abs(v) > 1)) {
      stop(sprintf("'%s' must be a named numeric vector of values in ",
                   what), "[-1, 1].", call. = FALSE)
    }
    p <- strsplit(names(v), ".", fixed = TRUE)
    ok <- vapply(p, function(q) length(q) == 2L && all(q %in% allowed) &&
                   q[1] != q[2], logical(1))
    if (!all(ok)) {
      stop(sprintf("The names of '%s' must have the form \"a.b\" with two ",
                   what), "different names of 'stats'.", call. = FALSE)
    }
    p
  }
  ep_pairs <- pairs(endpoint_corr, "endpoint_corr", unique(ep))
  st_pairs <- pairs(given, "given", nm)
  k <- length(nm)
  R <- matrix(NA_real_, k, k, dimnames = list(nm, nm))
  diag(R) <- 1
  ratio <- function(i, j) sqrt(min(info[i], info[j]) / max(info[i], info[j]))
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      if (i >= j) next
      r <- NA_real_
      if (ep[i] == ep[j]) {
        r <- ratio(i, j)
      } else if (length(ep_pairs) > 0L) {
        hit <- vapply(ep_pairs, function(q) setequal(q, c(ep[i], ep[j])),
                      logical(1))
        if (any(hit)) r <- endpoint_corr[[which(hit)[1]]] * ratio(i, j)
      }
      R[i, j] <- R[j, i] <- r
    }
  }
  for (q in seq_along(st_pairs)) {
    a <- st_pairs[[q]][1]
    b <- st_pairs[[q]][2]
    R[a, b] <- R[b, a] <- given[[q]]
  }
  if (fill == "product") {
    R0 <- R
    for (i in seq_len(k)) {
      for (j in seq_len(k)) {
        if (i >= j || !is.na(R0[i, j])) next
        for (o in list(c(i, j), c(j, i))) {
          u <- o[1]
          v <- o[2]
          cand <- which(ep == ep[v] & info <= info[v] & info >= info[u] &
                          seq_len(k) != v & seq_len(k) != u &
                          !is.na(R0[u, ]))
          if (length(cand) == 0L) next
          m <- cand[which.max(info[cand])]
          R[i, j] <- R[j, i] <- R0[u, m] * sqrt(info[m] / info[v])
          break
        }
      }
    }
  }
  R
}
