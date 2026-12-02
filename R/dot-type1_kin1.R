#' Type I Error Rate of a General Design
#'
#' @description
#' Internal helper for \code{type1_2in1()} with a design created by
#' \code{design_kin1()}. The means of the test statistics are set to zero
#' and the means of the decision statistics are nuisance parameters.
#'
#' @param design An object of class \code{design_kin1}.
#' @param shift \code{NULL}, a numeric vector of values for the mean of each
#'   decision statistic (all combinations are used), or a data frame or
#'   matrix with one column per decision statistic (named by them) giving
#'   the combinations; decision statistics without a column keep the means
#'   of the design. \code{NULL} gives \code{seq(-5, 5, by = 0.1)} for one
#'   decision statistic, \code{seq(-4, 4, by = 0.5)} for two and
#'   \code{seq(-3, 3, by = 1)} for more.
#'
#' @return An object of class \code{type1_kin1}; see \code{type1_2in1()}.
#'
#' @importFrom stats setNames
#' @keywords internal
#' @noRd
.type1_kin1 <- function(design, shift = NULL) {
  mu0 <- design$mean
  mu0[design$tested] <- 0
  rej <- function(mu) {
    sum(vapply(design$paths, function(p) {
      .kin1_path_prob(p, design$corr, mu, list(any = names(p$tests)))[["any"]]
    }, numeric(1)))
  }
  type1 <- rej(mu0)
  dec <- design$decision
  at_max <- mu0[dec]
  curve <- NULL
  max_type1 <- type1
  if (length(dec) > 0L) {
    if (is.null(shift)) {
      shift <- switch(as.character(min(length(dec), 3L)),
                      "1" = seq(-5, 5, by = 0.1), "2" = seq(-4, 4, by = 0.5),
                      "3" = seq(-3, 3, by = 1))
    }
    if (is.data.frame(shift) || is.matrix(shift)) {
      grid <- as.data.frame(shift)
      if (ncol(grid) < 1L || nrow(grid) < 1L || is.null(names(grid)) ||
          !all(names(grid) %in% dec) || anyDuplicated(names(grid))) {
        stop("The columns of 'shift' must be named by decision statistics ",
             "of the design: ", paste(dec, collapse = ", "), ".",
             call. = FALSE)
      }
    } else {
      grid <- expand.grid(setNames(rep(list(shift), length(dec)), dec),
                          KEEP.OUT.ATTRS = FALSE)
    }
    if (!all(vapply(grid, function(v) is.numeric(v) && all(is.finite(v)),
                    logical(1)))) {
      stop("'shift' must contain finite numbers.", call. = FALSE)
    }
    vals <- vapply(seq_len(nrow(grid)), function(i) {
      mu <- mu0
      mu[names(grid)] <- unlist(grid[i, ])
      rej(mu)
    }, numeric(1))
    curve <- data.frame(grid, type1 = vals)
    if (max(vals) > type1) {
      max_type1 <- max(vals)
      at_max[names(grid)] <- unlist(grid[which.max(vals), ])
    }
  }
  lev <- vapply(design$paths, function(p) {
    s <- names(p$tests)
    1 - .kin1_orthant(p$tests, design$corr[s, s, drop = FALSE])
  }, numeric(1))
  structure(list(type1 = type1, max_type1 = max_type1, mean_at_max = at_max,
                 curve = curve, alpha_paths = lev,
                 condition = .kin1_conditions(design), method = "normal",
                 design = design),
            class = "type1_kin1")
}
