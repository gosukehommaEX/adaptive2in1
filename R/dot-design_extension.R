#' Checks of the Weighted Test and of Sample Size Re-estimation
#'
#' @description
#' Internal helper of \code{\link{design_2in1}} that checks the arguments
#' \code{final_test}, \code{chw_weight} and \code{ssr}, fills in the
#' defaults and returns the correlations of X with the statistics of the
#' final analyses.
#'
#' @param n Numeric vector of the three sample sizes.
#' @param same Logical flags \code{xy}, \code{xz} and \code{yz}.
#' @param info Named vector of the informations of X, Y and Z.
#' @param corr Correlations of the statistic of X with the conventional
#'   statistics of Y at \code{n[2]} and Z at \code{n[3]}.
#' @param final_test \code{"standard"} or \code{"chw"}.
#' @param chw_weight \code{NULL} or the weight of the interim statistic.
#' @param ssr \code{NULL} or an object of class \code{ssr_2in1}.
#'
#' @return A list with the elements \code{corr}, \code{chw_weight},
#'   \code{chw_phase2} and \code{ssr}.
#'
#' @keywords internal
#' @noRd
.design_extension <- function(n, same, info, corr, final_test, chw_weight,
                              ssr) {
  if (!is.null(ssr) && !inherits(ssr, "ssr_2in1")) {
    stop("'ssr' must be NULL or created by ssr_2in1().", call. = FALSE)
  }
  chw <- final_test == "chw"
  if (!chw && !is.null(chw_weight)) {
    stop("'chw_weight' is used only with final_test = \"chw\".",
         call. = FALSE)
  }
  li <- !is.null(ssr) && ssr$rule == "li2024"
  if (chw && !li && !all(same)) {
    stop("final_test = \"chw\" requires X, Y and Z to be the same ",
         "endpoint (except with rule \"li2024\" of 'ssr').", call. = FALSE)
  }
  if (!is.null(ssr)) {
    if (li) {
      if (is.null(ssr$n_interim)) {
        if (!same[["xz"]]) {
          stop("Give 'n_interim' in ssr_2in1() when X is a different ",
               "endpoint from Z.", call. = FALSE)
        }
        ssr$n_interim <- n[1]
      }
      if (same[["xz"]] && ssr$n_interim != n[1]) {
        stop("'n_interim' must equal n[1] when X is the same endpoint as Z.",
             call. = FALSE)
      }
      if (ssr$n_interim >= n[3]) {
        stop("'n_interim' must be smaller than n[3].", call. = FALSE)
      }
      if (ssr$n_max < n[3]) {
        stop("'n_max' must be at least n[3].", call. = FALSE)
      }
      corr_xz1 <- if (same[["xz"]]) 1 else
        corr[["xz"]] * sqrt(n[3] / ssr$n_interim)
      if (abs(corr_xz1) > 1 + 1e-12) {
        stop("The correlation of X with the interim statistic of Z, ",
             "corr_xz * sqrt(n[3] / n_interim), exceeds 1; check ",
             "stat_corr[\"xz\"] and 'n_interim'.", call. = FALSE)
      }
      ssr$corr_xz1 <- max(-1, min(1, corr_xz1))
    } else {
      if (!chw) {
        stop("Rule \"cui2019\" requires final_test = \"chw\".",
             call. = FALSE)
      }
      if (ssr$n_switch <= n[1]) {
        stop("'n_switch' must be larger than n[1].", call. = FALSE)
      }
      ssr$n_interim <- n[1]
      ssr$corr_xz1 <- 1
    }
  }
  chw_phase2 <- chw && same[["xy"]]
  if (chw) {
    if (is.null(chw_weight)) {
      chw_weight <- if (li) ssr$n_interim / n[3] else n[1] / n[2]
    }
    if (!is.numeric(chw_weight) || length(chw_weight) != 1L ||
        !is.finite(chw_weight) || chw_weight <= 0 || chw_weight >= 1) {
      stop("'chw_weight' must be NULL or a single number in (0, 1).",
           call. = FALSE)
    }
    if (chw_phase2 && n[1] >= n[2]) {
      stop("The weighted test requires n[1] < n[2].", call. = FALSE)
    }
    # Correlations of X with the weighted statistics
    corr_u <- if (li) ssr$corr_xz1 else 1
    corr <- c(xy = if (chw_phase2) sqrt(chw_weight) else corr[["xy"]],
              xz = sqrt(chw_weight) * corr_u)
  } else {
    chw_weight <- NA_real_
  }
  list(corr = corr, chw_weight = chw_weight, chw_phase2 = chw_phase2,
       ssr = ssr)
}
