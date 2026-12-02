#' Print a Sample Size Re-estimation Rule
#'
#' @description
#' Print method for objects created by \code{\link{ssr_2in1}}.
#'
#' @param x An object of class \code{ssr_2in1}.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' print(ssr_2in1("li2024", n_max = 330, n_interim = 60))
#'
#' @export
print.ssr_2in1 <- function(x, ...) {
  if (x$rule == "li2024") {
    cat("Sample size re-estimation rule \"li2024\" (Li et al., 2024)\n")
    cat(sprintf("  Interim sample size of Z: %s\n",
                if (is.null(x$n_interim)) "n[1] of the design" else
                  format(x$n_interim)))
    cat(sprintf("  Maximum Phase 3 sample size: %g\n", x$n_max))
  } else {
    cat("Sample size re-estimation rule \"cui2019\" (Cui et al., 2019)\n")
    cat("  Phase 3 sample size between n[2] and n[3] of the design\n")
    cat(sprintf(paste0("  Re-estimated size used when the conditional ",
                       "power at %g exceeds %g\n"), x$n_switch, x$p_switch))
  }
  cat(sprintf("  Target conditional power: %g\n", x$power))
  invisible(x)
}
