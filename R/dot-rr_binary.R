#' Rejection Region of a Test for Two Binomial Proportions
#'
#' @description
#' Internal function. Rejection region of a one-sided test of the difference
#' of two binomial proportions, ported from \code{RR.binary()} of the
#' adaptive2in1binary package (Homma and Yoshida, 2026) with the same
#' variable names. The operators of fpCompare are replaced by
#' \code{\link{.fp_compare}}, and the unpooled Wald test (\code{"Wald"}) is
#' added.
#'
#' For the Z-pooled and the Boschloo exact unconditional tests, the p-value
#' of a table is the supremum over the nuisance parameter of the probability
#' of the tables whose statistic is at least as extreme, including the
#' tables with the same value of the statistic (Homma and Yoshida, 2026,
#' Appendix A). \code{RR.binary()} accumulates the probabilities in the order
#' of the tables, so that tied tables receive different p-values; here each
#' table of a group of ties takes the cumulative probability up to the last
#' table of the group (\code{\link{.tie_last}}). As in \code{RR.binary()},
#' the supremum is taken over \code{seq(0, 1, l = 100)}.
#'
#' @param N1 Sample size of group 1 (treatment group).
#' @param N2 Sample size of group 2 (control group).
#' @param alpha One-sided level of significance.
#' @param Test One of \code{"Wald"}, \code{"Chisq"}, \code{"Fisher"},
#'   \code{"Fisher-midP"}, \code{"Z-pool"} and \code{"Boschloo"}.
#'
#' @return A logical matrix of dimension (N1 + 1) x (N2 + 1); element
#'   (i + 1, j + 1) is TRUE when i responders in group 1 and j responders in
#'   group 2 fall in the rejection region.
#'
#' @references
#' Homma G, Yoshida T (2026). Analytical evaluation of the 2-in-1 adaptive
#' design for binary endpoints. Statistics in Medicine, 45, e70349.
#' \doi{10.1002/sim.70349}
#'
#' @importFrom stats dbinom pnorm phyper dhyper
#' @keywords internal
#' @noRd
.rr_binary <- function(N1, N2, alpha, Test) {
  if (Test == "Wald") {
    # Unpooled Wald statistics over all combinations of i and j
    p1.hat <- (0:N1) / N1
    p2.hat <- (0:N2) / N2
    Z.ij <- "/"(
      outer(p1.hat, p2.hat, "-"),
      sqrt(outer(p1.hat * (1 - p1.hat) / N1, p2.hat * (1 - p2.hat) / N2, "+"))
    )
    Z.ij[is.na(Z.ij)] <- 0
    p.val <- 1 - pnorm(Z.ij)
  } else if ((Test == "Chisq") | (Test == "Z-pool")) {
    # Test statistics for the Chisq over all combinations of i(=0,...,N1)
    # and j(=0,...,N2)
    Z.ij <- "/"(
      outer(N2 * (0:N1), N1 * (0:N2), "-") / (N1 * N2),
      sqrt(outer(0:N1, 0:N2, "+") / (N1 * N2) *
             (1 - outer(0:N1, 0:N2, "+") / (N1 + N2)))
    )
    Z.ij[is.na(Z.ij)] <- 0
    if (Test == "Chisq") {
      # p-values for the Chisq
      p.val <- 1 - pnorm(Z.ij)
    } else {
      # Zero and negative values of the test statistic are not significant
      posi <- .fp_compare(Z.ij, 0, ">>")
      Z.ij.posi <- Z.ij[posi]
      order.Z.ij.posi <- order(Z.ij.posi, decreasing = TRUE)
      i <- (row(Z.ij)[posi] - 1)[order.Z.ij.posi]
      j <- (col(Z.ij)[posi] - 1)[order.Z.ij.posi]
      # Calculate P_H0(X1 = i, X2 = j | theta)
      uniq.i <- sort(unique(i))
      dbinom.i <- sapply(seq(0, 1, l = 100),
                         function(theta) dbinom(uniq.i, N1, theta))
      uniq.j <- sort(unique(j))
      dbinom.j <- sapply(seq(0, 1, l = 100),
                         function(theta) dbinom(uniq.j, N2, theta))
      P_H0 <- dbinom.i[i, , drop = FALSE] * dbinom.j[j + 1, , drop = FALSE]
      # Tied tables are as extreme as each other: each takes the cumulative
      # probability up to the last table of its group of ties
      last <- .tie_last(Z.ij.posi[order.Z.ij.posi])
      cum.P_H0 <- matrix(apply(P_H0, 2, cumsum), nrow = nrow(P_H0))
      # p-values for all possible values of theta
      p.ij <- apply(cum.P_H0[last, , drop = FALSE], 1, max)
      # p-values for the Z-pool
      p.val <- 0 * Z.ij + 1
      p.val[cbind(i + 1, j + 1)] <- p.ij
    }
  } else if (Test == "Fisher-midP") {
    # p-values for the Fisher-midP
    p.val <- outer(0:N1, 0:N2, function(i, j) {
      phyper(i, N1, N2, i + j, lower.tail = FALSE) +
        0.5 * dhyper(i, N1, N2, i + j)
    })
  } else if ((Test == "Fisher") | (Test == "Boschloo")) {
    # p-values for the Fisher over all combinations of i and j
    p.fisher <- outer(0:N1, 0:N2, function(i, j) {
      phyper(i - 1, N1, N2, i + j, lower.tail = FALSE)
    })
    if (Test == "Fisher") {
      # p-values for the Fisher
      p.val <- p.fisher
    } else {
      # p-values with hat{p}_{1} - hat{p}_{2} <= 0 are not significant
      p.max.boschloo <- min(p.fisher[.fp_compare(
        outer(N2 * (0:N1), N1 * (0:N2), "-") / (N1 * N2), 0, "<=")])
      posi <- .fp_compare(p.fisher, p.max.boschloo, "<<")
      p.fisher.posi <- p.fisher[posi]
      order.p.fisher.posi <- order(p.fisher.posi, decreasing = FALSE)
      i <- (row(p.fisher)[posi] - 1)[order.p.fisher.posi]
      j <- (col(p.fisher)[posi] - 1)[order.p.fisher.posi]
      # Calculate P_H0(X1 = i, X2 = j | theta)
      uniq.i <- sort(unique(i))
      dbinom.i <- sapply(seq(0, 1, l = 100),
                         function(theta) dbinom(uniq.i, N1, theta))
      uniq.j <- sort(unique(j))
      dbinom.j <- sapply(seq(0, 1, l = 100),
                         function(theta) dbinom(uniq.j, N2, theta))
      P_H0 <- dbinom.i[i - min(uniq.i) + 1, , drop = FALSE] *
        dbinom.j[j + 1, , drop = FALSE]
      # Tied tables are as extreme as each other: each takes the cumulative
      # probability up to the last table of its group of ties
      last <- .tie_last(p.fisher.posi[order.p.fisher.posi])
      cum.P_H0 <- matrix(apply(P_H0, 2, cumsum), nrow = nrow(P_H0))
      # p-values for all possible values of theta
      p.ij <- apply(cum.P_H0[last, , drop = FALSE], 1, max)
      # p-values for the Boschloo
      p.val <- 0 * p.fisher + 1
      p.val[cbind(i + 1, j + 1)] <- p.ij
    }
  } else {
    stop("Unknown test.", call. = FALSE)
  }
  # Rejection region
  RR <- .fp_compare(p.val, alpha, "<<")
  # Return RR
  return(RR)
}
