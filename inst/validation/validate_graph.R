# Validation of the graphical approach (graph_2in1(), the argument graph of
# design_kin1() and the rejections of analyze_2in1()) by independent routes:
#   (1) closed forms of the weights of every set of hypotheses: Holm's
#       procedure (1 / |J| for every set J) with 2 to 6 hypotheses, the
#       fixed sequence (the first hypothesis of J gets 1) and graphs G1 and
#       G2 of Jin and Zhang (2021);
#   (2) random graphs with 2 to 6 hypotheses (with zero weights, rows of
#       zeros and pairs with g_lj * g_jl = 1): the weights of every set are
#       computed in this script by removing the other hypotheses in a random
#       order (Bretz et al., 2009, Algorithm 1; the result does not depend
#       on the order), and the rejections of the closed test with these
#       weights (a set J is rejected when p_j <= w_j(J) * alpha for some j in
#       J with w_j(J) > 0, and H_j when every set containing j is rejected)
#       are compared with the sequentially rejective procedure of
#       analyze_2in1() on random p-values;
#   (3) the graphicalMCP package, if installed: graph_generate_weights() and
#       graph_test_shortcut() on the same graphs and p-values.
# Verdict PASS when the weights agree within 1e-12 and all rejections
# agree.
#
# Run from the package root after devtools::load_all():
#   source("inst/validation/validate_graph.R")   # about a minute

TAMPER <- FALSE  # TRUE moves each package value away from its reference
                 # (the checks must FAIL)
SEED <- 20261202
NGRAPH <- 300
NP <- 20
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rows <- list()
add <- function(route, item, reference, package, tol) {
  if (TAMPER) package <- package + max(10 * tol, 1)
  rows[[length(rows) + 1L]] <<- data.frame(
    route = route, item = item, reference = reference, package = package,
    difference = package - reference, tolerance = tol,
    verdict = if (abs(package - reference) <= tol) "PASS" else "FAIL")
}
add_info <- function(route, item, package) {
  rows[[length(rows) + 1L]] <<- data.frame(
    route = route, item = item, reference = NA_real_, package = package,
    difference = NA_real_, tolerance = NA_real_, verdict = "INFO")
}
in_set <- function(mask, m) bitwAnd(mask, 2^(seq_len(m) - 1)) > 0

# (1) Closed forms ----------------------------------------------------------
route <- "closed form"
err <- 0
for (m in 2:6) {
  W <- .graph_weights(graph_2in1(rep(1 / m, m), (1 - diag(m)) / (m - 1)))
  for (mask in 1:(2^m - 1)) {
    J <- in_set(mask, m)
    err <- max(err, abs(W[mask + 1, ] - ifelse(J, 1 / sum(J), 0)))
  }
}
add(route, "Holm, 2 to 6 hypotheses, max |weight difference|", 0, err, 1e-12)
err <- 0
for (m in 2:6) {
  g <- matrix(0, m, m)
  g[cbind(1:(m - 1), 2:m)] <- 1
  W <- .graph_weights(graph_2in1(c(1, rep(0, m - 1)), g))
  for (mask in 1:(2^m - 1)) {
    J <- in_set(mask, m)
    err <- max(err, abs(W[mask + 1, ] - as.numeric(seq_len(m) ==
                                                      which(J)[1])))
  }
}
add(route, "fixed sequence, 2 to 6 hypotheses, max |weight difference|", 0,
    err, 1e-12)
W1 <- .graph_weights(graph_2in1(c(0.5, 0.5), rbind(c(0, 1), c(1, 0))))
W2 <- .graph_weights(graph_2in1(c(1, 0), rbind(c(0, 1), c(1, 0))))
add(route, "G1 of Jin and Zhang (2021), max |weight difference|", 0,
    max(abs(W1 - rbind(c(0, 0), c(1, 0), c(0, 1), c(0.5, 0.5)))), 1e-12)
add(route, "G2 of Jin and Zhang (2021), max |weight difference|", 0,
    max(abs(W2 - rbind(c(0, 0), c(1, 0), c(0, 1), c(1, 0)))), 1e-12)

# (2) Random graphs against the closed test of this script ----------------
# Weights of the set 'keep' by removing the other hypotheses in the order
# 'ord' (Bretz et al., 2009, Algorithm 1)
weights_by_order <- function(w, g, keep, ord) {
  m <- length(w)
  act <- rep(TRUE, m)
  for (j in ord[!keep[ord]]) {
    act[j] <- FALSE
    gn <- matrix(0, m, m)
    for (a in which(act)) {
      w[a] <- w[a] + w[j] * g[j, a]
      for (b in which(act)) {
        den <- 1 - g[a, j] * g[j, a]
        if (a != b && den > 0) gn[a, b] <- (g[a, b] + g[a, j] * g[j, b]) / den
      }
    }
    w[j] <- 0
    g <- gn
  }
  w
}
random_graph <- function(m) {
  w <- stats::runif(m) * (stats::runif(m) > 0.3)
  w <- if (sum(w) == 0) rep(1 / m, m) else w / sum(w) * stats::runif(1, 0.7, 1)
  g <- matrix(stats::runif(m * m) * (stats::runif(m * m) > 0.3), m, m)
  diag(g) <- 0
  rs <- rowSums(g)
  g[rs > 0, ] <- g[rs > 0, ] / rs[rs > 0] *
    ifelse(stats::runif(sum(rs > 0)) < 0.5, 1, stats::runif(sum(rs > 0)))
  if (stats::runif(1) < 0.4) {
    g[1:2, ] <- 0
    g[1, 2] <- g[2, 1] <- 1
  }
  list(weights = pmin(w, 1), transitions = pmin(g, 1))
}
set.seed(SEED)
have_gmcp <- requireNamespace("graphicalMCP", quietly = TRUE)
alpha <- 0.025
werr <- 0
nrej <- 0
nmis <- 0
gm_werr <- 0
gm_mis <- 0
pattern <- character(0)
for (it in seq_len(NGRAPH)) {
  m <- 2 + (it - 1) %% 5
  gr <- random_graph(m)
  hyp <- paste0("H", seq_len(m))
  g <- graph_2in1(stats::setNames(gr$weights, hyp), gr$transitions,
                  alpha = alpha)
  # Weights of every set in this script
  Ws <- t(vapply(0:(2^m - 1), function(mask) {
    weights_by_order(gr$weights, gr$transitions, in_set(mask, m), sample(m))
  }, numeric(m)))
  werr <- max(werr, abs(.graph_weights(g) - Ws))
  # One path, always taken, testing every hypothesis with its own statistic
  st <- paste0("T", seq_len(m))
  r <- diag(m)
  dimnames(r) <- list(st, st)
  des <- design_kin1(r, path_kin1(tests = stats::setNames(rep(NA, m), st),
                                  hypothesis = hyp), graph = g)
  member <- t(vapply(1:(2^m - 1), in_set, logical(m), m = m))
  for (i in seq_len(NP)) {
    p <- alpha * exp(stats::runif(m, log(0.01), log(2)))
    set_rej <- vapply(1:(2^m - 1), function(mask) {
      any(member[mask, ] & Ws[mask + 1, ] > 0 & p <= Ws[mask + 1, ] * alpha)
    }, logical(1))
    closed <- vapply(seq_len(m), function(j) all(set_rej[member[, j]]),
                     logical(1))
    res <- analyze_2in1(des, z_x = numeric(0),
                        z_final = stats::setNames(stats::qnorm(p,
                                                               lower.tail =
                                                                 FALSE), st))
    pkg <- res$tests$reject
    nrej <- nrej + sum(closed)
    nmis <- nmis + sum(pkg != closed)
    pattern <- c(pattern, paste(as.integer(closed), collapse = ""))
    if (have_gmcp) {
      gmg <- graphicalMCP::graph_create(stats::setNames(gr$weights, hyp),
                                        gr$transitions)
      sc <- graphicalMCP::graph_test_shortcut(gmg, p, alpha = alpha)
      gm_mis <- gm_mis + sum(unname(sc$outputs$rejected) != pkg)
    }
  }
  if (have_gmcp) {
    gw <- graphicalMCP::graph_generate_weights(gmg)
    mask <- as.vector(gw[, seq_len(m), drop = FALSE] %*% 2^(seq_len(m) - 1))
    gm_werr <- max(gm_werr, abs(.graph_weights(g)[mask + 1, , drop = FALSE] -
                                  gw[, m + seq_len(m), drop = FALSE]))
  }
}
route <- "closed test in this script"
add(route, sprintf(paste0("%d random graphs, weights of all sets (random ",
                          "order of removal), max |difference|"), NGRAPH),
    0, werr, 1e-12)
add(route, sprintf(paste0("%d p-value vectors, rejections differing from ",
                          "the closed test"), NGRAPH * NP), 0, nmis, 0)
add_info(route, "hypotheses rejected by the closed test", nrej)
add_info(route, "hypotheses tested", sum(nchar(pattern)))
add_info(route, "distinct rejection patterns", length(unique(pattern)))

# (3) graphicalMCP ----------------------------------------------------------
route <- "graphicalMCP"
if (have_gmcp) {
  add(route, sprintf(paste0("%d random graphs, weights of all sets ",
                            "(graph_generate_weights()), max |difference|"),
                     NGRAPH), 0, gm_werr, 1e-12)
  add(route, sprintf(paste0("%d p-value vectors, rejections differing ",
                            "from graph_test_shortcut()"), NGRAPH * NP), 0,
      gm_mis, 0)
  add_info(route, sprintf("graphicalMCP version %s",
                          utils::packageVersion("graphicalMCP")), NA_real_)
} else {
  add_info(route, "graphicalMCP not installed: comparison not run", NA_real_)
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "validate_graph.csv"),
                 row.names = FALSE)
print(table(res$route, res$verdict))
print(res[res$verdict != "PASS", ], row.names = FALSE)
