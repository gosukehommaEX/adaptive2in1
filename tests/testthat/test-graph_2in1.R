test_that("a graph is created with its names", {
  g <- graph_2in1(weights = c(PFS = 0.5, OS = 0.5),
                  transitions = rbind(c(0, 1), c(1, 0)))
  expect_s3_class(g, "graph_2in1")
  expect_identical(names(g$weights), c("PFS", "OS"))
  expect_identical(dimnames(g$transitions), list(c("PFS", "OS"),
                                                 c("PFS", "OS")))
  expect_identical(g$alpha, 0.025)
  h <- graph_2in1(rep(1 / 3, 3), (1 - diag(3)) / 2, alpha = 0.05)
  expect_identical(names(h$weights), c("H1", "H2", "H3"))
  expect_identical(h$alpha, 0.05)
  k <- graph_2in1(c(a = 1), matrix(0, 1, 1), names = "B")
  expect_identical(names(k$weights), "B")
})

test_that("invalid graphs are rejected", {
  tr <- rbind(c(0, 1), c(1, 0))
  expect_error(graph_2in1(c(-0.1, 0.5), tr), "'weights'")
  expect_error(graph_2in1(c(0.6, 0.5), tr), "'weights'")
  expect_error(graph_2in1(c(0.5, NA), tr), "'weights'")
  expect_error(graph_2in1(rep(0.05, 11), matrix(0, 11, 11)), "at most 10")
  expect_error(graph_2in1(c(0.5, 0.5), tr, names = c("A", "A")), "'names'")
  expect_error(graph_2in1(c(0.5, 0.5), tr, names = "A"), "'names'")
  expect_error(graph_2in1(c(0.5, 0.5), diag(2)), "'transitions'")
  expect_error(graph_2in1(c(0.5, 0.5), matrix(0.6, 2, 2) - diag(0.6, 2) +
                            cbind(c(0, 0.5), 0)), "'transitions'")
  expect_error(graph_2in1(c(0.5, 0.5), matrix(0, 3, 3)), "'transitions'")
  expect_error(graph_2in1(c(0.5, 0.5), tr, alpha = 0.5), "'alpha'")
})

test_that("the weights of all sets have their closed forms", {
  # Holm: 1 / |J| for every set J
  W <- .graph_weights(graph_2in1(rep(1 / 3, 3), (1 - diag(3)) / 2))
  for (mask in 1:7) {
    J <- bitwAnd(mask, c(1, 2, 4)) > 0
    expect_equal(unname(W[mask + 1, ]), ifelse(J, 1 / sum(J), 0),
                 tolerance = 1e-15)
  }
  expect_equal(unname(W[1, ]), rep(0, 3))
  # Fixed sequence H1 -> H2 -> H3: the first hypothesis of J gets 1
  W <- .graph_weights(graph_2in1(c(1, 0, 0),
                                 rbind(c(0, 1, 0), c(0, 0, 1), c(0, 0, 0))))
  for (mask in 1:7) {
    J <- bitwAnd(mask, c(1, 2, 4)) > 0
    expect_equal(unname(W[mask + 1, ]), as.numeric(seq_len(3) == which(J)[1]))
  }
  # Graph G1 of Jin and Zhang (2021)
  W <- .graph_weights(graph_2in1(c(0.5, 0.5), rbind(c(0, 1), c(1, 0))))
  expect_equal(unname(W), rbind(c(0, 0), c(1, 0), c(0, 1), c(0.5, 0.5)))
})

# Weights of the set 'keep' obtained by removing the others in the order
# 'ord' (Bretz et al., 2009, Algorithm 1), written independently.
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
  g <- g / pmax(rowSums(g), 1e-12) * (rowSums(g) > 0)
  if (m >= 2 && stats::runif(1) < 0.5) {
    g[1, ] <- 0
    g[2, ] <- 0
    g[1, 2] <- g[2, 1] <- 1
  }
  graph_2in1(pmin(w, 1), pmin(g, 1))
}

test_that("the weights do not depend on the order of removal", {
  set.seed(11)
  for (it in 1:30) {
    m <- sample(2:5, 1)
    gr <- random_graph(m)
    W <- .graph_weights(gr)
    for (mask in 0:(2^m - 1)) {
      keep <- bitwAnd(mask, 2^(seq_len(m) - 1)) > 0
      expect_equal(unname(W[mask + 1, ]),
                   weights_by_order(unname(gr$weights),
                                    unname(gr$transitions), keep,
                                    sample(m)),
                   tolerance = 1e-12)
    }
  }
})

test_that("the sequential rejections equal those of the closed test", {
  set.seed(12)
  for (it in 1:40) {
    m <- sample(2:5, 1)
    gr <- random_graph(m)
    W <- .graph_weights(gr)
    p <- matrix(stats::runif(20 * m)^3 * 0.06, 20, m)
    res <- .graph_reject(W, p, gr$alpha)
    for (i in 1:20) {
      closed <- vapply(seq_len(m), function(j) {
        all(vapply(1:(2^m - 1), function(mask) {
          J <- bitwAnd(mask, 2^(seq_len(m) - 1)) > 0
          !J[j] || any(J & p[i, ] <= W[mask + 1, ] * gr$alpha &
                         W[mask + 1, ] > 0)
        }, logical(1)))
      }, logical(1))
      expect_identical(unname(res$rejected[i, ]), closed)
    }
  }
})
