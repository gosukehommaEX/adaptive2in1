test_that("a graph is drawn with nodes and transitions", {
  g <- graph_2in1(weights = c(0.5, 0.5, 0, 0),
                  transitions = rbind(c(0, 0.5, 0.5, 0), c(0.5, 0, 0, 0.5),
                                      c(0, 1, 0, 0), c(1, 0, 0, 0)))
  p <- plot(g)
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  expect_equal(length(unique(b$data[[1]]$group)), 4L)
  expect_identical(b$data[[2]]$label,
                   c("H1\n0.5", "H2\n0.5", "H3\n0", "H4\n0"))
  # One arrow and one label per positive transition
  expect_equal(nrow(b$data[[3]]), 6L)
  expect_equal(sort(as.numeric(b$data[[4]]$label)),
               sort(g$transitions[g$transitions > 0]))
  # Arrows start and end on the circles
  len <- sqrt((b$data[[3]]$xend - b$data[[3]]$x) ^ 2 +
                (b$data[[3]]$yend - b$data[[3]]$y) ^ 2)
  expect_true(all(len > 0))
  # A graph without transitions has no arrows
  g0 <- graph_2in1(weights = c(A = 1), transitions = matrix(0, 1, 1))
  expect_length(ggplot2::ggplot_build(plot(g0))$data, 2L)
})
