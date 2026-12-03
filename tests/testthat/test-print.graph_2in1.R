test_that("a graph is printed", {
  g <- graph_g1()
  expect_output(print(g), "sequentially rejective test \\(alpha = 0.025\\)")
  expect_output(print(g), "Weights: H1 0.5000, H2 0.5000")
  expect_output(print(g), "Transitions: H1 -> H2 1.0000, H2 -> H1 1.0000")
  expect_output(print(graph_2in1(c(A = 0.5, B = 0.5), matrix(0, 2, 2))),
                "Transitions: none")
  expect_output(v <- withVisible(print(g)))
  expect_false(v$visible)
})
