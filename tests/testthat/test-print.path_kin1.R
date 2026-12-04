test_that("a path is printed", {
  p <- path_kin1(region = list(X = c(1.5, Inf)), tests = c(Z = qnorm(0.975)),
                 n = 600)
  expect_output(print(p), "Region: X in \\[1.5000, Inf\\)")
  expect_output(print(p), "Tests: Z > 1.9600 \\[H\\]")
  expect_output(print(p), "Sample size: 600")
  out <- utils::capture.output(v <- withVisible(print(p)))
  expect_false(v[["visible"]])
})

test_that("complements, graphs and re-estimation are printed", {
  p <- path_kin1(region = list(X1 = c(-Inf, 0.5), X2 = c(-Inf, 0.3)),
                 complement = TRUE, tests = c(Z1 = NA, Z2 = NA),
                 hypothesis = c("H1", "H2"))
  expect_output(print(p), paste0("Region: not \\(X1 in \\[-Inf, 0.5000\\) ",
                                 "and X2 in \\[-Inf, 0.3000\\)\\)"))
  expect_output(print(p), "Z1 > NA \\[H1\\], Z2 > NA \\[H2\\]")
  expect_output(print(p), "set by the graph")
  expect_false(any(grepl("Sample size", utils::capture.output(print(p)))))
  expect_output(print(path_kin1(tests = c(Y = 1.96))), "Region: always")
  ps <- path_kin1(region = list(X = c(0, Inf)), tests = c(Z = qnorm(0.975)),
                  n = 300, ssr = ssr_2in1("li2024", n_max = 600,
                                          n_interim = 150),
                  interim = "Z1F")
  expect_output(print(ps), paste0("re-estimation \\(li2024\\) from Z1F: ",
                                  "planned 300, interim 150, at most 600"))
})
