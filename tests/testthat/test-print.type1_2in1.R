test_that("the type I error rate is printed", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     x = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 400), cutpoint = 1,
                     stat_corr = c(xy = 0.3, xz = 0.6))
  expect_output(print(type1_2in1(des, shift = c(0, 1))), "does not hold")
})

test_that("the exact test size is printed", {
  des <- design_2in1(y = endpoint_binary(p_trt = 0.35, p_ctl = 0.05),
                     n = c(14, 52, 126), cutpoint = 0.15,
                     cutpoint_scale = "effect")
  expect_output(print(type1_2in1(des, method = "exact", test = "fisher",
                                 p_grid = c(0.2, 0.4))),
                "test size")
})

test_that("the correlation condition is not applicable with re-estimation", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 400), cutpoint = 1,
                     ssr = ssr_2in1("li2024", n_max = 800))
  expect_output(print(type1_2in1(des)), "not applicable")
})
