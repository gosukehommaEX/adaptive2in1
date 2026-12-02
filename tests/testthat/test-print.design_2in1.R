test_that("the design is printed", {
  des <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(80, 160, 400),
                     cutpoint = 1)
  expect_output(print(des), "events")
  expect_output(print(des), "the same endpoint")
})

test_that("the weighted test and re-estimation are printed", {
  des_c <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       n = c(160, 200, 1050), cutpoint = 0.794,
                       final_test = "chw", chw_weight = 0.6,
                       ssr = ssr_2in1("cui2019", p_switch = 0.5,
                                      n_switch = 270))
  expect_output(print(des_c), "weighted \\(CHW\\) statistic, weight 0.6000")
  expect_output(print(des_c), "Cui et al., 2019\\): between 200 and 1050")
  des_l <- design_2in1(y = endpoint_tte(hr = 0.7), z = endpoint_tte(hr = 0.7),
                       x = endpoint_binary(p_trt = 0.25, p_ctl = 0.1),
                       n = c(120, 118, 180), cutpoint = 2.206,
                       stat_corr = c(xy = 0.7, xz = 0.5 * sqrt(60 / 180)),
                       final_test = "chw",
                       ssr = ssr_2in1("li2024", n_max = 330, n_interim = 60))
  expect_output(print(des_l), "Phase 3 path only")
  expect_output(print(des_l), "interim 60, planned 180, maximum 330 \\(events")
  expect_output(print(des_l), "interim statistic of Z 0.5000")
})
