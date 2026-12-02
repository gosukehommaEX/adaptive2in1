test_that("the re-estimation rules are printed", {
  expect_output(print(ssr_2in1("li2024", n_max = 330, n_interim = 60)),
                "Maximum Phase 3 sample size: 330")
  expect_output(print(ssr_2in1("li2024", n_max = 330)),
                "n\\[1\\] of the design")
  expect_output(print(ssr_2in1("cui2019", p_switch = 0.5, n_switch = 270)),
                "conditional power at 270 exceeds 0.5")
})
