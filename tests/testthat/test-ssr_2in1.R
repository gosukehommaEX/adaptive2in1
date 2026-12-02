test_that("rule li2024 is stored", {
  s <- ssr_2in1("li2024", n_max = 330, n_interim = 60)
  expect_s3_class(s, "ssr_2in1")
  expect_identical(s$rule, "li2024")
  expect_equal(s$n_max, 330)
  expect_equal(s$n_interim, 60)
  expect_equal(s$power, 0.9)
  expect_null(s$p_switch)
  expect_equal(ssr_2in1("li2024", n_max = Inf)$n_max, Inf)
})

test_that("rule cui2019 is stored", {
  s <- ssr_2in1("cui2019", p_switch = 0.5, n_switch = 270, power = 0.8)
  expect_identical(s$rule, "cui2019")
  expect_equal(s$p_switch, 0.5)
  expect_equal(s$n_switch, 270)
  expect_equal(s$power, 0.8)
  expect_null(s$n_max)
})

test_that("invalid inputs are rejected", {
  expect_error(ssr_2in1("li2024"), "'n_max'")
  expect_error(ssr_2in1("li2024", n_max = -1), "'n_max'")
  expect_error(ssr_2in1("li2024", n_max = 300, n_interim = Inf),
               "'n_interim'")
  expect_error(ssr_2in1("li2024", n_max = 300, p_switch = 0.5),
               "'p_switch'")
  expect_error(ssr_2in1("li2024", n_max = 300, power = 1), "'power'")
  expect_error(ssr_2in1("cui2019", n_switch = 270), "'p_switch'")
  expect_error(ssr_2in1("cui2019", p_switch = 0.5), "'n_switch'")
  expect_error(ssr_2in1("cui2019", p_switch = 0.5, n_switch = 270,
                        n_max = 500), "does not use")
  expect_error(ssr_2in1("other"), "should be one of")
})
