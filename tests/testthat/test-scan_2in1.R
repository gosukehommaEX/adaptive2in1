case_a <- function(cutpoint = 0.4, scale = "effect") {
  design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
              n = c(18, 36, 60), cutpoint = cutpoint,
              cutpoint_scale = scale)
}

test_that("the exact scan agrees with oc_2in1() and type1_2in1()", {
  s <- scan_2in1(case_a(), method = "exact", test = c("fisher", "zpool"),
                 p_grid = seq(0, 1, length.out = 21))
  r <- s$results
  expect_s3_class(s, "scan_2in1")
  # 9 patients per group: the risk difference takes the values k / 9
  expect_equal(sort(unique(r$cutpoint)), (-9:9) / 9, tolerance = 1e-12)
  for (i in c(1, 7, 10, 14, 19, 26, 38)) {
    d <- case_a(r$cutpoint[i])
    o <- oc_2in1(d, method = "exact", test = r$test[i])
    t1 <- type1_2in1(d, method = "exact", test = r$test[i],
                     p_grid = seq(0, 1, length.out = 21))
    expect_equal(unlist(r[i, c("prob_expand", "power_phase2",
                               "power_phase3", "power", "expected_n",
                               "type1")], use.names = FALSE),
                 c(o[["prob_expand"]], o[["power_phase2"]],
                   o[["power_phase3"]], o[["power"]], o[["expected_n"]],
                   t1[["max_type1"]]), tolerance = 1e-12)
  }
})

test_that("cutpoints between the values of the risk difference work", {
  s <- scan_2in1(case_a(), cutpoint = c(0.3, 0.05), method = "exact",
                 test = "boschloo")
  expect_equal(s$results$cutpoint, c(0.05, 0.3))
  o <- oc_2in1(case_a(0.3), method = "exact", test = "boschloo")
  expect_equal(s$results$power[2], o[["power"]], tolerance = 1e-12)
})

test_that("cutpoints on the standardized scale are converted", {
  se <- scan_2in1(case_a(), method = "exact", test = "chisq")
  sz <- scan_2in1(case_a(1, "z"), method = "exact", test = "chisq")
  expect_identical(sz$cutpoint_scale, "z")
  expect_equal(sz$results$cutpoint,
               se$results$cutpoint * sqrt(case_a()$info[["x"]]))
  expect_equal(sz$results$power, se$results$power, tolerance = 1e-12)
})

test_that("the normal scan agrees with oc_2in1() and type1_2in1()", {
  des <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(100, 200, 400),
                     x = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
                     cutpoint = 1.5, stat_corr = c(xy = 0.4, xz = 0.3))
  s <- scan_2in1(des, cutpoint = c(0, 1.5, 2))
  r <- s$results
  expect_true(all(is.na(r$test)))
  expect_null(s$test)
  o <- oc_2in1(des)
  expect_equal(r$power[2], o[["power"]], tolerance = 1e-12)
  expect_equal(r$expected_n[2], o[["expected_n"]], tolerance = 1e-12)
  expect_equal(r$type1[2], type1_2in1(des)[["type1"]], tolerance = 1e-12)
  expect_equal(nrow(scan_2in1(des)$results), 121L)
})

test_that("the default normal cutpoints follow the scale of the design", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 0.3,
                     cutpoint_scale = "effect")
  s <- scan_2in1(des)
  expect_equal(range(s$results$cutpoint), c(-3, 3) / 5)
})

test_that("invalid input is rejected", {
  des <- case_a()
  expect_error(scan_2in1(list()), "design_2in1")
  expect_error(scan_2in1(des, test = "fisher"), "only with method")
  expect_error(scan_2in1(des, method = "exact", test = "logrank"),
               "'test' must be")
  expect_error(scan_2in1(des, method = "exact", test = c("wald", "wald")),
               "'test' must be")
  expect_error(scan_2in1(des, cutpoint = c(0, NA)), "finite")
  expect_error(scan_2in1(des, method = "exact", p_grid = 2), "p_grid")
  des_w <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
                       n = c(18, 36, 60), cutpoint = 1,
                       final_test = "chw")
  expect_error(scan_2in1(des_w, method = "exact"), "not available")
})
