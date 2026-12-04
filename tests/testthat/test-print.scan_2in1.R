test_that("the scan is printed", {
  des <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
                     n = c(18, 36, 60), cutpoint = 0.4,
                     cutpoint_scale = "effect")
  s <- scan_2in1(des, method = "exact", test = c("fisher", "boschloo"))
  expect_output(print(s), "19 cutpoints \\(effect scale, exact\\)")
  expect_output(print(s), "Fisher: power 0.6142 to 0.8508")
  expect_output(print(s), "maximum test size 0.0238")
  sn <- scan_2in1(design_2in1(y = endpoint_continuous(delta = 0.3),
                              n = c(100, 200, 600), cutpoint = 1.5),
                  cutpoint = c(0, 1))
  expect_output(print(sn), "normal approximation")
  expect_output(print(sn), "maximum type I error rate")
  out <- utils::capture.output(v <- withVisible(print(s)))
  expect_false(v[["visible"]])
})
