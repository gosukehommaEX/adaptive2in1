test_that("the path and the final test follow the design", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5,
                     alpha = c(0.05, 0.025))
  res3 <- analyze_2in1(des, z_x = 1.5, z_final = 2.0)
  expect_identical(res3$path, "phase3")
  expect_equal(res3$critical, qnorm(0.975))
  expect_true(res3$reject)
  expect_equal(res3$p_value, pnorm(2, lower.tail = FALSE))
  res2 <- analyze_2in1(des, z_x = 1.49, z_final = 1.7)
  expect_identical(res2$path, "phase2")
  expect_true(res2$reject)
  expect_true(is.na(analyze_2in1(des, z_x = 0)$reject))
})

test_that("invalid inputs are rejected", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  expect_error(analyze_2in1(des, z_x = NA), "'z_x'")
  expect_error(analyze_2in1(des, z_x = 1, z_final = "a"), "'z_final'")
})
