# Expected values were computed independently in Python (scipy.stats.norm).
test_that("the cutpoint gives the target probability of expansion", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  cp <- cutpoint_2in1(des, prob_expand = 0.6)
  expect_equal(unname(cp), c(1.2466528968642003, 0.24933057937284006),
               tolerance = 1e-12)
  des2 <- design_2in1(y = endpoint_continuous(delta = 0.3),
                      n = c(100, 200, 600), cutpoint = cp[["z"]])
  expect_equal(oc_2in1(des2)$prob_expand, 0.6, tolerance = 1e-12)
})

test_that("invalid inputs are rejected", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  expect_error(cutpoint_2in1(des, prob_expand = 1), "'prob_expand'")
  expect_error(cutpoint_2in1(des, prob_expand = 0.5, theta_x = NA),
               "'theta_x'")
})
