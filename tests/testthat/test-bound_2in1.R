# Expected values were computed independently in Python: the crossing
# probabilities of the Brownian motion by nested quadrature
# (scipy.integrate.quad) and the boundaries by root finding. gsDesign solves
# for the boundaries with a tolerance of about 1e-6, hence the tolerance.
test_that("boundaries from spending functions match independent values", {
  expect_equal(bound_2in1(c(1, 2)),
               c(2.9625880427275626, 1.9685956406374505), tolerance = 1e-6)
  expect_equal(bound_2in1(c(1, 2, 3)),
               c(3.7103028732624996, 2.5114274812696458, 1.9930474778251488),
               tolerance = 1e-6)
  expect_equal(bound_2in1(c(1, 2), spending = "pocock"),
               c(2.156999218344684, 2.200976967157607), tolerance = 1e-6)
  expect_equal(bound_2in1(c(100, 250, 400), spending = "hsd"),
               c(3.1553730326596154, 2.6009710348447865, 1.9940775322467013),
               tolerance = 1e-6)
  expect_equal(bound_2in1(c(100, 250, 400), spending = "hsd", gamma = 1),
               c(2.3761025271686353, 2.264539012161165, 2.2803233307659436),
               tolerance = 1e-6)
  # Fan et al. (2020), case study: PFS with alpha = 0.2%, OS with 2.3%
  expect_equal(bound_2in1(c(300, 530), alpha = 0.002),
               c(3.9443315587367915, 2.8803937399681456), tolerance = 1e-6)
  expect_equal(bound_2in1(c(280, 350), alpha = 0.023),
               c(2.2893661055607506, 2.0584926873932266), tolerance = 1e-6)
})

test_that("a numeric spending gives the cumulative alpha", {
  b <- bound_2in1(c(300, 400), spending = c(0.01, 0.025))
  expect_equal(b, c(2.3263478740408408, 2.015525960481169), tolerance = 1e-6)
  expect_equal(b[1], qnorm(0.99), tolerance = 1e-10)
  # No alpha spent at an analysis: no test there
  b0 <- bound_2in1(c(100, 300, 400), spending = c(0, 0.01, 0.025))
  expect_identical(b0[1], Inf)
  expect_equal(b0[2:3], b, tolerance = 1e-10)
  expect_identical(bound_2in1(c(300, 400), spending = c(0.025, 0.025)),
                   c(qnorm(0.975), Inf))
  expect_identical(bound_2in1(c(300, 400), spending = c(0, 0.025)),
                   c(Inf, qnorm(0.975)))
  expect_identical(bound_2in1(400), qnorm(0.975))
  expect_identical(bound_2in1(400, alpha = 0.01, spending = "pocock"),
                   qnorm(0.99))
})

test_that("invalid inputs are rejected", {
  expect_error(bound_2in1(c(2, 1)), "'info'")
  expect_error(bound_2in1(c(0, 1)), "'info'")
  expect_error(bound_2in1(c(1, NA)), "'info'")
  expect_error(bound_2in1(c(1, 2), alpha = 0.6), "'alpha'")
  expect_error(bound_2in1(c(1, 2), spending = c(0.01, 0.02)), "cumulative")
  expect_error(bound_2in1(c(1, 2), spending = c(0.02, 0.01, 0.025)),
               "cumulative")
  expect_error(bound_2in1(c(1, 2), spending = c(0.02, 0.01)), "cumulative")
  expect_error(bound_2in1(c(1, 2), spending = "linear"), "should be one of")
  expect_error(bound_2in1(c(1, 2), spending = TRUE), "'spending'")
  expect_error(bound_2in1(c(1, 2), spending = "hsd", gamma = NA), "'gamma'")
})
