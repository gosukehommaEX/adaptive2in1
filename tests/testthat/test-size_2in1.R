test_that("the sample size reaches the target power", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(50, 100, 300), cutpoint = 0.2,
                     cutpoint_scale = "effect")
  res <- size_2in1(des, power = 0.8)
  expect_gte(res$power, 0.8)
  smaller <- design_2in1(y = endpoint_continuous(delta = 0.3),
                         n = res$n - c(0, 0, 1), cutpoint = 0.2,
                         cutpoint_scale = "effect")
  # The power of the continuous factor is exactly the target
  exact <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       n = c(50, 100, 300) * res$factor, cutpoint = 0.2,
                       cutpoint_scale = "effect")
  expect_equal(oc_2in1(exact)$power, 0.8, tolerance = 1e-8)
  expect_equal(res$design$cutpoint_effect, 0.2)
  expect_true(all(res$n >= c(50, 100, 300) * res$factor))
  expect_lt(oc_2in1(smaller)$power, res$power)
})

test_that("unreachable targets are reported", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(50, 100, 300), cutpoint = 0.2,
                     cutpoint_scale = "effect")
  expect_error(size_2in1(des, power = 0.9999999, max_factor = 2),
               "max_factor")
  expect_error(size_2in1(des, power = 1.2), "'power'")
})

# Expected values for method = "exact" were computed independently in Python
# (brute-force rejection regions from the definitions of the tests and
# enumeration of the stage 1 tables), with p_trt = 0.6, p_ctl = 0.2,
# pi1 = pi2 = 0.3 and alpha = 0.025 (Homma and Yoshida, 2026, Table 1,
# Case A).
test_that("exact sample size matches enumeration", {
  cases <- list(
    list(test = "chisq", allocation = 0.5, cutpoint = 0.2, n = c(18, 36, 54),
         n_traditional = 46, prob_expand = 0.8652320735294919,
         power = 0.8221217438790495, expected_n = 51.574177323530854),
    list(test = "fisher", allocation = 0.5, cutpoint = 0.4,
         n = c(26, 52, 82), n_traditional = 54,
         prob_expand = 0.45824689037826283, power = 0.8128069026334974,
         expected_n = 65.74740671134788),
    list(test = "zpool", allocation = 2 / 3, cutpoint = 0.4,
         n = c(27, 54, 81), n_traditional = 54,
         prob_expand = 0.4791607766447255, power = 0.82305858977886,
         expected_n = 66.93734096940759))
  for (cs in cases) {
    des <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
                       n = c(18, 36, 60), cutpoint = cs$cutpoint,
                       cutpoint_scale = "effect",
                       allocation = cs$allocation)
    res <- size_2in1(des, power = 0.8, method = "exact", test = cs$test)
    expect_named(res, c("n", "factor", "power", "design", "method", "test",
                        "n_traditional"))
    expect_equal(res[["n"]], cs$n)
    expect_equal(res[["n_traditional"]], cs$n_traditional)
    expect_equal(res[["power"]], cs$power, tolerance = 1e-12)
    expect_true(is.na(res[["factor"]]))
    expect_identical(res[["test"]], cs$test)
    oc <- oc_2in1(res[["design"]], method = "exact", test = cs$test)
    expect_equal(oc[["power"]], cs$power, tolerance = 1e-12)
    expect_equal(oc[["prob_expand"]], cs$prob_expand, tolerance = 1e-12)
    expect_equal(oc[["expected_n"]], cs$expected_n, tolerance = 1e-12)
    expect_equal(res[["design"]]$cutpoint_effect, cs$cutpoint)
  }
})

test_that("exact sample size checks the design", {
  des_c <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       n = c(50, 100, 300), cutpoint = 0.2,
                       cutpoint_scale = "effect")
  expect_error(size_2in1(des_c, method = "exact"), "same binary endpoint")
  des_a <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
                       n = c(18, 36, 60), cutpoint = 0.2,
                       cutpoint_scale = "effect", allocation = 0.6)
  expect_error(size_2in1(des_a, method = "exact"), "whole number")
  des_p <- design_2in1(y = endpoint_binary(p_trt = 0.2, p_ctl = 0.6),
                       n = c(18, 36, 60), cutpoint = 0.2,
                       cutpoint_scale = "effect")
  expect_error(size_2in1(des_p, method = "exact"), "p_trt > p_ctl")
  des_b <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
                       n = c(18, 36, 60), cutpoint = 0.2,
                       cutpoint_scale = "effect")
  expect_error(size_2in1(des_b, method = "exact", max_factor = 0.5),
               "max_factor")
  expect_error(size_2in1(des_b, method = "exact", test = "logrank"),
               "should be one of")
})

test_that("the weighted test and re-estimation are rejected", {
  des_s <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       n = c(100, 200, 400), cutpoint = 1,
                       ssr = ssr_2in1("li2024", n_max = 800))
  expect_error(size_2in1(des_s), "not available")
})
