test_that("an endpoint and a design can be chained with the native pipe", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  piped <- endpoint_continuous(delta = 0.3) |>
    design_2in1(n = c(100, 200, 600), cutpoint = 1.5)
  expect_identical(piped, des)
  expect_identical(des |> oc_2in1(), oc_2in1(des))
  expect_identical(des |> type1_2in1(), type1_2in1(des))
  expect_identical(des |> cutpoint_2in1(prob_expand = 0.6),
                   cutpoint_2in1(des, prob_expand = 0.6))
  expect_identical(des |> analyze_2in1(z_x = 2, z_final = 2.5),
                   analyze_2in1(des, z_x = 2, z_final = 2.5))
  expect_identical(des |> estimate_2in1(theta_x = 0.35, theta_final = 0.28),
                   estimate_2in1(des, theta_x = 0.35, theta_final = 0.28))
  expect_s3_class(des |> scan_2in1(cutpoint = c(0, 1)) |> plot(), "ggplot")
})

test_that("the exact calculation can be chained from the endpoint to plot()", {
  # Case A of Homma and Yoshida (2026)
  des <- design_2in1(y = endpoint_binary(p_trt = 0.6, p_ctl = 0.2),
                     n = c(18, 36, 60), cutpoint = 0.4,
                     cutpoint_scale = "effect")
  oc <- endpoint_binary(p_trt = 0.6, p_ctl = 0.2) |>
    design_2in1(n = c(18, 36, 60), cutpoint = 0.4,
                cutpoint_scale = "effect") |>
    oc_2in1(method = "exact", test = "fisher")
  expect_identical(oc, oc_2in1(des, method = "exact", test = "fisher"))
  expect_s3_class(oc |> plot(), "ggplot")
})

test_that("a chain can continue from the design found by size_2in1()", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  s <- des |> size_2in1(power = 0.9)
  oc <- s$design |> oc_2in1()
  expect_s3_class(oc, "oc_2in1")
  expect_equal(oc$power, s$power, tolerance = 1e-12)
  expect_gte(oc$power, 0.9)
})

test_that("a general design can be chained from its correlation matrix", {
  R <- corr_2in1(stats = data.frame(name = c("X", "Y", "Z"),
                                    endpoint = c("A", "A", "A"),
                                    info = c(100, 200, 600)))
  paths <- list(
    phase2 = path_kin1(region = list(X = c(-Inf, 1.5)),
                       tests = c(Y = qnorm(0.975))),
    phase3 = path_kin1(region = list(X = c(1.5, Inf)),
                       tests = c(Z = qnorm(0.975))))
  t1 <- R |> design_kin1(paths = paths) |> type1_2in1()
  expect_identical(t1, type1_2in1(design_kin1(corr = R, paths = paths)))
  expect_s3_class(t1, "type1_kin1")
})
