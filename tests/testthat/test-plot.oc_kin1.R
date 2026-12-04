test_that("the paths of a design_kin1 design are drawn", {
  R <- corr_2in1(stats = data.frame(name = c("X", "Y", "Z"),
                                    endpoint = "A",
                                    info = c(100, 200, 600)))
  d <- design_kin1(corr = R, mean = c(X = 2.1, Y = 3, Z = 5.2), paths = list(
    phase2 = path_kin1(region = list(X = c(-Inf, 1.5)),
                       tests = c(Y = qnorm(0.975)), n = 200),
    phase3 = path_kin1(region = list(X = c(1.5, Inf)),
                       tests = c(Z = qnorm(0.975)), n = 600)))
  oc <- oc_2in1(d)
  p <- plot(oc)
  expect_identical(levels(p$data$path), c("phase2", "phase3"))
  expect_equal(p$data$prob[p$data$outcome == "Rejected"], oc$paths$reject)
  expect_match(p$labels$subtitle, "Expected sample size")
  # Regions that leave out some outcomes add a bar "No path"
  d2 <- design_kin1(corr = R, mean = c(X = 2.1, Y = 3, Z = 5.2), paths = list(
    phase3 = path_kin1(region = list(X = c(1.5, Inf)),
                       tests = c(Z = qnorm(0.975)))))
  oc2 <- oc_2in1(d2)
  p2 <- plot(oc2)
  expect_identical(levels(p2$data$path), c("phase3", "No path"))
  expect_equal(sum(p2$data$prob), 1)
  expect_no_match(p2$labels$subtitle, "Expected")
})
