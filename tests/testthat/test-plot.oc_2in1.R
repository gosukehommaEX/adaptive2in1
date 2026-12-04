test_that("the paths of a 2-in-1 design are drawn", {
  des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                     n = c(100, 200, 600), cutpoint = 1.5)
  oc <- oc_2in1(des)
  p <- plot(oc)
  expect_s3_class(p, "ggplot")
  d <- p$data
  rej <- d$prob[d$outcome == "Rejected"]
  tot <- tapply(d$prob, d$path, sum)
  expect_equal(rej, c(oc$power_phase2, oc$power_phase3))
  expect_equal(as.vector(tot), c(1 - oc$prob_expand, oc$prob_expand))
  expect_match(p$labels$subtitle, "Overall rejection probability 0.652")
})
