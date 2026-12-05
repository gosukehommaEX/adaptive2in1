test_that("a design without re-estimation is drawn as a diagram", {
  des <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(100, 200, 400),
                     x = endpoint_binary(p_trt = 0.4, p_ctl = 0.25),
                     cutpoint = 0.1, cutpoint_scale = "effect",
                     stat_corr = c(xy = 0.4, xz = 0.3))
  p <- plot(des)
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  lab <- b$data[[2]]$label
  expect_match(lab[1], "X on 100 patients")
  expect_match(lab[2], "Y on 200 events")
  expect_match(lab[3], "Z on 400 events")
  expect_identical(b$data[[4]]$label, c("Stay: X < 0.1", "Expand: X >= 0.1"))
  # The labels take the colours of their paths: Phase 2 (blue-grey) and
  # Phase 3 (teal)
  expect_identical(b$data[[4]]$colour, c("#7B93AD", "#0F9D8A"))
  expect_match(p$labels$subtitle, "effect scale")
})

test_that("sample size re-estimation is drawn as a curve", {
  des <- design_2in1(y = endpoint_tte(hr = 0.7), n = c(60, 120, 180),
                     cutpoint = 0,
                     ssr = ssr_2in1("li2024", n_max = 330, n_interim = 60))
  p <- plot(des)
  b <- ggplot2::ggplot_build(p)
  expect_equal(b$data[[1]]$yintercept, c(180, 330))
  expect_equal(b$data[[2]]$y, .n_star(des, b$data[[2]]$x))
  expect_equal(range(b$data[[2]]$y), c(180, 330))
  des_c <- design_2in1(y = endpoint_continuous(delta = 0.3),
                       n = c(100, 200, 600), cutpoint = 1,
                       final_test = "chw",
                       ssr = ssr_2in1("cui2019", p_switch = 0.5,
                                      n_switch = 270))
  p_c <- plot(des_c)
  b_c <- ggplot2::ggplot_build(p_c)
  expect_equal(b_c$data[[1]]$yintercept, c(200, 600))
  expect_equal(b_c$data[[3]]$xintercept, 1)
  expect_identical(p_c$labels$x, "Interim statistic of X")
})
