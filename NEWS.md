# adaptive2in1 0.1.0

* Initial version.
* `endpoint_continuous()`, `endpoint_binary()` and `endpoint_tte()` specify
  the endpoints, and `design_2in1()` specifies a 2-in-1 design with the same
  or different endpoints at the interim and the final analyses.
* `oc_2in1()` computes the probability of expansion, the power through each
  path and the expected sample size from the normal approximation or by
  simulation; `type1_2in1()` computes the type I error rate, including the
  maximum over a nuisance effect on the interim endpoint.
* `oc_2in1(method = "exact")` and `type1_2in1(method = "exact")` compute the
  operating characteristics and the test size for binary endpoints exactly
  (Homma and Yoshida, 2026), ported from the adaptive2in1binary package
  without its dependencies. For the Z-pooled and Boschloo tests, tables with
  the same value of the statistic count as equally extreme, as in the formula
  of the article (Appendix A); adaptive2in1binary accumulates them in their
  order, which changes some test sizes in the fourth decimal place.
* `cutpoint_2in1()` finds the cutpoint for a target probability of expansion
  and `size_2in1()` the sample sizes for a target power. With
  `method = "exact"`, `size_2in1()` finds the maximum sample size for binary
  endpoints by the exact calculation (Homma and Yoshida, 2026, formula (7)),
  ported from the adaptive2in1binary package.
* `simulate_2in1()` simulates the design from patient-level data.
* `analyze_2in1()` applies the interim decision and the final test, and
  `estimate_2in1()` gives the naive, mean unbiased, median unbiased and
  conditional bias adjusted estimates with confidence intervals. The standard
  errors of the conditional bias adjusted estimates use the exact covariance
  given the path by default, or the covariance of Bai et al. (2024,
  Appendices I and II) with `cba_se = "bai"`, which gave slightly too narrow
  intervals for `cba_s2` given the Phase 2 path in the validation.
